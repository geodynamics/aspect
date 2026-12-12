// ------------------------------------------------------
//
// SPDX-License-Identifier: GPL-2.0-or-later
//
// SPDX-FileCopyrightText: Copyright (C) 2017-2026 by the ASPECT authors.
//
// This file is part of ASPECT.
//
// Detailed license information governing the source code and
// contributions can be found in the folder LICENSES and in
// LICENSE and CONTRIBUTING.md at the top level directory.
//
// ------------------------------------------------------

#include <algorithm>
#include <aspect/simulator/solver/matrix_free_operators.h>
#include <aspect/simulator/solver/stokes_matrix_free.h>
#include <aspect/simulator/solver/stokes_matrix_free_global_coarsening.h>
#include <aspect/simulator/solver/block_stokes_preconditioner.h>

#include <aspect/mesh_deformation/interface.h>
#include <aspect/newton.h>

#include <deal.II/fe/mapping_q.h>
#include <deal.II/fe/mapping_q_cache.h>
#include <deal.II/numerics/vector_tools.h>

#include <deal.II/matrix_free/tools.h>
#include <deal.II/lac/solver_gmres.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_idr.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_renumbering.h>

#include <type_traits>

namespace aspect
{

  namespace
  {
    template <typename VectorType>
    class MGCoarseGridApplyAMG : public MGCoarseGridBase<VectorType>
    {
      public:
        MGCoarseGridApplyAMG(const LinearAlgebra::SparseMatrix &matrix,
                             const LinearAlgebra::PreconditionAMG &amg,
                             const IndexSet &locally_owned_dofs,
                             const MPI_Comm communicator,
                             const bool solve)
          : matrix(matrix), amg(amg), solve(solve)
        {
          amg_src.reinit(locally_owned_dofs, communicator);
          amg_dst.reinit(locally_owned_dofs, communicator);
        }



        void operator()(const unsigned int,
                        VectorType &dst,
                        const VectorType &src) const override
        {
          internal::ChangeVectorTypes::copy(amg_src, src);
          if (solve)
            {
              amg_dst = 0;
              if (amg_src.l2_norm() > 1e-50)
                {
                  // This approximate linear solve is not a linear
                  // operator even with a tight tolerance. We need to
                  // investigate if a switch of the outer GMRES to
                  // FGMRES and a change of the inner CG for
                  // "expensive solve" is helpful:
                  ReductionControl control(1000, 1e-50, 1e-10);
                  SolverCG<LinearAlgebra::Vector> solver(control);
                  solver.solve(matrix, amg_dst, amg_src, amg);
                }
            }
          else
            amg.vmult(amg_dst, amg_src);
          internal::ChangeVectorTypes::copy(dst, amg_dst);
        }

      private:
        const LinearAlgebra::SparseMatrix &matrix;
        const LinearAlgebra::PreconditionAMG &amg;
        const bool solve;
        mutable LinearAlgebra::Vector amg_src;
        mutable LinearAlgebra::Vector amg_dst;
    };
  }



  template <int dim, int velocity_degree>
  void
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::declare_parameters(ParameterHandler &prm)
  {
    prm.enter_subsection ("Solver parameters");
    prm.enter_subsection ("Matrix Free");
    {
      prm.declare_entry ("Output details", "false",
                         Patterns::Bool(),
                         "Turns on extra information for the matrix free GMG solver to be printed.");
      prm.declare_entry ("Execute solver timings", "false",
                         Patterns::Bool(),
                         "Executes different parts of the Stokes solver repeatedly and print timing information. "
                         "This is for internal benchmarking purposes: It is useful if you want to see how the solver "
                         "performs. Otherwise, you don't want to enable this, since it adds additional computational cost "
                         "to get the timing information.");
      prm.declare_entry ("Minimum number of cells on coarsest level", "1",
                         Patterns::Integer(1),
                         "Minimum global number of active cells on the coarsest mesh used by the "
                         "global coarsening GMG solver for both velocity and pressure. Coarser meshes "
                         "with fewer cells are skipped. The finest mesh is always retained, even if "
                         "it has fewer cells than requested. The default value of 1 uses the full hierarchy.");
      prm.declare_entry ("Velocity coarse solver", "Apply Chebyshev smoother",
                         Patterns::Selection("Apply Chebyshev smoother|Apply AMG cycle|Solve CG with AMG"),
                         "Coarse solver for the velocity block of the global coarsening GMG solver. "
                         "Choose 'Apply Chebyshev smoother' to apply the Chebyshev smoother configured "
                         "for the coarse level, 'Apply AMG cycle' to apply one AMG V-cycle, or 'Solve "
                         "CG with AMG' to solve with CG preconditioned by the AMG V-cycle.");
    }
    prm.leave_subsection ();
    prm.leave_subsection ();

  }



  template <int dim, int velocity_degree>
  void StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim,velocity_degree>::parse_parameters(ParameterHandler &prm)
  {
    prm.enter_subsection ("Solver parameters");
    prm.enter_subsection ("Matrix Free");
    {
      print_details = prm.get_bool ("Output details");
      do_timings = prm.get_bool ("Execute solver timings");
      minimum_coarse_cells = prm.get_integer ("Minimum number of cells on coarsest level");
      const std::string coarse_solver = prm.get("Velocity coarse solver");
      if (coarse_solver == "Apply Chebyshev smoother")
        velocity_coarse_solver = VelocityCoarseSolver::chebyshev;
      else if (coarse_solver == "Apply AMG cycle")
        velocity_coarse_solver = VelocityCoarseSolver::amg;
      else if (coarse_solver == "Solve CG with AMG")
        velocity_coarse_solver = VelocityCoarseSolver::cg_amg;
      else
        AssertThrow(false, ExcNotImplemented());
    }
    prm.leave_subsection ();
    prm.leave_subsection ();
  }



  template <int dim, int velocity_degree>
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::StokesMatrixFreeHandlerGlobalCoarseningImplementation (Simulator<dim> &/*simulator*/, const Parameters<dim> &parameters)
    :
    fe_v (FE_Q<dim>(parameters.stokes_velocity_degree), dim),
    fe_p (FE_Q<dim>(parameters.stokes_velocity_degree-1), 1),

    // The finite element used to describe the viscosity on the active level
    // and to project the viscosity to GMG levels needs to be DGQ1 if we are
    // using a degree 1 representation of viscosity, and DGQ0 if we are using
    // a cellwise constant average.
    fe_projection(FE_DGQ<dim>(parameters.material_averaging
                              ==
                              MaterialModel::MaterialAveraging::AveragingOperation::project_to_Q1
                              ||
                              parameters.material_averaging
                              ==
                              MaterialModel::MaterialAveraging::AveragingOperation::project_to_Q1_only_viscosity
                              ? 1 : 0), 1)
  {}



  template <int dim, int velocity_degree>
  void
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::initialize ()
  {
    CitationInfo::add("mf");

    // Sorry, not any time soon:
    AssertThrow(!this->get_parameters().include_melt_transport, ExcNotImplemented());
    // Not very difficult to do, but will require a different mass matrix
    // operator:
    AssertThrow(!this->get_parameters().use_locally_conservative_discretization, ExcNotImplemented());

    // sanity check:
    Assert(this->introspection().variable("velocity").block_index==0, ExcNotImplemented());
    Assert(this->introspection().variable("pressure").block_index==1, ExcNotImplemented());

    // Currently cannot solve compressible flow with implicit reference density
    if (this->get_material_model().is_compressible() == true)
      AssertThrow(this->get_parameters().formulation_mass_conservation !=
                  Parameters<dim>::Formulation::MassConservation::implicit_reference_density_profile,
                  ExcNotImplemented());
  }



  template <int dim, int velocity_degree>
  std::string
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::name () const
  {
    return "GMG-GC";
  }



  template <int dim, int velocity_degree>
  void StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::assemble (LinearAlgebra::BlockVector &system_rhs)
  {
    if (this->get_parameters().mesh_deformation_enabled)
      {
        // Update the geometry information stored in the MatrixFree
        // objects from the mapping.  Grab the mapping stored in the
        // object and do not replace with the simulator mapping as we have
        // different mappings per level.
        for (auto &obj : matrix_free_objects)
          obj->update_mapping(*obj->get_mapping_info().mapping);
      }

    evaluate_material_model();

    correct_stokes_rhs(system_rhs);
  }



  template <int dim, int velocity_degree>
  void StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::evaluate_material_model ()
  {
    const auto &dof_handler_projection = dofhandlers_projection.back();

    dealii::LinearAlgebra::distributed::Vector<double> active_viscosity_vector(dof_handler_projection.locally_owned_dofs(),
                                                                               this->get_mpi_communicator());

    const Quadrature<dim> &quadrature_formula = this->introspection().quadratures.velocities;

    MatrixFreeStokesOperators::fill_active_cell_data<dim, double>(this->get_dof_handler(),
                                                                  dof_handler_projection,
                                                                  this->introspection(),
                                                                  quadrature_formula,
                                                                  this->get_material_model(),
                                                                  this->get_parameters().material_averaging,
                                                                  this->get_mapping(),
                                                                  *stokes_matrix.get_matrix_free(),
                                                                  *Schur_complement_block_matrix.get_matrix_free(),
                                                                  *A_block_matrix.get_matrix_free(),
                                                                  this->get_current_linearization_point(),
                                                                  this->get_mpi_communicator(),
                                                                  active_viscosity_vector,
                                                                  active_cell_data,
                                                                  minimum_viscosity,
                                                                  maximum_viscosity);

    active_cell_data.is_compressible = this->get_material_model().is_compressible();
    active_cell_data.pressure_scaling = this->get_pressure_scaling();

    // Store viscosity tables and other data into the active level matrix-free objects.
    stokes_matrix.set_cell_data(active_cell_data);
    BT_block.set_cell_data(active_cell_data);

    if (this->get_parameters().n_expensive_stokes_solver_steps > 0)
      {
        A_block_matrix.set_cell_data(active_cell_data);
        Schur_complement_block_matrix.set_cell_data(active_cell_data);
      }

    level_cell_data.resize(min_level, max_level);

    MGLevelObject<dealii::LinearAlgebra::distributed::Vector<GMGNumberType>> level_viscosity_vector;
    level_viscosity_vector.resize(min_level, max_level);

    // Project the active level viscosity vector to multilevel vector representations
    // using MG transfer objects. This transfer is based on the same linear operator used to
    // transfer data inside a v-cycle.
    MGLevelObject<MGTwoLevelTransfer<dim, dealii::LinearAlgebra::distributed::Vector<GMGNumberType>>>
    transfers(min_level, max_level);

    for (unsigned int l = min_level; l < max_level; ++l)
      transfers[l + 1].reinit(dofhandlers_projection[l + 1], dofhandlers_projection[l]);

    const auto interpolate_viscosity = [&](const auto degree_tag)
    {
      constexpr int degree = decltype(degree_tag)::value;

      MGLevelObject<MatrixFreeOperators::MassOperator<dim, degree>> temp_ops;
      temp_ops.resize(min_level, max_level);

      for (auto l = min_level; l <= max_level; ++l)
        {
          AffineConstraints<double> cs;
          std::shared_ptr<MatrixFree<dim,double>>
          mf(new MatrixFree<dim,double>());
          mf->reinit(get_level_triangulation_mapping(l), dofhandlers_projection[l], cs, QGauss<1>(degree+1));
          temp_ops[l].initialize(mf);
        }

      GCMGTransferType<dim,GMGNumberType> transfer(transfers, [&](const auto l, auto &vec)
      {
        temp_ops[l].initialize_dof_vector(vec);
      });

      transfer.interpolate_to_mg(dof_handler_projection,
                                 level_viscosity_vector,
                                 active_viscosity_vector);
    };

    if (dof_handler_projection.get_fe().degree == 0)
      interpolate_viscosity(std::integral_constant<int, 0>());
    else if (dof_handler_projection.get_fe().degree == 1)
      interpolate_viscosity(std::integral_constant<int, 1>());
    else
      Assert(false, ExcNotImplemented());

    FEValues<dim> fe_values_projection (this->get_mapping(),
                                        fe_projection,
                                        quadrature_formula,
                                        update_values);

    for (unsigned int level=min_level; level<=max_level; ++level)
      {
        level_cell_data[level].is_compressible = this->get_material_model().is_compressible();
        level_cell_data[level].pressure_scaling = this->get_pressure_scaling();

        // Create viscosity tables on each level.
        const unsigned int n_cells = mg_matrices_A_block[level].get_matrix_free()->n_cell_batches();

        const unsigned int n_q_points = quadrature_formula.size();

        std::vector<GMGNumberType> values_on_quad;

        // One value per cell is required for DGQ0 projection and n_q_points
        // values per cell for DGQ1.
        if (dof_handler_projection.get_fe().degree == 0)
          level_cell_data[level].viscosity.reinit(TableIndices<2>(n_cells, 1));
        else
          {
            values_on_quad.resize(n_q_points);
            level_cell_data[level].viscosity.reinit(TableIndices<2>(n_cells, n_q_points));
          }

        std::vector<types::global_dof_index> local_dof_indices(fe_projection.dofs_per_cell);
        for (unsigned int cell=0; cell<n_cells; ++cell)
          {
            const unsigned int n_components_filled = mg_matrices_A_block[level].get_matrix_free()->n_active_entries_per_cell_batch(cell);

            for (unsigned int i=0; i<n_components_filled; ++i)
              {
                typename DoFHandler<dim>::active_cell_iterator FEQ_cell =
                  mg_matrices_A_block[level].get_matrix_free()->get_cell_iterator(cell,i);
                typename DoFHandler<dim>::active_cell_iterator DG_cell(&(dofhandlers_projection[level].get_triangulation()),
                                                                       FEQ_cell->level(),
                                                                       FEQ_cell->index(),
                                                                       &dofhandlers_projection[level]);
                DG_cell->get_active_or_mg_dof_indices(local_dof_indices);

                // For DGQ0, we simply use the viscosity at the single
                // support point of the element. For DGQ1, we must project
                // back to quadrature point values.
                if (dof_handler_projection.get_fe().degree == 0)
                  level_cell_data[level].viscosity(cell, 0)[i] = level_viscosity_vector[level](local_dof_indices[0]);
                else
                  {
                    fe_values_projection.reinit(DG_cell);
                    fe_values_projection.get_function_values(level_viscosity_vector[level],
                                                             local_dof_indices,
                                                             values_on_quad);

                    // Do not allow viscosity to be greater than or less than the limits
                    // of the evaluated viscosity on the active level.
                    for (unsigned int q=0; q<n_q_points; ++q)
                      level_cell_data[level].viscosity(cell,q)[i]
                        = std::clamp(values_on_quad[q], static_cast<GMGNumberType>(minimum_viscosity), static_cast<GMGNumberType>(maximum_viscosity));
                  }

              }
          }

        // Store viscosity tables and other data into the multigrid level matrix-free objects.
        mg_matrices_A_block[level].set_cell_data (level_cell_data[level]);
        mg_matrices_Schur_complement[level].set_cell_data (level_cell_data[level]);
      }

    {
      // create active mesh tables for stuff needed in Newton method
      // and plastic dilation
      if ((Parameters<dim>::is_defect_correction(this->get_parameters().nonlinear_solver)
           && this->get_newton_handler().parameters.newton_derivative_scaling_factor != 0)
          || this->get_parameters().enable_prescribed_dilation)
        {
          active_cell_data.enable_newton_derivatives = (Parameters<dim>::is_defect_correction(this->get_parameters().nonlinear_solver)
                                                        && this->get_newton_handler().parameters.newton_derivative_scaling_factor != 0);
          active_cell_data.enable_prescribed_dilation = this->get_parameters().enable_prescribed_dilation;

          // TODO: these are not implemented yet
          for (unsigned int level=min_level; level<=max_level; ++level)
            {
              level_cell_data[level].enable_newton_derivatives = false;
              level_cell_data[level].enable_prescribed_dilation = false;
            }

          FEValues<dim> fe_values (this->get_mapping(),
                                   this->get_fe(),
                                   quadrature_formula,
                                   update_values   |
                                   update_gradients |
                                   update_quadrature_points |
                                   update_JxW_values);

          const unsigned int n_cells = stokes_matrix.get_matrix_free()->n_cell_batches();
          const unsigned int n_q_points = quadrature_formula.size();

          MaterialModel::MaterialModelInputs<dim> in(n_q_points, this->introspection().n_compositional_fields);
          MaterialModel::MaterialModelOutputs<dim> out(n_q_points, this->introspection().n_compositional_fields);
          if (this->get_parameters().enable_elasticity &&
              out.template has_additional_output_object<MaterialModel::ElasticOutputs<dim>>() == false)
            out.additional_outputs.push_back(std::make_unique<MaterialModel::ElasticOutputs<dim>>(out.n_evaluation_points()));

          if (active_cell_data.enable_newton_derivatives)
            {
              this->get_newton_handler().create_material_model_outputs(out);

              active_cell_data.strain_rate_table.reinit(TableIndices<2>(n_cells, n_q_points));
              active_cell_data.newton_factor_wrt_pressure_table.reinit(TableIndices<2>(n_cells, n_q_points));
              active_cell_data.newton_factor_wrt_strain_rate_table.reinit(TableIndices<2>(n_cells, n_q_points));

              if (active_cell_data.enable_prescribed_dilation)
                {
                  active_cell_data.dilation_derivative_wrt_pressure_table.reinit(TableIndices<2>(n_cells, n_q_points));
                  active_cell_data.dilation_derivative_wrt_strain_rate_table.reinit(TableIndices<2>(n_cells, n_q_points));
                }

              // symmetrize the Newton_system when the stabilization is symmetric or SPD
              const bool symmetrize_newton_system =
                (this->get_newton_handler().parameters.velocity_block_stabilization & Newton::Parameters::Stabilization::symmetric)
                != Newton::Parameters::Stabilization::none;
              active_cell_data.symmetrize_newton_system = symmetrize_newton_system;
            }

          if (active_cell_data.enable_prescribed_dilation)
            {
              if (out.template has_additional_output_object<MaterialModel::PrescribedPlasticDilation<dim>>() == false)
                out.additional_outputs.push_back(std::make_unique<MaterialModel::PrescribedPlasticDilation<dim>>(out.n_evaluation_points()));

              active_cell_data.dilation_lhs_term_table.reinit(TableIndices<2>(n_cells, n_q_points));
            }

          const double newton_derivative_scaling_factor = active_cell_data.enable_newton_derivatives ?
                                                          this->get_newton_handler().parameters.newton_derivative_scaling_factor :
                                                          numbers::signaling_nan<double>();

          for (unsigned int cell=0; cell<n_cells; ++cell)
            {
              const unsigned int n_components_filled = stokes_matrix.get_matrix_free()->n_active_entries_per_cell_batch(cell);

              for (unsigned int i=0; i<n_components_filled; ++i)
                {
                  typename DoFHandler<dim>::active_cell_iterator matrix_free_cell =
                    stokes_matrix.get_matrix_free()->get_cell_iterator(cell,i);
                  typename DoFHandler<dim>::active_cell_iterator simulator_cell(&(this->get_triangulation()),
                                                                                matrix_free_cell->level(),
                                                                                matrix_free_cell->index(),
                                                                                &(this->get_dof_handler()));

                  fe_values.reinit(simulator_cell);
                  in.reinit(fe_values, simulator_cell, this->introspection(), this->get_current_linearization_point());

                  this->get_material_model().fill_additional_material_model_inputs(in, this->get_current_linearization_point(), fe_values, this->introspection());
                  this->get_material_model().evaluate(in, out);

                  MaterialModel::MaterialAveraging::average(this->get_parameters().material_averaging,
                                                            in.current_cell,
                                                            fe_values.get_quadrature(),
                                                            this->get_mapping(),
                                                            in.requested_properties,
                                                            out);

                  Assert(std::isfinite(in.strain_rate[0].norm()),
                         ExcMessage("Invalid strain_rate in the MaterialModelInputs. This is likely because it was "
                                    "not filled by the caller."));

                  if (active_cell_data.enable_newton_derivatives)
                    {
                      const std::shared_ptr<const MaterialModel::MaterialModelDerivatives<dim>> derivatives
                        = out.template get_additional_output_object<MaterialModel::MaterialModelDerivatives<dim>>();

                      Assert(derivatives != nullptr,
                             ExcMessage ("Error: The Newton method requires the material to "
                                         "compute derivatives."));

                      const std::shared_ptr<const MaterialModel::ElasticOutputs<dim>> elastic_out
                        = out.template get_additional_output_object<MaterialModel::ElasticOutputs<dim>>();

                      for (unsigned int q=0; q<n_q_points; ++q)
                        {
                          // use the correct strain rate for the Jacobian
                          // when elasticity is enabled use viscoelastic strain rate
                          // when stabilization is enabled, use the deviatoric strain rate because the SPD factor
                          // that is computed is only safe for the deviatoric strain rate (see PR #5580 and issue #5555)
                          SymmetricTensor<2,dim> effective_strain_rate = in.strain_rate[q];
                          if (elastic_out != nullptr)
                            effective_strain_rate = elastic_out->viscoelastic_strain_rate[q];
                          else if ((this->get_newton_handler().parameters.velocity_block_stabilization & Newton::Parameters::Stabilization::PD) != Newton::Parameters::Stabilization::none)
                            effective_strain_rate = deviator(effective_strain_rate);

                          // use the spd factor when the stabilization is PD or SPD.
                          const double alpha =  (this->get_newton_handler().parameters.velocity_block_stabilization
                                                 & Newton::Parameters::Stabilization::PD)
                                                != Newton::Parameters::Stabilization::none
                                                ?
                                                Utilities::compute_spd_factor<dim>(out.viscosities[q],
                                                                                   effective_strain_rate,
                                                                                   derivatives->viscosity_derivative_wrt_strain_rate[q],
                                                                                   this->get_newton_handler().parameters.SPD_safety_factor)
                                                :
                                                1.0;

                          active_cell_data.newton_factor_wrt_pressure_table(cell,q)[i]
                            = derivatives->viscosity_derivative_wrt_pressure[q] *
                              derivatives->viscosity_derivative_averaging_weights[q] *
                              newton_derivative_scaling_factor;
                          Assert(std::isfinite(active_cell_data.newton_factor_wrt_pressure_table(cell,q)[i]),
                                 ExcMessage("active_cell_data.newton_factor_wrt_pressure_table is not finite: " + std::to_string(active_cell_data.newton_factor_wrt_pressure_table(cell,q)[i]) +
                                            ". Relevant variables are derivatives->viscosity_derivative_wrt_pressure[q] = " + std::to_string(derivatives->viscosity_derivative_wrt_pressure[q]) +
                                            ", derivatives->viscosity_derivative_averaging_weights[q] = " + std::to_string(derivatives->viscosity_derivative_averaging_weights[q]) +
                                            ", and newton_derivative_scaling_factor = " + std::to_string(newton_derivative_scaling_factor)));

                          for (unsigned int m=0; m<dim; ++m)
                            for (unsigned int n=0; n<dim; ++n)
                              {
                                active_cell_data.strain_rate_table(cell, q)[m][n][i]
                                  = effective_strain_rate[m][n];

                                active_cell_data.newton_factor_wrt_strain_rate_table(cell, q)[m][n][i]
                                  = derivatives->viscosity_derivative_wrt_strain_rate[q][m][n] *
                                    derivatives->viscosity_derivative_averaging_weights[q] *
                                    newton_derivative_scaling_factor * alpha;

                                Assert(std::isfinite(active_cell_data.strain_rate_table(cell, q)[m][n][i]),
                                       ExcMessage("active_cell_data.strain_rate_table has an element which is not finite: " + std::to_string(active_cell_data.strain_rate_table(cell, q)[m][n][i])));
                                Assert(std::isfinite(active_cell_data.newton_factor_wrt_strain_rate_table(cell, q)[m][n][i]),
                                       ExcMessage("active_cell_data.newton_factor_wrt_strain_rate_table has an element which is not finite: " + std::to_string(active_cell_data.newton_factor_wrt_strain_rate_table(cell, q)[m][n][i])));
                              }

                          if (active_cell_data.enable_prescribed_dilation)
                            {
                              active_cell_data.dilation_derivative_wrt_pressure_table(cell,q)[i]
                                = derivatives->dilation_derivative_wrt_pressure[q] * newton_derivative_scaling_factor;
                              Assert(std::isfinite(active_cell_data.dilation_derivative_wrt_pressure_table(cell,q)[i]),
                                     ExcMessage("active_cell_data.dilation_derivative_wrt_pressure_table is not finite: " + std::to_string(active_cell_data.dilation_derivative_wrt_pressure_table(cell,q)[i]) +
                                                ". Relevant variables are derivatives->dilation_derivative_wrt_pressure[q] = " + std::to_string(derivatives->dilation_derivative_wrt_pressure[q]) +
                                                " and newton_derivative_scaling_factor = " + std::to_string(newton_derivative_scaling_factor)));

                              for (unsigned int m=0; m<dim; ++m)
                                for (unsigned int n=0; n<dim; ++n)
                                  {
                                    active_cell_data.dilation_derivative_wrt_strain_rate_table(cell,q)[m][n][i]
                                      = derivatives->dilation_derivative_wrt_strain_rate[q][m][n] *
                                        newton_derivative_scaling_factor;
                                    Assert(std::isfinite(active_cell_data.dilation_derivative_wrt_pressure_table(cell,q)[i]),
                                           ExcMessage("active_cell_data.dilation_derivative_wrt_strain_rate_table is not finite: " + std::to_string(active_cell_data.dilation_derivative_wrt_pressure_table(cell,q)[i]) +
                                                      ". Relevant variables are derivatives->dilation_derivative_wrt_strain_rate[q] = " + std::to_string(derivatives->dilation_derivative_wrt_pressure[q]) +
                                                      " and newton_derivative_scaling_factor = " + std::to_string(newton_derivative_scaling_factor)));
                                  }
                            }
                        }
                    }

                  if (active_cell_data.enable_prescribed_dilation)
                    {
                      const std::shared_ptr<const MaterialModel::PrescribedPlasticDilation<dim>> prescribed_dilation
                        = out.template get_additional_output_object<MaterialModel::PrescribedPlasticDilation<dim>>();

                      for (unsigned int q = 0; q < n_q_points; ++q)
                        {
                          active_cell_data.dilation_lhs_term_table(cell,q)[i] = prescribed_dilation->dilation_lhs_term[q];
                          Assert(std::isfinite(active_cell_data.dilation_lhs_term_table(cell,q)[i]),
                                 ExcMessage("active_cell_data.dilation_lhs_term_table is not finite: " + std::to_string(active_cell_data.dilation_lhs_term_table(cell,q)[i])));
                        }
                    }
                }
            }
        }
      else
        {
          // delete data used for Newton derivatives and prescribed dilation
          // TODO: use Table::clear() once implemented in 10.0.pre
          active_cell_data.enable_newton_derivatives = false;
          active_cell_data.enable_prescribed_dilation = false;
          active_cell_data.newton_factor_wrt_pressure_table.reinit(TableIndices<2>(0,0));
          active_cell_data.strain_rate_table.reinit(TableIndices<2>(0,0));
          active_cell_data.newton_factor_wrt_strain_rate_table.reinit(TableIndices<2>(0,0));
          active_cell_data.dilation_lhs_term_table.reinit(TableIndices<2>(0,0));
          active_cell_data.dilation_derivative_wrt_pressure_table.reinit(TableIndices<2>(0,0));
          active_cell_data.dilation_derivative_wrt_strain_rate_table.reinit(TableIndices<2>(0,0));

          for (unsigned int level=min_level; level<=max_level; ++level)
            {
              level_cell_data[level].enable_newton_derivatives = false;
              level_cell_data[level].enable_prescribed_dilation = false;
            }
        }
    }

    {
      // Create active mesh tables to store the product of the pressure perturbation and
      // the normalized gravity used in the free surface stabilization.
      // Currently, mutilevel is not implemented yet, it may slow down the convergence.

      // TODO: implement multilevel surface terms for the free surface stabilization.

      active_cell_data.apply_stabilization_free_surface_faces = this->get_parameters().mesh_deformation_enabled
                                                                && !this->get_mesh_deformation_handler().get_free_surface_boundary_indicators().empty();
      if (active_cell_data.apply_stabilization_free_surface_faces == true)
        {
          const double free_surface_theta = this->get_mesh_deformation_handler().get_free_surface_theta();

          const Quadrature<dim-1> &face_quadrature_formula = this->introspection().face_quadratures.velocities;

          const unsigned int n_face_q_points = face_quadrature_formula.size();

          // We need the gradients for the material model inputs.
          FEFaceValues<dim> fe_face_values (this->get_mapping(),
                                            this->get_fe(),
                                            face_quadrature_formula,
                                            update_values   |
                                            update_gradients |
                                            update_quadrature_points |
                                            update_JxW_values);

          const unsigned int n_faces_boundary = stokes_matrix.get_matrix_free()->n_boundary_face_batches();
          const unsigned int n_faces_interior = stokes_matrix.get_matrix_free()->n_inner_face_batches();

          active_cell_data.free_surface_boundary_indicators =
            this->get_mesh_deformation_handler().get_free_surface_boundary_indicators();

          MaterialModel::MaterialModelInputs<dim> face_material_inputs(n_face_q_points, this->introspection().n_compositional_fields);
          face_material_inputs.requested_properties = MaterialModel::MaterialProperties::density;
          MaterialModel::MaterialModelOutputs<dim> face_material_outputs(n_face_q_points, this->introspection().n_compositional_fields);

          active_cell_data.free_surface_stabilization_term_table.reinit(n_faces_boundary, n_face_q_points);

          for (unsigned int face=n_faces_interior; face<n_faces_boundary + n_faces_interior; ++face)
            {
              const unsigned int n_components_filled = stokes_matrix.get_matrix_free()->n_active_entries_per_face_batch(face);

              for (unsigned int i=0; i<n_components_filled; ++i)
                {
                  // The first element of the pair is the active cell iterator
                  // the second element of the pair is the face number
                  const auto cell_face_pair = stokes_matrix.get_matrix_free()->get_face_iterator(face, i, true);

                  typename DoFHandler<dim>::active_cell_iterator matrix_free_cell =
                    cell_face_pair.first;
                  typename DoFHandler<dim>::active_cell_iterator simulator_cell(&(this->get_triangulation()),
                                                                                matrix_free_cell->level(),
                                                                                matrix_free_cell->index(),
                                                                                &(this->get_dof_handler()));

                  const types::boundary_id boundary_indicator = stokes_matrix.get_matrix_free()->get_boundary_id(face);
                  Assert(boundary_indicator == simulator_cell->face(cell_face_pair.second)->boundary_id(), ExcInternalError());

                  // only apply on free surface faces
                  if (active_cell_data.free_surface_boundary_indicators.find(boundary_indicator)
                      == active_cell_data.free_surface_boundary_indicators.end())
                    continue;

                  fe_face_values.reinit(simulator_cell, cell_face_pair.second);

                  face_material_inputs.reinit  (fe_face_values,
                                                simulator_cell,
                                                this->introspection(),
                                                this->get_solution());
                  face_material_inputs.requested_properties = MaterialModel::MaterialProperties::density;
                  this->get_material_model().evaluate(face_material_inputs, face_material_outputs);

                  for (unsigned int q = 0; q < n_face_q_points; ++q)
                    {
                      const Tensor<1,dim>
                      gravity = this->get_gravity_model().gravity_vector(fe_face_values.quadrature_point(q));
                      const double g_norm = gravity.norm();

                      const Tensor<1,dim> g_hat = (g_norm == 0.0 ? Tensor<1,dim>() : gravity/g_norm);

                      const double pressure_perturbation = face_material_outputs.densities[q] *
                                                           this->get_timestep() *
                                                           free_surface_theta *
                                                           g_norm;
                      for (unsigned int d = 0; d < dim; ++d)
                        active_cell_data.free_surface_stabilization_term_table(face - n_faces_interior, q)[d][i]
                          = pressure_perturbation * g_hat[d];
                    }
                }
            }
        }
    }
  }



  template <int dim, int velocity_degree>
  void StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::correct_stokes_rhs(LinearAlgebra::BlockVector &system_rhs)
  {
    // We never include Newton terms in step 0 and after that we solve with zero boundary conditions.
    // Therefore, we don't need to include Newton terms here.

    const bool is_compressible = this->get_material_model().is_compressible();

    dealii::LinearAlgebra::distributed::BlockVector<double> rhs_correction(2);
    dealii::LinearAlgebra::distributed::BlockVector<double> u0(2);

    stokes_matrix.initialize_dof_vector(rhs_correction);
    stokes_matrix.initialize_dof_vector(u0);

    // The vector u0 is a zero vector, but we need to ensure that it
    // has the correct boundary values:
    u0 = 0;

    IndexSet stokes_dofs (this->get_dof_handler().n_dofs());
    stokes_dofs.add_range (0, u0.size());
    const AffineConstraints<double> current_stokes_constraints
      = this->get_current_constraints().get_view (stokes_dofs);
    current_stokes_constraints.distribute(u0);

    u0.update_ghost_values();

    rhs_correction = 0;

    FEEvaluation<dim,velocity_degree,velocity_degree+1,dim,double>
    velocity (*stokes_matrix.get_matrix_free(), 0);
    FEEvaluation<dim,velocity_degree-1,velocity_degree+1,1,double>
    pressure (*stokes_matrix.get_matrix_free(), 1);

    const bool use_viscosity_at_quadrature_points
      = (active_cell_data.viscosity.size(1) == velocity.n_q_points);

    const unsigned int n_cells = stokes_matrix.get_matrix_free()->n_cell_batches();

    // Much like the matrix-free apply_add() functions compute a matrix-vector
    // product by looping over cells and applying local matrix operations,
    // here we apply the negative of the stokes_matrix operator to u0.
    for (unsigned int cell=0; cell<n_cells; ++cell)
      {
        VectorizedArray<double> viscosity_x_2 = 2.0*active_cell_data.viscosity(cell, 0);

        // We must use read_dof_values_plain() as to not overwrite boundary information
        // with the zero boundary used by the stokes_matrix operator.
        velocity.reinit (cell);
        velocity.read_dof_values_plain (u0.block(0));
        velocity.evaluate (EvaluationFlags::gradients);

        pressure.reinit (cell);
        pressure.read_dof_values_plain (u0.block(1));
        pressure.evaluate (EvaluationFlags::values);

        for (const unsigned int q : velocity.quadrature_point_indices())
          {
            // Only update the viscosity if a Q1 projection is used.
            if (use_viscosity_at_quadrature_points)
              viscosity_x_2 = 2.0*active_cell_data.viscosity(cell, q);

            SymmetricTensor<2,dim,VectorizedArray<double>> sym_grad_u =
              velocity.get_symmetric_gradient (q);
            const VectorizedArray<double> pres = pressure.get_value(q);
            const VectorizedArray<double> div = trace(sym_grad_u);
            pressure.submit_value(this->get_pressure_scaling()*div, q);

            sym_grad_u *= viscosity_x_2;

            for (unsigned int d=0; d<dim; ++d)
              sym_grad_u[d][d] -= this->get_pressure_scaling()*pres;

            if (is_compressible)
              for (unsigned int d=0; d<dim; ++d)
                sym_grad_u[d][d] -= viscosity_x_2/3.0*div;

            velocity.submit_symmetric_gradient(-1.0*sym_grad_u, q);
          }


        velocity.integrate_scatter (EvaluationFlags::gradients,
                                    rhs_correction.block(0));

        pressure.integrate_scatter (EvaluationFlags::values,
                                    rhs_correction.block(1));
      }

    if (active_cell_data.apply_stabilization_free_surface_faces)
      {
        const unsigned int n_faces_boundary = stokes_matrix.get_matrix_free()->n_boundary_face_batches();
        const unsigned int n_faces_interior = stokes_matrix.get_matrix_free()->n_inner_face_batches();

        FEFaceEvaluation<dim,velocity_degree,velocity_degree+1,dim,double>
        velocity_boundary(*stokes_matrix.get_matrix_free());

        for (unsigned int face=n_faces_interior; face<n_faces_boundary + n_faces_interior; ++face)
          {
            const auto boundary_id = stokes_matrix.get_matrix_free()->get_boundary_id(face);
            if (active_cell_data.free_surface_boundary_indicators.find(boundary_id)
                == active_cell_data.free_surface_boundary_indicators.end())
              continue;

            velocity_boundary.reinit(face);
            velocity_boundary.read_dof_values_plain (u0.block(0));
            velocity_boundary.evaluate (EvaluationFlags::values);

            for (const unsigned int q : velocity_boundary.quadrature_point_indices())
              {
                const Tensor<1, dim, VectorizedArray<double>> phi_u_i = velocity_boundary.get_value(q);
#if DEAL_II_VERSION_GTE(9, 7, 0)
                const auto &normal_vector = velocity_boundary.normal_vector(q);
#else
                const auto &normal_vector = velocity_boundary.get_normal_vector(q);
#endif
                const auto stabilization_tensor = active_cell_data.free_surface_stabilization_term_table(face - n_faces_interior, q);
                const auto value_submit = (stabilization_tensor * phi_u_i) * normal_vector;
                velocity_boundary.submit_value(value_submit, q);

              }
            velocity_boundary.integrate_scatter(EvaluationFlags::values,
                                                rhs_correction.block(0));
          }
      }

    rhs_correction.compress(VectorOperation::add);

    // Copy to the correct vector type and add the correction to the system rhs.
    LinearAlgebra::BlockVector stokes_rhs_correction (this->introspection().index_sets.stokes_partitioning, this->get_mpi_communicator());
    internal::ChangeVectorTypes::copy(stokes_rhs_correction,rhs_correction);

    system_rhs.block(0) += stokes_rhs_correction.block(0);
    system_rhs.block(1) += stokes_rhs_correction.block(1);
  }



  template <int dim, int velocity_degree>
  StokesSolver::SolverOutputs
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim,velocity_degree>::solve(const LinearAlgebra::BlockSparseMatrix &/*system_matrix*/,
      const LinearAlgebra::BlockVector &system_rhs,
      const bool solve_newton_system,
      const double last_pressure_normalization_adjustment,
      LinearAlgebra::BlockVector &solution_vector)
  {
    StokesSolver::SolverOutputs outputs;

    // Below we define all the objects needed to build the GMG preconditioner:
    using VectorType = dealii::LinearAlgebra::distributed::Vector<GMGNumberType>;

    // ABlock GMG Smoother: Chebyshev, degree 4. Parameter values were chosen
    // by trial and error. We use a more powerful version of the smoother on the
    // coarsest level than on the other levels.
    using ASmootherType = PreconditionChebyshev<GMGABlockMatrixType,VectorType>;
    mg::SmootherRelaxation<ASmootherType, VectorType>
    mg_smoother_A;
    {
      MGLevelObject<typename ASmootherType::AdditionalData> smoother_data_A;
      smoother_data_A.resize(min_level, max_level);
      for (unsigned int level = min_level; level<=max_level; ++level)
        {
          if (level > min_level)
            {
              smoother_data_A[level].smoothing_range = 15.;
              smoother_data_A[level].degree = 4;
              smoother_data_A[level].eig_cg_n_iterations = 10;
            }
          else
            {
              smoother_data_A[level].smoothing_range = 1e-3;
              smoother_data_A[level].degree = 8;
              smoother_data_A[level].eig_cg_n_iterations = 100;
            }
          smoother_data_A[level].preconditioner = mg_matrices_A_block[level].get_matrix_diagonal_inverse();
        }
      mg_smoother_A.initialize(mg_matrices_A_block, smoother_data_A);
    }

    // Schur complement matrix GMG Smoother: Chebyshev, degree 4. Parameter values
    // were chosen by trial and error. We use a more powerful version of the smoother
    // on the coarsest level than on the other levels.
    using MSmootherType = PreconditionChebyshev<GMGSchurComplementMatrixType,VectorType>;
    mg::SmootherRelaxation<MSmootherType, VectorType>
    mg_smoother_Schur(4);
    {
      MGLevelObject<typename MSmootherType::AdditionalData> smoother_data_Schur;
      smoother_data_Schur.resize(min_level, max_level);
      for (unsigned int level = min_level; level<=max_level; ++level)
        {
          if (level > min_level)
            {
              smoother_data_Schur[level].smoothing_range = 15.;
              smoother_data_Schur[level].degree = 4;
              smoother_data_Schur[level].eig_cg_n_iterations = 10;
            }
          else
            {
              // The pressure mass matrix scaled by inverse diagonal has eigenvalues in
              // [0.5^dim, 1.5^dim] for Q1 and Q2 pressure. The Lanczos eigenvalue
              // estimate in deal.II uses a mean zero starting vector, so it misses the
              // largest eigenvalue. Instead, we manually prescribe the eigenvalues with
              // a safety factor:
              smoother_data_Schur[level].max_eigenvalue = 1.2*Utilities::fixed_power<dim>(1.5);
              smoother_data_Schur[level].smoothing_range = 1.2*Utilities::fixed_power<dim>(3.0);
              smoother_data_Schur[level].eig_cg_n_iterations = 0;
              smoother_data_Schur[level].degree = 8;
            }
          smoother_data_Schur[level].preconditioner = mg_matrices_Schur_complement[level].get_matrix_diagonal_inverse();
        }
      mg_smoother_Schur.initialize(mg_matrices_Schur_complement, smoother_data_Schur);
    }

    // Estimate the eigenvalues for the Chebyshev smoothers.

    types::global_dof_index coarse_A_size = numbers::invalid_dof_index, coarse_S_size = numbers::invalid_dof_index;

    //TODO: The setup for the smoother (as well as the entire GMG setup) should
    //       be moved to an assembly timing block instead of the Stokes solve
    //       timing block (as is currently the case).
    for (unsigned int level = min_level; level<=max_level; ++level)
      {
        VectorType temp_velocity;
        VectorType temp_pressure;
        mg_matrices_A_block[level].initialize_dof_vector(temp_velocity);
        mg_matrices_Schur_complement[level].initialize_dof_vector(temp_pressure);

        mg_smoother_A[level].estimate_eigenvalues(temp_velocity);
        mg_smoother_Schur[level].estimate_eigenvalues(temp_pressure);

        if (level==min_level)
          {
            coarse_A_size = temp_velocity.size();
            coarse_S_size = temp_pressure.size();
          }
      }


    // Set up AMG only when it is selected as the velocity coarse solver.
    LinearAlgebra::SparseMatrix coarse_matrix_A;
    LinearAlgebra::PreconditionAMG amg_A;
    MGCoarseGridApplySmoother<VectorType> coarse_chebyshev_A;
    std::unique_ptr<MGCoarseGridApplyAMG<VectorType>> coarse_amg_A;
    MGCoarseGridBase<VectorType> *mg_coarse_A;
    if (velocity_coarse_solver == VelocityCoarseSolver::chebyshev)
      {
        coarse_chebyshev_A.initialize(mg_smoother_A);
        mg_coarse_A = &coarse_chebyshev_A;
      }
    else
      {
        LinearAlgebra::PreconditionAMG::AdditionalData amg_data;
        amg_data.elliptic = true;
#ifdef ASPECT_USE_TPETRA
#if DEAL_II_VERSION_GTE(9,9,0)
        // constant modes in Tpetra are only supported since deal.II 9.9.0
        amg_data.constant_modes = DoFTools::extract_constant_modes(
                                    dofhandlers_v[min_level], ComponentMask(dim, true));
#endif
#else
        amg_data.higher_order_elements = true;
#if DEAL_II_VERSION_GTE(9,7,0)
        amg_data.constant_modes = DoFTools::extract_constant_modes(
                                    dofhandlers_v[min_level], ComponentMask(dim, true));
#else
        DoFTools::extract_constant_modes(dofhandlers_v[min_level],
                                         ComponentMask(dim, true),
                                         amg_data.constant_modes);
#endif
#endif

        mg_matrices_A_block[min_level].assemble_system_matrix(coarse_matrix_A);
        amg_A.initialize(coarse_matrix_A, amg_data);
        coarse_amg_A = std::make_unique<MGCoarseGridApplyAMG<VectorType>>(
                         coarse_matrix_A, amg_A, dofhandlers_v[min_level].locally_owned_dofs(),
                         this->get_mpi_communicator(), velocity_coarse_solver == VelocityCoarseSolver::cg_amg);
        mg_coarse_A = coarse_amg_A.get();
      }

    MGCoarseGridApplySmoother<VectorType> mg_coarse_Schur;
    mg_coarse_Schur.initialize(mg_smoother_Schur);


    if (print_details)
      {
        const unsigned int n_levels = max_level - min_level + 1;
        const std::string solver = (this->get_parameters().stokes_krylov_type == Parameters<dim>::StokesKrylovType::idr_s) ? ("IDR(" + std::to_string(this->get_parameters().idr_s_parameter) + ")") : "GMRES";

        this->get_pcout() << std::endl
                          << "     GMG coarse size A: " << coarse_A_size << ", coarse size S: " << coarse_S_size << std::endl
                          << "     GMG levels: " << min_level << " - " << max_level << " ("<< n_levels << " levels)" << std::endl
                          << "     Viscosity range: " << minimum_viscosity << " - " << maximum_viscosity << std::endl
                          << "     Stokes solver (" << solver << "): " << std::flush;
      }

    // MG Matrix
    mg::Matrix<VectorType> mg_matrix_A(mg_matrices_A_block);
    mg::Matrix<VectorType> mg_matrix_Schur(mg_matrices_Schur_complement);

    // MG object
    Multigrid<VectorType> mg_A(mg_matrix_A,
                               *mg_coarse_A,
                               *mg_transfer_A_block,
                               mg_smoother_A,
                               mg_smoother_A,
                               min_level, max_level);

    Multigrid<VectorType> mg_Schur(mg_matrix_Schur,
                                   mg_coarse_Schur,
                                   *mg_transfer_Schur_complement,
                                   mg_smoother_Schur,
                                   mg_smoother_Schur,
                                   min_level, max_level);

    // GMG Preconditioner for ABlock and Schur complement
    using GMGPreconditioner = PreconditionMG<dim, VectorType, GCMGTransferType<dim,double>>;
    GMGPreconditioner prec_A(dofhandlers_v.back(), mg_A, *mg_transfer_A_block);
    GMGPreconditioner prec_Schur(dofhandlers_p.back(), mg_Schur, *mg_transfer_Schur_complement);


    // Many parts of the solver depend on the block layout (velocity = 0,
    // pressure = 1). For example the linearized_stokes_initial_guess vector or the StokesBlock matrix
    // wrapper. Let us make sure that this holds (and shorten their names):
    const unsigned int block_vel = this->introspection().block_indices.velocities;
    const unsigned int block_p = (this->get_parameters().include_melt_transport) ?
                                 this->introspection().variable("fluid pressure").block_index
                                 : this->introspection().block_indices.pressure;

    LinearAlgebra::BlockVector distributed_stokes_solution (this->introspection().index_sets.stokes_partitioning,
                                                            this->get_mpi_communicator());
    // extract Stokes parts of rhs vector
    LinearAlgebra::BlockVector distributed_stokes_rhs(this->introspection().index_sets.stokes_partitioning,
                                                      this->get_mpi_communicator());

    distributed_stokes_rhs.block(block_vel) = system_rhs.block(block_vel);
    distributed_stokes_rhs.block(block_p) = system_rhs.block(block_p);

    Assert(block_vel == 0, ExcNotImplemented());
    Assert(block_p == 1, ExcNotImplemented());
    Assert(!this->get_parameters().include_melt_transport
           || this->introspection().variable("compaction pressure").block_index == 1, ExcNotImplemented());

    // Solve the singular system for translations in the nullspace instead
    // of using the constraint from Simulator::setup_nullspace_constraints().
    const auto &translation_modes = A_block_matrix.get_nullspace_modes();
    const std::vector<types::global_dof_index> translation_constrained_dofs
      = MatrixFreeStokesOperators::NullspaceTranslations::make_rhs_consistent(distributed_stokes_rhs.block(0),
                                                                              translation_modes,
                                                                              this->get_current_constraints());

    // create a completely distributed vector that will be used for
    // the scaled and denormalized solution and later used as a
    // starting guess for the linear solver
    LinearAlgebra::BlockVector linearized_stokes_initial_guess (this->introspection().index_sets.stokes_partitioning,
                                                                this->get_mpi_communicator());

    // copy the velocity and pressure from current_linearization_point into
    // the vector linearized_stokes_initial_guess. We need to do the copy because
    // linearized_stokes_variables has a different
    // layout than current_linearization_point, which also contains all the
    // other solution variables.
    if (solve_newton_system == false)
      {
        linearized_stokes_initial_guess.block (block_vel) = this->get_current_linearization_point().block (block_vel);
        linearized_stokes_initial_guess.block (block_p) = this->get_current_linearization_point().block (block_p);

        this->denormalize_pressure (last_pressure_normalization_adjustment,
                                    linearized_stokes_initial_guess);

        // Removing the nullspace after the last solve made the degrees of
        // freedom constrained for the nullspace nonzero. Shift the velocity
        // by a translation, which does not change the residual, rather than
        // setting these degrees of freedom to zero below:
        this->apply_nullspace_constraints_to_velocity(linearized_stokes_initial_guess);
      }
    else
      {
        // The Newton solver solves for updates to variables, for which our best guess is zero when
        // the it isn't the first nonlinear iteration. When it is the first nonlinear iteration, we
        // have to assemble the full (non-defect correction) Picard, to get the boundary conditions
        // right in combination with being able to use the initial guess optimally. So we may never
        // end up here when it is the first nonlinear iteration.
        Assert(this->get_nonlinear_iteration() != 0,
               ExcMessage ("The Newton solver may not be active in the first nonlinear iteration"));

        linearized_stokes_initial_guess.block (block_vel) = 0;
        linearized_stokes_initial_guess.block (block_p) = 0;
      }

    this->get_current_constraints().set_zero (linearized_stokes_initial_guess);
    linearized_stokes_initial_guess.block (block_p) /= this->get_pressure_scaling();

    double solver_tolerance = 0;
    if (solve_newton_system == false)
      {
        // (ab)use the distributed solution vector to temporarily put a residual in
        // (we don't care about the residual vector -- all we care about is the
        // value (number) of the initial residual). The initial residual is returned
        // to the caller (for nonlinear computations). This value is computed before
        // the solve because we want to compute || A^{k+1} U^k - F^{k+1} ||, which is
        // the nonlinear residual. Because the place where the nonlinear residual is
        // checked against the nonlinear tolerance comes after the solve, the system
        // is solved one time too many in the case of a nonlinear Picard solver.

        // We must copy between Trilinos/dealii vector types
        dealii::LinearAlgebra::distributed::BlockVector<double> solution_copy(2);
        dealii::LinearAlgebra::distributed::BlockVector<double> initial_copy(2);
        dealii::LinearAlgebra::distributed::BlockVector<double> rhs_copy(2);

        stokes_matrix.initialize_dof_vector(solution_copy);
        stokes_matrix.initialize_dof_vector(initial_copy);
        stokes_matrix.initialize_dof_vector(rhs_copy);

        internal::ChangeVectorTypes::copy(solution_copy,distributed_stokes_solution);
        internal::ChangeVectorTypes::copy(initial_copy,linearized_stokes_initial_guess);
        internal::ChangeVectorTypes::copy(rhs_copy,distributed_stokes_rhs);

        // Compute residual l2_norm
        stokes_matrix.vmult(solution_copy,initial_copy);
        solution_copy.sadd(-1,1,rhs_copy);
        // As in the matrix-based solvers, the rows of the degrees of
        // freedom constrained for the nullspace removal do not contribute
        // to the residual:
        MatrixFreeStokesOperators::NullspaceTranslations::set_entries_to_zero(solution_copy.block(0),
                                                                              translation_constrained_dofs);
        outputs.initial_nonlinear_residual = solution_copy.l2_norm();

        // Note: the residual is computed with a zero velocity, effectively computing
        // || B^T p - g ||, which we are going to use for our solver tolerance.
        // We do not use the current velocity for the initial residual because
        // this would not decrease the number of iterations if we had a better
        // initial guess (say using a smaller timestep). But we need to use
        // the pressure instead of only using the norm of the rhs, because we
        // are only interested in the part of the rhs not balanced by the static
        // pressure (the current pressure is a good approximation for the static
        // pressure).
        initial_copy.block(0) = 0.;
        stokes_matrix.vmult(solution_copy,initial_copy);
        solution_copy.block(0).sadd(-1,1,rhs_copy.block(0));
        MatrixFreeStokesOperators::NullspaceTranslations::set_entries_to_zero(solution_copy.block(0),
                                                                              translation_constrained_dofs);

        const double residual_u = solution_copy.block(0).l2_norm();

        const double residual_p = rhs_copy.block(1).l2_norm();

        solver_tolerance = this->get_parameters().linear_stokes_solver_tolerance *
                           std::sqrt(residual_u*residual_u+residual_p*residual_p);
      }
    else
      {
        // if we are solving for the Newton update, then the initial guess of the solution
        // vector is the zero vector, and the starting (nonlinear) residual is simply
        // the norm of the (Newton) right hand side vector
        // (without the rows of the degrees of freedom constrained for the
        // nullspace removal, as in the matrix-based solvers)
        dealii::LinearAlgebra::distributed::BlockVector<double> rhs_copy(2);
        stokes_matrix.initialize_dof_vector(rhs_copy);
        internal::ChangeVectorTypes::copy(rhs_copy,distributed_stokes_rhs);
        MatrixFreeStokesOperators::NullspaceTranslations::set_entries_to_zero(rhs_copy.block(0),
                                                                              translation_constrained_dofs);
        const double residual_u = rhs_copy.block(0).l2_norm();
        const double residual_p = distributed_stokes_rhs.block(1).l2_norm();
        solver_tolerance = this->get_parameters().linear_stokes_solver_tolerance *
                           std::sqrt(residual_u*residual_u+residual_p*residual_p);

        // as described in the documentation of the function, the initial
        // nonlinear residual for the Newton method is computed by just
        // taking the norm of the right hand side
        outputs.initial_nonlinear_residual = std::sqrt(residual_u*residual_u+residual_p*residual_p);
      }

    // Now overwrite the solution vector again with the current best guess
    // to solve the linear system
    distributed_stokes_solution = linearized_stokes_initial_guess;

    // Again, copy solution and rhs vectors to solve with matrix-free operators
    dealii::LinearAlgebra::distributed::BlockVector<double> solution_copy(2);
    dealii::LinearAlgebra::distributed::BlockVector<double> rhs_copy(2);

    stokes_matrix.initialize_dof_vector(solution_copy);
    stokes_matrix.initialize_dof_vector(rhs_copy);

    internal::ChangeVectorTypes::copy(solution_copy,distributed_stokes_solution);
    internal::ChangeVectorTypes::copy(rhs_copy,distributed_stokes_rhs);

    // create Solver controls for the cheap and expensive solver phase
    SolverControl solver_control_cheap (this->get_parameters().n_cheap_stokes_solver_steps,
                                        solver_tolerance, true);
    SolverControl solver_control_expensive (this->get_parameters().n_expensive_stokes_solver_steps,
                                            solver_tolerance);

    solver_control_cheap.enable_history_data();
    solver_control_expensive.enable_history_data();

    // create a cheap preconditioner that consists of only a single V-cycle
    using GMGPreconditioner = PreconditionMG<dim, VectorType, GCMGTransferType<dim,double>>;
    internal::InverseVelocityBlock<GMGPreconditioner, VectorType, ABlockMatrixType>
    inverse_velocity_block_cheap(A_block_matrix,
                                 prec_A,
                                 /*do_solve_A = */ false,
                                 this->stokes_A_block_is_symmetric(),
                                 this->get_parameters().linear_solver_A_block_tolerance);
    internal::InverseVelocityBlock<GMGPreconditioner, VectorType, ABlockMatrixType>
    inverse_velocity_block_expensive(A_block_matrix,
                                     prec_A,
                                     /*do_solve_A = */ true,
                                     this->stokes_A_block_is_symmetric(),
                                     this->get_parameters().linear_solver_A_block_tolerance
                                    );
    using SchurApproximationType=internal::SchurApproximation<GMGPreconditioner, StokesMatrixType, SchurComplementMatrixType, VectorType>;

    internal::SchurApproximation<GMGPreconditioner, StokesMatrixType, SchurComplementMatrixType, VectorType>
    schur_approximation_cheap(prec_Schur,
                              stokes_matrix,
                              Schur_complement_block_matrix,
                              /*do_solve_Schur*/ false,
                              this->get_parameters().linear_solver_S_block_tolerance);

    internal::SchurApproximation<GMGPreconditioner, StokesMatrixType, SchurComplementMatrixType, VectorType>
    schur_approximation_expensive(prec_Schur,
                                  stokes_matrix,
                                  Schur_complement_block_matrix,
                                  /*do_solve_Schur*/ true,
                                  this->get_parameters().linear_solver_S_block_tolerance);
    const internal::BlockSchurPreconditioner<internal::InverseVelocityBlock<GMGPreconditioner,VectorType,ABlockMatrixType>,
          SchurApproximationType,BTBlockOperatorType, dealii::LinearAlgebra::distributed::BlockVector<double>>
          preconditioner_cheap (inverse_velocity_block_cheap,
                                schur_approximation_cheap,
                                BT_block);

    const internal::BlockSchurPreconditioner<internal::InverseVelocityBlock<GMGPreconditioner,VectorType,ABlockMatrixType>,
          SchurApproximationType, BTBlockOperatorType, dealii::LinearAlgebra::distributed::BlockVector<double>>
          preconditioner_expensive (inverse_velocity_block_expensive,
                                    schur_approximation_expensive,
                                    BT_block);

    PrimitiveVectorMemory<dealii::LinearAlgebra::distributed::BlockVector<double>> mem;

    // Time vmult of different matrix-free operators, solver IDR with the cheap preconditioner, and
    // solver GMRES with the cheap preconditioner. Each timing is repeated 10 times, and the
    // function may be called a couple of times within each timing, depending on the argument repeats.
    if (do_timings)
      {
        const int n_timings = 10;
        Timer timer(this->get_mpi_communicator());

        auto time_this = [&](const char *name, int repeats, const std::function<void()> &body, const std::function<void()> &prepare)
        {
          this->get_pcout() << "Timing " << name << ' ' << n_timings << " time(s) and repeat "
                            << repeats << " time(s) within each timing:" << std::endl;

          body(); // warm up

          double average_time = 0.;

          for (int i=0; i<n_timings; ++i)
            {
              prepare();
              this->get_pcout() << "\t..." << std::flush;
              timer.restart();

              for (int r=0; r<repeats; ++r)
                body();

              timer.stop();
              double time = timer.wall_time();
              const double average_time_per_timing = time/repeats;
              this->get_pcout() << average_time_per_timing << std::endl;
              average_time += average_time_per_timing;
            }

          this->get_pcout() << "\taverage wall time of all: "<< average_time/n_timings << " seconds" << std::endl;

        };

        // stokes vmult
        {
          dealii::LinearAlgebra::distributed::BlockVector<double> tmp_dst = solution_copy;
          dealii::LinearAlgebra::distributed::BlockVector<double> tmp_src = rhs_copy;
          time_this("stokes_vmult", 10,
                    [&] ()
          {
            stokes_matrix.vmult(tmp_dst, tmp_src);
          },
          [&] ()
          {
            tmp_src = tmp_dst;
          }
                   );
        }

        // stokes preconditioner
        {
          dealii::LinearAlgebra::distributed::BlockVector<double> tmp_dst = solution_copy;
          dealii::LinearAlgebra::distributed::BlockVector<double> tmp_src = rhs_copy;
          time_this("stokes_preconditioner", 1,
                    [&] ()
          {
            preconditioner_cheap.vmult(tmp_dst, tmp_src);
          },
          [&] ()
          {
            tmp_src = tmp_dst;
          }
                   );
        }
        // A preconditioner
        {
          dealii::LinearAlgebra::distributed::BlockVector<double> tmp_dst = solution_copy;
          dealii::LinearAlgebra::distributed::BlockVector<double> tmp_src = rhs_copy;
          time_this("A_preconditioner", 1,
                    [&] ()
          {
            prec_A.vmult(tmp_dst.block(0), tmp_src.block(0));
          },
          [&] ()
          {
            tmp_src = tmp_dst;
          }
                   );
        }
        // S preconditioner
        {
          dealii::LinearAlgebra::distributed::BlockVector<double> tmp_dst = solution_copy;
          dealii::LinearAlgebra::distributed::BlockVector<double> tmp_src = rhs_copy;
          time_this("S_preconditioner", 5,
                    [&] ()
          {
            prec_Schur.vmult(tmp_dst.block(1), tmp_src.block(1));
          },
          [&] ()
          {
            tmp_src = tmp_dst;
          }
                   );
        }
        // Solve
        {
          // hard-code the number of iterations here to always do cheap iterations
          SolverControl solver_control_cheap (1000, solver_tolerance, true);

          dealii::LinearAlgebra::distributed::BlockVector<double> tmp_dst = solution_copy;
          dealii::LinearAlgebra::distributed::BlockVector<double> tmp_src = rhs_copy;
          time_this("Stokes_solve_cheap_idr", 1,
                    [&]
          {
            SolverIDR<dealii::LinearAlgebra::distributed::BlockVector<double>>
            solver(solver_control_cheap, mem,
            SolverIDR<dealii::LinearAlgebra::distributed::BlockVector<double>>::
            AdditionalData(this->get_parameters().idr_s_parameter));

            solver.solve (stokes_matrix,
            tmp_dst,
            tmp_src,
            preconditioner_cheap);
          },
          [&] ()
          {
            tmp_dst = solution_copy;
          }
                   );

          time_this("Stokes_solve_cheap_gmres", 1,
                    [&]
          {
            SolverGMRES<dealii::LinearAlgebra::distributed::BlockVector<double>>
            solver(solver_control_cheap, mem,
            SolverGMRES<dealii::LinearAlgebra::distributed::BlockVector<double>>::
            AdditionalData(this->get_parameters().stokes_gmres_restart_length+2,
            true));

            solver.solve (stokes_matrix,
            tmp_dst,
            tmp_src,
            preconditioner_cheap);
          },
          [&] ()
          {
            tmp_dst = solution_copy;
          }
                   );
        }
      }

    // step 1a: try if the simple and fast solver
    // succeeds in n_cheap_stokes_solver_steps steps or less.
    try
      {
        // if this cheaper solver is not desired, then simply short-cut
        // the attempt at solving with the cheaper preconditioner
        if (this->get_parameters().n_cheap_stokes_solver_steps == 0)
          throw SolverControl::NoConvergence(0,0);

        // Unlike with the expensive preconditioner which uses CG solves on both the
        // velocity and pressure space, the cheap preconditioner only contains matrix-vector
        // products and GMG v-cycle where the smoothers, transfer operators, and coarse
        // solvers are all defined to be linear operators which do not change from iteration
        // to iteration. Therefore we can use non-flexible Krylov methods like GMRES or IDR(s),
        // instead of requiring FGMRES, greatly lowing the memory requirement of the solver.
        if (this->get_parameters().stokes_krylov_type == Parameters<dim>::StokesKrylovType::gmres)
          {
            SolverGMRES<dealii::LinearAlgebra::distributed::BlockVector<double>>
            solver(solver_control_cheap, mem,
                   SolverGMRES<dealii::LinearAlgebra::distributed::BlockVector<double>>::
                   AdditionalData(this->get_parameters().stokes_gmres_restart_length+2,
                                  true));

            solver.solve (stokes_matrix,
                          solution_copy,
                          rhs_copy,
                          preconditioner_cheap);
          }
        else if (this->get_parameters().stokes_krylov_type == Parameters<dim>::StokesKrylovType::idr_s)
          {
            SolverIDR<dealii::LinearAlgebra::distributed::BlockVector<double>>
            solver(solver_control_cheap, mem,
                   SolverIDR<dealii::LinearAlgebra::distributed::BlockVector<double>>::
                   AdditionalData(this->get_parameters().idr_s_parameter));

            solver.solve (stokes_matrix,
                          solution_copy,
                          rhs_copy,
                          preconditioner_cheap);
          }
        else
          Assert(false,ExcNotImplemented());

        // Success. Print all iterations to screen (0 expensive iterations).
        this->get_pcout() << (solver_control_cheap.last_step() != numbers::invalid_unsigned_int ?
                              solver_control_cheap.last_step():
                              0)
                          << "+0"
                          << " iterations." << std::endl;

        outputs.final_linear_residual = solver_control_cheap.last_value();
      }
    // step 1b: take the stronger solver in case
    // the simple solver failed and attempt solving
    // it in n_expensive_stokes_solver_steps steps or less.
    catch (const SolverControl::NoConvergence &exc)
      {
        // The cheap solver failed or never ran.
        // Print the number of cheap iterations to screen to indicate we
        // try the expensive solver next.
        this->get_pcout() << (solver_control_cheap.last_step() != numbers::invalid_unsigned_int ?
                              solver_control_cheap.last_step():
                              0) << '+' << std::flush;

        // use the value defined by the user
        // OR
        // at least a restart length of 100 for melt models
        const unsigned int number_of_temporary_vectors = (this->get_parameters().include_melt_transport == false ?
                                                          this->get_parameters().stokes_gmres_restart_length :
                                                          std::max(this->get_parameters().stokes_gmres_restart_length, 100U));

        SolverFGMRES<dealii::LinearAlgebra::distributed::BlockVector<double>>
        solver(solver_control_expensive, mem,
               SolverFGMRES<dealii::LinearAlgebra::distributed::BlockVector<double>>::
               AdditionalData(number_of_temporary_vectors));

        try
          {
            // if no expensive steps allowed, we have failed
            if (this->get_parameters().n_expensive_stokes_solver_steps == 0)
              {
                this->get_pcout() << "0 iterations." << std::endl;
                throw exc;
              }

            solver.solve(stokes_matrix,
                         solution_copy,
                         rhs_copy,
                         preconditioner_expensive);

            // Success. Print expensive iterations to screen.
            this->get_pcout() << solver_control_expensive.last_step()
                              << " iterations." << std::endl;

            outputs.final_linear_residual = solver_control_expensive.last_value();
          }
        // if the solver fails trigger the post stokes solver signal and throw an exception
        catch (const std::exception &exc)
          {
            // *this is converted to a pointer to SimulatorAccess for the signal
            this->get_signals().post_stokes_solver(*this,
                                                   schur_approximation_cheap.n_iterations() + schur_approximation_expensive.n_iterations(),
                                                   inverse_velocity_block_cheap.n_iterations() + inverse_velocity_block_expensive.n_iterations(),
                                                   solver_control_cheap,
                                                   solver_control_expensive);

            std::vector<SolverControl> solver_controls;
            if (this->get_parameters().n_cheap_stokes_solver_steps > 0)
              solver_controls.push_back(solver_control_cheap);
            if (this->get_parameters().n_expensive_stokes_solver_steps > 0)
              solver_controls.push_back(solver_control_expensive);

            Utilities::throw_linear_solver_failure_exception("iterative Stokes solver",
                                                             "StokesMatrixFreeHandlerGlobalCoarseningImplementation::solve",
                                                             solver_controls,
                                                             exc,
                                                             this->get_mpi_communicator(),
                                                             this->get_parameters().output_directory+"solver_history.txt");
          }
      }

    // signal successful solver
    // *this is converted to a pointer to SimulatorAccess for the signal
    this->get_signals().post_stokes_solver(*this,
                                           schur_approximation_cheap.n_iterations() + schur_approximation_expensive.n_iterations(),
                                           inverse_velocity_block_cheap.n_iterations() + inverse_velocity_block_expensive.n_iterations(),
                                           solver_control_cheap,
                                           solver_control_expensive);

    // Apply the constraint from Simulator::setup_nullspace_constraints():
    MatrixFreeStokesOperators::NullspaceTranslations::apply_constraints(solution_copy.block(0),
                                                                        translation_modes,
                                                                        translation_constrained_dofs);

    // distribute hanging node and other constraints
    solution_copy.update_ghost_values();
    internal::ChangeVectorTypes::copy(distributed_stokes_solution,solution_copy);

    IndexSet stokes_dofs (this->get_dof_handler().n_dofs());
    stokes_dofs.add_range (0, distributed_stokes_solution.size());
    const AffineConstraints<double> current_stokes_constraints
      = this->get_current_constraints().get_view (stokes_dofs);
    current_stokes_constraints.distribute(distributed_stokes_solution);

    // now rescale the pressure back to real physical units
    distributed_stokes_solution.block(block_p) *= this->get_pressure_scaling();

    // then copy back the solution from the temporary (non-ghosted) vector
    // into the ghosted one with all solution components
    solution_vector.block(block_vel) = distributed_stokes_solution.block(block_vel);
    solution_vector.block(block_p) = distributed_stokes_solution.block(block_p);

    if (print_details)
      {
        this->get_pcout() << "     Schur complement preconditioner: " << schur_approximation_cheap.n_iterations()
                          << '+'
                          << schur_approximation_expensive.n_iterations()
                          << " iterations." << std::endl;
        this->get_pcout() << "     A block preconditioner: " << inverse_velocity_block_cheap.n_iterations()
                          << '+'
                          << inverse_velocity_block_expensive.n_iterations()
                          << " iterations." << std::endl;
      }

    // do some cleanup now that we have the solution
    this->remove_nullspace(solution_vector, distributed_stokes_solution);
    if (solve_newton_system == false)
      outputs.pressure_normalization_adjustment = this->normalize_pressure(solution_vector);

    return outputs;
  }



  template <int dim, int velocity_degree>
  const Mapping<dim> &
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::get_level_triangulation_mapping(const unsigned int level)
  {
    if (this->get_parameters().mesh_deformation_enabled)
      return this->get_mesh_deformation_handler().get_level_mapping(level);

    // A MappingQCache stores geometry for the cells of the simulator
    // triangulation. The level triangulations created by
    // create_geometric_coarsening_sequence() are separate, repartitioned
    // triangulations, on which evaluating that cache is invalid (and can
    // crash once the cell indices or partitions differ). Build an equivalent
    // manifold-based mapping of the same degree for them instead. The level
    // triangulations inherit the manifolds of the simulator triangulation, so
    // both mappings describe the same geometry.
    if (const MappingQ<dim> *mapping_q = dynamic_cast<const MappingQ<dim>*>(&this->get_mapping()))
      if (dynamic_cast<const MappingQCache<dim>*>(mapping_q) != nullptr)
        {
          if (level_triangulation_mapping.get() == nullptr)
            level_triangulation_mapping = std::make_unique<MappingQ<dim>>(mapping_q->get_degree());
          return *level_triangulation_mapping;
        }

    return this->get_mapping();
  }



  template <int dim, int velocity_degree>
  void
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::setup_multigrid_hierarchy()
  {
    trias = dealii::MGTransferGlobalCoarseningTools::create_geometric_coarsening_sequence(this->get_triangulation());
  }



  template <int dim, int velocity_degree>
  const std::vector<std::shared_ptr<const Triangulation<dim, dim>>> &
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::get_multigrid_triangulations() const
  {
    return trias;
  }



  template <int dim, int velocity_degree>
  void StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::setup_dofs()
  {
    // This vector will be refilled with the new MatrixFree objects below:
    matrix_free_objects.clear();

    Assert(!trias.empty(), ExcInternalError());
    min_level = 0;
    max_level = trias.size() - 1;

    // Retain the finest mesh even if it has fewer cells than requested.
    while (min_level < max_level &&
           trias[min_level]->n_global_active_cells() < minimum_coarse_cells)
      ++min_level;
    constraints_v.resize(min_level, max_level);
    constraints_p.resize(min_level, max_level);
    dofhandlers_v.resize(min_level, max_level);
    dofhandlers_p.resize(min_level, max_level);
    dofhandlers_projection.resize(min_level, max_level);

    transfers_p.resize(min_level, max_level);
    transfers_v.resize(min_level, max_level);
    mg_matrices_A_block.resize(min_level, max_level);
    mg_matrices_Schur_complement.resize(min_level, max_level);


    {
      for (auto l = min_level; l <= max_level; ++l)
        {
          const auto &tria = *trias[l];
          const Mapping<dim> &mapping = get_level_triangulation_mapping(l);

          // velocity:
          {
            auto &dof_handler = dofhandlers_v[l];
            auto &constraint  = constraints_v[l];

            dof_handler.reinit(tria);
            dof_handler.distribute_dofs(fe_v);

            DoFRenumbering::hierarchical(dof_handler);
#if DEAL_II_VERSION_GTE(9,7,0)
            const IndexSet locally_relevant_dofs = DoFTools::extract_locally_relevant_dofs(dof_handler);
#else
            IndexSet locally_relevant_dofs;
            DoFTools::extract_locally_relevant_dofs(dof_handler, locally_relevant_dofs);
#endif

            constraint.reinit(dof_handler.locally_owned_dofs(), locally_relevant_dofs);

            DoFTools::make_hanging_node_constraints(dof_handler, constraint);

            this->get_geometry_model().make_periodicity_constraints(dof_handler,
                                                                    constraint);

            std::set<types::boundary_id> dirichlet_boundary = this->get_boundary_velocity_manager().get_zero_boundary_velocity_indicators();
            for (const auto boundary_id: this->get_boundary_velocity_manager().get_prescribed_boundary_velocity_indicators())
              {
                const ComponentMask component_mask = this->get_boundary_velocity_manager().get_component_mask(boundary_id);

                if (component_mask != ComponentMask(this->introspection().n_components, false))
                  {
                    ComponentMask velocity_mask(fe_v.n_components(), false);

                    for (unsigned int i=0; i<dim; ++i)
                      velocity_mask.set(i, component_mask[this->introspection().component_indices.velocities[i]]);

                    VectorTools::interpolate_boundary_values (mapping,
                                                              dof_handler,
                                                              boundary_id,
                                                              Functions::ZeroFunction<dim>(dim),
                                                              constraint,
                                                              velocity_mask);
                  }
                else
                  {
                    // no mask given: add at the end
                    dirichlet_boundary.insert(boundary_id);
                  }
              }


            for (const auto id : dirichlet_boundary)
              {
                VectorTools::interpolate_boundary_values (mapping,
                                                          dof_handler,
                                                          id,
                                                          Functions::ZeroFunction<dim>(dim),
                                                          constraint);
              }


            if (this->get_boundary_velocity_manager().get_tangential_boundary_velocity_indicators().size() > 0)
              {
                if (!this->get_parameters().mesh_deformation_enabled)
                  {
                    VectorTools::compute_no_normal_flux_constraints(dof_handler,
                                                                    /* first_vector_component= */
                                                                    0,
                                                                    this->get_boundary_velocity_manager().get_tangential_boundary_velocity_indicators(),
                                                                    constraint,
                                                                    mapping,
                                                                    /* use_manifold_for_normal= */
                                                                    true);
                  }
                else
                  {
                    // If mesh deformation is active, we need to distinguish between tangential velocity boundaries
                    // where mesh deformation is active and where it is not. For the first case, we cannot use the manifold
                    // normal vectors since those do not include the mesh deformation.
                    VectorTools::compute_no_normal_flux_constraints(dof_handler,
                                                                    /* first_vector_component= */
                                                                    0,
                                                                    this->get_mesh_deformation_handler().get_tangential_velocity_with_active_mesh_deformation_boundary_indicators(),
                                                                    constraint,
                                                                    mapping,
                                                                    /* use_manifold_for_normal= */
                                                                    false);

                    VectorTools::compute_no_normal_flux_constraints(dof_handler,
                                                                    /* first_vector_component= */
                                                                    0,
                                                                    this->get_mesh_deformation_handler().get_tangential_velocity_without_active_mesh_deformation_boundary_indicators(),
                                                                    constraint,
                                                                    mapping,
                                                                    /* use_manifold_for_normal= */
                                                                    true);
                  }
              }

            this->get_prescribed_solution().constrain_solution(constraint);

            // Let plugins add more constraints if they so choose:
            this->get_signals().post_constraints_creation(*this, constraint);

            constraint.close();
          }

          // pressure:
          {
            auto &dof_handler = dofhandlers_p[l];
            auto &constraint  = constraints_p[l];
            dof_handler.reinit(tria);
            dof_handler.distribute_dofs(fe_p);

            DoFRenumbering::hierarchical(dof_handler);

#if DEAL_II_VERSION_GTE(9,7,0)
            const IndexSet locally_relevant_dofs = DoFTools::extract_locally_relevant_dofs(dof_handler);
#else
            IndexSet locally_relevant_dofs;
            DoFTools::extract_locally_relevant_dofs(dof_handler, locally_relevant_dofs);
#endif

            constraint.reinit(dof_handler.locally_owned_dofs(), locally_relevant_dofs);

            DoFTools::make_hanging_node_constraints(dof_handler, constraint);
            this->get_geometry_model().make_periodicity_constraints(dof_handler,
                                                                    constraint);

            constraint.close();
          }

          std::shared_ptr<MatrixFree<dim,double>> matrix_free;

          matrix_free = std::make_shared<MatrixFree<dim,double>>();
          matrix_free_objects.push_back(matrix_free);
          mg_matrices_A_block[l].reinit(mapping, dofhandlers_v[l], dofhandlers_p[l], constraints_v[l], constraints_p[l], matrix_free);

          matrix_free = std::make_shared<MatrixFree<dim,double>>();
          matrix_free_objects.push_back(matrix_free);
          mg_matrices_Schur_complement[l].reinit(mapping, dofhandlers_v[l], dofhandlers_p[l], constraints_v[l], constraints_p[l], matrix_free);

          // Coefficient transfer objects:
          {
            auto &dof_handler_projection = dofhandlers_projection[l];

            dof_handler_projection.reinit(tria);
            dof_handler_projection.distribute_dofs(fe_projection);

            DoFRenumbering::hierarchical(dof_handler_projection);
          }
        }
    }

    // Setup the matrix-free operators
    std::shared_ptr<MatrixFree<dim,double>> matrix_free = std::make_shared<MatrixFree<dim,double>>();
    matrix_free_objects.push_back(matrix_free);

    // Matrixfree object
    {
      typename MatrixFree<dim,double>::AdditionalData additional_data;
      additional_data.tasks_parallel_scheme = MatrixFree<dim,double>::AdditionalData::none;
      additional_data.mapping_update_flags = (update_gradients | update_JxW_values);

      if (this->get_parameters().mesh_deformation_enabled
          && !this->get_mesh_deformation_handler().get_free_surface_boundary_indicators().empty())
        additional_data.mapping_update_flags_boundary_faces =
          (update_values  |
           update_quadrature_points |
           update_normal_vectors |
           update_JxW_values);

      std::vector<const DoFHandler<dim>*> stokes_dofs {&dofhandlers_v.back(), &dofhandlers_p.back()};
      std::vector<const AffineConstraints<double> *> stokes_constraints {&constraints_v.back(), &constraints_p.back()};

      matrix_free->reinit(this->get_mapping(), stokes_dofs, stokes_constraints,
                          QGauss<1>(this->get_parameters().stokes_velocity_degree+1), additional_data);
    }

    // Stokes matrix
    {
      stokes_matrix.clear();
      stokes_matrix.initialize(matrix_free);
    }

    // ABlock matrix
    {
      A_block_matrix.clear();
      std::vector<unsigned int> selected = {0}; // select velocity DoFHandler
      A_block_matrix.initialize(matrix_free, selected, selected);
    }

    //B^T Block matrix
    {
      BT_block.clear();
      BT_block.initialize(matrix_free);
    }

    // Schur complement block matrix
    {
      Schur_complement_block_matrix.clear();
      std::vector< unsigned int > selected = {1}; // select pressure DoFHandler
      Schur_complement_block_matrix.initialize(matrix_free, selected, selected);
    }


    // Build MG transfer
    {
      {
        for (unsigned int l = min_level; l < max_level; ++l)
          transfers_v[l + 1].reinit(dofhandlers_v[l + 1],
                                    dofhandlers_v[l],
                                    constraints_v[l + 1],
                                    constraints_v[l]);

        mg_transfer_A_block = std::make_unique<GCMGTransferType<dim,GMGNumberType>>(transfers_v, [&](const auto l, auto &vec)
        {
          mg_matrices_A_block[l].initialize_dof_vector(vec);
        });

      }
      {
        for (unsigned int l = min_level; l < max_level; ++l)
          transfers_p[l + 1].reinit(dofhandlers_p[l + 1],
                                    dofhandlers_p[l],
                                    constraints_p[l + 1],
                                    constraints_p[l]);

        mg_transfer_Schur_complement  = std::make_unique<GCMGTransferType<dim,GMGNumberType>>(transfers_p, [&](const auto l, auto &vec)
        {
          mg_matrices_Schur_complement[l].initialize_dof_vector(vec);
        });
      }
    }
  }



  template <int dim, int velocity_degree>
  void StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::build_preconditioner()
  {
    this->get_computing_timer().enter_subsection("Build Stokes preconditioner");

    // Regularize the level operators for translations in their nullspace,
    // and the active A block for the translations removed by the user.
    std::vector<unsigned int> all_components(dim);
    std::iota(all_components.begin(), all_components.end(), 0U);

    for (auto l = min_level; l <= max_level; ++l)
      {
        mg_matrices_Schur_complement[l].compute_diagonal();
        mg_matrices_A_block[l].compute_diagonal();
        mg_matrices_A_block[l].set_translation_nullspace(all_components);
      }

    const std::vector<unsigned int> removed_components
      = MatrixFreeStokesOperators::NullspaceTranslations::get_removed_translation_components(this->get_parameters().nullspace_removal, dim);
    if (removed_components.size() > 0)
      {
        A_block_matrix.compute_diagonal();
        A_block_matrix.set_translation_nullspace(removed_components);
      }
    this->get_computing_timer().leave_subsection("Build Stokes preconditioner");
  }



  template <int dim, int velocity_degree>
  std::size_t
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::get_dof_handler_memory_consumption() const
  {
    std::size_t total = 0;

    for (auto l = min_level; l <= max_level; ++l)
      total += dofhandlers_v[l].memory_consumption() + dofhandlers_p[l].memory_consumption() + dofhandlers_projection[l].memory_consumption();

    return total;
  }



  template <int dim, int velocity_degree>
  std::size_t
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::get_mg_transfer_memory_consumption() const
  {
    return mg_transfer_A_block->memory_consumption() + mg_transfer_Schur_complement->memory_consumption();
  }



  template <int dim, int velocity_degree>
  std::size_t
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::get_constraint_memory_consumption() const
  {
    std::size_t total = 0;

    for (auto l = min_level; l <= max_level; ++l)
      total += constraints_v[l].memory_consumption() + constraints_p[l].memory_consumption();

    return total;
  }



  template <int dim, int velocity_degree>
  std::size_t
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>:: get_cell_data_memory_consumption() const
  {
    std::size_t total = active_cell_data.memory_consumption();

    for (unsigned int level=level_cell_data.min_level(); level<level_cell_data.max_level(); ++level)
      total += level_cell_data[level].memory_consumption();

    return total;
  }



// explicit instantiation of the functions we implement in this file
#define INSTANTIATE(dim) \
  template class StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim,2>; \
  template class StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim,3>;

  ASPECT_INSTANTIATE(INSTANTIATE)

#undef INSTANTIATE

}
