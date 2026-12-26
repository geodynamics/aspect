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

#include <deal.II/base/index_set.h>
#include <deal.II/fe/component_mask.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/fe/mapping_q_cache.h>
#include <deal.II/grid/grid_tools_geometry.h>
#include <deal.II/lac/la_parallel_vector.h>
#include <deal.II/numerics/vector_tools.h>

#include <deal.II/matrix_free/fe_evaluation.h>
#include <deal.II/matrix_free/operators.h>
#include <deal.II/multigrid/mg_coarse.h>
#include <deal.II/multigrid/mg_matrix.h>
#include <deal.II/multigrid/mg_smoother.h>
#include <deal.II/multigrid/mg_transfer_global_coarsening.templates.h>
#include <deal.II/multigrid/multigrid.h>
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
    if (this -> get_parameters().use_bfbt)
      return "GMG-GC-BFBT";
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

    MatrixFreeStokesOperators::fill_active_cell_data(*this,
                                                     dof_handler_projection,
                                                     *stokes_matrix.get_matrix_free(),
                                                     *Schur_complement_block_matrix.get_matrix_free(),
                                                     *A_block_matrix.get_matrix_free(),
                                                     active_viscosity_vector,
                                                     active_cell_data,
                                                     minimum_viscosity,
                                                     maximum_viscosity);

    // Dampen copy of viscosity vector for weighted BFBT.
    dealii::LinearAlgebra::distributed::Vector<double> active_viscosity_vector_damped;
    if (this->get_parameters().use_bfbt)
      active_viscosity_vector_damped = active_viscosity_vector;

    // Boundary ids that carry a Dirichlet velocity condition,
    // matching the sets used when building the velocity constraints.
    std::set<types::boundary_id> dirichlet_ids = this->get_boundary_velocity_manager().get_zero_boundary_velocity_indicators();
    for (const auto id : this->get_boundary_velocity_manager().get_prescribed_boundary_velocity_indicators())
      {
        const ComponentMask mask = this->get_boundary_velocity_manager().get_component_mask(id);
        bool all_prescribed = true;
        if (mask != ComponentMask(this->introspection().n_components, false))
          for (unsigned int d=0; d<dim; ++d)
            if (!mask[this->introspection().component_indices.velocities[d]])
              all_prescribed = false;
        if (all_prescribed)
          dirichlet_ids.insert(id);
      }


    // It is necessary to compute a bounding box
    // because we do not want a_r to depend
    // on how the coarse grid itself is defined.
    // we need to communicate the max and min of each
    // extent because each rank only contains a portion
    // of cells in the geometry.


    if (this->get_parameters().use_bfbt)
      {
        const auto bounding_box=GridTools::compute_bounding_box(this->get_triangulation());
        const auto &corners=bounding_box.get_boundary_points();
        double L = 0.0;
        for (unsigned int d = 0; d<dim; ++d)
          {
            const double lower_bound=Utilities::MPI::min(corners.first[d],
                                                         this->get_mpi_communicator());
            const double upper_bound=Utilities::MPI::max(corners.second[d],
                                                         this->get_mpi_communicator());
            L=std::max(L, upper_bound-lower_bound);
          }
        // The division by 16.0 is meant to match the a_r values in Rudi et al (2017) for the nsinker 3d box problem.
        const double h_ref = L/16.0;
        {
          std::vector<types::global_dof_index> local_dof_indices_damped(dof_handler_projection.get_fe().dofs_per_cell);
          for (const auto &cell : dof_handler_projection.active_cell_iterators())
            if (!cell->is_artificial() && cell->at_boundary())
              {
                bool has_dirichlet_face = false;
                for (unsigned int f = 0; f < GeometryInfo<dim>::faces_per_cell; ++f)
                  if (cell->face(f)->at_boundary() &&
                      dirichlet_ids.count(cell->face(f)->boundary_id()) > 0)
                    {
                      has_dirichlet_face = true;
                      break;
                    }
                if (!has_dirichlet_face)
                  continue;

                const double a_r=h_ref/cell->minimum_vertex_distance();
                cell->get_dof_indices(local_dof_indices_damped);
                for (const auto dof : local_dof_indices_damped)
                  if (active_viscosity_vector_damped.get_partitioner()->in_local_range(dof))
                    active_viscosity_vector_damped(dof) *= a_r * a_r;
              }
        }
      }


    // w-BFBT related active level matrix free objects.
    BT_block.set_cell_data(active_cell_data);
    B_block.set_cell_data(active_cell_data);
    lumped_velocity_mass_matrix.set_cell_data(active_cell_data);
    lumped_velocity_mass_matrix_damped.set_cell_data(active_cell_data_damped);

    // Store viscosity tables and other data into the active level matrix-free objects.
    stokes_matrix.set_cell_data(active_cell_data);

    // Weighted BFBT needs the A block for cheap solves too.
    if (this->get_parameters().use_bfbt || this->get_parameters().n_expensive_stokes_solver_steps > 0)
      {
        A_block_matrix.set_cell_data(active_cell_data);
        Schur_complement_block_matrix.set_cell_data(active_cell_data);
      }

    level_cell_data.resize(min_level, max_level);

    MGLevelObject<dealii::LinearAlgebra::distributed::Vector<GMGNumberType>> level_viscosity_vector;
    interpolate_viscosity_to_levels(active_viscosity_vector, level_viscosity_vector);

    for (unsigned int level=min_level; level<=max_level; ++level)
      {
        MatrixFreeStokesOperators::fill_level_cell_data(*this,
                                                        dofhandlers_projection[level],
                                                        *mg_matrices_A_block[level].get_matrix_free(),
                                                        level_viscosity_vector[level],
                                                        minimum_viscosity,
                                                        maximum_viscosity,
                                                        level_cell_data[level]);

        // Store viscosity tables and other data into the multigrid level matrix-free objects.
        mg_matrices_A_block[level].set_cell_data (level_cell_data[level]);
        mg_matrices_Schur_complement[level].set_cell_data (level_cell_data[level]);
      }
    if (this->get_parameters().use_bfbt)
      {
        MGLevelObject<dealii::LinearAlgebra::distributed::Vector<GMGNumberType>> level_viscosity_vector_damped;
        interpolate_viscosity_to_levels(active_viscosity_vector_damped, level_viscosity_vector_damped);

        MatrixFreeStokesOperators::fill_level_cell_data(*this, dof_handler_projection,
                                                        *stokes_matrix.get_matrix_free(),
                                                        active_viscosity_vector_damped,
                                                        minimum_viscosity, maximum_viscosity,
                                                        active_cell_data_damped);

        level_cell_data_damped.resize(min_level, max_level);
        for (unsigned int level=min_level; level<=max_level; ++level)
          MatrixFreeStokesOperators::fill_level_cell_data(*this, dofhandlers_projection[level],
                                                          *mg_matrices_A_block[level].get_matrix_free(),
                                                          level_viscosity_vector_damped[level],
                                                          minimum_viscosity, maximum_viscosity,
                                                          level_cell_data_damped[level]);

      }
    if (this->get_parameters().use_bfbt)
      {
        const auto sqrt_viscosity=[](const MatrixFreeStokesOperators::OperatorCellData<dim, GMGNumberType> &active_cell_data)
        {
          MatrixFreeStokesOperators::OperatorCellData<dim, GMGNumberType> cell_data_sqrt_viscosity=active_cell_data;
          auto &viscosity = cell_data_sqrt_viscosity.viscosity;
          for (unsigned int i=0; i<viscosity.size(0); ++i)
            for (unsigned int j=0; j<viscosity.size(1); ++j)
              for (unsigned int c=0; c<VectorizedArray<GMGNumberType>::size(); ++c)
                if (viscosity(i,j)[c]>0.)
                  viscosity(i,j)[c]=std::sqrt(viscosity(i,j)[c]);
          return cell_data_sqrt_viscosity;
        };
        level_cell_data_laplace.resize(min_level, max_level);
        level_cell_data_laplace_damped.resize(min_level, max_level);
        for (unsigned int level=min_level; level<=max_level; ++level)
          {
            level_cell_data_laplace[level]=sqrt_viscosity(level_cell_data[level]);
            mg_matrices_Laplace[level].set_cell_data(level_cell_data_laplace[level]);
            mg_matrices_B_block[level].set_cell_data(level_cell_data[level]);
            mg_matrices_BT_block[level].set_cell_data(level_cell_data[level]);
          }


        lumped_velocity_mass_matrix_finest_grid.set_cell_data(level_cell_data[max_level]);
        lumped_velocity_mass_matrix_damped_finest_grid.set_cell_data(level_cell_data_damped[max_level]);
        for (unsigned int level=min_level; level<=max_level; ++level)
          {
            level_cell_data_laplace_damped[level]=sqrt_viscosity(level_cell_data_damped[level]);
            mg_matrices_Laplace_damped[level].set_cell_data(level_cell_data_laplace_damped[level]);
          }
      }
  }



  template <int dim, int velocity_degree>
  void
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::interpolate_viscosity_to_levels(
    const dealii::LinearAlgebra::distributed::Vector<double> &active_viscosity_vector,
    MGLevelObject<dealii::LinearAlgebra::distributed::Vector<GMGNumberType>> &level_viscosity_vector)
  {
    const auto &dof_handler_projection = dofhandlers_projection.back();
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

    using MSmootherLaplaceType = PreconditionChebyshev<GMGLaplaceType,VectorType>;
    mg::SmootherRelaxation<MSmootherLaplaceType, VectorType>
    mg_smoother_Laplace(4);

    mg::SmootherRelaxation<MSmootherLaplaceType, VectorType>
    mg_smoother_Laplace_damped(4);
    {
      MGLevelObject<typename MSmootherType::AdditionalData> smoother_data_Schur;
      smoother_data_Schur.resize(min_level, max_level);
      MGLevelObject<typename MSmootherLaplaceType::AdditionalData> smoother_data_Laplace;
      MGLevelObject<typename MSmootherLaplaceType::AdditionalData> smoother_data_Laplace_damped;
      smoother_data_Laplace.resize(min_level, max_level);
      smoother_data_Laplace_damped.resize(min_level, max_level);

      for (unsigned int level = min_level; level<=max_level; ++level)
        {
          if (level > min_level)
            {
              if (this->get_parameters().use_bfbt)
                {

                  smoother_data_Laplace[level].smoothing_range = 15;
                  smoother_data_Laplace[level].degree = 4;
                  smoother_data_Laplace[level]. eig_cg_n_iterations= 10;

                  smoother_data_Laplace_damped[level].smoothing_range = 15;
                  smoother_data_Laplace_damped[level].degree = 4;
                  smoother_data_Laplace_damped[level]. eig_cg_n_iterations= 10;
                }
              else
                {
                  smoother_data_Schur[level].smoothing_range = 15.;
                  smoother_data_Schur[level].degree = 4;
                  smoother_data_Schur[level].eig_cg_n_iterations = 10;

                }
            }
          else
            {


              if (this->get_parameters().use_bfbt)
                {
                  smoother_data_Laplace[level].smoothing_range = 1e-3;
                  smoother_data_Laplace[level].degree = 8;
                  smoother_data_Laplace[level].eig_cg_n_iterations=10;

                  smoother_data_Laplace_damped[level].smoothing_range = 1e-3;
                  smoother_data_Laplace_damped[level].degree = 8;
                  smoother_data_Laplace_damped[level].eig_cg_n_iterations=10;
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
            }
          if (this->get_parameters().use_bfbt)
            {
              smoother_data_Laplace[level].preconditioner = mg_matrices_Laplace[level].get_matrix_diagonal_inverse();
              smoother_data_Laplace_damped[level].preconditioner = mg_matrices_Laplace_damped[level].get_matrix_diagonal_inverse();
            }
          else
            {
              smoother_data_Schur[level].preconditioner = mg_matrices_Schur_complement[level].get_matrix_diagonal_inverse();
            }
        }
      if (this->get_parameters().use_bfbt)
        {
          mg_smoother_Laplace.initialize(mg_matrices_Laplace,smoother_data_Laplace);
          mg_smoother_Laplace_damped.initialize(mg_matrices_Laplace_damped,smoother_data_Laplace_damped);
        }
      else
        {
          mg_smoother_Schur.initialize(mg_matrices_Schur_complement, smoother_data_Schur);
        }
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

        if (this->get_parameters().use_bfbt)
          {
            mg_matrices_Laplace[level].initialize_dof_vector(temp_pressure);
            mg_matrices_Laplace_damped[level].initialize_dof_vector(temp_pressure);
          }
        else
          {
            mg_matrices_Schur_complement[level].initialize_dof_vector(temp_pressure);

          }

        mg_smoother_A[level].estimate_eigenvalues(temp_velocity);
        if (this->get_parameters().use_bfbt)
          {
            mg_smoother_Laplace[level].estimate_eigenvalues(temp_pressure);
            mg_smoother_Laplace_damped[level].estimate_eigenvalues(temp_pressure);

          }
        else
          {
            mg_smoother_Schur[level].estimate_eigenvalues(temp_pressure);

          }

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


    //Schur complement matrix GMG
    MGCoarseGridApplySmoother<VectorType> mg_coarse_Schur;


    //Pressure Laplace operator for weighted BFBT GMG
    MGCoarseGridApplySmoother<VectorType> mg_coarse_Laplace;
    internal::MGCoarseGridApplySmootherRemoveNullspace<VectorType> mg_coarse_Laplace_remove_ns;

    MGCoarseGridApplySmoother<VectorType> mg_coarse_Laplace_damped;
    internal::MGCoarseGridApplySmootherRemoveNullspace<VectorType> mg_coarse_Laplace_damped_remove_ns;
    if (this->get_parameters().use_bfbt)
      {
        mg_coarse_Laplace.initialize(mg_smoother_Laplace);
        mg_coarse_Laplace_remove_ns.initialize(mg_coarse_Laplace, constraints_p_laplace[min_level]);

        mg_coarse_Laplace_damped.initialize(mg_smoother_Laplace_damped);
        mg_coarse_Laplace_damped_remove_ns.initialize(mg_coarse_Laplace_damped, constraints_p_laplace[min_level]);

      }
    else
      {
        mg_coarse_Schur.initialize(mg_smoother_Schur);

      }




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
    mg::Matrix<VectorType> mg_matrix_Laplace(mg_matrices_Laplace);
    mg::Matrix<VectorType> mg_matrix_Laplace_damped(mg_matrices_Laplace_damped);
    // MG object
    // ABlock GMG
    Multigrid<VectorType> mg_A(mg_matrix_A,
                               *mg_coarse_A,
                               *mg_transfer_A_block,
                               mg_smoother_A,
                               mg_smoother_A,
                               min_level, max_level);

    // Schur complement matrix GMG
    Multigrid<VectorType> mg_Schur(mg_matrix_Schur,
                                   mg_coarse_Schur,
                                   *mg_transfer_Schur_complement,
                                   mg_smoother_Schur,
                                   mg_smoother_Schur,
                                   min_level, max_level);

    //Pressure Laplace operator for GMG BFBT.

    // The pressure Laplace features a mean value removal
    //   if there is a pressure nullspace and
    //   does not otherwise.
    const MGCoarseGridBase<VectorType>   &coarse_Laplace = this->pressure_laplace_has_nullspace?
                                                           static_cast<const MGCoarseGridBase<VectorType> &>(mg_coarse_Laplace_remove_ns)
                                                           :
                                                           static_cast<const MGCoarseGridBase<VectorType> &>(mg_coarse_Laplace);

    const MGCoarseGridBase<VectorType>   &coarse_Laplace_damped = this->pressure_laplace_has_nullspace?
                                                                  static_cast<const MGCoarseGridBase<VectorType> &>(mg_coarse_Laplace_damped_remove_ns)
                                                                  :
                                                                  static_cast<const MGCoarseGridBase<VectorType> &>(mg_coarse_Laplace_damped);
    Multigrid<VectorType> mg_Laplace(mg_matrix_Laplace,
                                     coarse_Laplace,
                                     *mg_transfer_Schur_complement,
                                     mg_smoother_Laplace,
                                     mg_smoother_Laplace,
                                     min_level,
                                     max_level);

    Multigrid<VectorType> mg_Laplace_damped(mg_matrix_Laplace_damped,
                                            coarse_Laplace_damped,
                                            *mg_transfer_Schur_complement,
                                            mg_smoother_Laplace_damped,
                                            mg_smoother_Laplace_damped,
                                            min_level,
                                            max_level);



    // GMG Preconditioner for ABlock and Schur complement
    using GMGPreconditioner = PreconditionMG<dim, VectorType, GCMGTransferType<dim,double>>;
    GMGPreconditioner prec_A(dofhandlers_v.back(), mg_A, *mg_transfer_A_block);
    GMGPreconditioner prec_Schur(dofhandlers_p.back(), mg_Schur, *mg_transfer_Schur_complement);
    GMGPreconditioner prec_Laplace(dofhandlers_p.back(), mg_Laplace, *mg_transfer_Schur_complement);
    GMGPreconditioner prec_Laplace_damped(dofhandlers_p.back(), mg_Laplace_damped, *mg_transfer_Schur_complement);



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
        const double residual_u = distributed_stokes_rhs.block(0).l2_norm();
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
    using BlockSchurPreconditionerType = internal::BlockSchurPreconditioner<
                                         internal::InverseVelocityBlock<GMGPreconditioner, VectorType, ABlockMatrixType>,
                                         BTBlockOperatorType,
                                         dealii::LinearAlgebra::distributed::BlockVector<double>,
                                         VectorType>;

    std::unique_ptr<internal::SchurComplementOperator<VectorType>> schur_approximation_cheap;
    std::unique_ptr<internal::SchurComplementOperator<VectorType>> schur_approximation_expensive;

    if (this->get_parameters().use_bfbt)
      {
        lumped_velocity_mass_matrix.compute_diagonal();
        lumped_velocity_mass_matrix_damped.compute_diagonal();

        const dealii::LinearAlgebra::distributed::Vector<double> &diag_lumped_mass_inv=lumped_velocity_mass_matrix.get_matrix_diagonal_inverse()->get_vector();
        const dealii::LinearAlgebra::distributed::Vector<double> &diag_lumped_mass_inv_damped=lumped_velocity_mass_matrix_damped.get_matrix_diagonal_inverse()->get_vector();




        using WeightedBFBTType = MatrixFreeStokesOperators::WeightedBFBT<StokesMatrixType, ABlockMatrixType, BBlockOperatorType, BTBlockOperatorType,  VectorType, GMGPreconditioner>;

        schur_approximation_cheap = std::make_unique<WeightedBFBTType>(
                                      prec_Laplace,
                                      prec_Laplace_damped,
                                      diag_lumped_mass_inv,
                                      diag_lumped_mass_inv_damped,
                                      stokes_matrix,
                                      A_block_matrix,
                                      B_block,
                                      BT_block,
                                      constraints_p[max_level],
                                      this->pressure_laplace_has_nullspace);

        schur_approximation_expensive = std::make_unique<WeightedBFBTType>(
                                          prec_Laplace,
                                          prec_Laplace_damped,
                                          diag_lumped_mass_inv,
                                          diag_lumped_mass_inv_damped,
                                          stokes_matrix,
                                          A_block_matrix,
                                          B_block,
                                          BT_block,
                                          constraints_p[max_level],
                                          this->pressure_laplace_has_nullspace);
      }
    else
      {
        schur_approximation_cheap= std::make_unique<SchurApproximationType>(prec_Schur,
                                                                            stokes_matrix,
                                                                            Schur_complement_block_matrix,
                                                                            /*do_solve_Schur*/ false,
                                                                            this->get_parameters().linear_solver_S_block_tolerance);

        schur_approximation_expensive= std::make_unique<SchurApproximationType>(prec_Schur,
                                                                                stokes_matrix,
                                                                                Schur_complement_block_matrix,
                                                                                /*do_solve_Schur*/ true,
                                                                                this->get_parameters().linear_solver_S_block_tolerance);
      }
    const BlockSchurPreconditionerType preconditioner_cheap(
      inverse_velocity_block_cheap,
      *schur_approximation_cheap,
      BT_block);

    const BlockSchurPreconditionerType preconditioner_expensive(
      inverse_velocity_block_expensive,
      *schur_approximation_expensive,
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
            schur_approximation_cheap->vmult(tmp_dst.block(1), tmp_src.block(1));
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
                                                   schur_approximation_cheap->n_iterations() + schur_approximation_expensive->n_iterations(),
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

    //signal successful solver
    // *this is converted to a pointer to SimulatorAccess for the signal
    this->get_signals().post_stokes_solver(*this,
                                           schur_approximation_cheap->n_iterations() + schur_approximation_expensive->n_iterations(),
                                           inverse_velocity_block_cheap.n_iterations() + inverse_velocity_block_expensive.n_iterations(),
                                           solver_control_cheap,
                                           solver_control_expensive);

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
        this->get_pcout() << "     Schur complement preconditioner: " << schur_approximation_cheap->n_iterations()
                          << '+'
                          << schur_approximation_expensive->n_iterations()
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
    if (this->get_parameters().use_bfbt)
      this->compute_pressure_nullspace_flag();
    setup_multigrid_dofs();
    setup_operators();
    setup_mg_transfers();
  }



  template <int dim, int velocity_degree>
  void
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::setup_multigrid_dofs()
  {
    Assert(!trias.empty(), ExcInternalError());
    min_level = 0;
    max_level = trias.size() - 1;

    // Retain the finest mesh even if it has fewer cells than requested.
    while (min_level < max_level &&
           trias[min_level]->n_global_active_cells() < minimum_coarse_cells)
      ++min_level;
    constraints_v.resize(min_level, max_level);
    constraints_p.resize(min_level, max_level);
    constraints_p_laplace.resize(min_level,max_level);
    dofhandlers_v.resize(min_level, max_level);
    dofhandlers_p.resize(min_level, max_level);
    dofhandlers_projection.resize(min_level, max_level);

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
          // Constraints for pressure Laplace
          // operator used in BFBT.
          if (this->get_parameters().use_bfbt)
            {
              auto &constraint_laplace = constraints_p_laplace[l];
              constraint_laplace.copy_from(constraint);
              if (!this->free_velocity_boundaries.empty() && l < max_level)
                {
                  const IndexSet free_face_dofs = DoFTools::extract_boundary_dofs(dof_handler, ComponentMask(),
                                                                                  this->free_velocity_boundaries);
                  for (const auto i : free_face_dofs)
                    if (constraint_laplace.can_store_line(i) && !constraint_laplace.is_constrained(i))
                      constraint_laplace.constrain_dof_to_zero(i);
                }
              constraint_laplace.close();
            }
          constraint.close();
        }

        // Viscosity projection:
        {
          auto &dof_handler_projection = dofhandlers_projection[l];

          dof_handler_projection.reinit(tria);
          dof_handler_projection.distribute_dofs(fe_projection);

          DoFRenumbering::hierarchical(dof_handler_projection);
        }
      }
  }



  template <int dim, int velocity_degree>
  void
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::setup_operators()
  {
    matrix_free_objects.clear();
    mg_matrices_A_block.resize(min_level, max_level);
    mg_matrices_Schur_complement.resize(min_level, max_level);

    mg_matrices_Laplace.resize(min_level, max_level);
    mg_matrices_Laplace_damped.resize(min_level, max_level);
    mg_matrices_B_block.resize(min_level, max_level);
    mg_matrices_BT_block.resize(min_level, max_level);
    for (auto l = min_level; l <= max_level; ++l)
      {
        const Mapping<dim> &mapping = get_level_triangulation_mapping(l);
        auto matrix_free = std::make_shared<MatrixFree<dim,double>>();
        matrix_free_objects.push_back(matrix_free);
        mg_matrices_A_block[l].reinit(mapping, dofhandlers_v[l], dofhandlers_p[l], constraints_v[l], constraints_p[l], matrix_free);

        matrix_free = std::make_shared<MatrixFree<dim,double>>();
        matrix_free_objects.push_back(matrix_free);
        mg_matrices_Schur_complement[l].reinit(mapping, dofhandlers_v[l], dofhandlers_p[l], constraints_v[l], constraints_p[l], matrix_free);
        if (this->get_parameters().use_bfbt)
          {
            matrix_free = std::make_shared<MatrixFree<dim,double>>();
            matrix_free_objects.push_back(matrix_free);
            mg_matrices_Laplace[l].reinit(mapping, dofhandlers_v[l], dofhandlers_p[l],
                                          constraints_v[l], constraints_p_laplace[l], matrix_free);
            mg_matrices_Laplace_damped[l].initialize(matrix_free,
                                                     std::vector<unsigned int> {1},
                                                     std::vector<unsigned int> {1});
            mg_matrices_B_block[l].initialize(matrix_free);
            mg_matrices_BT_block[l].initialize(matrix_free);

            // On the finest level, set up the operator
            // used to compute the diagonal of
            // the lumped velocity mass matrix
            // and its damped version. This is only
            // relevant on the finest level if the boundary
            // has a part with non prescribed velocity, as
            // then set_BCinvBT() is used in place of
            // pressure Laplace.
            if (l == max_level)
              {
                const std::vector<unsigned int> selected = {0};
                lumped_velocity_mass_matrix_finest_grid.clear();
                lumped_velocity_mass_matrix_finest_grid.initialize(matrix_free, selected);
                lumped_velocity_mass_matrix_damped_finest_grid.clear();
                lumped_velocity_mass_matrix_damped_finest_grid.initialize(matrix_free, selected);
              }
          }
      }

    // All active operators share the same MatrixFree object.
    auto matrix_free = std::make_shared<MatrixFree<dim,double>>();
    matrix_free_objects.push_back(matrix_free);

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

    stokes_matrix.clear();
    stokes_matrix.initialize(matrix_free);

    A_block_matrix.clear();
    const std::vector<unsigned int> select_velocity = {0};
    A_block_matrix.initialize(matrix_free, select_velocity);
    if (this->get_parameters().use_bfbt)
      {
        // B Block matrix (for w-BFBT)
        {
          B_block.clear();
          B_block.initialize(matrix_free);
        }
        // Lumped velocity mass matrices (for w-BFBT)
        {
          const std::vector<unsigned int> selected= {0};

          lumped_velocity_mass_matrix.clear();
          lumped_velocity_mass_matrix.initialize(matrix_free,selected);

          lumped_velocity_mass_matrix_damped.clear();
          lumped_velocity_mass_matrix_damped.initialize(matrix_free,selected);
        }
      }

    BT_block.clear();
    BT_block.initialize(matrix_free);

    Schur_complement_block_matrix.clear();
    const std::vector<unsigned int> select_pressure = {1};
    Schur_complement_block_matrix.initialize(matrix_free, select_pressure);
  }


  template <int dim, int velocity_degree>
  void
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::setup_mg_transfers()
  {
    transfers_v.resize(min_level, max_level);
    transfers_p.resize(min_level, max_level);

    const bool bfbt = this->get_parameters().use_bfbt;
    for (unsigned int l = min_level; l < max_level; ++l)
      {

        transfers_v[l + 1].reinit(dofhandlers_v[l + 1],
                                  dofhandlers_v[l],
                                  constraints_v[l + 1],
                                  constraints_v[l]);

        transfers_p[l+1].reinit(dofhandlers_p[l+1],
                                dofhandlers_p[l],
                                bfbt ? constraints_p_laplace[l+1]:
                                constraints_p[l+1],
                                bfbt ? constraints_p_laplace[l] :
                                constraints_p[l]);
      }

    mg_transfer_A_block = std::make_unique<GCMGTransferType<dim,GMGNumberType>>(transfers_v, [&](const auto l, auto &vec)
    {
      mg_matrices_A_block[l].initialize_dof_vector(vec);
    });


    mg_transfer_Schur_complement  = std::make_unique<GCMGTransferType<dim,GMGNumberType>>(transfers_p, [&](const auto l, auto &vec)
    {
      if (this->get_parameters().use_bfbt)
        mg_matrices_Laplace[l].initialize_dof_vector(vec);
      else
        mg_matrices_Schur_complement[l].initialize_dof_vector(vec);
    });
  }



  template <int dim, int velocity_degree>
  void StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>::build_preconditioner()
  {
    this->get_computing_timer().enter_subsection("Build Stokes preconditioner");

    for (auto l = min_level; l <= max_level; ++l)
      {
        if (this->get_parameters().use_bfbt)
          {
            mg_matrices_Laplace[l].compute_diagonal();
            mg_matrices_Laplace_damped[l].compute_diagonal();
          }
        else
          mg_matrices_Schur_complement[l].compute_diagonal();
        mg_matrices_A_block[l].compute_diagonal();
      }
    // On the finest level use the true BC^{-1}B^T operator.
    if (this->get_parameters().use_bfbt)
      {
        lumped_velocity_mass_matrix_finest_grid.compute_diagonal();
        lumped_velocity_mass_matrix_damped_finest_grid.compute_diagonal();

        if (!this->free_velocity_boundaries.empty())
          {
            mg_matrices_Laplace[max_level].set_BCinvBT(mg_matrices_B_block[max_level], mg_matrices_BT_block[max_level],
                                                       lumped_velocity_mass_matrix_finest_grid.get_matrix_diagonal_inverse()->get_vector());

            mg_matrices_Laplace_damped[max_level].set_BCinvBT(mg_matrices_B_block[max_level], mg_matrices_BT_block[max_level],
                                                              lumped_velocity_mass_matrix_damped_finest_grid.get_matrix_diagonal_inverse()->get_vector());
          }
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
      total += constraints_v[l].memory_consumption() + constraints_p[l].memory_consumption() + constraints_p_laplace[l].memory_consumption();

    return total;
  }



  template <int dim, int velocity_degree>
  std::size_t
  StokesMatrixFreeHandlerGlobalCoarseningImplementation<dim, velocity_degree>:: get_cell_data_memory_consumption() const
  {
    std::size_t total = active_cell_data.memory_consumption();

    for (unsigned int level=level_cell_data.min_level(); level<=level_cell_data.max_level(); ++level)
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
