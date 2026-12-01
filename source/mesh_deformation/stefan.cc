// ------------------------------------------------------
//
// SPDX-License-Identifier: GPL-2.0-or-later
//
// SPDX-FileCopyrightText: Copyright (C) 2026 by the ASPECT authors.
//
// This file is part of ASPECT.
//
// Detailed license information governing the source code and
// contributions can be found in the folder LICENSES and in
// LICENSE and CONTRIBUTING.md at the top level directory.
//
// ------------------------------------------------------


#include <aspect/mesh_deformation/stefan.h>
#include <aspect/boundary_temperature/interface.h>
#include <aspect/geometry_model/interface.h>
#include <aspect/material_model/interface.h>
#include <aspect/gravity_model/interface.h>
#include <aspect/simulator/assemblers/interface.h>
#include <aspect/postprocess/heat_flux_map.h>
#include <aspect/simulator_signals.h>
#include <aspect/linear_algebra_types.h>

#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/lac/sparsity_tools.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/precondition.h>


namespace aspect
{
  namespace MeshDeformation
  {
    namespace
    {
      /**
       * An assembler that adds the linearization of the load on a Stefan
       * boundary to the Stokes system; see the documentation of the Stefan
       * class.
       */
      template <int dim>
      class StefanBoundaryLoadAssembler : public Assemblers::Interface<dim>,
        public SimulatorAccess<dim>
      {
        public:
          explicit StefanBoundaryLoadAssembler (const Stefan<dim> &stefan_plugin)
            :
            stefan_plugin (stefan_plugin)
          {}

          void
          execute (internal::Assembly::Scratch::ScratchBase<dim>   &scratch,
                   internal::Assembly::CopyData::CopyDataBase<dim> &data) const override
          {
            stefan_plugin.assemble_boundary_load_linearization (scratch, data);
          }

        private:
          const Stefan<dim> &stefan_plugin;
      };
    }



    template <int dim>
    Stefan<dim>::Stefan()
      :
      current_timestep_number(numbers::invalid_unsigned_int),
      current_timestep_size(0.),
      have_old_velocities(false),
      current_front_weight(1.),
      have_last_solution(false),
      solved_timestep_number(numbers::invalid_unsigned_int),
      have_computed_front_velocity(false),
      coupling_iteration(0),
      relaxation_factor(1.),
      external_heat_flux(1)
    {}



    template <int dim>
    void
    Stefan<dim>::initialize ()
    {
      // After mesh refinement, the stored velocities no longer match the
      // degrees of freedom. Start over, as in the first time step.
      this->get_signals().post_refinement_load_user_data.connect(
        [this](typename parallel::distributed::Triangulation<dim> &)
      {
        current_timestep_number = numbers::invalid_unsigned_int;
        have_old_velocities = false;
        have_computed_front_velocity = false;
        have_last_solution = false;
      });

      if (linearize_boundary_load)
        this->get_signals().set_assemblers.connect(
          [this](const SimulatorAccess<dim> &,
                 aspect::Assemblers::Manager<dim> &assemblers)
        {
          assemblers.stokes_system.push_back(
            std::make_unique<StefanBoundaryLoadAssembler<dim>> (*this));
          assemblers.stokes_system_assembler_on_boundary_face_properties.needed_update_flags |=
            (update_values | update_quadrature_points | update_normal_vectors | update_JxW_values);
        });
    }



    template <int dim>
    void
    Stefan<dim>::assemble_boundary_load_linearization (internal::Assembly::Scratch::ScratchBase<dim>   &scratch_base,
                                                       internal::Assembly::CopyData::CopyDataBase<dim> &data_base) const
    {
      internal::Assembly::Scratch::StokesSystem<dim> &scratch
        = dynamic_cast<internal::Assembly::Scratch::StokesSystem<dim>&> (scratch_base);
      internal::Assembly::CopyData::StokesSystem<dim> &data
        = dynamic_cast<internal::Assembly::CopyData::StokesSystem<dim>&> (data_base);

      // In time step 0 the boundary does not move.
      if (this->get_timestep_number() == 0 || this->get_timestep() == 0.0
          || stefan_boundary_ids.empty())
        return;

      const typename DoFHandler<dim>::active_cell_iterator cell (&this->get_triangulation(),
                                                                 scratch.finite_element_values.get_cell()->level(),
                                                                 scratch.finite_element_values.get_cell()->index(),
                                                                 &this->get_dof_handler());
      if (!cell->at_boundary() || !cell->is_locally_owned())
        return;

      const DoFHandler<dim> &mesh_deformation_dof_handler =
        this->get_mesh_deformation_handler().get_mesh_deformation_dof_handler();
      const typename DoFHandler<dim>::active_cell_iterator mesh_cell (&this->get_triangulation(),
                                                                      cell->level(),
                                                                      cell->index(),
                                                                      &mesh_deformation_dof_handler);

      const Introspection<dim> &introspection = this->introspection();
      const unsigned int n_face_q_points = scratch.face_finite_element_values.n_quadrature_points;
      const unsigned int stokes_dofs_per_cell = data.local_dof_indices.size();
      const FEValuesExtractors::Vector extract_mesh_velocity(0);

      // The normal flow velocity that the current position of the boundary
      // corresponds to is the front velocity the mesh moved with, minus
      // the conductive part of the front velocity computed after the last
      // solve, i.e. the normal flow velocity of the last solve plus the
      // difference between the front velocity the mesh moved with and the
      // one computed after the last solve.
      const bool use_last_solve = have_last_solution && have_computed_front_velocity;

      FEFaceValues<dim> mesh_fe_face_values (this->get_mapping(),
                                             mesh_deformation_dof_handler.get_fe(),
                                             scratch.face_finite_element_values.get_quadrature(),
                                             update_values);
      std::vector<Tensor<1,dim>> used_front_velocities (n_face_q_points);
      std::vector<Tensor<1,dim>> computed_front_velocities (n_face_q_points);
      std::vector<Tensor<1,dim>> reference_flow_velocities (n_face_q_points);

      const double front_weight_times_dt = current_front_weight * this->get_timestep();

      for (const unsigned int face_no : cell->face_indices())
        if (cell->face(face_no)->at_boundary()
            &&
            stefan_boundary_ids.find(cell->face(face_no)->boundary_id()) != stefan_boundary_ids.end())
          {
            scratch.face_finite_element_values.reinit (cell, face_no);

            scratch.face_material_model_inputs.reinit (scratch.face_finite_element_values,
                                                       cell,
                                                       introspection,
                                                       this->get_solution());
            scratch.face_material_model_inputs.requested_properties = MaterialModel::MaterialProperties::density;
            this->get_material_model().evaluate (scratch.face_material_model_inputs,
                                                 scratch.face_material_model_outputs);

            if (use_last_solve)
              {
                scratch.face_finite_element_values[introspection.extractors.velocities]
                .get_function_values (last_solution, reference_flow_velocities);
                mesh_fe_face_values.reinit (mesh_cell, face_no);
                mesh_fe_face_values[extract_mesh_velocity].get_function_values (front_velocity,
                                                                                used_front_velocities);
                mesh_fe_face_values[extract_mesh_velocity].get_function_values (computed_front_velocity,
                                                                                computed_front_velocities);
              }
            else
              // For example after mesh refinement: use the flow velocity
              // at the start of the time step.
              scratch.face_finite_element_values[introspection.extractors.velocities]
              .get_function_values (this->get_old_solution(), reference_flow_velocities);

            for (unsigned int q=0; q<n_face_q_points; ++q)
              {
                const Tensor<1,dim> normal = scratch.face_finite_element_values.normal_vector(q);
                const Tensor<1,dim> gravity
                  = this->get_gravity_model().gravity_vector (scratch.face_finite_element_values.quadrature_point(q));
                const double g_norm = gravity.norm();
                if (g_norm == 0.0)
                  continue;
                const Tensor<1,dim> g_hat = gravity / g_norm;

                double reference_normal_velocity = reference_flow_velocities[q] * normal;
                if (use_last_solve)
                  reference_normal_velocity += (used_front_velocities[q] - computed_front_velocities[q]) * normal;

                // The change of the traction on the boundary per unit change
                // of its normal velocity: the boundary moves by
                // c dt (u.n - u*.n) more than it does now, and the load on it
                // changes by the density difference times g times that.
                const double load_factor = (scratch.face_material_model_outputs.densities[q] - outside_density)
                                           * g_norm * front_weight_times_dt;
                const double JxW = scratch.face_finite_element_values.JxW(q);

                for (unsigned int i_stokes=0; i_stokes<stokes_dofs_per_cell; ++i_stokes)
                  {
                    const unsigned int i = introspection.stokes_dof_info[i_stokes].local_dof_index;
                    scratch.phi_u[i_stokes] = scratch.face_finite_element_values[introspection.extractors.velocities].value(i, q);
                  }

                for (unsigned int i=0; i<stokes_dofs_per_cell; ++i)
                  {
                    const double phi_i_times_g_hat = scratch.phi_u[i] * g_hat;
                    if (phi_i_times_g_hat == 0.0)
                      continue;

                    data.local_rhs(i) -= load_factor * reference_normal_velocity * phi_i_times_g_hat * JxW;

                    if (scratch.rebuild_stokes_matrix)
                      for (unsigned int j=0; j<stokes_dofs_per_cell; ++j)
                        data.local_matrix(i,j) -= load_factor * phi_i_times_g_hat * (scratch.phi_u[j] * normal) * JxW;
                  }
              }
          }
    }



    template <int dim>
    void
    Stefan<dim>::update ()
    {
      if (this->convert_output_to_years())
        external_heat_flux.set_time (this->get_time() / year_in_seconds);
      else
        external_heat_flux.set_time (this->get_time());
    }



    template <int dim>
    bool
    Stefan<dim>::needs_implicit_coupling () const
    {
      return time_stepping != FrontTimeStepping::forward_Euler;
    }



    template <int dim>
    void
    Stefan<dim>::compute_front_velocity (const bool use_consistent_boundary_flux,
                                         LinearAlgebra::Vector &output) const
    {
      const DoFHandler<dim> &mesh_deformation_dof_handler =
        this->get_mesh_deformation_handler().get_mesh_deformation_dof_handler();
      const IndexSet &mesh_locally_owned = mesh_deformation_dof_handler.locally_owned_dofs();
      const IndexSet mesh_locally_relevant = DoFTools::extract_locally_relevant_dofs (mesh_deformation_dof_handler);

      // The consistent boundary flux needs the temperature at the current
      // and the two previous time steps, and the sizes of the time steps
      // between them. It is therefore only computed right after a solve.
      LinearAlgebra::BlockVector boundary_heat_flux;
      if (use_consistent_boundary_flux)
        boundary_heat_flux = Postprocess::internal::compute_dirichlet_boundary_heat_flux_solution_vector(*this);

      const QGauss<dim-1> face_quadrature(std::max(mesh_deformation_dof_handler.get_fe().degree,
                                                   this->get_parameters().temperature_degree)+1);

      FEFaceValues<dim> mesh_fe_face_values (this->get_mapping(),
                                             mesh_deformation_dof_handler.get_fe(),
                                             face_quadrature,
                                             update_values | update_JxW_values);
      FEFaceValues<dim> fe_face_values (this->get_mapping(),
                                        this->get_fe(),
                                        face_quadrature,
                                        update_values | update_gradients |
                                        update_quadrature_points |
                                        update_normal_vectors | update_JxW_values);

      const unsigned int n_face_q_points = fe_face_values.n_quadrature_points;
      const unsigned int dofs_per_cell = mesh_fe_face_values.dofs_per_cell;

      std::vector<types::global_dof_index> cell_dof_indices (dofs_per_cell);
      Vector<double> cell_vector (dofs_per_cell);
      FullMatrix<double> cell_matrix (dofs_per_cell, dofs_per_cell);

      std::vector<Tensor<1,dim>> temperature_gradients (n_face_q_points);
      std::vector<Tensor<1,dim>> velocity_values (n_face_q_points);
      std::vector<double> outward_heat_flux (n_face_q_points);
      std::vector<Tensor<1,dim>> phi (dofs_per_cell);

      MaterialModel::MaterialModelInputs<dim> in (n_face_q_points, this->n_compositional_fields());
      MaterialModel::MaterialModelOutputs<dim> out (n_face_q_points, this->n_compositional_fields());

      AffineConstraints<double> mass_matrix_constraints (mesh_locally_owned, mesh_locally_relevant);
      DoFTools::make_hanging_node_constraints (mesh_deformation_dof_handler, mass_matrix_constraints);
      this->get_geometry_model().make_periodicity_constraints (mesh_deformation_dof_handler,
                                                               mass_matrix_constraints);
      mass_matrix_constraints.close();

      LinearAlgebra::SparseMatrix mass_matrix;
      LinearAlgebra::DynamicSparsityPattern dsp (mesh_locally_relevant);
      DoFTools::make_sparsity_pattern (mesh_deformation_dof_handler,
                                       dsp,
                                       mass_matrix_constraints,
                                       false,
                                       Utilities::MPI::this_mpi_process(this->get_mpi_communicator()));
      SparsityTools::distribute_sparsity_pattern (dsp,
                                                  mesh_locally_owned,
                                                  this->get_mpi_communicator(),
                                                  mesh_locally_relevant);
      mass_matrix.reinit (mesh_locally_owned, dsp, this->get_mpi_communicator());

      const FEValuesExtractors::Vector extract_vel(0);

      LinearAlgebra::Vector rhs, dist_solution;
      rhs.reinit (mesh_locally_owned, this->get_mpi_communicator());
      dist_solution.reinit (mesh_locally_owned, this->get_mpi_communicator());

      typename DoFHandler<dim>::active_cell_iterator
      cell = this->get_dof_handler().begin_active(),
      endc = this->get_dof_handler().end();
      typename DoFHandler<dim>::active_cell_iterator
      mesh_cell = mesh_deformation_dof_handler.begin_active();

      for (; cell!=endc; ++cell, ++mesh_cell)
        if (cell->is_locally_owned() && cell->at_boundary())
          for (const unsigned int face_no : cell->face_indices())
            if (cell->face(face_no)->at_boundary()
                &&
                stefan_boundary_ids.find(cell->face(face_no)->boundary_id()) != stefan_boundary_ids.end())
              {
                fe_face_values.reinit (cell, face_no);
                mesh_fe_face_values.reinit (mesh_cell, face_no);
                mesh_cell->get_dof_indices (cell_dof_indices);

                fe_face_values[this->introspection().extractors.temperature]
                .get_function_gradients (this->get_solution(), temperature_gradients);
                fe_face_values[this->introspection().extractors.velocities]
                .get_function_values (this->get_solution(), velocity_values);
                if (use_consistent_boundary_flux)
                  fe_face_values[this->introspection().extractors.temperature]
                  .get_function_values (boundary_heat_flux, outward_heat_flux);

                in.reinit (fe_face_values, cell, this->introspection(), this->get_solution());
                in.requested_properties = MaterialModel::MaterialProperties::equation_of_state_properties |
                                          MaterialModel::MaterialProperties::thermal_conductivity;
                this->get_material_model().evaluate (in, out);

                cell_vector = 0;
                cell_matrix = 0;
                for (unsigned int q=0; q<n_face_q_points; ++q)
                  {
                    const Tensor<1,dim> normal = fe_face_values.normal_vector(q);

                    // Heat conducted away from the front into the domain,
                    // minus the heat supplied to the front from outside.
                    // The consistent boundary flux is the outward heat flux
                    // -k grad T . n.
                    const double conducted_flux = (use_consistent_boundary_flux
                                                   ?
                                                   -outward_heat_flux[q]
                                                   :
                                                   out.thermal_conductivities[q] *
                                                   (temperature_gradients[q] * normal));
                    const double normal_front_velocity =
                      (conducted_flux - external_heat_flux.value(fe_face_values.quadrature_point(q)))
                      / (out.densities[q] * latent_heat)
                      + (include_flow_velocity ? velocity_values[q] * normal : 0.0);

                    const double JxW = mesh_fe_face_values.JxW(q);
                    for (unsigned int i=0; i<dofs_per_cell; ++i)
                      phi[i] = mesh_fe_face_values[extract_vel].value(i,q);

                    for (unsigned int i=0; i<dofs_per_cell; ++i)
                      {
                        for (unsigned int j=0; j<dofs_per_cell; ++j)
                          cell_matrix(i,j) += (phi[j] * phi[i]) * JxW;

                        cell_vector(i) += (phi[i] * normal) * normal_front_velocity * JxW;
                      }
                  }

                mass_matrix_constraints.distribute_local_to_global (cell_matrix, cell_vector,
                                                                    cell_dof_indices, mass_matrix, rhs, false);
              }

      rhs.compress (VectorOperation::add);
      mass_matrix.compress (VectorOperation::add);

      // As in the free surface plugin, the matrix is zero away from the
      // boundary, so use a Jacobi preconditioner.
      LinearAlgebra::PreconditionJacobi preconditioner_mass;
#ifdef ASPECT_USE_TPETRA
      LinearAlgebra::PreconditionJacobi::AdditionalData preconditioner_control(1,true,1e-16,1);
#else
      LinearAlgebra::PreconditionJacobi::AdditionalData preconditioner_control;
#endif
      preconditioner_mass.initialize (mass_matrix, preconditioner_control);

      // Solve accurately: the coupling iterations compare front velocities
      // to a relative tolerance that may be small.
      SolverControl solver_control (5*rhs.size(), 1e-12*rhs.l2_norm());
      SolverCG<LinearAlgebra::Vector> cg (solver_control);

      try
        {
          cg.solve (mass_matrix, dist_solution, rhs, preconditioner_mass);
        }
      catch (const std::exception &exc)
        {
          Utilities::throw_linear_solver_failure_exception("iterative Stefan boundary solver",
                                                           "MeshDeformation::Stefan::compute_front_velocity()",
                                                           std::vector<SolverControl> {solver_control},
                                                           exc,
                                                           this->get_mpi_communicator());
        }

      mass_matrix_constraints.distribute (dist_solution);

      output.reinit (mesh_locally_owned, mesh_locally_relevant, this->get_mpi_communicator());
      output = dist_solution;
    }



    template <int dim>
    void
    Stefan<dim>::start_new_timestep () const
    {
      const unsigned int timestep_number = this->get_timestep_number();
      const bool is_repeated_timestep = (timestep_number == current_timestep_number);

      if (!is_repeated_timestep)
        {
          if (current_timestep_number != numbers::invalid_unsigned_int
              && current_timestep_number + 1 == timestep_number
              && have_computed_front_velocity
              && solved_timestep_number == current_timestep_number)
            {
              // The previous time step was completed: its front velocity at
              // the end of the step, and the velocity the boundary moved with.
              old_front_velocity = computed_front_velocity;
              old_mesh_velocity = mesh_velocity;
              have_old_velocities = true;
            }
          else if (have_computed_front_velocity
                   && solved_timestep_number + 1 == timestep_number)
            {
              // The first time step: the front velocity of the initial
              // condition was computed after the solve in time step 0.
              old_front_velocity = computed_front_velocity;
              have_old_velocities = false;
            }
          else
            {
              // No usable history (for example, after mesh refinement). The
              // mesh is still at the start of the time step, so the velocity
              // can be computed from the current solution, but not with the
              // consistent boundary flux.
              compute_front_velocity (false, old_front_velocity);
              have_old_velocities = false;
            }
        }

      // The front velocity used in this time step: the velocity at the
      // start of the step for the explicit scheme, and the first guess for
      // the velocity at the end of the step for the implicit schemes.
      front_velocity = old_front_velocity;

      current_timestep_number = timestep_number;
      current_timestep_size = this->get_timestep();
    }



    template <int dim>
    void
    Stefan<dim>::compute_velocity_constraints_on_boundary(const DoFHandler<dim> &mesh_deformation_dof_handler,
                                                          AffineConstraints<double> &mesh_velocity_constraints,
                                                          const std::set<types::boundary_id> &boundary_ids) const
    {
      const std::set<types::boundary_id> &fixed_temperature_boundaries =
        this->get_boundary_temperature_manager().get_fixed_temperature_boundary_indicators();
      for (const auto boundary_id : boundary_ids)
        AssertThrow (fixed_temperature_boundaries.find(boundary_id) != fixed_temperature_boundaries.end(),
                     ExcMessage("The Stefan mesh deformation plugin can only be used on boundaries "
                                "with a fixed (melting) temperature."));
      stefan_boundary_ids = boundary_ids;

      const IndexSet constrained_dofs =
        DoFTools::extract_boundary_dofs (mesh_deformation_dof_handler,
                                         ComponentMask(dim, true),
                                         boundary_ids);

      // In time step 0 the time step size is zero and the mesh does not move.
      if (this->get_timestep() == 0.0)
        {
          for (const types::global_dof_index index : constrained_dofs)
            if (mesh_velocity_constraints.can_store_line(index))
              if (mesh_velocity_constraints.is_constrained(index) == false)
                mesh_velocity_constraints.add_constraint (index, {}, 0.0);
          return;
        }

      // The first call in a time step sets up the front velocity. Later
      // calls in the same time step are coupling iterations, for which
      // update_after_solve() has updated the front velocity.
      if (this->get_timestep_number() != current_timestep_number
          || this->get_timestep() != current_timestep_size)
        start_new_timestep ();

      // The velocity with which the boundary moves during this time step.
      // Backward Euler and forward Euler move it with the front velocity
      // (at the end and at the start of the time step, respectively).
      // BDF2 with variable time steps, written for the displacement over
      // the time step, gives
      //   v = ((1+omega) V_{n+1} + omega v_n) / (1 + 2 omega),
      // with omega = dt/dt_old, and v_n the velocity of the boundary in the
      // previous time step.
      double front_weight = 1.0;
      double old_mesh_velocity_weight = 0.0;
      if (time_stepping == FrontTimeStepping::bdf2
          && have_old_velocities
          && this->get_old_timestep() > 0.0)
        {
          const double omega = this->get_timestep() / this->get_old_timestep();
          front_weight = (1.0 + omega) / (1.0 + 2.0*omega);
          old_mesh_velocity_weight = omega / (1.0 + 2.0*omega);
        }
      current_front_weight = (time_stepping == FrontTimeStepping::forward_Euler ? 0.0 : front_weight);

      LinearAlgebra::Vector distributed_mesh_velocity (mesh_deformation_dof_handler.locally_owned_dofs(),
                                                       this->get_mpi_communicator());
      distributed_mesh_velocity = front_velocity;
      distributed_mesh_velocity *= front_weight;
      if (old_mesh_velocity_weight != 0.0)
        {
          LinearAlgebra::Vector distributed_old_mesh_velocity (mesh_deformation_dof_handler.locally_owned_dofs(),
                                                               this->get_mpi_communicator());
          distributed_old_mesh_velocity = old_mesh_velocity;
          distributed_mesh_velocity.add (old_mesh_velocity_weight, distributed_old_mesh_velocity);
        }
      mesh_velocity.reinit (front_velocity);
      mesh_velocity = distributed_mesh_velocity;

      for (const types::global_dof_index index : constrained_dofs)
        if (mesh_velocity_constraints.can_store_line(index))
          if (mesh_velocity_constraints.is_constrained(index) == false)
            mesh_velocity_constraints.add_constraint (index,
                                                      {},
                                                      mesh_velocity[index]);
    }



    template <int dim>
    bool
    Stefan<dim>::update_after_solve ()
    {
      // Compute the front velocity from the temperature that was just
      // solved for, on the mesh at the end of the time step. In time step 0
      // the temperature has no time derivative yet, which the consistent
      // boundary flux needs.
      const unsigned int timestep_number = this->get_timestep_number();
      compute_front_velocity (heat_flux_method == HeatFluxMethod::consistent_boundary_flux
                              && timestep_number > 0,
                              computed_front_velocity);
      have_computed_front_velocity = true;
      solved_timestep_number = timestep_number;

      if (linearize_boundary_load)
        {
          last_solution.reinit (this->get_solution());
          last_solution = this->get_solution();
          have_last_solution = true;
        }

      if (timestep_number == 0 || time_stepping == FrontTimeStepping::forward_Euler)
        return true;

      // Coupling iterations for the implicit schemes: the residual is the
      // difference between the front velocity computed from the new
      // temperature and the one the mesh moved with.
      const IndexSet &locally_owned = computed_front_velocity.locally_owned_elements();
      LinearAlgebra::Vector residual (locally_owned, this->get_mpi_communicator());
      LinearAlgebra::Vector distributed_front_velocity (locally_owned, this->get_mpi_communicator());
      residual = computed_front_velocity;
      distributed_front_velocity = front_velocity;
      residual -= distributed_front_velocity;

      // Norms have to be computed on vectors without ghost entries.
      LinearAlgebra::Vector distributed_computed_front_velocity (locally_owned, this->get_mpi_communicator());
      distributed_computed_front_velocity = computed_front_velocity;
      const double residual_norm = residual.l2_norm();
      const double velocity_norm = distributed_computed_front_velocity.l2_norm();
      const double relative_change = (velocity_norm > 0.0 ? residual_norm / velocity_norm : residual_norm);

      this->get_pcout() << "   Stefan front coupling iteration " << coupling_iteration
                        << ": relative change of the front velocity " << relative_change
                        << std::endl;

      if (relative_change <= coupling_tolerance)
        {
          coupling_iteration = 0;
          return true;
        }

      if (coupling_iteration+1 >= max_coupling_iterations)
        {
          this->get_pcout() << "   WARNING: The Stefan front did not converge within "
                            << max_coupling_iterations << " coupling iterations." << std::endl;
          coupling_iteration = 0;
          return true;
        }

      // Aitken's dynamic relaxation (Irons and Tuck, 1969; Kuettler and
      // Wall, 2008): the relaxation factor is updated from the change of
      // the residual between iterations.
      if (coupling_iteration == 0)
        relaxation_factor = initial_relaxation_factor;
      else
        {
          LinearAlgebra::Vector residual_change (locally_owned, this->get_mpi_communicator());
          residual_change = residual;
          residual_change -= previous_residual;
          const double denominator = residual_change * residual_change;
          if (denominator > 0.0)
            relaxation_factor = -relaxation_factor * (previous_residual * residual_change) / denominator;
        }

      distributed_front_velocity.add (relaxation_factor, residual);
      front_velocity = distributed_front_velocity;

      previous_residual.reinit (locally_owned, this->get_mpi_communicator());
      previous_residual = residual;
      ++coupling_iteration;

      return false;
    }



    template <int dim>
    void
    Stefan<dim>::declare_parameters (ParameterHandler &prm)
    {
      prm.enter_subsection ("Mesh deformation");
      {
        prm.enter_subsection ("Stefan");
        {
          prm.declare_entry ("Latent heat of fusion", "3.34e5",
                             Patterns::Double (0.),
                             "The latent heat released when material freezes onto the "
                             "boundary, and consumed when the boundary melts. "
                             "Units: \\si{\\joule\\per\\kilogram}.");
          prm.declare_entry ("Front time stepping", "BDF2",
                             Patterns::Selection ("BDF2|backward Euler|forward Euler"),
                             "How to advance the front in time. `BDF2' and `backward Euler' "
                             "are implicit: they move the front with the velocity at the end "
                             "of the time step, so the mesh deformation and the solve of each "
                             "time step are repeated until the front velocity computed from "
                             "the new temperature agrees with the one the mesh moved with. "
                             "`BDF2' is second order accurate in time, like the temperature "
                             "equation; it uses backward Euler in the first time step and "
                             "after mesh refinement. `forward Euler' is explicit and first "
                             "order accurate: it moves the front with the velocity computed "
                             "from the temperature at the start of the time step, and becomes "
                             "unstable at the scale of the mesh if the time step is too long.");
          prm.declare_entry ("Heat flux method", "consistent boundary flux",
                             Patterns::Selection ("consistent boundary flux|temperature gradient"),
                             "How to compute the heat flux conducted into the domain at the "
                             "front. `consistent boundary flux' uses the consistent boundary "
                             "flux method (Gresho et al., 1987), as the heat flux "
                             "postprocessors do. `temperature gradient' evaluates "
                             "$k \\nabla T \\cdot \\mathbf n$ on the boundary faces, which is "
                             "less accurate. The temperature gradient is always used for the "
                             "initial condition, which has no time derivative yet.");
          prm.declare_entry ("Coupling tolerance", "1e-6",
                             Patterns::Double (0.),
                             "For the implicit time stepping schemes: the coupling iterations "
                             "stop when the change of the front velocity, relative to its "
                             "norm, is smaller than this value.");
          prm.declare_entry ("Maximum number of coupling iterations", "20",
                             Patterns::Integer (1),
                             "For the implicit time stepping schemes: the maximum number of "
                             "coupling iterations in each time step. If the front velocity "
                             "has not converged by then, a warning is printed and the "
                             "simulation continues.");
          prm.declare_entry ("Initial relaxation factor", "1.0",
                             Patterns::Double (0.),
                             "The relaxation factor of the first coupling iteration in each "
                             "time step. Later iterations use Aitken's dynamic relaxation. "
                             "Values below one make the first iteration more robust for very "
                             "long time steps.");
          prm.declare_entry ("Include flow velocity", "true",
                             Patterns::Bool (),
                             "Whether to add the normal component of the flow velocity "
                             "on the boundary to the velocity of the melting front. "
                             "With a free slip or no slip boundary condition on the "
                             "moving boundary this component is zero.");
          prm.declare_entry ("Linearize boundary load", "false",
                             Patterns::Bool (),
                             "Whether to add the change of the load on the boundary that its "
                             "motion causes to the Stokes system (a Newton linearization of the "
                             "boundary load, similar to the free surface stabilization of "
                             "Kaus et al., 2010). This is needed for implicit time stepping "
                             "when the boundary carries a load, for example the pressure of an "
                             "ocean, and boundary topography relaxes faster than a time step; "
                             "otherwise the coupling iterations diverge. The term vanishes when "
                             "the coupling iterations have converged. It requires "
                             "`Include flow velocity' and has no effect on free slip "
                             "boundaries.");
          prm.declare_entry ("Density outside the boundary", "0.",
                             Patterns::Double (0.),
                             "The density of the material on the other side of the moving "
                             "boundary, for example the ocean water below an ice shell, which "
                             "is used by the boundary load linearization. The load on the "
                             "boundary changes by the density of the material inside minus "
                             "this density, times the gravity, per unit displacement of the "
                             "boundary. Units: \\si{\\kilogram\\per\\meter\\cubed}.");

          prm.enter_subsection ("External heat flux");
          {
            Functions::ParsedFunction<dim>::declare_parameters (prm, 1);
          }
          prm.leave_subsection ();
        }
        prm.leave_subsection ();
      }
      prm.leave_subsection ();
    }



    template <int dim>
    void
    Stefan<dim>::parse_parameters (ParameterHandler &prm)
    {
      prm.enter_subsection ("Mesh deformation");
      {
        prm.enter_subsection ("Stefan");
        {
          latent_heat = prm.get_double ("Latent heat of fusion");
          AssertThrow (latent_heat > 0.,
                       ExcMessage("The latent heat of fusion must be positive."));
          include_flow_velocity = prm.get_bool ("Include flow velocity");
          linearize_boundary_load = prm.get_bool ("Linearize boundary load");
          outside_density = prm.get_double ("Density outside the boundary");
          AssertThrow (!linearize_boundary_load || include_flow_velocity,
                       ExcMessage("The linearization of the boundary load of the Stefan plugin "
                                  "requires `Include flow velocity' to be true."));

          const std::string stepping = prm.get ("Front time stepping");
          if (stepping == "BDF2")
            time_stepping = FrontTimeStepping::bdf2;
          else if (stepping == "backward Euler")
            time_stepping = FrontTimeStepping::backward_Euler;
          else
            time_stepping = FrontTimeStepping::forward_Euler;

          if (prm.get ("Heat flux method") == "consistent boundary flux")
            heat_flux_method = HeatFluxMethod::consistent_boundary_flux;
          else
            heat_flux_method = HeatFluxMethod::temperature_gradient;

          coupling_tolerance = prm.get_double ("Coupling tolerance");
          max_coupling_iterations = prm.get_integer ("Maximum number of coupling iterations");
          initial_relaxation_factor = prm.get_double ("Initial relaxation factor");

          prm.enter_subsection ("External heat flux");
          {
            try
              {
                external_heat_flux.parse_parameters (prm);
              }
            catch (...)
              {
                std::cerr << "ERROR: FunctionParser failed to parse\n"
                          << "\t'Mesh deformation.Stefan.External heat flux'\n"
                          << "with expression\n"
                          << "\t'" << prm.get("Function expression") << "'"
                          << "More information about the cause of the parse error \n"
                          << "is shown below.\n";
                throw;
              }
          }
          prm.leave_subsection ();
        }
        prm.leave_subsection ();
      }
      prm.leave_subsection ();
    }
  }
}


// explicit instantiation of the functions we implement in this file
namespace aspect
{
  namespace MeshDeformation
  {
    ASPECT_REGISTER_MESH_DEFORMATION_MODEL(Stefan,
                                           "stefan",
                                           "A plugin that moves a boundary as a melting or "
                                           "freezing front, following the Stefan condition. "
                                           "The boundary has to have a fixed temperature, which "
                                           "is taken to be the melting temperature. The boundary "
                                           "moves in its outward normal direction with the velocity "
                                           "$V_n = \\mathbf u \\cdot \\mathbf n + (k \\nabla T \\cdot "
                                           "\\mathbf n - q_\\text{ext})/(\\rho L)$, where $k$ and "
                                           "$\\rho$ are the thermal conductivity and density from the "
                                           "material model, $L$ is the latent heat of fusion and "
                                           "$q_\\text{ext}$ is the heat flux supplied to the boundary "
                                           "from outside the model, for example from an ocean below "
                                           "an ice shell. A positive $V_n$ means that material "
                                           "freezes onto the boundary and the domain grows. The "
                                           "conducted heat flux is by default computed with the "
                                           "consistent boundary flux method. By default the front "
                                           "is advanced implicitly with the second order backward "
                                           "differentiation formula (BDF2), which means that the "
                                           "mesh deformation and the solve of each time step are "
                                           "repeated until the front velocity is consistent with "
                                           "the temperature at the end of the time step.")
  }
}
