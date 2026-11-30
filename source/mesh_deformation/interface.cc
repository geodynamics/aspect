// ------------------------------------------------------
//
// SPDX-License-Identifier: GPL-2.0-or-later
//
// SPDX-FileCopyrightText: Copyright (C) 2014-2026 by the ASPECT authors.
//
// This file is part of ASPECT.
//
// Detailed license information governing the source code and
// contributions can be found in the folder LICENSES and in
// LICENSE and CONTRIBUTING.md at the top level directory.
//
// ------------------------------------------------------


#include <aspect/global.h>
#include <aspect/mesh_deformation/interface.h>
#include <aspect/geometry_model/initial_topography_model/zero_topography.h>
#include <aspect/geometry_model/box.h>
#include <aspect/simulator/solver/matrix_free_operators.h>
#include <aspect/simulator/solver/stokes_matrix_free.h>
#include <aspect/linear_algebra_types.h>

#include <deal.II/dofs/dof_renumbering.h>
#include <deal.II/dofs/dof_accessor.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/mapping_q1_eulerian.h>
#include <deal.II/fe/mapping_q_eulerian.h>

#include <deal.II/lac/sparsity_tools.h>
#include <deal.II/lac/precondition.h>

#include <deal.II/multigrid/mg_constrained_dofs.h>

#include <deal.II/numerics/vector_tools.h>

#include <limits>

#include <aspect/melt.h>

namespace aspect
{
  namespace Assemblers
  {
    template <int dim>
    ApplyStabilization<dim>::ApplyStabilization(const double stabilization_theta)
      :
      free_surface_theta(stabilization_theta)
    {}



    template <int dim>
    void
    ApplyStabilization<dim>::
    execute (internal::Assembly::Scratch::ScratchBase<dim>       &scratch_base,
             internal::Assembly::CopyData::CopyDataBase<dim>      &data_base) const
    {
      internal::Assembly::Scratch::StokesSystem<dim> &scratch = dynamic_cast<internal::Assembly::Scratch::StokesSystem<dim>& > (scratch_base);
      internal::Assembly::CopyData::StokesSystem<dim> &data = dynamic_cast<internal::Assembly::CopyData::StokesSystem<dim>& > (data_base);

      AssertThrow(!this->get_mesh_deformation_handler().get_boundary_indicators_requiring_stabilization().empty(),
                  ExcMessage("Applying surface stabilization, even though no boundary requires it."));


      if (this->get_parameters().include_melt_transport)
        {
          this->get_melt_handler().apply_free_surface_stabilization_with_melt (free_surface_theta,
                                                                               scratch.cell,
                                                                               scratch,
                                                                               data);
          return;
        }

      const Introspection<dim> &introspection = this->introspection();

      const typename DoFHandler<dim>::active_cell_iterator cell (&this->get_triangulation(),
                                                                 scratch.finite_element_values.get_cell()->level(),
                                                                 scratch.finite_element_values.get_cell()->index(),
                                                                 &this->get_dof_handler());

      const unsigned int n_face_q_points = scratch.face_finite_element_values.n_quadrature_points;
      const unsigned int stokes_dofs_per_cell = data.local_dof_indices.size();

      // Get the boundary indicators of those boundaries that require stabilization
      const std::set<types::boundary_id> tmp_boundary_indicators_requiring_stabilization = this->get_mesh_deformation_handler().get_boundary_indicators_requiring_stabilization();

      // only apply on mesh deformation faces that require stabilization
      if (cell->at_boundary() && cell->is_locally_owned())
        for (const unsigned int face_no : cell->face_indices())
          if (cell->face(face_no)->at_boundary())
            {
              const types::boundary_id boundary_indicator
                = cell->face(face_no)->boundary_id();

              if (tmp_boundary_indicators_requiring_stabilization.find(boundary_indicator)
                  == tmp_boundary_indicators_requiring_stabilization.end())
                continue;

              scratch.face_finite_element_values.reinit(cell, face_no);

              scratch.face_material_model_inputs.reinit  (scratch.face_finite_element_values,
                                                          cell,
                                                          this->introspection(),
                                                          this->get_solution());
              scratch.face_material_model_inputs.requested_properties = MaterialModel::MaterialProperties::density;

              this->get_material_model().evaluate(scratch.face_material_model_inputs, scratch.face_material_model_outputs);

              for (unsigned int q = 0; q < n_face_q_points; ++q)
                {
                  for (unsigned int i_stokes = 0; i_stokes < stokes_dofs_per_cell; ++i_stokes)
                    {
                      const unsigned int i = introspection.stokes_dof_info[i_stokes].local_dof_index;
                      scratch.phi_u[i_stokes] = scratch.face_finite_element_values[introspection.extractors.velocities].value(i, q);
                    }

                  const Tensor<1,dim>
                  gravity = this->get_gravity_model().gravity_vector(scratch.face_finite_element_values.quadrature_point(q));
                  const double g_norm = gravity.norm();

                  // construct the relevant vectors
                  const Tensor<1,dim> n_hat = scratch.face_finite_element_values.normal_vector(q);
                  const Tensor<1,dim> g_hat = (g_norm == 0.0 ? Tensor<1,dim>() : gravity/g_norm);

                  small_vector<double> phi_u_times_g_hat(stokes_dofs_per_cell);
                  small_vector<double> phi_u_times_n_hat(stokes_dofs_per_cell);
                  for (unsigned int i=0; i<stokes_dofs_per_cell; ++i)
                    {
                      phi_u_times_g_hat[i] = scratch.phi_u[i] * g_hat;
                      phi_u_times_n_hat[i] = scratch.phi_u[i] * n_hat;
                    }

                  const double pressure_perturbation = scratch.face_material_model_outputs.densities[q] *
                                                       this->get_timestep() *
                                                       free_surface_theta *
                                                       g_norm;

                  const double JxW = scratch.face_finite_element_values.JxW(q);

                  // see Kaus et al 2010 for details of the stabilization term
                  for (unsigned int i=0; i< stokes_dofs_per_cell; ++i)
                    for (unsigned int j=0; j< stokes_dofs_per_cell; ++j)
                      {
                        // The fictive stabilization stress is (phi_u[i].g)*(phi_u[j].n)
                        const double stress_value = -pressure_perturbation*
                                                    phi_u_times_g_hat[i] * phi_u_times_n_hat[j]
                                                    * JxW;

                        data.local_matrix(i,j) += stress_value;
                      }
                }
            }
    }
  }



  namespace MeshDeformation
  {
    template <int dim>
    bool
    Interface<dim>::needs_surface_stabilization () const
    {
      return false;
    }



    template <int dim>
    Tensor<1,dim>
    Interface<dim>::
    compute_initial_deformation_on_boundary(const types::boundary_id /*boundary_indicator*/,
                                            const Point<dim> &/*position*/) const
    {
      return Tensor<1,dim>();
    }



    template <int dim>
    void
    Interface<dim>::
    compute_initial_deformation_as_constraints(const Mapping<dim> &mapping,
                                               const DoFHandler<dim> &mesh_deformation_dof_handler,
                                               const types::boundary_id boundary_indicator,
                                               AffineConstraints<double> &constraints) const
    {
      Utilities::VectorFunctionFromVelocityFunctionObject<dim> vel
      (dim,
       [&] (const Point<dim> &x) -> Tensor<1,dim>
      {
        return this->compute_initial_deformation_on_boundary(boundary_indicator, x);
      });

      VectorTools::interpolate_boundary_values (mapping,
                                                mesh_deformation_dof_handler,
                                                boundary_indicator,
                                                vel,
                                                constraints);
    }


    template <int dim>
    void
    Interface<dim>::
    compute_velocity_constraints_on_boundary(const DoFHandler<dim> &/*mesh_deformation_dof_handler*/,
                                             AffineConstraints<double> &/*mesh_velocity_constraints*/,
                                             const std::set<types::boundary_id> &/*boundary_id*/) const
    {}



    template <int dim>
    double
    Interface<dim>::
    boundary_composition (const types::boundary_id /*boundary_indicator*/,
                          const Point<dim> &/*position*/,
                          const unsigned int /*compositional_field*/) const
    {
      //If the boundary_composition function is not implemented for a mesh deformation plugin,
      // return zero.
      return 0.0;
    }



    template <int dim>
    bool
    Interface<dim>::needs_implicit_coupling () const
    {
      return false;
    }



    template <int dim>
    bool
    Interface<dim>::update_after_solve ()
    {
      return true;
    }



    template <int dim>
    MeshDeformationHandler<dim>::MeshDeformationHandler (Simulator<dim> &simulator)
      : sim(simulator),  // reference to the simulator that owns the MeshDeformationHandler
        mesh_deformation_fe (FE_Q<dim>(sim.parameters.stokes_velocity_degree),dim),
        mesh_deformation_dof_handler (sim.triangulation),
        include_initial_topography(false),
        use_automatic_mapping_order(true),
        explicit_mapping_order(1),
        initial_deformation_substeps(1),
        computing_initial_deformation(false)
    {
    }



    template <int dim>
    MeshDeformationHandler<dim>::~MeshDeformationHandler ()
    {
      // Free the Simulator's mapping object, otherwise
      // when the MeshDeformationHandler gets destroyed,
      // the mapping's reference to the mesh displacement
      // vector will be invalid.
      sim.mapping.reset();
    }



    namespace
    {
      std::tuple
      <aspect::internal::Plugins::UnusablePluginList,
      aspect::internal::Plugins::UnusablePluginList,
      aspect::internal::Plugins::PluginList<Interface<2>>,
      aspect::internal::Plugins::PluginList<Interface<3>>> registered_plugins;
    }



    template <int dim>
    void
    MeshDeformationHandler<dim>::initialize ()
    {
      // For geometries with curved elements, higher-order mesh deformation
      // is required for accurate representation
      if (this->get_geometry_model().has_curved_elements())
        AssertThrow(this->get_parameters().stokes_velocity_degree > 1,
                    ExcMessage("For geometries with curved elements, the Stokes velocity polynomial degree "
                               "must be greater than 1 to ensure accurate mesh deformation."));

      // In case we prescribed initial topography, we should take this into
      // account. However, it is not included in the mesh displacements,
      // so we need to fetch it separately.
      if (!Plugins::plugin_type_matches<InitialTopographyModel::ZeroTopography<dim>>(this->get_initial_topography_model()))
        include_initial_topography = true;

      // If a surface needs to be stabilized, set up the assemblers.
      if (!this->get_mesh_deformation_handler().get_boundary_indicators_requiring_stabilization().empty())
        {
          this->get_signals().set_assemblers.connect(
            [&](const SimulatorAccess<dim> &sim_access,
                aspect::Assemblers::Manager<dim> &assemblers)
          {
            this->set_assemblers(sim_access, assemblers);
          });
        }
    }



    template <int dim>
    void MeshDeformationHandler<dim>::set_assemblers(const SimulatorAccess<dim> &,
                                                     aspect::Assemblers::Manager<dim> &assemblers) const
    {
      assemblers.stokes_system.push_back(
        std::make_unique<aspect::Assemblers::ApplyStabilization<dim>> (surface_theta));

      // Note that we do not want face_material_model_data, because we do not
      // connect to a face assembler. We instead connect to a normal assembler,
      // and compute our own material_model_inputs in apply_stabilization
      // (because we want to use the solution instead of the current_linearization_point
      // to compute the material properties).
      assemblers.stokes_system_assembler_on_boundary_face_properties.needed_update_flags |= (update_values  |
          update_gradients |
          update_quadrature_points |
          update_normal_vectors |
          update_JxW_values);
    }



    template <int dim>
    void
    MeshDeformationHandler<dim>::register_mesh_deformation (const std::string &name,
                                                            const std::string &description,
                                                            void (*declare_parameters_function) (ParameterHandler &),
                                                            std::unique_ptr<Interface<dim>> (*factory_function) ())
    {
      std::get<dim>(registered_plugins).register_plugin (name,
                                                         description,
                                                         declare_parameters_function,
                                                         factory_function);
    }



    template <int dim>
    void
    MeshDeformationHandler<dim>::update ()
    {
      AssertThrow(this->get_parameters().mesh_deformation_enabled, ExcInternalError());

      for (const auto &boundary_and_deformation_objects : mesh_deformation_objects)
        {
          for (const auto &model : boundary_and_deformation_objects.second)
            model->update();
        }
    }



    template <int dim>
    void MeshDeformationHandler<dim>::declare_parameters(ParameterHandler &prm)
    {
      prm.enter_subsection ("Mesh deformation");
      {
        const std::string pattern_of_names
          = std::get<dim>(registered_plugins).get_pattern_of_names ();

        prm.declare_entry ("Additional tangential mesh velocity boundary indicators", "",
                           Patterns::List (Patterns::Anything()),
                           "A comma separated list of names denoting those boundaries "
                           "where there the mesh is allowed to move tangential to the "
                           "boundary. All tangential mesh movements along "
                           "those boundaries that have tangential material velocity "
                           "boundary conditions are allowed by default, this parameters "
                           "allows to generate mesh movements along other boundaries that are "
                           "open, or have prescribed material velocities or tractions."
                           "\n\n"
                           "The names of the boundaries listed here can either be "
                           "numbers (in which case they correspond to the numerical "
                           "boundary indicators assigned by the geometry object), or they "
                           "can correspond to any of the symbolic names the geometry object "
                           "may have provided for each part of the boundary. You may want "
                           "to compare this with the documentation of the geometry model you "
                           "use in your model.");
        prm.declare_entry ("Mesh deformation boundary indicators", "",
                           Patterns::List (Patterns::Anything()),
                           "A comma separated list of names denoting those boundaries "
                           "where there the mesh is allowed to move according to the "
                           "specified mesh deformation objects. "
                           "\n\n"
                           "The names of the boundaries listed here can either be "
                           "numbers (in which case they correspond to the numerical "
                           "boundary indicators assigned by the geometry object), or they "
                           "can correspond to any of the symbolic names the geometry object "
                           "may have provided for each part of the boundary. You may want "
                           "to compare this with the documentation of the geometry model you "
                           "use in your model. "
                           "\n\n"
                           "The format is id1: object1 \\& object2, id2: object3 \\& object2, where "
                           "objects are one of " + std::get<dim>(registered_plugins).get_description_string());

        prm.declare_entry ("Mesh deformation mapping order", "auto",
                           Patterns::Anything(),
                           "Polynomial degree used by the MappingQEulerian object for mesh deformation. "
                           "Set to `auto` to choose a robust default. For geometries with curved elements, "
                           "the mapping order is the larger of 4 and the Stokes velocity polynomial degree. For geometries "
                           "without curved elements, the mapping order is 1. "
                           "Set this parameter to an integer >= 1 to explicitly enforce a mapping order. "
                           "In most cases, `auto` is recommended. Explicit values are mainly useful for "
                           "stability investigations or reproducibility studies.");

        prm.declare_entry ("Number of initial mesh deformation substeps", "1",
                           Patterns::Integer(1),
                           "Number of substeps over which the initial mesh deformation is applied. "
                           "The full initial deformation is split into this many equal steps. Applying "
                           "the deformation gradually avoids producing inverted cells for steep initial "
                           "topography but requires a linear solve in each step. The default value of 1 "
                           "applies the entire initial deformation in one step.");

        prm.enter_subsection ("Free surface");
        {
          prm.declare_entry("Free surface stabilization theta", "0.5",
                            Patterns::Double(0., 1.),
                            "Theta parameter described in \\cite{kaus:etal:2010}. "
                            "An unstabilized free surface can overshoot its "
                            "equilibrium position quite easily and generate "
                            "unphysical results.  One solution is to use a "
                            "quasi-implicit correction term to the forces near the "
                            "free surface.  This parameter describes how much "
                            "the free surface is stabilized with this term, "
                            "where zero is no stabilization, and one is fully "
                            "implicit.");
        }
        prm.leave_subsection ();
      }
      prm.leave_subsection ();

      std::get<dim>(registered_plugins).declare_parameters (prm);
    }



    template <int dim>
    void MeshDeformationHandler<dim>::parse_parameters(ParameterHandler &prm)
    {
      prm.enter_subsection ("Mesh deformation");
      {
        // Create the map of prescribed mesh movement boundary indicators
        // Each boundary indicator can carry a number of mesh deformation plugin names.
        const std::vector<std::string> x_mesh_deformation_boundary_indicators
          = Utilities::split_string_list(prm.get("Mesh deformation boundary indicators"),",");

        for (const auto &entry : x_mesh_deformation_boundary_indicators)
          {
            // each entry has the format (white space is optional):
            // <boundary_id> : <object_name & object_name, ...>
            const std::vector<std::string> split_parts = Utilities::split_string_list (entry, ':');
            AssertThrow (split_parts.size() == 2,
                         ExcMessage ("The format for mesh deformation indicators "
                                     "requires that each entry has the form `"
                                     "<id> : <value & value & ...>', but there does not "
                                     "appear to be a colon in the entry <"
                                     + entry
                                     + ">."));

            // Get the values, i.e. the mesh deformation plugin names
            const std::vector<std::string> object_names = Utilities::split_string_list(split_parts[1],"&");

            // Try to translate the id into a boundary_id.
            types::boundary_id boundary_id;
            try
              {
                boundary_id = this->get_geometry_model().translate_symbolic_boundary_name_to_id(split_parts[0]);
              }
            catch (const std::string &error)
              {
                AssertThrow (false, ExcMessage ("While parsing the entry <Mesh deformation/"
                                                "Mesh deformation boundary indicators>, there was an error. Specifically, "
                                                "the conversion function complained as follows:\n\n"
                                                + error));
              }

            // Store the boundary indicator. If the entry exists this does nothing.
            prescribed_mesh_deformation_boundary_indicators.insert(boundary_id);

            // If the mesh deformation boundary also has a tangential velocity boundary condition,
            // store it in the appropriate set.
            const auto &indicators = this->get_boundary_velocity_manager().get_tangential_boundary_velocity_indicators();
            if (indicators.find(boundary_id) != indicators.end())
              tangential_velocity_with_prescribed_mesh_deformation_boundary_indicators.insert(boundary_id);

            for (const auto &object_name : object_names)
              {
                // Make sure there are no duplicated entries. If this boundary is not
                // already in the map the first call to map[key] will create an empty entry.
                AssertThrow(std::find(mesh_deformation_object_names[boundary_id].begin(),
                                      mesh_deformation_object_names[boundary_id].end(), object_name)
                            == mesh_deformation_object_names[boundary_id].end(),
                            ExcMessage("The current mesh deformation object is listed twice for boundary indicator "
                                       + dealii::Utilities::int_to_string(boundary_id)));

                mesh_deformation_object_names[boundary_id].push_back(object_name);

                if (object_name == "free surface")
                  free_surface_boundary_indicators.insert(boundary_id);
              }
          }

        // Create the list of indicators for tangential velocity boundaries on which mesh deformation does not occur
        for (const auto &boundary_id : this->get_boundary_velocity_manager().get_tangential_boundary_velocity_indicators())
          {
            if (prescribed_mesh_deformation_boundary_indicators.find(boundary_id)
                == prescribed_mesh_deformation_boundary_indicators.end())
              tangential_velocity_without_prescribed_mesh_deformation_boundary_indicators.insert(boundary_id);
          }

        // Create the list of tangential mesh movement boundary indicators
        try
          {
            const std::vector<types::boundary_id> x_additional_tangential_mesh_boundary_indicators
              = this->get_geometry_model().translate_symbolic_boundary_names_to_ids(Utilities::split_string_list
                                                                                    (prm.get ("Additional tangential mesh velocity boundary indicators")));

            tangential_mesh_deformation_boundary_indicators.insert(x_additional_tangential_mesh_boundary_indicators.begin(),
                                                                   x_additional_tangential_mesh_boundary_indicators.end());
          }
        catch (const std::string &error)
          {
            AssertThrow (false, ExcMessage ("While parsing the entry <Mesh deformation/Additional tangential "
                                            "mesh velocity boundary indicators>, there was an error. Specifically, "
                                            "the conversion function complained as follows:\n\n"
                                            + error));
          }

        // Boundaries with tangential Stokes velocity boundary conditions are implicitly
        // treated as tangential mesh boundaries, but only if they do not have
        // assigned mesh deformation objects.
        for (const auto &boundary_id : this->get_boundary_velocity_manager().get_tangential_boundary_velocity_indicators())
          tangential_mesh_deformation_boundary_indicators.insert(boundary_id);

        // The tangential mesh boundaries can accidentally contain prescribed mesh
        // boundaries if they were in the list of tangential Stokes boundaries.
        // If so remove them.
        for (const auto &boundary_id : prescribed_mesh_deformation_boundary_indicators)
          tangential_mesh_deformation_boundary_indicators.erase(boundary_id);

        // All periodic boundaries are implicitly treated as tangential mesh deformation boundaries.
        using periodic_boundary_pair = std::pair<std::pair<types::boundary_id, types::boundary_id>, unsigned int>;
        for (const periodic_boundary_pair &p : this->get_geometry_model().get_periodic_boundary_pairs())
          {
            tangential_mesh_deformation_boundary_indicators.insert(p.first.first);
            tangential_mesh_deformation_boundary_indicators.insert(p.first.second);
          }

        // Create the list of zero mesh movement (fixed) boundary indicators, these are
        // all boundaries, which are not prescribed or tangential.
        zero_mesh_deformation_boundary_indicators = this->get_geometry_model().get_used_boundary_indicators();

        for (const auto &boundary_id : prescribed_mesh_deformation_boundary_indicators)
          zero_mesh_deformation_boundary_indicators.erase(boundary_id);

        for (const auto &boundary_id : tangential_mesh_deformation_boundary_indicators)
          zero_mesh_deformation_boundary_indicators.erase(boundary_id);

        prm.enter_subsection ("Free surface");
        {
          surface_theta = prm.get_double("Free surface stabilization theta");
        }
        prm.leave_subsection ();

        const std::string mapping_order = prm.get("Mesh deformation mapping order");
        if (mapping_order == "auto")
          {
            use_automatic_mapping_order = true;
            explicit_mapping_order = 1;
          }
        else
          {
            use_automatic_mapping_order = false;

            int parsed_mapping_order = -1;
            try
              {
                parsed_mapping_order = Utilities::string_to_int(mapping_order);
              }
            catch (const std::exception &)
              {
                AssertThrow(false,
                            ExcMessage("The entry <Mesh deformation/Mesh deformation mapping order> "
                                       "must be either `auto' or an integer >= 1, but is <"
                                       + mapping_order + ">."));
              }

            AssertThrow(parsed_mapping_order >= 1,
                        ExcMessage("The entry <Mesh deformation/Mesh deformation mapping order> "
                                   "must be either `auto' or an integer >= 1, but is <"
                                   + mapping_order + ">."));

            explicit_mapping_order = static_cast<unsigned int>(parsed_mapping_order);
          }

        initial_deformation_substeps = prm.get_integer("Number of initial mesh deformation substeps");
      }
      prm.leave_subsection ();

      // go through the list of object names, create objects and let them parse
      // their own parameters
      for (const auto &boundary_and_object_names : mesh_deformation_object_names)
        {
          for (const auto &object_name : boundary_and_object_names.second)
            {
              mesh_deformation_objects[boundary_and_object_names.first].push_back(
                std::unique_ptr<Interface<dim>> (std::get<dim>(registered_plugins)
                                                  .create_plugin (object_name,
                                                                  "Mesh deformation::Model names")));

              if (SimulatorAccess<dim> *sim = dynamic_cast<SimulatorAccess<dim>*>(mesh_deformation_objects[boundary_and_object_names.first].back().get()))
                sim->initialize_simulator (this->get_simulator());

              mesh_deformation_objects[boundary_and_object_names.first].back()->parse_parameters (prm);
              mesh_deformation_objects[boundary_and_object_names.first].back()->initialize ();
            }
        }

      // Go through the objects, and get the indicators for boundaries that need to be stabilized.
      for (const auto &boundary_and_deformation_objects : mesh_deformation_objects)
        {
          for (const auto &model : boundary_and_deformation_objects.second)
            if (model->needs_surface_stabilization() == true)
              boundary_indicators_requiring_stabilization.insert(boundary_and_deformation_objects.first);
        }
    }



    template <int dim>
    void MeshDeformationHandler<dim>::execute()
    {
      AssertThrow(this->get_parameters().mesh_deformation_enabled, ExcInternalError());

      this->get_computing_timer().enter_subsection("Mesh deformation");

      old_mesh_displacements = mesh_displacements;

      // Keep the mesh velocity of the previous time step for the BDF2 ALE
      // correction in interpolate_mesh_velocity().
      old_fs_mesh_velocity = fs_mesh_velocity;
      old_fs_mesh_velocity_is_valid = (fs_mesh_velocity_timestep != numbers::invalid_unsigned_int
                                       && fs_mesh_velocity_timestep + 1 == this->get_timestep_number());

      // Make the constraints for the elliptic problem.
      make_constraints();

      // Assemble and solve the vector Laplace problem which determines
      // the mesh displacements in the interior of the domain
      if (this->is_stokes_matrix_free())
        compute_mesh_displacements_gmg();
      else
        compute_mesh_displacements();

      fs_mesh_velocity_timestep = this->get_timestep_number();

      // Interpolate the mesh velocity into the same
      // finite element space as used in the Stokes solve, which
      // is needed for the ALE corrections.
      interpolate_mesh_velocity();

      // After changing the mesh we need to rebuild things
      sim.rebuild_stokes_matrix = sim.rebuild_stokes_preconditioner = true;

      this->get_computing_timer().leave_subsection("Mesh deformation");
    }



    template <int dim>
    void MeshDeformationHandler<dim>::repeat_execute()
    {
      AssertThrow(this->get_parameters().mesh_deformation_enabled, ExcInternalError());

      // Go back to the mesh at the start of the time step. execute()
      // stores the current displacements as the old ones, so it then
      // starts from the same mesh as the first execution in this time step.
      mesh_displacements = old_mesh_displacements;
      fs_mesh_velocity = old_fs_mesh_velocity;
      fs_mesh_velocity_timestep = (old_fs_mesh_velocity_is_valid
                                   ?
                                   this->get_timestep_number() - 1
                                   :
                                   numbers::invalid_unsigned_int);
      execute();
    }



    template <int dim>
    bool
    MeshDeformationHandler<dim>::needs_implicit_coupling () const
    {
      for (const auto &boundary_and_deformation_objects : mesh_deformation_objects)
        for (const auto &model : boundary_and_deformation_objects.second)
          if (model->needs_implicit_coupling())
            return true;
      return false;
    }



    template <int dim>
    bool
    MeshDeformationHandler<dim>::update_after_solve ()
    {
      bool converged = true;
      for (const auto &boundary_and_deformation_objects : mesh_deformation_objects)
        for (const auto &model : boundary_and_deformation_objects.second)
          {
            // Call every plugin, even after one has reported that it
            // has not converged.
            const bool model_converged = model->update_after_solve();
            converged = converged && model_converged;
          }
      return converged;
    }



    template <int dim>
    const Mapping<dim> &
    MeshDeformationHandler<dim>::get_level_mapping(const unsigned int level) const
    {
      return *level_mappings[level].get();
    }



    template <int dim>
    double
    MeshDeformationHandler<dim>::boundary_composition (const types::boundary_id boundary_indicator,
                                                       const Point<dim> &position,
                                                       const unsigned int compositional_field) const
    {
      double composition = 0.0;

      // Loop over all mesh deformation objects that are assigned to this
      // boundary indicator and sum their contributions
      for (const auto &deformation_object : mesh_deformation_objects.at(boundary_indicator))
        {
          composition += deformation_object->boundary_composition(boundary_indicator,
                                                                  position,
                                                                  compositional_field);
        }

      return composition;
    }

    template <int dim>
    void MeshDeformationHandler<dim>::make_constraints()
    {
      AssertThrow(this->get_parameters().mesh_deformation_enabled, ExcInternalError());

      // Now construct the mesh displacement constraints
      mesh_velocity_constraints.clear();
      mesh_velocity_constraints.reinit(mesh_deformation_dof_handler.locally_owned_dofs(),
                                       mesh_locally_relevant);
      // mesh_velocity_constraints can use the same hanging node
      // information that was used for mesh_vertex constraints.
      mesh_velocity_constraints.merge(mesh_vertex_constraints);

      // Let the geometry model join periodic boundaries, including any
      // rotation needed by curved geometries.
      this->get_geometry_model().make_periodicity_constraints(mesh_deformation_dof_handler,
                                                              mesh_velocity_constraints);

      // Zero out the displacement for the zero-velocity boundaries
      // if the boundary is not in the set of tangential mesh boundaries and not in the set of mesh deformation boundary indicators
      for (const auto &boundary_id : zero_mesh_deformation_boundary_indicators)
        {
          VectorTools::interpolate_boundary_values (this->get_mapping(),
                                                    mesh_deformation_dof_handler,
                                                    boundary_id,
                                                    Functions::ZeroFunction<dim>(dim),
                                                    mesh_velocity_constraints);
        }

      this->get_signals().pre_compute_no_normal_flux_constraints(sim.triangulation);

      // Make the no flux boundary constraints for all boundaries on which the mesh
      // is allowed to move tangential to that boundary. This is independent of any
      // constraints on the movement of material on these boundaries.
      // As these boundaries are not allowed to move normal to themselves, they
      // should remain aligned with the initial manifold. We can therefore use
      // the manifold to compute the normal vector.
      VectorTools::compute_no_normal_flux_constraints (mesh_deformation_dof_handler,
                                                       /* first_vector_component= */
                                                       0,
                                                       tangential_mesh_deformation_boundary_indicators,
                                                       mesh_velocity_constraints,
                                                       this->get_mapping(),
                                                       /* use_manifold_for_normal= */
                                                       true);

      this->get_signals().post_compute_no_normal_flux_constraints(sim.triangulation);

      // Ask all plugins to add their constraints.
      // For the moment add constraints from all plugins into one object, then
      // merge that object with the existing constraints (respecting the existing
      // constraints as more important).
#if DEAL_II_VERSION_GTE(9,7,0)
      AffineConstraints<double> plugin_constraints(mesh_deformation_dof_handler.locally_owned_dofs(),
                                                   mesh_vertex_constraints.get_local_lines());
#else
      AffineConstraints<double> plugin_constraints(mesh_vertex_constraints.get_local_lines());
#endif

      for (const auto &boundary_id : mesh_deformation_objects)
        {
          const std::set<types::boundary_id> boundary_id_set = { boundary_id.first };

          for (const auto &model : boundary_id.second)
            {
#if DEAL_II_VERSION_GTE(9,7,0)
              AffineConstraints<double> current_plugin_constraints(mesh_deformation_dof_handler.locally_owned_dofs(),
                                                                   mesh_vertex_constraints.get_local_lines());
#else
              AffineConstraints<double> current_plugin_constraints(mesh_vertex_constraints.get_local_lines());
#endif

              model->compute_velocity_constraints_on_boundary(mesh_deformation_dof_handler,
                                                              current_plugin_constraints,
                                                              boundary_id_set);
              const IndexSet local_lines = current_plugin_constraints.get_local_lines();
              for (dealii::IndexSet::size_type local_line : local_lines)
                {
                  if (current_plugin_constraints.is_constrained(local_line))
                    {
                      if (plugin_constraints.is_constrained(local_line) == false)
                        {
                          plugin_constraints.add_constraint(local_line,
                                                            {},
                                                            current_plugin_constraints.get_inhomogeneity(local_line));
                        }
                      else
                        {
                          // Add the inhomogeneity of the current plugin to the existing constraints
                          const double inhomogeneity = plugin_constraints.get_inhomogeneity(local_line);
                          plugin_constraints.set_inhomogeneity(local_line,
                                                               current_plugin_constraints.get_inhomogeneity(local_line) + inhomogeneity);
                        }
                    }
                }
            }
        }

      mesh_velocity_constraints.merge(plugin_constraints, AffineConstraints<double>::left_object_wins);
      mesh_velocity_constraints.close();
    }



    template <int dim>
    void MeshDeformationHandler<dim>::make_initial_constraints(const double initial_deformation_scale)
    {
      AssertThrow(this->get_parameters().mesh_deformation_enabled, ExcInternalError());

      // This might look incorrect at first glance, but it is okay to
      // overwrite the velocity constraints with our displacements
      // because this object is used for updating the displacement in
      // compute_mesh_displacements().
      mesh_velocity_constraints.clear();
      mesh_velocity_constraints.reinit(mesh_deformation_dof_handler.locally_owned_dofs(),
                                       mesh_locally_relevant);
      // mesh_velocity_constraints can use the same hanging node
      // information that was used for mesh_vertex constraints.
      mesh_velocity_constraints.merge(mesh_vertex_constraints);

      // Let the geometry model join periodic boundaries, including any
      // rotation needed by curved geometries.
      this->get_geometry_model().make_periodicity_constraints(mesh_deformation_dof_handler,
                                                              mesh_velocity_constraints);

      // Zero out the displacement for the fixed boundaries
      for (const types::boundary_id &boundary_id : zero_mesh_deformation_boundary_indicators)
        {
          VectorTools::interpolate_boundary_values (this->get_mapping(),
                                                    mesh_deformation_dof_handler,
                                                    boundary_id,
                                                    Functions::ZeroFunction<dim>(dim),
                                                    mesh_velocity_constraints);
        }

      // Make the no flux boundary constraints for all boundaries on which the mesh
      // is allowed to move tangential to that boundary. This is independent of any
      // constraints on the movement of material on these boundaries.
      // As these boundaries are not allowed to move normal to themselves, they
      // should remain aligned with the initial manifold. We can therefore use
      // the manifold to compute the normal vector.
      this->get_signals().pre_compute_no_normal_flux_constraints(sim.triangulation);
      VectorTools::compute_no_normal_flux_constraints (mesh_deformation_dof_handler,
                                                       /* first_vector_component= */
                                                       0,
                                                       tangential_mesh_deformation_boundary_indicators,
                                                       mesh_velocity_constraints,
                                                       this->get_mapping(),
                                                       /* use_manifold_for_normal= */
                                                       true);
      this->get_signals().post_compute_no_normal_flux_constraints(sim.triangulation);

      // Ask all plugins to add their constraints.
      // For the moment add constraints from all plugins into one matrix, then
      // merge that matrix with the existing constraints (respecting the existing
      // constraints as more important)
#if DEAL_II_VERSION_GTE(9,7,0)
      AffineConstraints<double> plugin_constraints(mesh_vertex_constraints.get_local_lines(),
                                                   mesh_vertex_constraints.get_local_lines());
#else
      AffineConstraints<double> plugin_constraints(mesh_vertex_constraints.get_local_lines());
#endif

      for (const auto &boundary_id_and_deformation_objects: mesh_deformation_objects)
        {
          for (const auto &deformation_object : boundary_id_and_deformation_objects.second)
            {
#if DEAL_II_VERSION_GTE(9,7,0)
              AffineConstraints<double> current_plugin_constraints(mesh_vertex_constraints.get_local_lines(),
                                                                   mesh_vertex_constraints.get_local_lines());
#else
              AffineConstraints<double> current_plugin_constraints(mesh_vertex_constraints.get_local_lines());
#endif

              deformation_object->compute_initial_deformation_as_constraints(
                this->get_mapping(),
                mesh_deformation_dof_handler,
                boundary_id_and_deformation_objects.first,
                current_plugin_constraints);

              const IndexSet local_lines = current_plugin_constraints.get_local_lines();
              for (dealii::IndexSet::size_type local_line : local_lines)
                {
                  if (current_plugin_constraints.is_constrained(local_line))
                    {
                      // Scale the plugin's initial deformation by the requested
                      // fraction so that the initial topography can be applied
                      // incrementally over a number of substeps (see
                      // MeshDeformationHandler::setup_dofs()).
                      const double inhomogeneity
                        = initial_deformation_scale * current_plugin_constraints.get_inhomogeneity(local_line);
                      if (plugin_constraints.is_constrained(local_line) == false)
                        {
                          plugin_constraints.add_constraint(local_line,
                                                            {},
                                                            inhomogeneity);
                        }
                      else
                        {
                          // Add the current plugin constraints to the existing inhomogeneity
                          plugin_constraints.set_inhomogeneity(local_line, inhomogeneity + plugin_constraints.get_inhomogeneity(local_line));
                        }
                    }
                }
            }
        }
      mesh_velocity_constraints.merge(plugin_constraints,
                                      AffineConstraints<double>::left_object_wins);
      mesh_velocity_constraints.close();
    }



    template <int dim>
    void MeshDeformationHandler<dim>::compute_mesh_displacements()
    {
      // This functions updates the mesh displacement of the whole
      // domain (stored in the vector mesh_displacements) based on
      // information on the boundary.
      //
      // Each step, we get the velocity specified on the free surface
      // boundary (stored in mesh_velocity_constraints) and solve for
      // the velocity in the interior by solving a vector Laplace
      // problem. This velocity is then used to update the
      // displacement vector.
      //
      // This is different in timestep 0. Here, the information on the
      // boundary is actually a displacement (given initial
      // topography), which is used to set the initial
      // displacement. The process in this function is otherwise
      // identical.

      const QGauss<dim> quadrature(mesh_deformation_fe.degree + 1);
      UpdateFlags update_flags = UpdateFlags(update_values | update_JxW_values | update_gradients);
      FEValues<dim> fe_values (this->get_mapping(), mesh_deformation_fe, quadrature, update_flags);

      const unsigned int dofs_per_cell = fe_values.dofs_per_cell,
                         dofs_per_face = this->get_fe().dofs_per_face,
                         n_q_points    = fe_values.n_quadrature_points;

      std::vector<types::global_dof_index> cell_dof_indices (dofs_per_cell);
      std::vector<unsigned int> face_dof_indices (dofs_per_face);
      Vector<double> cell_vector (dofs_per_cell);
      FullMatrix<double> cell_matrix (dofs_per_cell, dofs_per_cell);

      // We are just solving a Laplacian in each spatial direction, so
      // the degrees of freedom for different dimensions do not couple.
      Table<2,DoFTools::Coupling> coupling (dim, dim);
      coupling.fill(DoFTools::none);

      for (unsigned int c=0; c<dim; ++c)
        coupling[c][c] = DoFTools::always;

      LinearAlgebra::SparseMatrix mesh_matrix;
      LinearAlgebra::DynamicSparsityPattern dsp (mesh_locally_relevant);
      DoFTools::make_sparsity_pattern (mesh_deformation_dof_handler,
                                       coupling,
                                       dsp,
                                       mesh_velocity_constraints,
                                       false,
                                       Utilities::MPI::this_mpi_process(this->get_mpi_communicator()));

      SparsityTools::distribute_sparsity_pattern(dsp,
                                                 mesh_locally_owned,
                                                 this->get_mpi_communicator(),
                                                 mesh_locally_relevant);

      mesh_matrix.reinit (mesh_locally_owned,
                          dsp,
                          this->get_mpi_communicator());

      // carry out the solution
      FEValuesExtractors::Vector extract_vel(0);

      LinearAlgebra::Vector rhs, solution;
      rhs.reinit(mesh_locally_owned, this->get_mpi_communicator());
      solution.reinit(mesh_locally_owned, this->get_mpi_communicator());

      for (const auto &cell : mesh_deformation_dof_handler.active_cell_iterators())
        if (cell->is_locally_owned())
          {
            cell->get_dof_indices (cell_dof_indices);
            fe_values.reinit (cell);

            cell_vector = 0;
            cell_matrix = 0;
            for (unsigned int q=0; q<n_q_points; ++q)
              {
                const double JxW = fe_values.JxW(q);
                for (unsigned int i=0; i<dofs_per_cell; ++i)
                  {
                    for (unsigned int j=0; j<dofs_per_cell; ++j)
                      cell_matrix(i,j) += scalar_product( fe_values[extract_vel].gradient(i,q),
                                                          fe_values[extract_vel].gradient(j,q) ) *
                                          JxW;
                  }
              }

            mesh_velocity_constraints.distribute_local_to_global (cell_matrix, cell_vector,
                                                                  cell_dof_indices, mesh_matrix, rhs, false);
          }

      rhs.compress (VectorOperation::add);
      mesh_matrix.compress (VectorOperation::add);

      // TODO: think about keeping object between time steps
      LinearAlgebra::PreconditionAMG preconditioner_stiffness;
      LinearAlgebra::PreconditionAMG::AdditionalData Amg_data;

#ifndef ASPECT_USE_TPETRA
#if !DEAL_II_VERSION_GTE(9,7,0)
      std::vector<std::vector<bool>> constant_modes;
      DoFTools::extract_constant_modes (mesh_deformation_dof_handler,
                                        ComponentMask(dim, true),
                                        constant_modes);
      Amg_data.constant_modes = constant_modes;
#else
      Amg_data.constant_modes = DoFTools::extract_constant_modes (mesh_deformation_dof_handler,
                                                                  ComponentMask(dim, true));
#endif
      Amg_data.higher_order_elements = this->get_parameters().stokes_velocity_degree > 1 ? true : false;
#else
#if DEAL_II_VERSION_GTE(9,9,0)
      Amg_data.constant_modes = DoFTools::extract_constant_modes (mesh_deformation_dof_handler,
                                                                  ComponentMask(dim, true));
#endif
#endif
      Amg_data.elliptic = true;
      Amg_data.smoother_sweeps = 2;
      Amg_data.aggregation_threshold = 0.02;
      preconditioner_stiffness.initialize(mesh_matrix, Amg_data);

      // we solve with higher accuracy in the initial timestep:
      const double tolerance
        = this->get_parameters().linear_stokes_solver_tolerance
          * (computing_initial_deformation ? 1e-5 : 1.0);

      SolverControl solver_control(5*rhs.size(), tolerance * rhs.l2_norm());
      SolverCG<LinearAlgebra::Vector> cg(solver_control);

      try
        {
          this->get_pcout() << "   Solving mesh displacement system... " << std::flush;
          cg.solve (mesh_matrix, solution, rhs, preconditioner_stiffness);
          this->get_pcout() << solver_control.last_step() <<" iterations."<< std::endl;
        }
      catch (const std::exception &exc)
        {
          // if the solver fails, report the error from processor 0 with some additional
          // information about its location, and throw a quiet exception on all other
          // processors
          Utilities::throw_linear_solver_failure_exception("iterative mesh displacement solver",
                                                           "MeshDeformationHandler::compute_mesh_displacements()",
                                                           std::vector<SolverControl> {solver_control},
                                                           exc,
                                                           this->get_mpi_communicator());
        }

      mesh_velocity_constraints.distribute (solution);

      // Update the mesh velocity vector
      fs_mesh_velocity = solution;

      // Update the mesh displacement vector
      if (!computing_initial_deformation)
        {
          // during the simulation, we add dt*solution
          LinearAlgebra::Vector distributed_mesh_displacements(mesh_locally_owned, this->get_mpi_communicator());
          distributed_mesh_displacements = mesh_displacements;
          distributed_mesh_displacements.add(this->get_timestep(), solution);
          mesh_displacements = distributed_mesh_displacements;
        }
      else
        {
          // In the initial step we apply 100% of the initial displacement
          mesh_displacements = solution;
        }

      check_mesh_deformation ();
    }



    template <int dim>
    void MeshDeformationHandler<dim>::check_mesh_deformation ()
    {
      // The deformed mesh is represented by the simulator's mapping, which
      // holds the (just updated) mesh_displacements vector. Evaluate the
      // Jacobian determinant of that mapping on every active cell to make sure
      // the deformation has not turned any cell inside out. A negative cell
      // measure makes the mapping ill-defined and silently corrupts the
      // solution, so we abort with an explanatory message instead.
      //
      // This typically happens when the prescribed initial topography or mesh
      // motion varies by more than the size of a cell over a single cell, e.g.
      // a step-like (discontinuous) initial topography on a coarse mesh.

      const QGauss<dim> quadrature(4);
      const UpdateFlags update_flags = UpdateFlags(update_jacobians);
      FEValues<dim> fe_values (this->get_mapping(), mesh_deformation_fe, quadrature, update_flags);

      // The Jacobian determinant of the deformed mapping is the (signed)
      // measure of the cell at each quadrature point. A negative value
      // indicates that the cell has been turned inside out by the
      // deformation.
      double min_cell_measure = std::numeric_limits<double>::max();

      for (const auto &cell : mesh_deformation_dof_handler.active_cell_iterators())
        if (cell->is_locally_owned())
          {
            fe_values.reinit (cell);
            for (unsigned int q=0; q<fe_values.n_quadrature_points; ++q)
              min_cell_measure = std::min (min_cell_measure,
                                           fe_values.jacobian (q).determinant ());
          }

      const double global_min_cell_measure
        = Utilities::MPI::min (min_cell_measure, this->get_mpi_communicator());

      if (global_min_cell_measure < 0.)
        {
          const std::string error_message
            = "The mesh deformation produced a cell with a negative Jacobian "
              "determinant (minimum cell measure: " +
              std::to_string (global_min_cell_measure) +
              "). In other words, the deformed mesh contains inverted cells, "
              "which makes the mapping ill-defined and the computed solution "
              "unphysical. This usually happens when the initial topography or "
              "the prescribed mesh motion changes by more than the size of a "
              "cell within a single cell, for example a discontinuous "
              "(step-like) initial topography on a coarse mesh. Please refine "
              "the mesh in regions with steep topography, or use a smoother "
              "initial topography, so that the topography does not vary by "
              "more than the cell size within a single cell.";
          AssertThrow (false, ExcMessage (error_message));
        }
    }



    template <int dim>
    void MeshDeformationHandler<dim>::compute_mesh_displacements_gmg()
    {
      // We use the same polynomial degree for the mesh deformation as for the
      // Stokes velocity. This ensures that we have consistent accuracy between
      // the two physics solvers.
      switch (this->get_parameters().stokes_velocity_degree)
        {
          case 1:
            compute_mesh_displacements_gmg_for_degree<1>();
            break;
          case 2:
            compute_mesh_displacements_gmg_for_degree<2>();
            break;
          case 3:
            compute_mesh_displacements_gmg_for_degree<3>();
            break;
          default:
            AssertThrow(false, ExcMessage("Unsupported polynomial degree (determined from Stokes velocity degree)!"));
        }
    }



    template <int dim>
    template <unsigned int mesh_deformation_fe_degree>
    void MeshDeformationHandler<dim>::compute_mesh_displacements_gmg_for_degree()
    {

      // Same as compute_mesh_displacements, but using matrix-free GMG
      // instead of matrix-based AMG.

      // Mesh deformation GMG is only used when the Stokes solver is also GMG:
      // local smoothing needs the triangulation constructed with
      // limit_level_difference_at_vertices and construct_multigrid_hierarchy,
      // which that solver already requests.

      // To be efficient, the operations performed in the matrix-free implementation require
      // knowledge of loop lengths at compile time, which are given by the degree of the finite element.

      using SystemOperatorType = dealii::MatrixFreeOperators::
                                 LaplaceOperator<dim, mesh_deformation_fe_degree, mesh_deformation_fe_degree + 1, dim>;

      SystemOperatorType laplace_operator;

      typename MatrixFree<dim, double>::AdditionalData additional_data;
      additional_data.tasks_parallel_scheme =
        MatrixFree<dim, double>::AdditionalData::none;
      const UpdateFlags update_flags(update_values | update_JxW_values | update_gradients);
      additional_data.mapping_update_flags = update_flags;
      std::shared_ptr<MatrixFree<dim, double>> system_mf_storage
        = std::make_shared<MatrixFree<dim, double>>();
      system_mf_storage->reinit(this->get_mapping(),
                                mesh_deformation_dof_handler,
                                mesh_velocity_constraints,
                                QGauss<1>(mesh_deformation_fe_degree + 1),
                                additional_data);
      laplace_operator.initialize(system_mf_storage);

      // correct rhs:
      // In a matrix-free method, since the LaplaceOperator class represents
      // the matrix-vector product of a homogeneous operator (the left-hand
      // side of the last formula). It does not matter whether the AffineConstraints
      // object passed to the MatrixFree::reinit() contains inhomogeneous constraints or not,
      // the MatrixFree::cell_loop() call will only resolve the homogeneous
      // part of the constraints as long as it represents a linear operator.

      // What this function does is to move the inhomogeneous constraints to the
      // right-hand side of the system by computing the residual of the system
      // and subtracting it from the right-hand side: r = b - A*u0,
      // where u0 is the initial guess and stored the degrees of freedom constrained by
      // Inhomogeneous Dirichlet boundary conditions, and r is rhs.
      // Then we have a new system Ax = r, and the solution is u = u0 + x.
      // More details can be found in deal.II tutorial step-37 Section Possibilities for extensions.
      dealii::LinearAlgebra::distributed::Vector<double> u0, rhs, solution;
      laplace_operator.initialize_dof_vector(u0);
      laplace_operator.initialize_dof_vector(rhs);
      laplace_operator.initialize_dof_vector(solution);
      u0 = 0.;
      mesh_velocity_constraints.distribute(u0);
      u0.update_ghost_values();

      rhs = 0.;

      FEEvaluation<dim, mesh_deformation_fe_degree, mesh_deformation_fe_degree + 1, dim, double> mesh_deformation(*laplace_operator.get_matrix_free());
      for (unsigned int cell = 0;
           cell < laplace_operator.get_matrix_free()->n_cell_batches();
           ++cell)
        {
          mesh_deformation.reinit(cell);
          mesh_deformation.read_dof_values_plain(u0);
          mesh_deformation.evaluate(EvaluationFlags::gradients);
          for (unsigned int q = 0; q < mesh_deformation.n_q_points; ++q)
            {
              mesh_deformation.submit_gradient(-1.0 * mesh_deformation.get_gradient(q), q);
            }
          mesh_deformation.integrate(EvaluationFlags::gradients);
          mesh_deformation.distribute_local_to_global(rhs);
        }
      rhs.compress(VectorOperation::add);

      mesh_velocity_constraints.set_zero(solution);

      if (this->get_parameters().stokes_gmg_type ==
          Parameters<dim>::StokesGMGType::global_coarsening)
        solve_mesh_deformation_global_coarsening<mesh_deformation_fe_degree>(laplace_operator,
                                                                             rhs,
                                                                             solution);
      else
        solve_mesh_deformation_local_smoothing<mesh_deformation_fe_degree>(laplace_operator,
                                                                           rhs,
                                                                           solution);

      mesh_velocity_constraints.distribute(solution);
      solution.update_ghost_values();

      // copy solution:
      LinearAlgebra::Vector solution_tmp;
      solution_tmp.reinit(mesh_locally_owned, this->get_mpi_communicator());
      internal::ChangeVectorTypes::copy(solution_tmp, solution);

      // Update the mesh velocity vector
      fs_mesh_velocity = solution_tmp;

      // Update the mesh displacement vector
      if (!computing_initial_deformation)
        {
          // during the simulation, we add dt*solution
          LinearAlgebra::Vector distributed_mesh_displacements(mesh_locally_owned, this->get_mpi_communicator());
          distributed_mesh_displacements = mesh_displacements;
          distributed_mesh_displacements.add(this->get_timestep(), solution_tmp);
          mesh_displacements = distributed_mesh_displacements;
        }
      else
        {
          // In the initial step we apply 100% of the initial displacement
          mesh_displacements = solution_tmp;
        }

      if (this->get_parameters().stokes_gmg_type ==
          Parameters<dim>::StokesGMGType::global_coarsening)
        update_global_coarsening_multigrid();
      else
        update_local_smoothing_multigrid();
      check_mesh_deformation ();
    }



    template <int dim>
    template <unsigned int mesh_deformation_fe_degree,
              typename SystemOperatorType>
    void
    MeshDeformationHandler<dim>::solve_mesh_deformation_local_smoothing(
      const SystemOperatorType &laplace_operator,
      const dealii::LinearAlgebra::distributed::Vector<double> &rhs,
      dealii::LinearAlgebra::distributed::Vector<double> &solution)
    {
      local_smoothing_mg_constrained_dofs.clear();
      local_smoothing_mg_constrained_dofs.initialize(mesh_deformation_dof_handler);
      local_smoothing_mg_constrained_dofs.make_zero_boundary_constraints(
        mesh_deformation_dof_handler,
        get_dirichlet_mesh_deformation_boundary_ids());

      using LevelOperatorType = dealii::MatrixFreeOperators::
                                LaplaceOperator<dim,
                                mesh_deformation_fe_degree,
                                mesh_deformation_fe_degree + 1,
                                dim>;

      MGLevelObject<LevelOperatorType> mg_matrices;

      const UpdateFlags update_flags(update_values | update_JxW_values | update_gradients);

      // setup GMG, following deal.II step-37:
      const unsigned int n_levels = this->get_triangulation().n_global_levels();

      mg_matrices.resize(0, n_levels-1);

      for (unsigned int level = 0; level < n_levels; ++level)
        {
#if DEAL_II_VERSION_GTE(9,7,0)
          const IndexSet relevant_dofs = DoFTools::extract_locally_relevant_level_dofs(mesh_deformation_dof_handler,
                                                                                       level);
#else
          IndexSet relevant_dofs;
          DoFTools::extract_locally_relevant_level_dofs(mesh_deformation_dof_handler,
                                                        level,
                                                        relevant_dofs);
#endif


          AffineConstraints<double> level_constraints;
          level_constraints.reinit(mesh_deformation_dof_handler.locally_owned_mg_dofs(level),
                                   relevant_dofs);
          for (const auto index : local_smoothing_mg_constrained_dofs.get_boundary_indices(level))
            level_constraints.constrain_dof_to_zero(index);
          level_constraints.close();

          const Mapping<dim> &mapping = get_level_mapping(level);

          if (!tangential_mesh_deformation_boundary_indicators.empty())
            {
              AffineConstraints<double> user_level_constraints;
              user_level_constraints.reinit(mesh_deformation_dof_handler.locally_owned_mg_dofs(level),
                                            relevant_dofs);
              const IndexSet &refinement_edge_indices =
                local_smoothing_mg_constrained_dofs.get_refinement_edge_indices(level);
              VectorTools::compute_no_normal_flux_constraints_on_level(
                mesh_deformation_dof_handler,
                0,
                tangential_mesh_deformation_boundary_indicators,
                user_level_constraints,
                mapping,
                refinement_edge_indices,
                level,
                /* use_manifold_for_normal= */
                true);

              user_level_constraints.close();
              local_smoothing_mg_constrained_dofs.add_user_constraints(level,
                                                                       user_level_constraints);

              // let Dirichlet values win over no normal flux:
              level_constraints.merge(user_level_constraints, AffineConstraints<double>::left_object_wins);
              level_constraints.close();
            }

          typename MatrixFree<dim, double>::AdditionalData additional_data;
          additional_data.tasks_parallel_scheme =
            MatrixFree<dim, double>::AdditionalData::none;
          additional_data.mapping_update_flags = update_flags;
          additional_data.mg_level = level;
          std::shared_ptr<MatrixFree<dim, double>> mg_mf_storage_level
            = std::make_shared<MatrixFree<dim, double>>();

          mg_mf_storage_level->reinit(mapping,
                                      mesh_deformation_dof_handler,
                                      level_constraints,
                                      QGauss<1>(mesh_deformation_fe_degree + 1),
                                      additional_data);
          mg_matrices[level].clear();
          mg_matrices[level].initialize(mg_mf_storage_level,
                                        local_smoothing_mg_constrained_dofs,
                                        level);
        }

      // Rebuild the persistent transfer after adding the level-specific
      // tangential/no-normal-flux constraints. The same transfer is used for
      // the solve and for updating the level displacement vectors.
      Assert(local_smoothing_mg_transfer != nullptr, ExcInternalError());
      local_smoothing_mg_transfer->clear();
      local_smoothing_mg_transfer->initialize_constraints(local_smoothing_mg_constrained_dofs);
      local_smoothing_mg_transfer->build(mesh_deformation_dof_handler);

      using SmootherType =
        PreconditionChebyshev<LevelOperatorType, dealii::LinearAlgebra::distributed::Vector<double>>;

      mg::SmootherRelaxation<SmootherType, dealii::LinearAlgebra::distributed::Vector<double>> mg_smoother;

      MGLevelObject<typename SmootherType::AdditionalData> smoother_data;
      smoother_data.resize(0, n_levels - 1);

      // Smoother: Chebyshev, degree 5. We use a relatively high degree here (5),
      // since matrix-vector products are comparably cheap. We choose to smooth out
      // a range of [1.2lambda_max/15,1.2lambda_max] in the smoother where lambda_max
      // is an estimate of the largest eigenvalue (the factor 1.2 is applied inside
      // PreconditionChebyshev). In order to compute that eigenvalue,
      // the Chebyshev initialization performs a few steps of a CG algorithm without preconditioner.
      // Since the highest eigenvalue is usually the easiest one to find
      // and a rough estimate is enough, we choose 10 iterations.
      for (unsigned int level = 0; level < n_levels;
           ++level)
        {
          if (level > 0)
            {
              smoother_data[level].smoothing_range = 15.;
              smoother_data[level].degree = 5;
              smoother_data[level].eig_cg_n_iterations = 10;
            }
          else
            {
              // On level zero, we initialize the smoother differently
              // because we want to use the Chebyshev iteration as a solver.
              smoother_data[0].smoothing_range = 1e-3;
              smoother_data[0].degree = numbers::invalid_unsigned_int;
              smoother_data[0].eig_cg_n_iterations = 50;
            }
          mg_matrices[level].compute_diagonal();
          smoother_data[level].preconditioner =
            mg_matrices[level].get_matrix_diagonal_inverse();
        }
      mg_smoother.initialize(mg_matrices, smoother_data);
      MGCoarseGridApplySmoother<dealii::LinearAlgebra::distributed::Vector<double>> mg_coarse;
      mg_coarse.initialize(mg_smoother);

      // set up the interface matrices
      mg::Matrix<dealii::LinearAlgebra::distributed::Vector<double>> mg_matrix(mg_matrices);
      MGLevelObject<MatrixFreeOperators::MGInterfaceOperator<LevelOperatorType>> mg_interface_matrices;
      mg_interface_matrices.resize(0, n_levels - 1);
      for (unsigned int level = 0; level < n_levels;
           ++level)
        mg_interface_matrices[level].initialize(mg_matrices[level]);
      mg::Matrix<dealii::LinearAlgebra::distributed::Vector<double>> mg_interface(mg_interface_matrices);
      Multigrid<dealii::LinearAlgebra::distributed::Vector<double>> mg(mg_matrix, mg_coarse, *local_smoothing_mg_transfer, mg_smoother, mg_smoother);
      mg.set_edge_matrices(mg_interface, mg_interface);
      PreconditionMG<dim,
                     dealii::LinearAlgebra::distributed::Vector<double>,
                     MGTransferType<dim, double>>
                     preconditioner(mesh_deformation_dof_handler, mg, *local_smoothing_mg_transfer);


      // we solve with higher accuracy in the initial timestep:
      const double tolerance
        = this->get_parameters().linear_stokes_solver_tolerance
          * (computing_initial_deformation ? 1e-5 : 1.0);

      SolverControl solver_control_mf(5 * rhs.size(),
                                      tolerance * rhs.l2_norm());
      SolverCG<dealii::LinearAlgebra::distributed::Vector<double>> cg(solver_control_mf);

      try
        {
          this->get_pcout() << "   Solving mesh displacement system... " << std::flush;
          cg.solve(laplace_operator, solution, rhs, preconditioner);
          this->get_pcout() << solver_control_mf.last_step() <<" iterations."<< std::endl;
        }
      catch (const std::exception &exc)
        {
          // if the solver fails, report the error from processor 0 with some additional
          // information about its location, and throw a quiet exception on all other
          // processors
          Utilities::throw_linear_solver_failure_exception("iterative mesh displacement solver",
                                                           "MeshDeformationHandler::solve_mesh_deformation_local_smoothing()",
                                                           std::vector<SolverControl> {solver_control_mf},
                                                           exc,
                                                           this->get_mpi_communicator());
        }
    }



    template <int dim>
    template <unsigned int mesh_deformation_fe_degree,
              typename SystemOperatorType>
    void
    MeshDeformationHandler<dim>::solve_mesh_deformation_global_coarsening(
      const SystemOperatorType &laplace_operator,
      const dealii::LinearAlgebra::distributed::Vector<double> &rhs,
      dealii::LinearAlgebra::distributed::Vector<double> &solution)
    {
      using LevelOperatorType = dealii::MatrixFreeOperators::
                                LaplaceOperator<dim,
                                mesh_deformation_fe_degree,
                                mesh_deformation_fe_degree + 1,
                                dim>;

      const unsigned int min_level = global_coarsening_dof_handlers.min_level();
      const unsigned int max_level = global_coarsening_dof_handlers.max_level();

      MGLevelObject<LevelOperatorType> mg_matrices(min_level, max_level);

      const UpdateFlags update_flags(update_values | update_JxW_values | update_gradients);

      for (unsigned int level = min_level; level <= max_level; ++level)
        {
          const auto &dof_handler = global_coarsening_dof_handlers[level];
          AffineConstraints<double> level_constraints;
          level_constraints.reinit(dof_handler.locally_owned_dofs(),
                                   global_coarsening_constraints[level].get_local_lines());
          level_constraints.merge(global_coarsening_constraints[level]);

          if (!tangential_mesh_deformation_boundary_indicators.empty())
            VectorTools::compute_no_normal_flux_constraints(
              dof_handler,
              /* first_vector_component= */
              0,
              tangential_mesh_deformation_boundary_indicators,
              level_constraints,
              get_level_mapping(level),
              /* use_manifold_for_normal= */
              true);

          level_constraints.close();

          typename MatrixFree<dim, double>::AdditionalData additional_data;
          additional_data.tasks_parallel_scheme =
            MatrixFree<dim, double>::AdditionalData::none;
          additional_data.mapping_update_flags = update_flags;

          std::shared_ptr<MatrixFree<dim, double>> matrix_free =
            std::make_shared<MatrixFree<dim, double>>();
          matrix_free->reinit(get_level_mapping(level),
                              dof_handler,
                              level_constraints,
                              QGauss<1>(mesh_deformation_fe_degree + 1),
                              additional_data);
          mg_matrices[level].initialize(matrix_free);
        }

      Assert(global_coarsening_mg_transfer != nullptr, ExcInternalError());

      using SmootherType =
        PreconditionChebyshev<LevelOperatorType,
        dealii::LinearAlgebra::distributed::Vector<double>>;

      mg::SmootherRelaxation<SmootherType,
      dealii::LinearAlgebra::distributed::Vector<double>> mg_smoother;

      MGLevelObject<typename SmootherType::AdditionalData> smoother_data(min_level,
                                                                         max_level);

      for (unsigned int level = min_level; level <= max_level; ++level)
        {
          if (level > min_level)
            {
              smoother_data[level].smoothing_range = 15.;
              smoother_data[level].degree = 5;
              smoother_data[level].eig_cg_n_iterations = 10;
            }
          else
            {
              smoother_data[level].smoothing_range = 1e-3;
              smoother_data[level].degree = numbers::invalid_unsigned_int;
              smoother_data[level].eig_cg_n_iterations = 50;
            }
          mg_matrices[level].compute_diagonal();
          smoother_data[level].preconditioner =
            mg_matrices[level].get_matrix_diagonal_inverse();
        }

      mg_smoother.initialize(mg_matrices, smoother_data);
      MGCoarseGridApplySmoother<dealii::LinearAlgebra::distributed::Vector<double>> mg_coarse;
      mg_coarse.initialize(mg_smoother);

      mg::Matrix<dealii::LinearAlgebra::distributed::Vector<double>> mg_matrix(mg_matrices);
      Multigrid<dealii::LinearAlgebra::distributed::Vector<double>> mg(
        mg_matrix,
        mg_coarse,
        *global_coarsening_mg_transfer,
        mg_smoother,
        mg_smoother);

      PreconditionMG<dim,
                     dealii::LinearAlgebra::distributed::Vector<double>,
                     GCMGTransferType<dim, double>>
                     preconditioner(global_coarsening_dof_handlers[max_level],
                                    mg,
                                    *global_coarsening_mg_transfer);

      // we solve with higher accuracy in the initial timestep:
      const double tolerance
        = this->get_parameters().linear_stokes_solver_tolerance
          * (computing_initial_deformation ? 1e-5 : 1.0);

      SolverControl solver_control_mf(5 * rhs.size(),
                                      tolerance * rhs.l2_norm());
      SolverCG<dealii::LinearAlgebra::distributed::Vector<double>> cg(solver_control_mf);

      try
        {
          this->get_pcout() << "   Solving mesh displacement system... " << std::flush;
          cg.solve(laplace_operator, solution, rhs, preconditioner);
          this->get_pcout() << solver_control_mf.last_step() <<" iterations."<< std::endl;
        }
      catch (const std::exception &exc)
        {
          Utilities::throw_linear_solver_failure_exception("iterative mesh displacement solver",
                                                           "MeshDeformationHandler::solve_mesh_deformation_global_coarsening()",
                                                           std::vector<SolverControl> {solver_control_mf},
                                                           exc,
                                                           this->get_mpi_communicator());
        }
    }



    template <int dim>
    void MeshDeformationHandler<dim>::set_initial_topography()
    {
      LinearAlgebra::Vector distributed_initial_topography;
      distributed_initial_topography.reinit(mesh_locally_owned, this->get_mpi_communicator());

      if (!include_initial_topography)
        distributed_initial_topography = 0.;
      else
        {
          const std::vector<Point<dim>> support_points
            = mesh_deformation_fe.base_element(0).get_unit_support_points();

          const Quadrature<dim> quad(support_points);
          const UpdateFlags update_flags = UpdateFlags(update_quadrature_points);
          FEValues<dim> fs_fe_values (this->get_mapping(), mesh_deformation_fe, quad, update_flags);

          const unsigned int n_q_points = fs_fe_values.n_quadrature_points,
                             dofs_per_cell = fs_fe_values.dofs_per_cell;

          std::vector<types::global_dof_index> cell_dof_indices (dofs_per_cell);

          for (const auto &cell : mesh_deformation_dof_handler.active_cell_iterators())
            if (cell->is_locally_owned())
              {
                cell->get_dof_indices (cell_dof_indices);

                fs_fe_values.reinit (cell);
                for (unsigned int j=0; j<n_q_points; ++j)
                  {
                    Point<dim-1> surface_point;
                    std::array<double, dim> natural_coord = this->get_geometry_model().cartesian_to_natural_coordinates(fs_fe_values.quadrature_point(j));
                    if (Plugins::plugin_type_matches<const GeometryModel::Box<dim>> (this->get_geometry_model()))
                      {
                        for (unsigned int d=0; d<dim-1; ++d)
                          surface_point[d] = natural_coord[d];
                      }
                    else
                      {
                        for (unsigned int d=1; d<dim; ++d)
                          surface_point[d-1] = natural_coord[d];
                      }
                    // Get the topography at this point.
                    const double topo = this->get_initial_topography_model().value(surface_point);


                    // TODO adapt to radial topography
                    const unsigned int support_point_index
                      = mesh_deformation_fe.component_to_system_index(dim-1,/*dof index within component=*/ j);
                    distributed_initial_topography[cell_dof_indices[support_point_index]] = topo;
                  }
              }
        }

      distributed_initial_topography.compress(VectorOperation::insert);
      initial_topography = distributed_initial_topography;
    }


    template <int dim>
    void MeshDeformationHandler<dim>::interpolate_mesh_velocity()
    {
      // Interpolate the mesh vertex velocity onto the Stokes velocity system for use in ALE corrections
      LinearAlgebra::BlockVector distributed_mesh_velocity;
      distributed_mesh_velocity.reinit(this->introspection().index_sets.system_partitioning, this->get_mpi_communicator());

      const std::vector<Point<dim>> support_points
        = this->get_fe().base_element(this->introspection().component_indices.velocities[0]).get_unit_support_points();

      const Quadrature<dim> quad(support_points);
      const UpdateFlags update_flags = UpdateFlags(update_values | update_JxW_values);
      FEValues<dim> fs_fe_values (this->get_mapping(), mesh_deformation_fe, quad, update_flags);
      FEValues<dim> fe_values (this->get_mapping(), this->get_fe(), quad, update_flags);
      const unsigned int n_q_points = fe_values.n_quadrature_points,
                         dofs_per_cell = fe_values.dofs_per_cell;

      std::vector<types::global_dof_index> cell_dof_indices (dofs_per_cell);
      FEValuesExtractors::Vector extract_vel(0);
      std::vector<Tensor<1,dim>> velocity_values(n_q_points);
      std::vector<Tensor<1,dim>> old_velocity_values(n_q_points);

      // The advection equations are discretized in time with BDF2 after the
      // first time step. The time derivative of a field at the mesh nodes is
      // then the derivative along the parabola through the node positions at
      // the last three times, and the ALE correction has to use the velocity
      // of the nodes along this path at the end of the time step:
      //   w = (1+2 omega)/(1+omega) v_n - omega/(1+omega) v_{n-1},
      // with omega = dt/dt_old, and v_n, v_{n-1} the mesh velocities (the
      // displacement over the time step divided by its length) in the
      // current and the previous time step. Using v_n instead makes the
      // time discretization first order accurate when the mesh velocity
      // changes with time.
      const bool use_bdf2_correction = old_fs_mesh_velocity_is_valid
                                       && this->get_timestep_number() > 1
                                       && this->get_old_timestep() > 0.0;
      const double omega = (use_bdf2_correction ? this->get_timestep() / this->get_old_timestep() : 0.0);
      const double current_weight = (1. + 2.*omega) / (1. + omega);
      const double old_weight = -omega / (1. + omega);

      typename DoFHandler<dim>::active_cell_iterator
      fscell = mesh_deformation_dof_handler.begin_active();

      for (const auto &cell : this->get_dof_handler().active_cell_iterators())
        {
          if (cell->is_locally_owned())
            {
              cell->get_dof_indices (cell_dof_indices);

              fe_values.reinit (cell);
              fs_fe_values.reinit (fscell);
              fs_fe_values[extract_vel].get_function_values(fs_mesh_velocity, velocity_values);
              if (use_bdf2_correction)
                {
                  fs_fe_values[extract_vel].get_function_values(old_fs_mesh_velocity, old_velocity_values);
                  for (unsigned int j=0; j<n_q_points; ++j)
                    velocity_values[j] = current_weight * velocity_values[j] + old_weight * old_velocity_values[j];
                }
              for (unsigned int j=0; j<n_q_points; ++j)
                for (unsigned int dir=0; dir<dim; ++dir)
                  {
                    const unsigned int support_point_index
                      = this->get_fe().component_to_system_index(/*velocity component=*/ this->introspection().component_indices.velocities[dir],
                                                                                         /*dof index within component=*/ j);
                    distributed_mesh_velocity[cell_dof_indices[support_point_index]] = velocity_values[j][dir];
                  }
            }
          ++fscell;
        }

      distributed_mesh_velocity.compress(VectorOperation::insert);
      mesh_velocity = distributed_mesh_velocity;
    }



    template <int dim>
    std::set<types::boundary_id>
    MeshDeformationHandler<dim>::get_dirichlet_mesh_deformation_boundary_ids() const
    {
      std::set<types::boundary_id> dirichlet_boundary_ids =
        zero_mesh_deformation_boundary_indicators;
      for (const auto &boundary_and_deformation_objects : mesh_deformation_objects)
        if (!boundary_and_deformation_objects.second.empty())
          dirichlet_boundary_ids.insert(boundary_and_deformation_objects.first);
      return dirichlet_boundary_ids;
    }



    template <int dim>
    dealii::LinearAlgebra::distributed::Vector<double>
    MeshDeformationHandler<dim>::create_distributed_mesh_displacements() const
    {
      dealii::LinearAlgebra::distributed::Vector<double> displacements(
        mesh_deformation_dof_handler.locally_owned_dofs(),
        this->get_mpi_communicator());
      dealii::LinearAlgebra::ReadWriteVector<double> rwv;
#ifndef ASPECT_USE_TPETRA
      rwv.reinit(mesh_displacements);
#else
      rwv.reinit(mesh_displacements.locally_owned_elements());
      rwv.import_elements(mesh_displacements, VectorOperation::insert);
#endif
      displacements.import_elements(rwv, VectorOperation::insert);
      return displacements;
    }



    template <int dim>
    void MeshDeformationHandler<dim>::setup_local_smoothing_multigrid()
    {
      AssertThrow(this->get_geometry_model().get_periodic_boundary_pairs().empty(),
                  ExcMessage("The local-smoothing geometric multigrid solver cannot "
                             "compute mesh displacements on a geometry with periodic "
                             "boundaries."));


      const unsigned int mapping_degree = get_mapping_degree();

      mesh_deformation_dof_handler.distribute_mg_dofs();

      const unsigned int n_levels = this->get_triangulation().n_global_levels();

      level_displacements.resize(0, n_levels-1);
      // Important! Preallocate level vectors with all needed ghost
      // entries. While interpolate_to_mg can create these vectors
      // automatically, they will not contain all ghost values that we
      // need to evaluate the mapping later.
      for (unsigned int level = 0; level < n_levels; ++level)
        {
#if DEAL_II_VERSION_GTE(9,7,0)
          const IndexSet relevant_mg_dofs = DoFTools::extract_locally_relevant_level_dofs(mesh_deformation_dof_handler, level);
#else
          IndexSet relevant_mg_dofs;
          DoFTools::extract_locally_relevant_level_dofs(mesh_deformation_dof_handler,
                                                        level,
                                                        relevant_mg_dofs);
#endif

          level_displacements[level].reinit(mesh_deformation_dof_handler.locally_owned_mg_dofs(level),
                                            relevant_mg_dofs,
                                            sim.mpi_communicator);
          level_displacements[level].update_ghost_values();
        }

      // create the mappings on each level:
      level_mappings.resize(0, n_levels-1);
      level_mappings.apply([&](const unsigned int level, std::unique_ptr<Mapping<dim>> &object)
      {
        object = std::make_unique<MappingQEulerian<dim,
        dealii::LinearAlgebra::distributed::Vector<double>>>(
          mapping_degree,
          mesh_deformation_dof_handler,
          level_displacements[level],
          level);
      });

      local_smoothing_mg_transfer = std::make_unique<MGTransferType<dim, double>>();
      local_smoothing_mg_constrained_dofs.clear();
      local_smoothing_mg_constrained_dofs.initialize(mesh_deformation_dof_handler);
      local_smoothing_mg_constrained_dofs.make_zero_boundary_constraints(
        mesh_deformation_dof_handler,
        get_dirichlet_mesh_deformation_boundary_ids());

      local_smoothing_mg_transfer->initialize_constraints(local_smoothing_mg_constrained_dofs);
      local_smoothing_mg_transfer->build(mesh_deformation_dof_handler);
    }



    template <int dim>
    void MeshDeformationHandler<dim>::setup_global_coarsening_multigrid()
    {
      const unsigned int mapping_degree = get_mapping_degree();

      const auto *matrix_free_stokes_solver =
        dynamic_cast<const StokesMatrixFreeHandler<dim> *>(sim.stokes_solver.get());
      Assert(matrix_free_stokes_solver != nullptr, ExcInternalError());

      const auto &triangulations = matrix_free_stokes_solver->get_multigrid_triangulations();
      Assert(!triangulations.empty(), ExcInternalError());

      const unsigned int min_level = 0;
      const unsigned int max_level = triangulations.size() - 1;

      global_coarsening_mg_transfer = std::make_unique<GCMGTransferType<dim, double>>();
      global_coarsening_dof_handlers.resize(min_level, max_level);
      global_coarsening_constraints.resize(min_level, max_level);
      global_coarsening_two_level_transfers.resize(min_level, max_level);
      level_displacements.resize(min_level, max_level);
      level_mappings.resize(min_level, max_level);

      const std::set<types::boundary_id> dirichlet_boundary_ids =
        get_dirichlet_mesh_deformation_boundary_ids();

      for (unsigned int level = min_level; level <= max_level; ++level)
        {
          auto &dof_handler = global_coarsening_dof_handlers[level];
          dof_handler.reinit(*triangulations[level]);
          dof_handler.distribute_dofs(mesh_deformation_fe);
          DoFRenumbering::hierarchical(dof_handler);

#if DEAL_II_VERSION_GTE(9,7,0)
          const IndexSet relevant_dofs = DoFTools::extract_locally_relevant_dofs(dof_handler);
#else
          IndexSet relevant_dofs;
          DoFTools::extract_locally_relevant_dofs(dof_handler, relevant_dofs);
#endif

          level_displacements[level].reinit(dof_handler.locally_owned_dofs(),
                                            relevant_dofs,
                                            sim.mpi_communicator);
          level_displacements[level].update_ghost_values();

          level_mappings[level] =
            std::make_unique<MappingQEulerian<dim,
            dealii::LinearAlgebra::distributed::Vector<double>>>(
              mapping_degree,
              dof_handler,
              level_displacements[level]);

          auto &constraints = global_coarsening_constraints[level];
          constraints.reinit(dof_handler.locally_owned_dofs(), relevant_dofs);
          DoFTools::make_hanging_node_constraints(dof_handler, constraints);
          this->get_geometry_model().make_periodicity_constraints(dof_handler,
                                                                  constraints);

          for (const types::boundary_id boundary_id : dirichlet_boundary_ids)
            VectorTools::interpolate_boundary_values(get_level_mapping(level),
                                                     dof_handler,
                                                     boundary_id,
                                                     Functions::ZeroFunction<dim>(dim),
                                                     constraints);

          constraints.close();
        }

      for (unsigned int level = min_level; level < max_level; ++level)
        global_coarsening_two_level_transfers[level + 1].reinit(
          global_coarsening_dof_handlers[level + 1],
          global_coarsening_dof_handlers[level],
          global_coarsening_constraints[level + 1],
          global_coarsening_constraints[level]);

      global_coarsening_mg_transfer->initialize_two_level_transfers(
        global_coarsening_two_level_transfers);
      global_coarsening_mg_transfer->build();
    }



    template <int dim>
    void MeshDeformationHandler<dim>::setup_dofs()
    {
      AssertThrow(this->get_parameters().mesh_deformation_enabled, ExcInternalError());

      // these live in the same FE as the velocity variable:
      mesh_velocity.reinit(this->introspection().index_sets.system_partitioning,
                           this->introspection().index_sets.system_relevant_partitioning,
                           this->get_mpi_communicator());

      mesh_deformation_dof_handler.distribute_dofs(mesh_deformation_fe);

      // Renumber the DoFs hierarchical so that we get the
      // same numbering if we resume the computation. This
      // is because the numbering depends on the order the
      // cells are created.
      DoFRenumbering::hierarchical (mesh_deformation_dof_handler);

      const unsigned int mapping_degree = get_mapping_degree();

      // If necessary reset the mapping of the simulator to something
      // that captures mesh deformation in time. This has to
      // happen after we distribute the mesh_deformation DoFs
      // above.
      if (dynamic_cast<const MappingQEulerian<dim, LinearAlgebra::Vector>*>(&(this->get_mapping())) == nullptr)
        {
          sim.mapping.reset (new MappingQEulerian<dim, LinearAlgebra::Vector> (mapping_degree,
                                                                               mesh_deformation_dof_handler,
                                                                               mesh_displacements));

          // Reset the simulator's mapping to a MappingQEulerian that captures mesh deformation over time.
          // This must be done *after* distributing the mesh_deformation degrees of freedom (DoFs),
          // because the mapping depends on those DoFs being set up correctly.
          //
          // Note that resetting the mapping changes the underlying pointer, which invalidates
          // the ParticleHandler's internal non-owning pointer to the mapping. Therefore,
          // we must reinitialize each particle handler here to ensure they use the updated mapping
          // and avoid dangling references or errors.
          //
          // This design choice was made to correctly track mesh deformation in time,
          // but it requires careful synchronization between the mesh deformation DoFs,
          // the mapping, and the particle handlers.
          for (unsigned int i = 0; i < this->n_particle_managers(); ++i)
            {
              auto &pm = this->get_particle_manager(i);
              pm.get_particle_handler().initialize(this->get_triangulation(),
                                                   this->get_mapping(),
                                                   pm.get_property_manager().get_n_property_components());
            }
        }

      if (this->is_stokes_matrix_free())
        {
          if (this->get_parameters().stokes_gmg_type ==
              Parameters<dim>::StokesGMGType::global_coarsening)
            setup_global_coarsening_multigrid();
          else
            setup_local_smoothing_multigrid();
        }

      {
        std::locale s = this->get_pcout().get_stream().getloc();
        // Creating std::locale with an empty string previously caused problems
        // on some platforms, so the functionality to catch the exception and ignore
        // is kept here, even though explicitly setting a facet should always work.
        try
          {
            // Imbue the stream with a locale that does the right thing. The
            // locale is responsible for later deleting the object pointed
            // to by the last argument (the "facet"), see
            // https://en.cppreference.com/w/cpp/locale/locale/locale
            this->get_pcout().get_stream().imbue(std::locale(std::locale(),
                                                             new aspect::Utilities::ThousandSep));
          }
        catch (const std::runtime_error &e)
          {
            // If the locale doesn't work, just give up
          }

        this->get_pcout() << "Number of mesh deformation degrees of freedom: "
                          << mesh_deformation_dof_handler.n_dofs()
                          << std::endl;

        this->get_pcout().get_stream().imbue(s);
      }

      mesh_locally_owned = mesh_deformation_dof_handler.locally_owned_dofs();
#if DEAL_II_VERSION_GTE(9,7,0)
      mesh_locally_relevant = DoFTools::extract_locally_relevant_dofs(mesh_deformation_dof_handler);
#else
      DoFTools::extract_locally_relevant_dofs (mesh_deformation_dof_handler,
                                               mesh_locally_relevant);
#endif

      // This will initialize the mesh displacement and free surface
      // mesh velocity vectors with zero-valued entries.
      mesh_displacements.reinit(mesh_locally_owned, mesh_locally_relevant, this->get_mpi_communicator());
      old_mesh_displacements.reinit(mesh_locally_owned, mesh_locally_relevant, this->get_mpi_communicator());
      initial_topography.reinit(mesh_locally_owned, mesh_locally_relevant, this->get_mpi_communicator());
      fs_mesh_velocity.reinit(mesh_locally_owned, mesh_locally_relevant, this->get_mpi_communicator());
      old_fs_mesh_velocity.reinit(mesh_locally_owned, mesh_locally_relevant, this->get_mpi_communicator());
      fs_mesh_velocity_timestep = numbers::invalid_unsigned_int;
      old_fs_mesh_velocity_is_valid = false;

      // if we are just starting, we need to set the initial topography.
      if (this->simulator_is_past_initialization() == false ||
          this->get_timestep_number() == 0)
        set_initial_topography();

      // We would like to make sure that the mesh stays conforming upon
      // redistribution, so we construct mesh_vertex_constraints, which
      // keeps track of hanging node constraints.
      // Note: this would be a more natural fit in make_constraints(),
      // but we would like to be able to apply vertex constraints directly
      // after setup_dofs(), as is done, for instance, during mesh
      // refinement.
      mesh_vertex_constraints.clear();
      mesh_vertex_constraints.reinit(mesh_deformation_dof_handler.locally_owned_dofs(),
                                     mesh_locally_relevant);
      DoFTools::make_hanging_node_constraints(mesh_deformation_dof_handler, mesh_vertex_constraints);

      // We can safely close this now
      mesh_vertex_constraints.close();

      // if we are just starting, we need to prescribe the initial deformation
      if (this->simulator_is_past_initialization() == false ||
          this->get_timestep_number() == 0)
        {
          this->get_computing_timer().enter_subsection("Mesh deformation initialize");

          computing_initial_deformation = true;

          // Apply the initial deformation incrementally over a number of
          // substeps instead of all at once. On substep k of K, only a
          // fraction k/K of the full initial topography is prescribed on the
          // boundary, and the corresponding Laplace problem is solved on the
          // already deformed configuration of the previous substep (this
          // happens automatically because the simulator's mapping reads the
          // updated mesh_displacements vector). Deforming the mesh gradually
          // keeps the intermediate and final meshes free of inverted cells
          // (negative Jacobian determinant), which a single-shot deformation
          // can produce for steep initial topography.
          //
          // The number of substeps K is a user parameter
          // ("Number of initial mesh deformation substeps"); K = 1 (the
          // default) applies the entire initial deformation in a single step.
          for (unsigned int substep = 1; substep <= initial_deformation_substeps; ++substep)
            {
              make_initial_constraints(static_cast<double>(substep) /
                                       static_cast<double>(initial_deformation_substeps));
              if (this->is_stokes_matrix_free())
                compute_mesh_displacements_gmg();
              else
                compute_mesh_displacements();
            }

          computing_initial_deformation = false;

          this->get_computing_timer().leave_subsection("Mesh deformation initialize");
        }

      if (this->is_stokes_matrix_free())
        {
          if (this->get_parameters().stokes_gmg_type ==
              Parameters<dim>::StokesGMGType::global_coarsening)
            update_global_coarsening_multigrid();
          else
            update_local_smoothing_multigrid();
        }
    }



    template <int dim>
    void MeshDeformationHandler<dim>::update_local_smoothing_multigrid()
    {
      Assert(this->is_stokes_matrix_free(), ExcInternalError());
      Assert(local_smoothing_mg_transfer != nullptr, ExcInternalError());

      const dealii::LinearAlgebra::distributed::Vector<double> displacements =
        create_distributed_mesh_displacements();

      const unsigned int n_levels = this->get_triangulation().n_global_levels();
      for (unsigned int level = 0; level < n_levels; ++level)
        {
          level_displacements[level].zero_out_ghost_values();
        }

      // Interpolating the displacement used by the mapping is a plain field
      // transfer. interpolate_to_mg() does not apply the GMG constraints to
      // the transferred field, so the solve transfer can be reused directly.
      local_smoothing_mg_transfer->interpolate_to_mg(mesh_deformation_dof_handler,
                                                     level_displacements,
                                                     displacements);

      for (unsigned int level = 0; level < n_levels; ++level)
        {
          level_displacements[level].update_ghost_values();
        }

    }



    template <int dim>
    void MeshDeformationHandler<dim>::update_global_coarsening_multigrid()
    {
      // Take the displacements on the finest level and transfer them to each multigrid level
      // using interpolate_to_mg() and store them in level_displacements.

      Assert(this->is_stokes_matrix_free(), ExcInternalError());
      Assert(global_coarsening_mg_transfer != nullptr, ExcInternalError());

      const dealii::LinearAlgebra::distributed::Vector<double> displacements =
        create_distributed_mesh_displacements();

      const unsigned int min_level = level_displacements.min_level();
      const unsigned int max_level = level_displacements.max_level();

      MGLevelObject<dealii::LinearAlgebra::distributed::Vector<double>> transferred_displacements(
        min_level,
        max_level);

      global_coarsening_mg_transfer->interpolate_to_mg(
        mesh_deformation_dof_handler,
        transferred_displacements,
        displacements);

      for (unsigned int level = min_level; level <= max_level; ++level)
        {
          level_displacements[level].zero_out_ghost_values();
          level_displacements[level].copy_locally_owned_data_from(
            transferred_displacements[level]);
          level_displacements[level].update_ghost_values();
        }
    }



    template <int dim>
    const std::map<types::boundary_id, std::vector<std::string>> &
    MeshDeformationHandler<dim>::get_active_mesh_deformation_names () const
    {
      return mesh_deformation_object_names;
    }



    template <int dim>
    const std::map<types::boundary_id,std::vector<std::unique_ptr<Interface<dim>>>> &
    MeshDeformationHandler<dim>::get_active_mesh_deformation_models () const
    {
      return mesh_deformation_objects;
    }



    template <int dim>
    const std::set<types::boundary_id> &
    MeshDeformationHandler<dim>::get_active_mesh_deformation_boundary_indicators () const
    {
      return prescribed_mesh_deformation_boundary_indicators;
    }


    template <int dim>
    const std::set<types::boundary_id> &
    MeshDeformationHandler<dim>::get_tangential_velocity_with_active_mesh_deformation_boundary_indicators () const
    {
      return tangential_velocity_with_prescribed_mesh_deformation_boundary_indicators;
    }



    template <int dim>
    const std::set<types::boundary_id> &
    MeshDeformationHandler<dim>::get_tangential_velocity_without_active_mesh_deformation_boundary_indicators () const
    {
      return tangential_velocity_without_prescribed_mesh_deformation_boundary_indicators;
    }



    template <int dim>
    const std::set<types::boundary_id> &
    MeshDeformationHandler<dim>::get_boundary_indicators_requiring_stabilization () const
    {
      return boundary_indicators_requiring_stabilization;
    }



    template <int dim>
    const std::set<types::boundary_id> &
    MeshDeformationHandler<dim>::get_free_surface_boundary_indicators () const
    {
      return free_surface_boundary_indicators;
    }



    template <int dim>
    double MeshDeformationHandler<dim>::get_free_surface_theta()const
    {
      return surface_theta;
    }



    template <int dim>
    const LinearAlgebra::Vector &
    MeshDeformationHandler<dim>::get_mesh_displacements () const
    {
      return mesh_displacements;
    }



    template <int dim>
    const DoFHandler<dim> &
    MeshDeformationHandler<dim>::get_mesh_deformation_dof_handler () const
    {
      return mesh_deformation_dof_handler;
    }



    template <int dim>
    const LinearAlgebra::BlockVector &
    MeshDeformationHandler<dim>::get_mesh_velocity () const
    {
      return mesh_velocity;
    }



    template <int dim>
    const LinearAlgebra::Vector &
    MeshDeformationHandler<dim>::get_initial_topography () const
    {
      return initial_topography;
    }



    template <int dim>
    std::string
    get_valid_model_names_pattern ()
    {
      return std::get<dim>(registered_plugins).get_pattern_of_names ();
    }



    template <int dim>
    void
    MeshDeformationHandler<dim>::write_plugin_graph (std::ostream &out)
    {
      std::get<dim>(registered_plugins).write_plugin_graph ("Mesh deformation interface",
                                                            out);
    }



    template <int dim>
    unsigned int
    MeshDeformationHandler<dim>::get_mapping_degree() const
    {
      const bool geometry_has_curved_elements = this->get_geometry_model().has_curved_elements();

      if (use_automatic_mapping_order)
        {
          if (geometry_has_curved_elements)
            return std::max(4u, mesh_deformation_fe.degree);

          return 1u;
        }
      else
        {
          if (geometry_has_curved_elements)
            this->get_pcout() << "Warning: You set <Mesh deformation/Mesh deformation mapping order> to "
                              << explicit_mapping_order
                              << " for a geometry with curved elements. "
                              << "Higher mapping orders can improve geometric accuracy; "
                              << "consider using `auto` or a larger value if accuracy is affected "
                              << "(for example, 4 is commonly used for spherical geometries)."
                              << std::endl;

          return explicit_mapping_order;
        }
    }
  }
}


// explicit instantiation of the functions we implement in this file
namespace aspect
{
  namespace MeshDeformation
  {
#define INSTANTIATE(dim) \
  template class Interface<dim>; \
  template class MeshDeformationHandler<dim>; \
  \
  template \
  std::string \
  get_valid_model_names_pattern<dim> ();

    ASPECT_INSTANTIATE(INSTANTIATE)

#undef INSTANTIATE
  }
}
