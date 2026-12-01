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


#ifndef _aspect_mesh_deformation_stefan_h
#define _aspect_mesh_deformation_stefan_h

#include <aspect/mesh_deformation/interface.h>
#include <aspect/simulator_access.h>
#include <aspect/simulator/assemblers/interface.h>

#include <deal.II/base/parsed_function.h>


namespace aspect
{
  namespace MeshDeformation
  {
    /**
     * A plugin that moves a boundary as a melting/freezing front (a Stefan
     * condition). The boundary is assumed to be at the melting temperature,
     * which has to be imposed as a fixed temperature boundary condition.
     * The front moves in its outward normal direction with the velocity
     * @f[
     *   V_n = \mathbf u \cdot \mathbf n
     *         + \frac{k \nabla T \cdot \mathbf n - q_\text{ext}}{\rho L},
     * @f]
     * where $k$ and $\rho$ are the thermal conductivity and density of the
     * material model on the boundary, $L$ is the latent heat of fusion and
     * $q_\text{ext}$ is the heat flux supplied to the boundary from outside
     * the model (for example, from an ocean below an ice shell). Positive
     * $V_n$ means that the domain grows (freezing). The conducted heat flux
     * is by default computed with the consistent boundary flux method.
     *
     * By default the front is advanced implicitly with the second order
     * backward differentiation formula (BDF2), the same scheme that is used
     * for the temperature equation. Because the front velocity then depends
     * on the temperature at the end of the time step, the mesh deformation
     * and the solve of each time step are iterated until they are
     * consistent; the iterations are accelerated with Aitken's dynamic
     * relaxation.
     *
     * If the moving boundary is not a free slip boundary but carries a
     * load, for example the pressure of an ocean below an ice shell, the
     * normal flow velocity, and with it the front velocity, responds to the
     * position of the boundary on the time scale on which boundary
     * topography relaxes. If this time scale is much shorter than the time
     * step, the coupling iterations diverge (the same instability that the
     * free surface stabilization of Kaus et al. (2010) addresses). The
     * plugin can then add the change of the boundary load that the motion
     * of the boundary during the remainder of the coupling iterations would
     * cause to the Stokes system (a Newton linearization of the boundary
     * load): the traction
     * $\Delta\rho |\mathbf g| c \Delta t ((\mathbf u - \mathbf u^*)
     * \cdot \mathbf n) \hat{\mathbf g}$, with $\Delta\rho$ the density
     * of the material inside minus that outside the boundary, $c \Delta t$
     * the change of the boundary displacement over the time step per unit
     * change of the front velocity, and $\mathbf u^* \cdot \mathbf n$ the
     * normal flow velocity that the current position of the boundary
     * corresponds to. This term vanishes when the coupling iterations have
     * converged, so it does not change the solution.
     *
     * @ingroup MeshDeformation
     */
    template <int dim>
    class Stefan : public Interface<dim>, public SimulatorAccess<dim>
    {
      public:
        Stefan();

        void initialize() override;

        /**
         * Update the time of the external heat flux function.
         */
        void update() override;

        /**
         * Constrain the mesh velocity on the given boundaries to the
         * velocity of the melting/freezing front.
         */
        void
        compute_velocity_constraints_on_boundary(const DoFHandler<dim> &mesh_deformation_dof_handler,
                                                 AffineConstraints<double> &mesh_velocity_constraints,
                                                 const std::set<types::boundary_id> &boundary_ids) const override;

        /**
         * Return true for the implicit front time stepping schemes.
         */
        bool needs_implicit_coupling () const override;

        /**
         * Compute the front velocity from the temperature that was just
         * solved for, and for the implicit schemes, update the front velocity
         * for the next coupling iteration and check for convergence.
         */
        bool update_after_solve () override;

        static
        void declare_parameters (ParameterHandler &prm);

        void parse_parameters (ParameterHandler &prm) override;

        /**
         * Add the linearization of the boundary load to the Stokes system
         * of a cell. Called by the assembler that initialize() registers.
         */
        void
        assemble_boundary_load_linearization (internal::Assembly::Scratch::ScratchBase<dim>   &scratch,
                                              internal::Assembly::CopyData::CopyDataBase<dim> &data) const;

      private:
        /**
         * Compute the front velocity on the boundaries this plugin is
         * responsible for, from the current solution on the current mesh,
         * and project it onto the mesh deformation finite element space.
         * The vector contains the normal velocity times the outward normal
         * at the boundary nodes, and is zero elsewhere.
         */
        void compute_front_velocity (const bool use_consistent_boundary_flux,
                                     LinearAlgebra::Vector &output) const;

        /**
         * Prepare the front velocity history at the start of a new time
         * step, and compute the first guess for the front velocity at the end
         * of the time step.
         */
        void start_new_timestep () const;

        /**
         * The boundaries this plugin moves. Set from the first call to
         * compute_velocity_constraints_on_boundary().
         */
        mutable std::set<types::boundary_id> stefan_boundary_ids;

        /**
         * The time stepping scheme for the front.
         */
        enum class FrontTimeStepping
        {
          bdf2,
          backward_Euler,
          forward_Euler
        } time_stepping;

        /**
         * How the heat flux conducted into the domain at the front is
         * computed.
         */
        enum class HeatFluxMethod
        {
          consistent_boundary_flux,
          temperature_gradient
        } heat_flux_method;

        /**
         * Vectors in the mesh deformation finite element space (with ghost
         * entries), with the outward normal front velocity times the normal at
         * the boundary nodes.
         *
         * front_velocity: the velocity at the end of the current time step,
         * t_{n+1}, which is used to move the mesh in this time step. For the
         * explicit scheme, the velocity at t_n.
         *
         * old_front_velocity: the velocity at the end of the previous time step.
         *
         * old_mesh_velocity: the velocity with which the boundary moved during
         * the previous time step, needed by BDF2.
         *
         * computed_front_velocity: the velocity computed from the solution
         * after the last solve (at t_{n+1} for the current iterate).
         *
         * mesh_velocity: the velocity with which the boundary moves in the
         * current time step.
         */
        mutable LinearAlgebra::Vector front_velocity;
        mutable LinearAlgebra::Vector old_front_velocity;
        mutable LinearAlgebra::Vector old_mesh_velocity;
        mutable LinearAlgebra::Vector computed_front_velocity;
        mutable LinearAlgebra::Vector mesh_velocity;

        /**
         * The number of the time step (and its start time) for which
         * front_velocity and mesh_velocity are set up, and whether
         * old_front_velocity and old_mesh_velocity belong to the time step
         * before it. A repeated time step has the same number but a
         * different time step size.
         */
        mutable unsigned int current_timestep_number;
        mutable double current_timestep_size;
        mutable bool have_old_velocities;

        /**
         * The change of the boundary velocity over the time step per unit
         * change of the front velocity at the end of the time step: one for
         * backward Euler, (1+omega)/(1+2 omega) for BDF2.
         */
        mutable double current_front_weight;

        /**
         * The solution of the last solve, and whether it exists on the
         * current mesh. Used by the boundary load linearization.
         */
        LinearAlgebra::BlockVector last_solution;
        bool have_last_solution;

        /**
         * The time step number and size of the last completed solve, and
         * whether computed_front_velocity belongs to it.
         */
        unsigned int solved_timestep_number;
        bool have_computed_front_velocity;

        /**
         * State of the coupling iterations: the iteration number, the
         * residual (computed minus used front velocity) of the previous
         * iteration, and Aitken's relaxation factor.
         */
        unsigned int coupling_iteration;
        LinearAlgebra::Vector previous_residual;
        double relaxation_factor;

        /**
         * Parameters of the coupling iterations.
         */
        double coupling_tolerance;
        unsigned int max_coupling_iterations;
        double initial_relaxation_factor;

        /**
         * Latent heat of fusion (J/kg).
         */
        double latent_heat;

        /**
         * Whether to add the normal component of the flow velocity to the
         * velocity of the front.
         */
        bool include_flow_velocity;

        /**
         * Whether to add the linearization of the boundary load to the
         * Stokes system, and the density of the material outside the
         * boundary.
         */
        bool linearize_boundary_load;
        double outside_density;

        /**
         * Heat flux supplied to the boundary from outside the model (W/m^2),
         * as a function of position and time.
         */
        Functions::ParsedFunction<dim> external_heat_flux;
    };
  }
}


#endif
