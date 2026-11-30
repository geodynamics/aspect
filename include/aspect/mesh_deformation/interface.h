// ------------------------------------------------------
//
// SPDX-License-Identifier: GPL-2.0-or-later
//
// SPDX-FileCopyrightText: Copyright (C) 2011-2026 by the ASPECT authors.
//
// This file is part of ASPECT.
//
// Detailed license information governing the source code and
// contributions can be found in the folder LICENSES and in
// LICENSE and CONTRIBUTING.md at the top level directory.
//
// ------------------------------------------------------


#ifndef _aspect_mesh_deformation_interface_h
#define _aspect_mesh_deformation_interface_h

#include <aspect/plugins.h>
#include <aspect/simulator_access.h>
#include <aspect/global.h>

#include <deal.II/fe/fe_system.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/base/index_set.h>
#include <deal.II/base/mg_level_object.h>
#include <deal.II/lac/la_parallel_vector.h>
#include <deal.II/multigrid/mg_constrained_dofs.h>
#include <deal.II/multigrid/mg_transfer_matrix_free.h>
#include <deal.II/multigrid/mg_transfer_global_coarsening.templates.h>
#include <aspect/simulator/assemblers/interface.h>

namespace aspect
{
  namespace Assemblers
  {
    /**
     * Apply stabilization to a cell of the system matrix. The
     * stabilization is only added to cells on a free surface. The
     * scheme is based on that of Kaus et. al., 2010. Called during
     * assembly of the system matrix.
     */
    template <int dim>
    class ApplyStabilization: public Assemblers::Interface<dim>,
      public SimulatorAccess<dim>
    {
      public:
        ApplyStabilization(const double stabilization_theta);

        void
        execute (internal::Assembly::Scratch::ScratchBase<dim>   &scratch,
                 internal::Assembly::CopyData::CopyDataBase<dim> &data) const override;

      private:
        /**
         * Stabilization parameter for the free surface. Should be between
         * zero and one. A value of zero means no stabilization. See Kaus
         * et. al. 2010 for more details.
         */
        const double free_surface_theta;
    };
  }

  template <int dim> class Simulator;

  /**
   * A namespace that contains everything that is related to the deformation
   * of the mesh vertices over time.
   */
  namespace MeshDeformation
  {
    /**
     * A base class for mesh deformation plugins. Each derived class should
     * implement a function that determines the deformation velocity for certain
     * mesh vertices and store them in a AffineConstraints<double> object. The velocities
     * for all non-constrained vertices will be computed by solving a Laplace
     * problem with the given constraints.
     *
     * @ingroup MeshDeformation
     */
    template <int dim>
    class Interface : public Plugins::InterfaceBase
    {
      public:
        /**
         * A function that will be called to check whether stabilization is needed.
         */
        virtual bool needs_surface_stabilization() const;


        /**
         * A function that returns the initial deformation of points on the
         * boundary (e.g. the surface vertices). @p position is the undeformed
         * position and this function is expected to return the
         * displacement vector of this position. The default implementation
         * returns a zero displacement (= no initial deformation).
         */
        virtual
        Tensor<1,dim>
        compute_initial_deformation_on_boundary(const types::boundary_id boundary_indicator,
                                                const Point<dim> &position) const;


        /**
         * A function that creates constraints for the initial deformation of the mesh.
         *
         * This function gives an alternative way to determine the initial deformation
         * instead of using the compute_initial_deformation_on_boundary function. The
         * default implementation of this function calls compute_initial_deformation_on_boundary()
         * with the coordinates of each point on the boundary. If you need lower level control
         * over the initial deformation or it is more efficient to provide constraints directly,
         * override this function.
         */
        virtual
        void
        compute_initial_deformation_as_constraints(const Mapping<dim> &mapping,
                                                   const DoFHandler<dim> &mesh_deformation_dof_handler,
                                                   const types::boundary_id boundary_indicator,
                                                   AffineConstraints<double> &constraints) const;

        /**
         * A function that creates constraints for the velocity of certain mesh
         * vertices (e.g. the surface vertices) for a specific set of boundaries.
         * The calling class will respect
         * these constraints when computing the new vertex positions.
         * The default implementation creates no constraints.
         */
        virtual
        void
        compute_velocity_constraints_on_boundary(const DoFHandler<dim> &mesh_deformation_dof_handler,
                                                 AffineConstraints<double> &mesh_velocity_constraints,
                                                 const std::set<types::boundary_id> &boundary_ids) const;

        /**
         * Return the composition that is to hold at a particular position on
         * the boundary of the domain.
         *
         * @param boundary_indicator The boundary indicator of the part of the
         * boundary of the domain on which the point is located at which we
         * are requesting the composition.
         * @param position The position of the point at which we ask for the
         * composition.
         * @param compositional_field The index of the compositional field
         * between 0 and @p parameters.n_compositional_fields.
         * @return Boundary value of the compositional field @p
         * compositional_field at the position @p position.
         */
        virtual
        double
        boundary_composition (const types::boundary_id boundary_indicator,
                              const Point<dim> &position,
                              const unsigned int compositional_field) const;

        /**
         * Whether the boundary motion of this plugin depends on the solution
         * at the end of the time step, so that the mesh deformation and the
         * solution of the time step have to be iterated until they are
         * consistent. If any active plugin returns true, the simulator
         * repeats the mesh deformation and the solve of each time step until
         * update_after_solve() of all plugins returns true. The default
         * implementation returns false.
         */
        virtual
        bool
        needs_implicit_coupling () const;

        /**
         * A function that is called after the solution of each time step
         * (and of each coupling iteration within a time step) has been
         * computed, while the mesh is still in its deformed state at the end
         * of the time step. Plugins can use it to compute boundary motion
         * from the new solution. The return value says whether the boundary
         * motion used in this time step is consistent with the solution,
         * i.e., whether the coupling iterations have converged. It is only
         * used if needs_implicit_coupling() returns true. The default
         * implementation does nothing and returns true.
         */
        virtual
        bool
        update_after_solve ();
    };



    /**
     * The MeshDeformationHandler that handles the motion
     * of the surface, the internal nodes and computes the
     * Arbitrary-Lagrangian-Eulerian correction terms.
     */
    template <int dim>
    class MeshDeformationHandler: public SimulatorAccess<dim>
    {
      public:
        /**
         * Initialize the mesh deformation handler, allowing it to read in
         * relevant parameters as well as giving it a reference to the
         * Simulator that owns it, since it needs to make fairly extensive
         * changes to the internals of the simulator.
         */
        MeshDeformationHandler(Simulator<dim> &simulator);

        /**
         * Destructor for the mesh deformation handler.
         */
        ~MeshDeformationHandler() override;

        /**
         * Initialization function of the MeshDeformationHandler.
         *
         * The default implementation of this function does nothing.
         */
        void initialize();

        /**
         * Called by Simulator::set_assemblers() to allow the FreeSurface plugin
         * to register its assembler.
         */
        void set_assemblers(const SimulatorAccess<dim> &simulator_access,
                            aspect::Assemblers::Manager<dim> &assemblers) const;

        /**
         * Update function of the MeshDeformationHandler. This function
         * allows the individual mesh deformation objects to update.
         */
        void update();

        /**
         * The main execution step for the mesh deformation implementation. This
         * computes the motion of the surface, moves the boundary nodes
         * accordingly, redistributes the internal nodes in order to
         * preserve mesh regularity, and calculates the
         * Arbitrary-Lagrangian-Eulerian correction terms for advected quantities.
         */
        void execute();

        /**
         * Repeat the mesh deformation of the current time step: reset the
         * mesh to its state at the start of the time step and execute the
         * mesh deformation again. This is used for the coupling iterations
         * of plugins whose boundary motion depends on the solution at the end
         * of the time step (see Interface::needs_implicit_coupling()).
         */
        void repeat_execute();

        /**
         * Whether any of the active mesh deformation plugins needs the mesh
         * deformation and the solution of a time step to be iterated.
         */
        bool needs_implicit_coupling () const;

        /**
         * Call Interface::update_after_solve() of all active plugins, and
         * return whether all of them report that the boundary motion is
         * consistent with the current solution.
         */
        bool update_after_solve ();

        /**
         * Allocates and sets up the members of the MeshDeformationHandler. This
         * is called by Simulator<dim>::setup_dofs()
         */
        void setup_dofs();

        /**
         * Declare parameters for the mesh deformation handling.
         */
        static
        void declare_parameters (ParameterHandler &prm);

        /**
         * Parse parameters for the mesh deformation handling.
         */
        void parse_parameters (ParameterHandler &prm);

        /**
         * Write the data of this object to a stream for the purpose of
         * serialization.
         */
        template <class Archive>
        void save (Archive &ar,
                   const unsigned int version) const;

        /**
         * Read the data of this object from a stream for the purpose of
         * serialization.
         */
        template <class Archive>
        void load (Archive &ar,
                   const unsigned int version);

        BOOST_SERIALIZATION_SPLIT_MEMBER()

        /**
         * A function that is used to register mesh deformation objects in such
         * a way that the Manager can deal with all of them without having to
         * know them by name. This allows the files in which individual
         * plugins are implemented to register these plugins, rather than also
         * having to modify the Manager class by adding the new initial
         * mesh deformation plugin class.
         *
         * @param name A string that identifies the mesh deformation model
         * @param description A text description of what this model does and that
         * will be listed in the documentation of the parameter file.
         * @param declare_parameters_function A pointer to a function that can be
         * used to declare the parameters that this mesh deformation model
         * wants to read from input files.
         * @param factory_function A pointer to a function that can create an
         * object of this mesh deformation model.
         */
        static
        void
        register_mesh_deformation
        (const std::string &name,
         const std::string &description,
         void (*declare_parameters_function) (ParameterHandler &),
         std::unique_ptr<Interface<dim>> (*factory_function) ());

        /**
         * Return a map of boundary indicators to the names of all mesh deformation models currently
         * used in the computation, as specified in the input file.
         */
        const std::map<types::boundary_id, std::vector<std::string>> &
        get_active_mesh_deformation_names () const;

        /**
         * Return a map of boundary indicators to vectors of pointers to all mesh deformation models
         * currently used in the computation, as specified in the input file.
         */
        const std::map<types::boundary_id,std::vector<std::unique_ptr<Interface<dim>>>> &
        get_active_mesh_deformation_models () const;

        /**
         * Return a set of all the indicators of boundaries with
         * mesh deformation objects on them.
         */
        const std::set<types::boundary_id> &
        get_active_mesh_deformation_boundary_indicators () const;

        /**
         * Return a set of all the indicators of boundaries with
         * mesh deformation objects on them that also have tangential
         * velocity boundary conditions.
         */
        const std::set<types::boundary_id> &
        get_tangential_velocity_with_active_mesh_deformation_boundary_indicators () const;

        /**
         * Return a set of all the indicators of boundaries without
         * mesh deformation objects on them that have tangential
         * velocity boundary conditions.
         */
        const std::set<types::boundary_id> &
        get_tangential_velocity_without_active_mesh_deformation_boundary_indicators () const;

        /**
         * Return a set of all the indicators of boundaries that
         * require surface stabilization.
         */
        const std::set<types::boundary_id> &
        get_boundary_indicators_requiring_stabilization () const;

        /**
         * Return the boundary id of the surface that has a free surface
         * mesh deformation object. If no free surface is used,
         * an empty set is returned.
         */
        const std::set<types::boundary_id> &
        get_free_surface_boundary_indicators () const;

        /**
         * Return the stabilization parameter for the free surface.
         */
        double get_free_surface_theta () const;

        /**
         * Return the initial topography stored on
         * the Q1 finite element that describes the mesh geometry.
         * Note that a topography is set for all mesh nodes,
         * but only the values of surface boundary nodes are correct.
         * The internal nodes get the same initial topography as the
         * corresponding surface node. In other words, there is
         * no decrease of the initial topography with depth.
         * However, only the topography stored at the surface nodes
         * is taken into account in the diffusion plugin that
         * uses this function. TODO Once all initial_topography
         * is prescribed through initial_mesh_deformation, this
         * function can be removed.
         */
        const LinearAlgebra::Vector &
        get_initial_topography () const;

        /**
         * Return the mesh displacements based on the mesh deformation
         * DoFHandler you can access with get_mesh_deformation_dof_handler().
         */
        const LinearAlgebra::Vector &
        get_mesh_displacements () const;

        /**
         * Return the velocity of the mesh, interpolated into the velocity
         * components of the finite element space of the solution (i.e., in
         * a vector that has the same layout as the solution vector).
         */
        const LinearAlgebra::BlockVector &
        get_mesh_velocity () const;

        /**
         * Return the DoFHandler used to represent the mesh deformation space.
         */
        const DoFHandler<dim> &
        get_mesh_deformation_dof_handler () const;

        /**
         * Go through the list of all mesh deformation objects that have been selected
         * in the input file (and are consequently currently active) and return
         * true if one of them has the desired type specified by the template
         * argument.
         *
         * This function can only be called if the given template type (the first template
         * argument) is a class derived from the Interface class in this namespace.
         */
        template <typename MeshDeformationType,
                  typename = typename std::enable_if_t<std::is_base_of<Interface<dim>,MeshDeformationType>::value>>
        bool
        has_matching_mesh_deformation_object () const;

        /**
         * Go through the list of all mesh deformation objects that have been selected
         * in the input file (and are consequently currently active) and see
         * if one of them has the type specified by the template
         * argument or can be cast to that type. If so, return a reference
         * to it. If no mesh deformation object is active that matches the given type,
         * throw an exception.
         *
         * This function can only be called if the given template type (the first template
         * argument) is a class derived from the Interface class in this namespace.
         */
        template <typename MeshDeformationType,
                  typename = typename std::enable_if_t<std::is_base_of<Interface<dim>,MeshDeformationType>::value>>
        const MeshDeformationType &
        get_matching_mesh_deformation_object () const;


        /**
         * If multilevel solvers are used, we need a mapping on each multigrid level. These
         * are automatically updated by this handler class and can be accessed with this
         * method.
         */
        const Mapping<dim> &
        get_level_mapping(const unsigned int level) const;

        /**
         * Loop over all mesh deformation objects that are active on the boundary
         * with the ID boundary_indicator and sum their contributions to the compositional field
         * with index compositional_field at the given position.
         * For example, the plugin might want to set the field representing sediment to 1
         * if deposition occurs, or a field representing deposition depth to the depth below sea level.
         */
        double
        boundary_composition (const types::boundary_id boundary_indicator,
                              const Point<dim> &position,
                              const unsigned int compositional_field) const;

        /**
         * For the current plugin subsystem, write a connection graph of all of the
         * plugins we know about, in the format that the
         * programs dot and neato understand. This allows for a visualization of
         * how all of the plugins that ASPECT knows about are interconnected, and
         * connect to other parts of the ASPECT code.
         *
         * @param output_stream The stream to write the output to.
         */
        static
        void
        write_plugin_graph (std::ostream &output_stream);

        /**
         * Exception.
         */
        DeclException1 (ExcMeshDeformationNameNotFound,
                        std::string,
                        << "Could not find entry <"
                        << arg1
                        << "> among the names of registered mesh deformation objects.");

      private:
        /**
         * Compute the initial constraints for the mesh displacement
         * on the boundaries of the domain.  This is used on the mesh
         * deformation boundaries to describe a displacement (initial
         * topography) to be used during the simulation. The
         * displacement is given by the active deformation plugins.
         *
         * The inhomogeneities contributed by the deformation plugins are
         * multiplied by @p initial_deformation_scale. This is used to apply
         * the initial deformation incrementally over a number of substeps.
         */
        void make_initial_constraints (const double initial_deformation_scale);

        /**
         * Compute the constraints for the mesh velocity on the
         * boundaries of the domain.  On the mesh deformation
         * boundaries, the velocity is given by the active deformation
         * plugins.
         *
         * Velocities on free-slip boundaries are constrained to be
         * tangential to those boundaries. Velocities on no-slip
         * boundaries are set to be zero. If a no-slip boundary is
         * marked as additional tangential, then velocities are
         * constrained as tangential.
         */
        void make_constraints ();

        /**
         * Solve vector Laplacian equation for internal mesh displacements and update
         * the current displacement vector based on the solution.
         */
        void compute_mesh_displacements ();

        /**
         * Solve vector Laplacian equation using GMG for internal mesh displacements and update
         * the current displacement vector based on the solution.
         */
        void compute_mesh_displacements_gmg ();

        /**
         * Return the polynomial degree to use for the mesh mapping.
         *
         * If the parameter ``Mesh deformation mapping order'' is set to
         * ``auto'', this function chooses an order based on the geometry and
         * mesh deformation finite element degree. Otherwise, it returns the
         * user-provided explicit value.
         */
        unsigned int get_mapping_degree () const;

        /**
         * Compute mesh displacements using GMG solver
         * for a specific mesh deformation finite element degree.
         * This is the implementation called by compute_mesh_displacements_gmg().
         */
        template <unsigned int mesh_deformation_fe_degree>
        void compute_mesh_displacements_gmg_for_degree();

        /**
         * Check that the current mesh deformation has not produced any cells
         * with a negative Jacobian determinant (inverted cells) in the deformed
         * mesh. If such a cell is found, this function aborts with an
         * explanatory error message.
         */
        void check_mesh_deformation ();

        /**
         * Solve the matrix-free mesh deformation system using a geometric
         * multigrid preconditioner with local smoothing.
         */
        template <unsigned int mesh_deformation_fe_degree,
                  typename SystemOperatorType>
        void solve_mesh_deformation_local_smoothing(
          const SystemOperatorType &laplace_operator,
          const dealii::LinearAlgebra::distributed::Vector<double> &rhs,
          dealii::LinearAlgebra::distributed::Vector<double> &solution);

        /**
         * Solve the matrix-free mesh deformation system using a geometric
         * multigrid preconditioner with global coarsening.
         */
        template <unsigned int mesh_deformation_fe_degree,
                  typename SystemOperatorType>
        void solve_mesh_deformation_global_coarsening(
          const SystemOperatorType &laplace_operator,
          const dealii::LinearAlgebra::distributed::Vector<double> &rhs,
          dealii::LinearAlgebra::distributed::Vector<double> &solution);

        /**
         * Return the boundary indicators that are treated as homogeneous
         * Dirichlet conditions for the mesh deformation Laplace problem:
         * zero-displacement boundaries plus boundaries that have an active
         * mesh deformation object.
         */
        std::set<types::boundary_id>
        get_dirichlet_mesh_deformation_boundary_ids() const;

        /**
         * Copy @p mesh_displacements into a deal.II distributed vector on
         * the locally owned mesh-deformation DoFs, for use with the
         * matrix-free GMG transfers.
         */
        dealii::LinearAlgebra::distributed::Vector<double>
        create_distributed_mesh_displacements() const;

        /**
         * Set up the multigrid hierarchy used by the local-smoothing mesh
         * deformation solver.
         */
        void setup_local_smoothing_multigrid();

        /**
         * Set up the multigrid hierarchy used by the global-coarsening mesh
         * deformation solver.
         */
        void setup_global_coarsening_multigrid();

        /**
         * Set up the vector with initial displacements of the mesh
         * due to the initial topography, as supplied by the initial
         * topography plugin based on the surface coordinates of the
         * mesh nodes. We set all entries to the initial topography
         * based on its surface coordinates, i.e. the initial topography
         * is not corrected for depth from the surface as it is
         * for the initial mesh deformation. TODO this is ok for now,
         * because the surface diffusion plugin only cares about the
         * initial topography at the surface, but it would be more correct if it
         * sets the initial topography to the actual initial distortion of
         * the mesh cells. When all initial_topography plugins are converted
         * to the new initial_mesh_deformation functionality, this function
         * can be removed.
         */
        void set_initial_topography ();

        /**
         * Calculate the velocity of the mesh for ALE corrections.
         */
        void interpolate_mesh_velocity ();

        /**
         * Update the mesh deformation on the levels of the local-smoothing
         * multigrid hierarchy.
         */
        void update_local_smoothing_multigrid();

        /**
         * Update the mesh deformation on the triangulations of the
         * global-coarsening multigrid hierarchy.
         */
        void update_global_coarsening_multigrid();

        /**
         * Reference to the Simulator object to which a MeshDeformationHandler
         * instance belongs.
         */
        Simulator<dim> &sim;

        /**
         * Finite element for the mesh deformation implementation, which is
         * used for tracking mesh deformation.
         */
        const FESystem<dim> mesh_deformation_fe;

        /**
         * DoFHandler for the mesh deformation implementation.
         */
        DoFHandler<dim> mesh_deformation_dof_handler;

        /**
         * BlockVector which stores the mesh velocity in the
         * Stokes finite element space.
         * This is used for ALE corrections.
         */
        LinearAlgebra::BlockVector mesh_velocity;

        /**
         * Vector for storing the positions of the mesh vertices. This
         * is used for calculating the mapping from the reference cell to
         * the position of the cell in the deformed mesh. This must be
         * redistributed upon mesh refinement.
         */
        LinearAlgebra::Vector mesh_displacements;

        /**
         * mesh_displacements from the last time step.
         */
        LinearAlgebra::Vector old_mesh_displacements;

        /**
         * Vector for storing the positions of the mesh vertices at the initial timestep.
         * This must be redistributed upon mesh refinement.
         * We need to store the initial topography because it is not taken
         * into account into the mesh displacements used by the MappingQ1Eulerian.
         * The current mesh displacements plus the initial topography provide
         * the actual topography at any time.
         */
        LinearAlgebra::Vector initial_topography;

        /**
         * Vector for storing the mesh velocity in the mesh deformation finite
         * element space, which is, in general, not the same finite element
         * space as the Stokes system. This is used for interpolating
         * the mesh velocity in the mesh deformation finite element space onto
         * the velocity in the Stokes finite element space, which is then
         * used for making the ALE correction in the advection equations.
         */
        LinearAlgebra::Vector fs_mesh_velocity;

        /**
         * fs_mesh_velocity of the previous time step, and the number of the
         * time step in which fs_mesh_velocity was computed (invalid after
         * the degrees of freedom were set up again, e.g., after mesh
         * refinement). With the BDF2 time discretization of the advection
         * equations, the ALE correction has to use the velocity of the mesh
         * nodes along the path through their positions at the last three
         * times, which depends on the mesh velocity in both time steps.
         */
        LinearAlgebra::Vector old_fs_mesh_velocity;
        unsigned int fs_mesh_velocity_timestep = numbers::invalid_unsigned_int;
        bool old_fs_mesh_velocity_is_valid = false;

        /**
         * IndexSet for the locally owned DoFs for the mesh system
         */
        IndexSet mesh_locally_owned;

        /**
         * IndexSet for the locally relevant DoFs for the mesh system
         */
        IndexSet mesh_locally_relevant;

        /**
         * Storage for the mesh velocity constraints for solving the
         * elliptic problem.
         */
        AffineConstraints<double> mesh_velocity_constraints;

        /**
         * Storage for the mesh vertex constraints for keeping the mesh conforming
         * upon redistribution.
         */
        AffineConstraints<double> mesh_vertex_constraints;

        /**
         * A map of boundary ids to mesh deformation objects that have been requested
         * in the parameter file.
         */
        std::map<types::boundary_id,std::vector<std::unique_ptr<Interface<dim>>>> mesh_deformation_objects;

        /**
         * Map from boundary id to a vector of names representing
         * mesh deformation objects.
         */
        std::map<types::boundary_id, std::vector<std::string>> mesh_deformation_object_names;

        /**
         * The set of boundary indicators for which mesh deformation
         * objects are set and that therefore can deform over time as
         * prescribed in the mesh_deformation_objects.
         */
        std::set<types::boundary_id> prescribed_mesh_deformation_boundary_indicators;

        /**
         * The set of boundary indicators for which mesh deformation
         * objects are set and that also
         * have tangential velocity boundary conditions.
         */
        std::set<types::boundary_id> tangential_velocity_with_prescribed_mesh_deformation_boundary_indicators;

        /**
         * The set of boundary indicators for which mesh deformation
         * objects are not set and that
         * have tangential velocity boundary conditions.
         */
        std::set<types::boundary_id> tangential_velocity_without_prescribed_mesh_deformation_boundary_indicators;

        /**
         * A set of boundary indicators that denote those boundaries that are
         * allowed to move their mesh tangential to the boundary.
         */
        std::set<types::boundary_id> tangential_mesh_deformation_boundary_indicators;

        /**
         * A set of boundary indicators, on which mesh deformation is prescribed to
         * be zero (fixed boundaries that never move). All boundaries except those
         * in prescribed_mesh_deformation_boundary_indicators and
         * tangential_mesh_deformation_boundary_indicators are in this set.
         */
        std::set<types::boundary_id> zero_mesh_deformation_boundary_indicators;

        /**
         * The boundary indicator(s) of the free surface(s). This is the
         * subset of prescribed_mesh_deformation_boundary_indicators for which
         * the 'free surface' plugin was selected.
         */
        std::set<types::boundary_id> free_surface_boundary_indicators;

        /**
         * The set of boundary indicators for which the mesh deformation
         * objects need surface stabilization.
         */
        std::set<types::boundary_id> boundary_indicators_requiring_stabilization;

        bool include_initial_topography;

        /**
         * Stabilization parameter for the free surface. Should be between
         * zero and one. A value of zero means no stabilization.  See Kaus
         * et. al. 2010 for more details.
         *
         * This variable is read from the parameter file through a parameter called 'Free surface stabilization theta'.
         */
        double surface_theta;

        /**
         * Whether mapping order selection is automatic (``auto'').
         */
        bool use_automatic_mapping_order;

        /**
         * Explicit mapping order used when automatic selection is disabled.
         */
        unsigned int explicit_mapping_order;

        /**
         * Number of substeps over which the initial mesh deformation
         * (initial topography) is applied. The full initial deformation is
         * split into this many equal steps; on substep k of K only a fraction
         * k/K of the initial topography is prescribed, and each subsequent
         * substep is solved on the already deformed configuration. This
         * avoids producing inverted cells (negative Jacobian determinant) for
         * steep initial topography, which a single-shot deformation (K = 1)
         * can create.
         */
        unsigned int initial_deformation_substeps;

        /**
         * True while setup_dofs() is solving for the initial deformation,
         * including on each initial adaptive refinement cycle.
         */
        bool computing_initial_deformation;

        /**
         * Mesh deformation DoFHandlers on the triangulations of the global
         * coarsening hierarchy.
         */
        MGLevelObject<DoFHandler<dim>> global_coarsening_dof_handlers;

        /**
         * Hanging-node, periodicity, and Dirichlet constraints for the mesh
         * deformation DoFHandlers on the global coarsening hierarchy. These
         * are used by the two-level transfers. No-flux constraints are
         * rebuilt from the current mapping when assembling the level
         * operators.
         */
        MGLevelObject<AffineConstraints<double>> global_coarsening_constraints;

        /**
         * Two-level transfer operators for the global coarsening hierarchy.
         */
        MGLevelObject<MGTwoLevelTransfer<dim,
                      dealii::LinearAlgebra::distributed::Vector<double>>>
                      global_coarsening_two_level_transfers;

        /**
         * If required, store a mapping for each multigrid level.
         */
        MGLevelObject<std::unique_ptr<Mapping<dim>>> level_mappings;

        /**
         * One vector on each multigrid level for the mesh displacement used in the mapping.
         */
        MGLevelObject<dealii::LinearAlgebra::distributed::Vector<double>> level_displacements;

        /**
         * Dirichlet and refinement-edge constraints used to build
         * @p local_smoothing_mg_transfer. deal.II stores a pointer to this
         * object, so it must outlive the transfer.
         */
        MGConstrainedDoFs local_smoothing_mg_constrained_dofs;

        /**
         * Multigrid transfer operator for the displacements used by the
         * local-smoothing GMG implementation. Only one of this and
         * @p global_coarsening_mg_transfer is allocated, depending on the
         * selected Stokes GMG type.
         */
        std::unique_ptr<MGTransferType<dim, double>> local_smoothing_mg_transfer;

        /**
         * Multigrid transfer operator for the displacements used by the
         * global-coarsening GMG implementation. Only one of this and
         * @p local_smoothing_mg_transfer is allocated, depending on the
         * selected Stokes GMG type.
         */
        std::unique_ptr<GCMGTransferType<dim, double>> global_coarsening_mg_transfer;

        friend class Simulator<dim>;
        friend class SimulatorAccess<dim>;
    };


    template <int dim>
    template <class Archive>
    void MeshDeformationHandler<dim>::save (Archive &ar,
                                            const unsigned int) const
    {
      // let all the mesh deformation plugins save their data in a map and then
      // serialize that
      //TODO: for now we assume the same plugins are active before and after restart.
      std::map<std::string,std::string> saved_text;
      for (const auto &boundary_id_and_mesh_deformation_objects : mesh_deformation_objects)
        for (const auto &p : boundary_id_and_mesh_deformation_objects.second)
          p->save (saved_text);

      ar &saved_text;
    }


    template <int dim>
    template <class Archive>
    void MeshDeformationHandler<dim>::load (Archive &ar,
                                            const unsigned int)
    {
      // get the map back out of the stream; then let the mesh deformation plugins
      // that we currently have get their data from there. note that this
      // may not be the same set ofmesh deformation plugins we had when we saved
      // their data
      std::map<std::string,std::string> saved_text;
      ar &saved_text;

      for (const auto &boundary_id_and_mesh_deformation_objects : mesh_deformation_objects)
        for (const auto &p : boundary_id_and_mesh_deformation_objects.second)
          p->load (saved_text);
    }




    template <int dim>
    template <typename MeshDeformationType, typename>
    inline
    bool
    MeshDeformationHandler<dim>::has_matching_mesh_deformation_object () const
    {
      for (const auto &object_iterator : mesh_deformation_objects)
        for (const auto &p : object_iterator.second)
          if (Plugins::plugin_type_matches<MeshDeformationType>(*p))
            return true;

      return false;
    }



    template <int dim>
    template <typename MeshDeformationType, typename>
    inline
    const MeshDeformationType &
    MeshDeformationHandler<dim>::get_matching_mesh_deformation_object () const
    {
      AssertThrow(has_matching_mesh_deformation_object<MeshDeformationType> (),
                  ExcMessage("You asked MeshDeformation::MeshDeformationHandler::get_matching_mesh_deformation_object() for a "
                             "mesh deformation object of type <" + boost::core::demangle(typeid(MeshDeformationType).name()) + "> "
                             "that could not be found in the current model. Activate this "
                             "mesh deformation in the input file."));

      for (const auto &object_iterator : mesh_deformation_objects)
        for (const auto &p : object_iterator.second)
          if (Plugins::plugin_type_matches<MeshDeformationType>(*p))
            return Plugins::get_plugin_as_type<MeshDeformationType>(*p);

      // We will never get here, because we had the Assert above. Just to avoid warnings.
      typename std::vector<std::unique_ptr<Interface<dim>>>::const_iterator mesh_def;
      return Plugins::get_plugin_as_type<MeshDeformationType>(*(*mesh_def));

    }


    /**
     * Return a string that consists of the names of mesh deformation models that can
     * be selected. These names are separated by a vertical line '|' so
     * that the string can be an input to the deal.II classes
     * Patterns::Selection or Patterns::MultipleSelection.
     */
    template <int dim>
    std::string
    get_valid_model_names_pattern ();



    /**
     * Given a class name, a name, and a description for the parameter file
     * for a mesh deformation model, register it with the functions that can
     * declare their parameters and create these objects.
     *
     * @ingroup MeshDeformations
     */
#define ASPECT_REGISTER_MESH_DEFORMATION_MODEL(classname,name,description) \
  template class classname<2>; \
  template class classname<3>; \
  namespace ASPECT_REGISTER_MESH_DEFORMATION_MODEL_ ## classname \
  { \
    aspect::internal::Plugins::RegisterHelper<aspect::MeshDeformation::Interface<2>,classname<2>> \
    dummy_ ## classname ## _2d (&aspect::MeshDeformation::MeshDeformationHandler<2>::register_mesh_deformation, \
                                name, description); \
    aspect::internal::Plugins::RegisterHelper<aspect::MeshDeformation::Interface<3>,classname<3>> \
    dummy_ ## classname ## _3d (&aspect::MeshDeformation::MeshDeformationHandler<3>::register_mesh_deformation, \
                                name, description); \
  }
  }
}

#endif
