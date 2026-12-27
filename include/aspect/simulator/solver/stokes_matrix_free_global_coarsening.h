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

#ifndef _aspect_simulator_solver_stokes_matrix_free_global_coarsening_h
#define _aspect_simulator_solver_stokes_matrix_free_global_coarsening_h

#include <aspect/global.h>
#include <aspect/simulator/solver/stokes_matrix_free.h>
#include <aspect/simulator/solver/matrix_free_operators.h>

#include <deal.II/base/mg_level_object.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/matrix_free/matrix_free.h>
#include <deal.II/multigrid/mg_transfer_global_coarsening.h>

namespace aspect
{
  /**
   * Main class of the Matrix-free method. Here are all the functions for
   * setup, assembly and solving the Stokes system.
   *
   * We need to derive from StokesMatrixFreeHandler to be able to introduce a
   * second template argument for the degree of the Stokes finite
   * element. This way, the main simulator does not need to know about the
   * degree by using a pointer to the base class and we can pick the desired
   * velocity degree at runtime.
   */
  template <int dim, int velocity_degree>
  class StokesMatrixFreeHandlerGlobalCoarseningImplementation: public StokesMatrixFreeHandler<dim>
  {
    public:
      /**
       * Constructor. Give it a reference to the
       * Simulator that owns it, since it needs to make fairly extensive
       * changes to the internals of the simulator.
       */
      StokesMatrixFreeHandlerGlobalCoarseningImplementation(Simulator<dim> &simulator,
                                                            const Parameters<dim> &parameters);

      /**
       * Destructor.
       */
      ~StokesMatrixFreeHandlerGlobalCoarseningImplementation() override = default;

      /**
       * Initialize the matrix-free solver.
       */
      void initialize() override;

      /**
       * Return the name of the solver for screen output.
       */
      std::string name() const override;

      /**
       * Solves the Stokes linear system using the matrix-free
       * solver.
       *
       * @param system_matrix The system matrix. Note that we do not actually
       * use this matrix for this matrix free solver.
       * @param system_rhs The right hand side vector of the system.
       * @param solve_newton_system A flag indicating whether the system to be
       * solved is the normal linear system or the Newton system. If the Newton
       * system is solved, some operations have to change, e.g. the residual
       * is computed differently.
       * @param last_pressure_normalization_adjustment The amount by which the
       * pressure was adjusted to satisfy the chosen pressure normalization. This
       * information is used to undo the normalization before the solve.
       * @param solution_vector The solution vector that will be
       * updated with the new solution. This vector is expected to have the
       * block structure of the full solution vector, and its velocity and
       * pressure blocks will be updated with the new solution.
       *
       * @return A structure that contains information about the solver, like
       * the initial and final residual.
       */
      StokesSolver::SolverOutputs
      solve(const LinearAlgebra::BlockSparseMatrix &system_matrix,
            const LinearAlgebra::BlockVector &system_rhs,
            const bool solve_newton_system,
            const double last_pressure_normalization_adjustment,
            LinearAlgebra::BlockVector &solution_vector) override;

      /**
       * Allocates and sets up the members of the StokesMatrixFreeHandler. This
       * is called by Simulator<dim>::setup_dofs()
       */
      void setup_dofs() override;

      /**
       * Set up the triangulations used by the global coarsening hierarchy.
       */
      void setup_multigrid_hierarchy() override;

      /**
       * Return the triangulations used by the global coarsening hierarchy.
       */
      const std::vector<std::shared_ptr<const Triangulation<dim, dim>>> &
      get_multigrid_triangulations() const override;

      /**
       * Perform various tasks to update the linear system to solve
       * for. Note that we are not assembling a matrix (as this is a
       * matrix-free algorithm), but we are evaluating the material
       * model and storing the information necessary for a later call
       * to solve(). The function can modify @p system_rhs to account
       * for boundary conditions as is necessary for matrix-free methods.
       */
      void assemble(LinearAlgebra::BlockVector &system_rhs) override;

      /**
       * Computes and sets the diagonal for both the mass matrix operator and the A-block
       * operators on each level for the purpose of smoothing inside the multigrid v-cycle.
       */
      void build_preconditioner() override;

      /**
       * Declare parameters.
       */
      static
      void declare_parameters (ParameterHandler &prm);

      /**
       * Parse parameters.
       */
      void parse_parameters (ParameterHandler &prm) override;

      /**
       * Return memory consumption in bytes for all DoFHandler objects.
       */
      std::size_t get_dof_handler_memory_consumption() const override;

      /**
       * Return memory consumption in bytes for all transfer objects.
       */
      std::size_t get_mg_transfer_memory_consumption() const override;

      /**
       * Return memory consumption in bytes for all transfer objects.
       */
      std::size_t get_constraint_memory_consumption() const override;

      /**
       * Return the memory consumption in bytes that are used to store
       * equation data like viscosity to be able to apply the operators.
       */
      std::size_t get_cell_data_memory_consumption() const override;

    private:
      /**
       * Methods for solving the velocity block on the coarsest GMG level.
       */
      enum class VelocityCoarseSolver
      {
        /**
         * Apply the Chebyshev smoother configured for the coarse level.
         */
        chebyshev,
        /**
         * Apply one AMG V-cycle.
         */
        amg,
        /**
         * Solve with CG preconditioned by AMG V-cycles.
         */
        cg_amg
      };

      /**
       * The velocity coarse solver selected in the parameter file.
       */
      VelocityCoarseSolver velocity_coarse_solver;

      /**
       * Select the levels to use and set up the velocity, pressure and
       * viscosity projection DoFHandlers and the Stokes constraints.
       */
      void setup_multigrid_dofs();

      /**
       * Initialize the multigrid level operators and the active Stokes
       * operators using the DoFHandlers and constraints on each level.
       */
      void setup_operators();

      /**
       * Build the velocity and pressure transfers using the level operators
       * to initialize vectors with the correct partitioning.
       */
      void setup_mg_transfers();

      /**
       * Interpolate the projected viscosity on the active mesh to the
       * discontinuous finite element spaces on all retained levels.
       */
      void interpolate_viscosity_to_levels(
        const dealii::LinearAlgebra::distributed::Vector<double> &active_viscosity_vector,
        MGLevelObject<dealii::LinearAlgebra::distributed::Vector<GMGNumberType>> &level_viscosity_vector);

      /**
       * Evaluate the MaterialModel to query information like the viscosity and
       * project this viscosity to the multigrid hierarchy. Also queries
       * other parameters like pressure scaling.
       */
      void evaluate_material_model();

      /**
       * Add correction to system RHS for non-zero boundary condition. See description in
       * StokesMatrixFreeHandler::correct_stokes_rhs() for more information.
       */
      void correct_stokes_rhs(LinearAlgebra::BlockVector &system_rhs);

      /**
       * Print detailed debug information about the GMG solver.
       */
      bool print_details;

      /**
       * If true, it will time the key components of this matrix-free implementation, such as
       * vmult of different matrices, solver IDR with the cheap preconditioner, etc.
       */
      bool do_timings;

      /**
       * Minimum global number of active cells on the coarsest mesh used by GMG.
       */
      unsigned int minimum_coarse_cells;

      /**
       * The max/min of the evaluated viscosities.
       */
      double minimum_viscosity;
      double maximum_viscosity;

      FESystem<dim> fe_v;
      FESystem<dim> fe_p;
      FESystem<dim> fe_projection;

      /**
       * Store the data for the Stokes operator (viscosity, etc.) for the active cells.
       */
      MatrixFreeStokesOperators::OperatorCellData<dim, GMGNumberType> active_cell_data;

      /**
       * Store the data for the Stokes operator (viscosity, etc.) for each multigrid level.
       */
      MGLevelObject<MatrixFreeStokesOperators::OperatorCellData<dim, GMGNumberType>> level_cell_data;

      using StokesMatrixType = MatrixFreeStokesOperators::StokesOperator<dim,velocity_degree,double>;
      using SchurComplementMatrixType = MatrixFreeStokesOperators::MassMatrixOperator<dim,velocity_degree-1,double>;
      using ABlockMatrixType = MatrixFreeStokesOperators::ABlockOperator<dim,velocity_degree,double>;
      using BTBlockOperatorType = MatrixFreeStokesOperators::BTBlockOperator<dim,velocity_degree,double>;
      using GMGSchurComplementMatrixType = MatrixFreeStokesOperators::MassMatrixOperator<dim,velocity_degree-1,GMGNumberType>;
      using GMGABlockMatrixType = MatrixFreeStokesOperators::ABlockOperator<dim,velocity_degree,GMGNumberType>;
      //for weighted bfbt
      using GMGBBlockOperatorType  = MatrixFreeStokesOperators::BBlockOperator<dim,velocity_degree,GMGNumberType>;
      using GMGBTBlockOperatorType = MatrixFreeStokesOperators::BTBlockOperator<dim,velocity_degree,GMGNumberType>;

      StokesMatrixType stokes_matrix;
      ABlockMatrixType A_block_matrix;
      BTBlockOperatorType BT_block;
      SchurComplementMatrixType Schur_complement_block_matrix;

      MGLevelObject<GMGABlockMatrixType> mg_matrices_A_block;
      MGLevelObject<GMGSchurComplementMatrixType> mg_matrices_Schur_complement;

      //for weighted bfbt
      MGLevelObject<GMGBTBlockOperatorType> mg_matrices_BT_block;
      MGLevelObject<GMGBBlockOperatorType> mg_matrices_B_block;

      unsigned int min_level;
      unsigned int max_level;

      std::vector<std::shared_ptr<MatrixFree<dim,double>>> matrix_free_objects;

      std::vector<std::shared_ptr<const Triangulation<dim, dim>>> trias;

      /**
       * Return a mapping that is valid on the (repartitioned copies of the)
       * triangulation at @p level of the global coarsening hierarchy. When
       * mesh deformation is active, this is the corresponding mapping from
       * the mesh deformation handler. The simulator mapping can otherwise be
       * a MappingQCache, which caches geometry information for the cells of
       * the simulator triangulation only and must not be evaluated on other
       * triangulations. In that case an equivalent manifold-based mapping is
       * built and stored in #level_triangulation_mapping.
       */
      const Mapping<dim> &get_level_triangulation_mapping(const unsigned int level);

      /**
       * Storage for the mapping returned by
       * get_level_triangulation_mapping().
       */
      std::unique_ptr<Mapping<dim>> level_triangulation_mapping;

      MGLevelObject<DoFHandler<dim>> dofhandlers_v;
      MGLevelObject<DoFHandler<dim>> dofhandlers_p;
      MGLevelObject<DoFHandler<dim>> dofhandlers_projection;

      MGLevelObject<AffineConstraints<double>> constraints_v;
      MGLevelObject<AffineConstraints<double>> constraints_p;

      MGLevelObject<MGTwoLevelTransfer<dim, dealii::LinearAlgebra::distributed::Vector<GMGNumberType>>> transfers_v;
      MGLevelObject<MGTwoLevelTransfer<dim, dealii::LinearAlgebra::distributed::Vector<GMGNumberType>>> transfers_p;
      std::unique_ptr<GCMGTransferType<dim,GMGNumberType>> mg_transfer_A_block;
      std::unique_ptr<GCMGTransferType<dim,GMGNumberType>> mg_transfer_Schur_complement;

      // For weighted BFBT:
      using BBlockOperatorType     = MatrixFreeStokesOperators::BBlockOperator<dim,velocity_degree,double>;
      using GMGLaplaceType = MatrixFreeStokesOperators::PressureLaplaceOperator<dim,velocity_degree-1,GMGNumberType,
            GMGBBlockOperatorType, GMGBTBlockOperatorType>;
      using LumpedVelocityMassMatrixType    = MatrixFreeStokesOperators::LumpedVelocityMassOperator<dim,velocity_degree,double>;
      using GMGLumpedVelocityMassMatrixType = MatrixFreeStokesOperators::LumpedVelocityMassOperator<dim,velocity_degree,GMGNumberType>;

      MatrixFreeStokesOperators::OperatorCellData<dim, GMGNumberType> active_cell_data_damped;
      MGLevelObject<MatrixFreeStokesOperators::OperatorCellData<dim, GMGNumberType>> level_cell_data_damped;
      MGLevelObject<MatrixFreeStokesOperators::OperatorCellData<dim, GMGNumberType>> level_cell_data_laplace;
      MGLevelObject<MatrixFreeStokesOperators::OperatorCellData<dim, GMGNumberType>> level_cell_data_laplace_damped;

      BBlockOperatorType B_block;
      LumpedVelocityMassMatrixType lumped_velocity_mass_matrix;
      LumpedVelocityMassMatrixType lumped_velocity_mass_matrix_damped;

      GMGLumpedVelocityMassMatrixType lumped_velocity_mass_matrix_finest_grid;
      GMGLumpedVelocityMassMatrixType lumped_velocity_mass_matrix_damped_finest_grid;

      MGLevelObject<GMGLaplaceType> mg_matrices_Laplace;
      MGLevelObject<GMGLaplaceType> mg_matrices_Laplace_damped;
      MGLevelObject<AffineConstraints<double>> constraints_p_laplace;
  };
}

#endif
