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

#ifndef _aspect_simulator_solver_stokes_matrix_free_h
#define _aspect_simulator_solver_stokes_matrix_free_h

#include <aspect/global.h>
#include <aspect/parameters.h>
#include <aspect/simulator/solver/interface.h>

namespace aspect
{
  /**
   * Typedef for the number type for the multigrid operators. Can be either float or double.
   */
  using GMGNumberType = double;

  /**
   * Base class for matrix-free Stokes solvers that use geometric multigrid.
   * Local smoothing uses the refinement levels of the simulator triangulation.
   * Global coarsening uses a separate triangulation for each level.
   *
   * create_matrix_free_solver() selects the implementation and velocity
   * polynomial degree at runtime.
   */
  template <int dim>
  class StokesMatrixFreeHandler: public StokesSolver::Interface<dim>
  {
    public:
      /**
       * Set up the DoFHandlers, constraints, matrix-free operators, and
       * multigrid transfers for the current mesh.
       */
      virtual void setup_dofs()=0;

      /**
       * Create the sequence of triangulations for global coarsening.
       * The default implementation does nothing, as required for local smoothing.
       */
      virtual void setup_multigrid_hierarchy();

      /**
       * Return the sequence of triangulations for global coarsening.
       * The local smoothing implementation throws an exception.
       */
      virtual const std::vector<std::shared_ptr<const Triangulation<dim, dim>>> &
      get_multigrid_triangulations() const = 0;

      /**
       * Update the matrix-free operators after mesh deformation, evaluate
       * the material coefficients, and correct @p system_rhs for
       * inhomogeneous constraints.
       */
      virtual void assemble(LinearAlgebra::BlockVector &system_rhs)=0;

      /**
       * Computes and sets the diagonal for both the mass matrix
       * operator and the A-block operators on each level for the
       * purpose of smoothing inside the multigrid v-cycle.
       */
      virtual void build_preconditioner()=0;

      /**
       * Declare parameters necessary for this solver.
       */
      static
      void declare_parameters (ParameterHandler &prm);

      /**
       * Return memory consumption in bytes for all DoFHandler objects.
       */
      virtual std::size_t get_dof_handler_memory_consumption() const = 0;

      /**
       * Return memory consumption in bytes for all transfer objects.
       */
      virtual std::size_t get_mg_transfer_memory_consumption() const = 0;

      /**
       * Return the memory used by the velocity and pressure constraints
       * in bytes.
       */
      virtual std::size_t get_constraint_memory_consumption() const = 0;

      /**
       * Return the memory consumption in bytes that are used to store
       * equation data like viscosity to be able to apply the operators.
       */
      virtual std::size_t get_cell_data_memory_consumption() const = 0;
  };

  /**
   * Create an instance of the StokesMatrixFreeHandler based on the input parameters.
   */
  template <int dim>
  std::unique_ptr<StokesMatrixFreeHandler<dim>> create_matrix_free_solver(Simulator<dim> &simulator, const Parameters<dim> &parameters);



}

#endif
