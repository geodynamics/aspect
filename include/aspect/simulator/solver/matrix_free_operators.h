// ------------------------------------------------------
//
// SPDX-License-Identifier: GPL-2.0-or-later
//
// SPDX-FileCopyrightText: Copyright (C) 2018-2026 by the ASPECT authors.
//
// This file is part of ASPECT.
//
// Detailed license information governing the source code and
// contributions can be found in the folder LICENSES and in
// LICENSE and CONTRIBUTING.md at the top level directory.
//
// ------------------------------------------------------

#ifndef _aspect_simulator_stokes_matrix_free_operators_h
#define _aspect_simulator_stokes_matrix_free_operators_h

#include <aspect/global.h>
#include <aspect/simulator/solver/interface.h>
#include <aspect/simulator.h>

#include <deal.II/matrix_free/matrix_free.h>
#include <deal.II/matrix_free/operators.h>
#include <deal.II/matrix_free/fe_evaluation.h>

#include <deal.II/multigrid/mg_constrained_dofs.h>
#include <deal.II/multigrid/multigrid.h>
#include <deal.II/multigrid/mg_transfer_matrix_free.h>
#include <deal.II/multigrid/mg_transfer_global_coarsening.templates.h>
#include <deal.II/multigrid/mg_tools.h>
#include <deal.II/multigrid/mg_coarse.h>
#include <deal.II/multigrid/mg_smoother.h>
#include <deal.II/multigrid/mg_matrix.h>

#include <deal.II/lac/vector.h>
#include <deal.II/lac/block_vector.h>
#include <deal.II/lac/la_parallel_vector.h>
#include <deal.II/lac/la_parallel_block_vector.h>

namespace aspect
{
  namespace internal
  {
    /**
     * Matrix-free operators must use deal.II defined vectors, while the rest of the ASPECT
     * software is based on Trilinos vectors. Here we define functions which copy between the
     * vector types.
     */
    namespace ChangeVectorTypes
    {
      void import(aspect::LinearAlgebra::Vector &out,
                  const dealii::LinearAlgebra::ReadWriteVector<double> &rwv,
                  const VectorOperation::values                 operation);

      void copy(aspect::LinearAlgebra::Vector &out,
                const dealii::LinearAlgebra::distributed::Vector<double> &in);

      void copy(dealii::LinearAlgebra::distributed::Vector<double> &out,
                const aspect::LinearAlgebra::Vector &in);

      void copy(aspect::LinearAlgebra::BlockVector &out,
                const dealii::LinearAlgebra::distributed::BlockVector<double> &in);

      void copy(dealii::LinearAlgebra::distributed::BlockVector<double> &out,
                const aspect::LinearAlgebra::BlockVector &in);
    }
  }

  /**
   * This namespace contains all matrix-free operators used in the Stokes solver.
   */
  namespace MatrixFreeStokesOperators
  {

    /**
     * This struct stores the data for the current linear operator that is required to perform
     * matrix-vector products.
     *
     * The members of type Table<2, VectorizedArray<X>> contain values
     * of type X, grouped by cell batch using the VectorizedArray. The
     * table is indexed by the index of the cell batch and quadrature
     * point index.  In other words, you can access the value by
     * <tt>table(cell_batch_index, q_index)[cell_index]</tt>
     */
    template <int dim, typename number>
    struct OperatorCellData
    {
      /**
       * Information on the compressibility of the flow.
       */
      bool is_compressible;

      /**
       * Pressure scaling constant.
       */
      double pressure_scaling;

      /**
       * If true, Newton terms are part of the operator.
       */
      bool enable_newton_derivatives;

      /**
       * If true, plastic dilation terms are part of the operator.
       */
      bool enable_prescribed_dilation;

      /**
       * Symmetrize the Newton system when it's true (i.e., the
       * stabilization is symmetric or SPD).
       */
      bool symmetrize_newton_system;

      /**
       * If true, apply the stabilization on free surface faces.
       */
      bool apply_stabilization_free_surface_faces;

      /**
       * If true, average the Newton factors in each cell.
       */
      bool average_newton_factors;

      /**
       * Table which stores viscosity values for each cell.
       *
       * If the second dimension is of size 1, the viscosity is
       * assumed to be constant per cell.
       */
      Table<2, VectorizedArray<number>> viscosity;

      /**
       * Table which stores the strain rate for each cell to be used
       * for the Newton terms.
       */
      Table<2, SymmetricTensor<2, dim, VectorizedArray<number>>> strain_rate_table;

      /**
       * Table which stores the product of the following three
       * variables: viscosity derivative with respect to pressure,
       * the Newton derivative scaling factor, and the averaging weight.
       */
      Table<2, VectorizedArray<number>> newton_factor_wrt_pressure_table;

      /**
       * Table which stores the product of the following four
       * variables: viscosity derivative with respect to strain rate,
       * newton derivative scaling factor, alpha, and the averaging
       * weight. Here alpha is the spd factor when the stabilization
       * is PD or SPD, otherwise, it is 1.
       */
      Table<2, SymmetricTensor<2, dim, VectorizedArray<number>>>
      newton_factor_wrt_strain_rate_table;

      /**
       * Table which stores the dilation LHS terms. For the definition of this
       * term, see the comments of MaterialModel::PrescribedPlasticDilation::
       * dilation_lhs_term.
       */
      Table<2, VectorizedArray<number>> dilation_lhs_term_table;

      /**
       * Table which stores the product of the plastic dilation derivative
       * with respect to pressure and the Newton derivative scaling factor.
       * Note that the plastic dilation derivative does not include the term
       * $\bar\alpha\alpha / \eta^{ve}$, which is always on the left-hand
       * side no matter if the Newton method is applied.
       */
      Table<2, VectorizedArray<number>>
      dilation_derivative_wrt_pressure_table;

      /**
       * Table which stores the product of the plastic dilation derivative
       * with respect to strain-rate and the Newton derivative scaling factor.
       */
      Table<2, SymmetricTensor<2, dim, VectorizedArray<number>>>
      dilation_derivative_wrt_strain_rate_table;

      /**
       * Table which stores the product of the pressure perturbation
       * and the normalized gravity. The size is n_face_boundary * n_face_q_points,
       * but only those on the free surface are computed and stored.
       */
      Table<2, Tensor<1, dim, VectorizedArray<number>>> free_surface_stabilization_term_table;

      /**
       * Boundary indicators of those boundaries with a free surface.
       */
      std::set<types::boundary_id> free_surface_boundary_indicators;

      /**
       * Determine an estimate for the memory consumption (in bytes) of this
       * object.
       */
      std::size_t
      memory_consumption() const;

      /**
       * Reset the object and free all memory
       */
      void clear();
    };

    /**
     * Evaluate the material model on the active mesh, project viscosities onto
     * @p dof_handler_projection, fill @p active_viscosity_vector and
     * @p active_cell_data.viscosity, and update @p minimum_viscosity /
     * @p maximum_viscosity. @p matrix_free_schur and @p matrix_free_A are used
     * only for DEBUG consistency checks of MatrixFree cell iteration order.
     */
    template <int dim, typename number>
    void fill_active_cell_data(const DoFHandler<dim> &dof_handler,
                               const DoFHandler<dim> &dof_handler_projection,
                               const Introspection<dim> &introspection,
                               const Quadrature<dim> &quadrature_formula,
                               const MaterialModel::Interface<dim> &material_model,
                               const MaterialModel::MaterialAveraging::AveragingOperation &material_averaging,
                               const Mapping<dim> &mapping,
                               const MatrixFree<dim, double> &matrix_free,
                               const MatrixFree<dim, double> &matrix_free_schur,
                               const MatrixFree<dim, double> &matrix_free_A,
                               const LinearAlgebra::BlockVector &current_linearization_point,
                               const MPI_Comm &mpi_comm,
                               dealii::LinearAlgebra::distributed::Vector<double> &active_viscosity_vector,
                               OperatorCellData<dim, number> &active_cell_data,
                               double &minimum_viscosity,
                               double &maximum_viscosity);

    /**
     * Operator for the entire Stokes block.
     */
    template <int dim, int degree_v, typename number>
    class StokesOperator
      : public MatrixFreeOperators::Base<dim, dealii::LinearAlgebra::distributed::BlockVector<number>>
    {
      public:

        /**
         * Constructor.
         */
        StokesOperator ();

        /**
         * Reset object.
         */
        void clear () override;

        /**
         * Pass in a reference to the problem data.
         */
        void set_cell_data (const OperatorCellData<dim,number> &data);

        /**
         * Computes the diagonal of the matrix. Since matrix-free operators have not access
         * to matrix elements, we must apply the matrix-free operator to the unit vectors to
         * recover the diagonal.
         */
        void compute_diagonal () override;

      private:

        /**
         * Performs the application of the matrix-free operator. This function is called by
         * vmult() functions MatrixFreeOperators::Base.
         */
        void apply_add (dealii::LinearAlgebra::distributed::BlockVector<number> &dst,
                        const dealii::LinearAlgebra::distributed::BlockVector<number> &src) const override;

        /**
         * Defines the application of the cell matrix.
         */
        void local_apply (const dealii::MatrixFree<dim, number> &data,
                          dealii::LinearAlgebra::distributed::BlockVector<number> &dst,
                          const dealii::LinearAlgebra::distributed::BlockVector<number> &src,
                          const std::pair<unsigned int, unsigned int> &cell_range) const;

        /**
         * This function doesn't do anything, it's created to use the matrixfree loop.
         */
        void local_apply_face (const dealii::MatrixFree<dim, number> &data,
                               dealii::LinearAlgebra::distributed::BlockVector<number> &dst,
                               const dealii::LinearAlgebra::distributed::BlockVector<number> &src,
                               const std::pair<unsigned int, unsigned int> &face_range) const;

        /**
         * Apply the stabilization on free surface faces.
         */
        void local_apply_boundary_face (const dealii::MatrixFree<dim, number> &data,
                                        dealii::LinearAlgebra::distributed::BlockVector<number> &dst,
                                        const dealii::LinearAlgebra::distributed::BlockVector<number> &src,
                                        const std::pair<unsigned int, unsigned int> &face_range) const;

        /**
         * A pointer to the current cell data that contains viscosity and other required parameters per cell.
         */
        const OperatorCellData<dim,number> *cell_data;
    };



    /**
     * Operator for the B^T block.
     */
    template <int dim, int degree_v, typename number>
    class BTBlockOperator
      : public MatrixFreeOperators::Base<dim, dealii::LinearAlgebra::distributed::BlockVector<number>>
    {
      public:

        /**
         * Constructor.
         */
        BTBlockOperator ();

        /**
         * Reset object.
         */
        void clear () override;

        /**
         * Pass in a reference to the problem data.
         */
        void set_cell_data (const OperatorCellData<dim,number> &data);

        /**
         * Computes the diagonal of the matrix. Since matrix-free operators have not access
         * to matrix elements, we must apply the matrix-free operator to the unit vectors to
         * recover the diagonal.
         */
        void compute_diagonal () override;

      private:

        /**
         * Performs the application of the matrix-free operator. This function is called by
         * vmult() functions MatrixFreeOperators::Base.
         */
        void apply_add (dealii::LinearAlgebra::distributed::BlockVector<number> &dst,
                        const dealii::LinearAlgebra::distributed::BlockVector<number> &src) const override;

        /**
         * Defines the application of the cell matrix.
         */
        void local_apply (const dealii::MatrixFree<dim, number> &data,
                          dealii::LinearAlgebra::distributed::BlockVector<number> &dst,
                          const dealii::LinearAlgebra::distributed::BlockVector<number> &src,
                          const std::pair<unsigned int, unsigned int> &cell_range) const;

        /**
         * This function doesn't do anything, it's created to use the matrixfree loop.
         */
        void local_apply_face (const dealii::MatrixFree<dim, number> &data,
                               dealii::LinearAlgebra::distributed::BlockVector<number> &dst,
                               const dealii::LinearAlgebra::distributed::BlockVector<number> &src,
                               const std::pair<unsigned int, unsigned int> &face_range) const;

        /**
         * A pointer to the current cell data that contains viscosity and other required parameters per cell.
         */
        const OperatorCellData<dim,number> *cell_data;
    };



    /**
     * Operator for the pressure mass matrix used in the block preconditioner
     */
    template <int dim, int degree_p, typename number>
    class MassMatrixOperator
      : public MatrixFreeOperators::Base<dim, dealii::LinearAlgebra::distributed::Vector<number>>
    {
      public:

        /**
         * Constructor
         */
        MassMatrixOperator ();

        /**
         * Reset the object.
         */
        void clear () override;

        /**
         * Initialize the MatrixFree object given in @p mf_storage and use that to
         * initialize this operator.
         */
        void reinit(const Mapping<dim>              &mapping,
                    const DoFHandler<dim>           &dof_handler_v,
                    const DoFHandler<dim>           &dof_handler_p,
                    const AffineConstraints<number> &constraints_v,
                    const AffineConstraints<number> &constraints_p,
                    std::shared_ptr<MatrixFree<dim,double>> mf_storage,
                    const unsigned int level = numbers::invalid_unsigned_int);

        /**
         * Pass in a reference to the problem data.
         */
        void set_cell_data (const OperatorCellData<dim,number> &data);

        /**
         * Computes the diagonal of the matrix. Since matrix-free operators have not access
         * to matrix elements, we must apply the matrix-free operator to the unit vectors to
         * recover the diagonal.
         */
        void compute_diagonal () override;

      private:

        /**
         * Performs the application of the matrix-free operator. This function is called by
         * vmult() functions MatrixFreeOperators::Base.
         */
        void apply_add (dealii::LinearAlgebra::distributed::Vector<number> &dst,
                        const dealii::LinearAlgebra::distributed::Vector<number> &src) const override;

        /**
         * Defines the application of the cell matrix.
         */
        void local_apply (const dealii::MatrixFree<dim, number> &data,
                          dealii::LinearAlgebra::distributed::Vector<number> &dst,
                          const dealii::LinearAlgebra::distributed::Vector<number> &src,
                          const std::pair<unsigned int, unsigned int> &cell_range) const;

        /**
         * This function contains the inner-most operation done on a single cell
         */
        void inner_cell_operation(FEEvaluation<dim,
                                  degree_p,
                                  degree_p+2,
                                  1,
                                  number> &pressure) const;

        /**
         * A pointer to the current cell data that contains viscosity and other required parameters per cell.
         */
        const OperatorCellData<dim,number> *cell_data;
    };

    /**
     * Operator for the A block of the Stokes matrix. The same class is used for both
     * active and level mesh operators.
     */
    template <int dim, int degree_v, typename number>
    class ABlockOperator
      : public MatrixFreeOperators::Base<dim, dealii::LinearAlgebra::distributed::Vector<number>>
    {
      public:

        /**
         * Constructor
         */
        ABlockOperator ();

        /**
         * Reset the operator.
         */
        void clear () override;

        /**
         * Initialize the MatrixFree object given in @p mf_storage and use that to
         * initialize this operator.
         */
        void reinit(const Mapping<dim>              &mapping,
                    const DoFHandler<dim>           &dof_handler_v,
                    const DoFHandler<dim>           &dof_handler_p,
                    const AffineConstraints<number> &constraints_v,
                    const AffineConstraints<number> &constraints_p,
                    std::shared_ptr<MatrixFree<dim,double>> mf_storage,
                    const unsigned int level = numbers::invalid_unsigned_int);
        /**
         * Pass in a reference to the problem data.
         */
        void set_cell_data (const OperatorCellData<dim,number> &data);

        /**
         * Computes the diagonal of the matrix. Since matrix-free operators have not access
         * to matrix elements, we must apply the matrix-free operator to the unit vectors to
         * recover the diagonal.
         */
        void compute_diagonal () override;

        /**
         * Manually set the diagonal inside the matrix-free object. This function is needed
         * when using tangential constraints as the function compute_diagonal() cannot handle
         * non-Dirichlet boundary conditions.
         */
        void set_diagonal (const dealii::LinearAlgebra::distributed::Vector<number> &diag);

        /**
         * Assemble the sparse matrix represented by this operator.
         */
        void assemble_system_matrix(LinearAlgebra::SparseMatrix &system_matrix) const;

        /**
         * For each velocity component $d$ in @p translation_components, test
         * whether the translation $t_d$ (one in all unconstrained degrees of
         * freedom of component $d$, zero elsewhere) is in the nullspace of
         * the operator. For every such $t$, the operator becomes
         * $A + w w^T$ with $w = D t / \sqrt{t^T D t}$, where $D$ is the
         * diagonal of $A$. This makes the operator positive definite, gives
         * $t$ the generalized eigenvalue one with respect to $D$, and leaves
         * all other eigenpairs of $D^{-1}A$ unchanged. The vectors $w$ are
         * updated whenever the diagonal is recomputed.
         *
         * The diagonal must have been computed before calling this function.
         * Returns the number of translations in the nullspace.
         */
        unsigned int
        set_translation_nullspace (const std::vector<unsigned int> &translation_components);

        /**
         * Return the translations $t$ found by set_translation_nullspace().
         */
        const std::vector<dealii::LinearAlgebra::distributed::Vector<number>> &
        get_nullspace_modes () const;

      private:
        /**
         * Compute the vectors $w$ from the nullspace modes and the diagonal.
         */
        void compute_weighted_nullspace_modes ();

        /**
         * Translations in the nullspace of the operator.
         */
        std::vector<dealii::LinearAlgebra::distributed::Vector<number>> nullspace_modes;

        /**
         * The vectors $w$ of the regularization $A + w w^T$.
         */
        std::vector<dealii::LinearAlgebra::distributed::Vector<number>> weighted_nullspace_modes;

        /**
         * Defines the inner-most operator on a single cell batch with
         * the loop over quadrature points.
         */
        void inner_cell_operation(FEEvaluation<dim,
                                  degree_v,
                                  degree_v+1,
                                  dim,
                                  number> &velocity) const;

        /**
         * Defines the operation on a single cell batch including
         * load/store and calls inner_cell_operation().
         */
        void cell_operation(FEEvaluation<dim,
                            degree_v,
                            degree_v+1,
                            dim,
                            number> &velocity) const;

        /**
        * Assemble the local cell matrix for assemble_system_matrix().
        */
        void cell_operation_local(FEEvaluation<dim,
                                  degree_v,
                                  degree_v+1,
                                  dim,
                                  number> &velocity) const;

        /**
         * Performs the application of the matrix-free operator. This
         * function is called by vmult() functions
         * MatrixFreeOperators::Base.
         */
        void apply_add (dealii::LinearAlgebra::distributed::Vector<number> &dst,
                        const dealii::LinearAlgebra::distributed::Vector<number> &src) const override;

        /**
         * Defines the application of the cell matrix.
         */
        void local_apply (const dealii::MatrixFree<dim, number> &data,
                          dealii::LinearAlgebra::distributed::Vector<number> &dst,
                          const dealii::LinearAlgebra::distributed::Vector<number> &src,
                          const std::pair<unsigned int, unsigned int> &cell_range) const;

        /**
         * A pointer to the current cell data that contains viscosity and other required parameters per cell.
         */
        const OperatorCellData<dim,number> *cell_data;

    };



    /**
     * Helper functions for removing translations from the nullspace in the
     * matrix-free solvers. Instead of using the velocity degree of freedom
     * that Simulator::setup_nullspace_constraints() constrains to zero, the
     * solvers solve the singular, consistent system and then shift the
     * solution by a translation so that this degree of freedom is zero.
     */
    namespace NullspaceTranslations
    {
      /**
       * Return the velocity components whose translation (net translation
       * or linear momentum) is removed according to the flags
       * @p nullspace_removal (see Parameters::nullspace_removal).
       */
      std::vector<unsigned int>
      get_removed_translation_components (const unsigned int nullspace_removal,
                                          const unsigned int dim);

      /**
       * For each translation in @p modes, find the degree of freedom that
       * Simulator::setup_nullspace_constraints() constrained in
       * @p constraints (or numbers::invalid_dof_index if there is none),
       * and set the entry of the velocity right hand side @p rhs in this
       * degree of freedom so that @p rhs is orthogonal to the translation.
       * Returns the degrees of freedom found.
       */
      std::vector<types::global_dof_index>
      make_rhs_consistent (aspect::LinearAlgebra::Vector &rhs,
                           const std::vector<dealii::LinearAlgebra::distributed::Vector<double>> &modes,
                           const AffineConstraints<double> &constraints);

      /**
       * Add multiples of the translations in @p modes to the velocity
       * @p solution so that it is zero in @p constrained_dofs, as returned
       * by make_rhs_consistent().
       */
      void
      apply_constraints (dealii::LinearAlgebra::distributed::Vector<double> &solution,
                         const std::vector<dealii::LinearAlgebra::distributed::Vector<double>> &modes,
                         const std::vector<types::global_dof_index> &constrained_dofs);

      /**
       * Set the entries of @p vector in @p constrained_dofs, as returned by
       * make_rhs_consistent(), to zero. This is used to exclude the rows of
       * these degrees of freedom from residuals.
       */
      void
      set_entries_to_zero (dealii::LinearAlgebra::distributed::Vector<double> &vector,
                           const std::vector<types::global_dof_index> &constrained_dofs);
    }
  }

}

#endif
