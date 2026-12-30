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
     * Fill the active Stokes operator coefficients and project viscosity onto
     * @p dof_handler_projection for transfer to the multigrid levels. Return
     * the global viscosity bounds used to limit the projected DGQ1 values.
     * The two block operators share this data and must use the same cell order.
     */
    template <int dim, typename number>
    void
    fill_active_cell_data(const SimulatorAccess<dim> &simulator,
                          const DoFHandler<dim> &dof_handler_projection,
                          const MatrixFree<dim, double> &matrix_free,
                          const MatrixFree<dim, double> &matrix_free_schur,
                          const MatrixFree<dim, double> &matrix_free_A,
                          dealii::LinearAlgebra::distributed::Vector<double> &active_viscosity_vector,
                          OperatorCellData<dim, number> &active_cell_data,
                          double &minimum_viscosity,
                          double &maximum_viscosity);

    /**
     * Fill the coefficients of the velocity and pressure operators on one
     * multigrid level using the viscosity transferred by the solver.
     */
    template <int dim, typename number>
    void
    fill_level_cell_data(const SimulatorAccess<dim> &simulator,
                         const DoFHandler<dim> &dof_handler_projection,
                         const MatrixFree<dim, number> &matrix_free,
                         const dealii::LinearAlgebra::distributed::Vector<number> &level_viscosity_vector,
                         const double minimum_viscosity,
                         const double maximum_viscosity,
                         OperatorCellData<dim, number> &level_cell_data);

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

        /**
         * Treat the velocity degrees of freedom @p dofs like degrees of
         * freedom with a homogeneous Dirichlet constraint: their values in
         * the source vector are ignored and their rows are the identity.
         * This adds the constraints from
         * Simulator::setup_nullspace_constraints() to this operator without
         * adding them to the constraints of the matrix-free object, which
         * the multigrid preconditioner shares. Degrees of freedom that are
         * already constrained in the matrix-free object are skipped.
         */
        void set_pinned_velocity_dofs (const std::vector<types::global_dof_index> &dofs);

      private:

        /**
         * Performs the application of the matrix-free operator. This function is called by
         * vmult() functions MatrixFreeOperators::Base.
         */
        void apply_add (dealii::LinearAlgebra::distributed::BlockVector<number> &dst,
                        const dealii::LinearAlgebra::distributed::BlockVector<number> &src) const override;

        /**
         * Apply the operator without the degrees of freedom set by
         * set_pinned_velocity_dofs().
         */
        void apply_add_unpinned (dealii::LinearAlgebra::distributed::BlockVector<number> &dst,
                                 const dealii::LinearAlgebra::distributed::BlockVector<number> &src) const;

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

        /**
         * Locally owned velocity degrees of freedom set by
         * set_pinned_velocity_dofs(), as local indices into block zero.
         */
        std::vector<unsigned int> pinned_velocity_local_indices;

        /**
         * Whether any process has degrees of freedom set by
         * set_pinned_velocity_dofs().
         */
        bool have_pinned_velocity_dofs;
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
         * For the translation $t$ of each velocity component in
         * @p translation_components, replace the operator $A$ by
         * $A + w w^T$ with $w = D t / \sqrt{t^T D t}$, where $D$ is the
         * diagonal of $A$. The translations must be in the nullspace of
         * $A$, see NullspaceTranslations::find_translations_in_nullspace().
         * The diagonal must already be computed.
         */
        void
        set_translation_nullspace (const std::vector<unsigned int> &translation_components);

        /**
         * Return the translations $t$ given to set_translation_nullspace().
         */
        const std::vector<dealii::LinearAlgebra::distributed::Vector<number>> &
        get_nullspace_modes () const;

        /**
         * Return the velocity component of each translation returned by
         * get_nullspace_modes().
         */
        const std::vector<unsigned int> &
        get_nullspace_components () const;

        /**
         * Return the vectors $w$ of the regularization $A + w w^T$, one for
         * each translation returned by get_nullspace_modes(). The matrix
         * built by assemble_system_matrix() does not contain this term.
         */
        const std::vector<dealii::LinearAlgebra::distributed::Vector<number>> &
        get_weighted_nullspace_modes () const;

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
         * The velocity component of each entry of nullspace_modes.
         */
        std::vector<unsigned int> nullspace_components;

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
     * Helper functions for the matrix-free solvers if translations are in
     * the nullspace of the velocity block. The Stokes operator contains the
     * constraints from Simulator::setup_nullspace_constraints() (see
     * StokesOperator::set_pinned_velocity_dofs()), but the multigrid
     * hierarchy cannot represent them. The velocity block of the
     * preconditioner therefore works with the singular velocity block $A$
     * and maps to and from the constrained space with these functions.
     */
    namespace NullspaceTranslations
    {
      /**
       * Return the velocity components whose translation is in the
       * nullspace of the velocity block $A$ with the given @p constraints.
       * $A$ only contains the strain rate, which is zero for a translation.
       * A translation is therefore in the nullspace if and only if it
       * satisfies the homogeneous version of all constraints.
       *
       * If @p level is given, consider the operator on this multigrid level
       * of @p dof_handler, in which the degrees of freedom in
       * @p refinement_edge_indices are constrained to zero as well.
       */
      template <int dim>
      std::vector<unsigned int>
      find_translations_in_nullspace (const DoFHandler<dim> &dof_handler,
                                      const AffineConstraints<double> &constraints,
                                      const MPI_Comm mpi_communicator,
                                      const unsigned int level = numbers::invalid_unsigned_int,
                                      const IndexSet &refinement_edge_indices = IndexSet());

      /**
       * For each translation $t$ in @p modes, change the entry of
       * @p vector in the corresponding degree of freedom in @p pinned_dofs
       * so that $t^T$ @p vector is zero. The translation must be one in
       * these degrees of freedom.
       *
       * For a symmetric $A$, the solution $u$ of $A u = b'$, where $b'$ is
       * the vector changed in this way, with $u$ zero in @p pinned_dofs,
       * is the solution of the system in which these degrees of freedom are
       * constrained to zero.
       */
      void
      make_orthogonal_to_translations (dealii::LinearAlgebra::distributed::Vector<double> &vector,
                                       const std::vector<dealii::LinearAlgebra::distributed::Vector<double>> &modes,
                                       const std::vector<types::global_dof_index> &pinned_dofs);

      /**
       * Subtract translations in @p modes from @p vector so that it is zero
       * in @p pinned_dofs.
       */
      void
      subtract_translations (dealii::LinearAlgebra::distributed::Vector<double> &vector,
                             const std::vector<dealii::LinearAlgebra::distributed::Vector<double>> &modes,
                             const std::vector<types::global_dof_index> &pinned_dofs);

      /**
       * An approximate inverse of the velocity block in which the degrees
       * of freedom @p pinned_dofs are constrained to zero, built from an
       * approximate inverse @p inverse of the velocity block $A$ without
       * these constraints, which has the translations @p modes in its
       * nullspace. Each application makes the input orthogonal to the
       * translations, applies @p inverse, and subtracts translations from
       * the result so that it is zero in @p pinned_dofs. This requires $A$
       * to be symmetric. That holds for the velocity block used in the
       * preconditioner even if the Stokes operator is not symmetric, for
       * example because of the free surface stabilization, which is why
       * the Stokes operator keeps the constraints instead.
       */
      template <class InverseType>
      class ConstrainedInverseVelocityBlock
      {
        public:
          using VectorType = dealii::LinearAlgebra::distributed::Vector<double>;

          ConstrainedInverseVelocityBlock (const InverseType &inverse,
                                           const std::vector<VectorType> &modes,
                                           const std::vector<types::global_dof_index> &pinned_dofs)
            :
            inverse (inverse),
            modes (modes),
            pinned_dofs (pinned_dofs)
          {
            AssertDimension(modes.size(), pinned_dofs.size());
          }

          void vmult (VectorType &dst,
                      const VectorType &src) const
          {
            if (modes.empty())
              {
                inverse.vmult(dst, src);
                return;
              }

            if (orthogonal_src.size() != src.size())
              orthogonal_src.reinit(src, /*omit_zeroing_entries=*/ true);
            orthogonal_src.copy_locally_owned_data_from(src);

            make_orthogonal_to_translations(orthogonal_src, modes, pinned_dofs);
            inverse.vmult(dst, orthogonal_src);
            subtract_translations(dst, modes, pinned_dofs);
          }

        private:
          const InverseType &inverse;
          const std::vector<VectorType> &modes;
          const std::vector<types::global_dof_index> &pinned_dofs;
          mutable VectorType orthogonal_src;
      };
    }
  }

}

#endif
