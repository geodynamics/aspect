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

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/trilinos_solver.h>
#include <deal.II/lac/trilinos_sparse_matrix.h>
#include <deal.II/matrix_free/matrix_free.h>
#include <deal.II/matrix_free/operators.h>
#include <deal.II/matrix_free/fe_evaluation.h>

#include <deal.II/multigrid/mg_base.h>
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
#include <aspect/simulator/solver/block_stokes_preconditioner.h>

namespace aspect
{
  namespace internal
  {

    /**
      * Applies the coarse grid solve with a mean value nullspace removal.
      * Used in w-BFBT A bfbt BC^{-1}B^T v-cycle.
      */
    template <typename VectorType>
    class MGCoarseGridApplySmootherRemoveNullspace: public dealii::MGCoarseGridBase<VectorType>
    {
      public:
        virtual void operator()(const unsigned int level,
                                VectorType &dst,
                                const VectorType &src) const override;
        void initialize(const dealii::MGCoarseGridApplySmoother<VectorType> &coarse_grid_solver,
                        const dealii::AffineConstraints<double> &constraints);
      private:
        const dealii::MGCoarseGridApplySmoother<VectorType> *coarse_grid_solver=nullptr;
        const dealii::AffineConstraints<double> *constraints=nullptr;
    };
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
    * Operator for the B block.
    */
    template <int dim, int degree_v, typename number>
    class BBlockOperator
      : public MatrixFreeOperators::Base<dim, dealii::LinearAlgebra::distributed::BlockVector<number>>
    {
      public:

        /**
         * Constructor.
         */
        BBlockOperator ();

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
     * The triple product BC^{-1}B^T where C is the
     * lumped velocity mass matrix weighted by the
     * square root of viscosity. This triple product is used
     * in the Weighted BFBT implementation, but only ever
     * on the finest level of the GMG v cycle, and
     * only if a part of the boundary does not prescribe a normal velocity.
     * Otherwise, a pressure Laplace operator viscosity weighted is used in place.
     */
    template<class BOperatorType, class BTOperatorType>
    class BC_invBT_Operator
    {
      public:
        /**
         * Constructor.
         *
         * @param B_operator Operator for the B block.
         * @param BT_operator Operator for the B^T block.
         * @param inverse_lumped_velocity_mass_matrix The diagonal
         * of C^{-1}, which is the inverse viscosity weighted lumped velocity
         * mass matrix's diagonal.
         */
        BC_invBT_Operator(
          const BOperatorType &B_operator,
          const BTOperatorType &BT_operator,
          const dealii::LinearAlgebra::distributed::Vector<double> &inverse_lumped_velocity_mass_matrix):
          B_operator(B_operator),
          BT_operator(BT_operator),
          inverse_lumped_velocity_mass_matrix(inverse_lumped_velocity_mass_matrix)
        {}
        void vmult(dealii::LinearAlgebra::distributed::Vector<double> &dst,
                   const dealii::LinearAlgebra::distributed::Vector<double> &src) const;
      private:
        const BOperatorType &B_operator;
        const BTOperatorType &BT_operator;
        const dealii::LinearAlgebra::distributed::Vector<double> &inverse_lumped_velocity_mass_matrix;
    };
    /**
     * Operator for the pressure Laplace operator used in the BFBT preconditioner. Matrix is weighted by
     * the square root of the viscosity.
     */
    template <int dim, int degree_p, typename number, class BOperatorType, class BTOperatorType>
    class PressureLaplaceOperator
      : public MatrixFreeOperators::Base<dim, dealii::LinearAlgebra::distributed::Vector<number>>
    {
      public:

        /**
         * Constructor
         */
        PressureLaplaceOperator ();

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

        /**
         * For the finest grid, (Blumped(M_v)^{-1}B^T)'s action is represented
         * as a triple product rather than discretized as a viscosity
         * weighted pressure laplace operator. This is consistent
         * with the treatment given by Rudi et al (2017).
         */
        void set_BCinvBT(const BOperatorType &B,
                         const BTOperatorType &BT,
                         const dealii::LinearAlgebra::distributed::Vector<double> &inverse_lumped_velocity_mass_matrix);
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

        /**
         * A pointer to the triple product BC^{-1}B^T, where C is the lumped velocity mass matrix
         * weighted by the square root of viscosity. This is part of the weighted BFBT Schur complement
         * approximation. Note that even when weighted BFBT is used, this should be a nullptr unless
         * BC^{-1}B^T is used on the finest level, which is only when there exists a part of the boundary
         * that does not prescribe a normal velocity.
         */
        std::unique_ptr<BC_invBT_Operator<BOperatorType, BTOperatorType>> BCinvBTOperator;
    };

    template <int dim, int degree_v, typename number>
    class LumpedVelocityMassOperator
      : public MatrixFreeOperators::Base<dim, dealii::LinearAlgebra::distributed::Vector<number>>
    {
      public:

        /**
         * Constructor
         */
        LumpedVelocityMassOperator ();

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

      private:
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
     * Approximates the Schur Complement with Weighted BFBT given by Rudi et al (2017).
     * S_inv_wbfbt=(BC^{-1}B^T)^{-1}(BC^{-1}AD^{-1}B^T)(BD^{-1}B^T)^{-1}, where C and
     * D are both viscosity weighted lumped velocity mass matrices, potentially differing with
     * due to boundary corrections. BC^{-1}B^T and BD^{-1}B^T are only represented via triple
     * products when there exists a part of the boundary where normal velocity is not prescribed, otherwise
     * the GMG v cycle cosists of a discretized pressure Laplace operator.
     */
    template <class StokesMatrixType, class AOperatorType, class BOperatorType, class BTOperatorType, class VectorType, class PreconditionerMp>
    class WeightedBFBT: public internal::SchurComplementOperator<VectorType>
    {
      public:
        /**
         * Constructor.
         * @param mp_preconditioner A GMG v-cycle approximating the
         * inverse of the BC^{-1}B^T operator.
         * @param lumped_velocity_mass_matrix Lumped velocity mass matrix used in weighted BFBT.
         * @param system_matrix The Stokes operator of the form
         * [A B^T
         *  B 0].
         * @param A_operator The velocity block operator.
         * @param B_operator The B block operator.
         * @param BT_operator The B^T block operator.
         * @param constraints Affineconstraints used for boundary corrections.
         * @param pressure_laplace_has_nullspace Flag that determines how boundary conditions are handled for the
         * pressure Laplace operator.
         */
        WeightedBFBT(const PreconditionerMp &mp_preconditioner,
                     const PreconditionerMp &mp_preconditioner_damped,
                     const dealii::LinearAlgebra::distributed::Vector<double> &lumped_velocity_mass_matrix,
                     const dealii::LinearAlgebra::distributed::Vector<double> &lumped_velocity_mass_matrix_damped,
                     const StokesMatrixType &system_matrix,
                     const AOperatorType &A_operator,
                     const BOperatorType &B_operator,
                     const BTOperatorType &BT_operator,
                     const dealii::AffineConstraints<double> &constraints,
                     const bool pressure_laplace_has_nullspace);

        void vmult(VectorType &dst,
                   const VectorType &src) const override;

        unsigned int n_iterations() const override;

      private:
        mutable unsigned int n_iterations_;
        const PreconditionerMp &mp_preconditioner;
        const PreconditionerMp &mp_preconditioner_damped;
        const dealii::LinearAlgebra::distributed::Vector<double> &lumped_velocity_mass_matrix;
        const dealii::LinearAlgebra::distributed::Vector<double> &lumped_velocity_mass_matrix_damped;
        const StokesMatrixType &system_matrix;
        const AOperatorType &A_operator;
        const BOperatorType &B_operator;
        const BTOperatorType &BT_operator;
        const dealii::AffineConstraints<double> &constraints;
        const bool pressure_laplace_has_nullspace;
    };
  }

}

#endif
