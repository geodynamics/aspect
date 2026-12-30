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

#ifndef _aspect_material_model_averaging_h
#define _aspect_material_model_averaging_h

#include <aspect/material_model/interface.h>
#include <aspect/simulator_access.h>

namespace aspect
{
  namespace MaterialModel
  {
    /**
     * An enum to define what kind of averaging operations are implemented.
     * These are:
     *
     * - No averaging, i.e., leave the values as they were provided by the
     * material model.
     *
     * - Arithmetic averaging: Set the values of each output quantity at
     * every quadrature point to \f[ \bar x = \frac 1Q \sum_{q=1}^Q x_q \f]
     * where $x_q$ are the values at the $Q$ quadrature points.
     *
     * - Harmonic averaging: Set the values of each output quantity at every
     * quadrature point to \f[ \bar x = \left(\frac 1Q \sum_{q=1}^Q
     * \frac{1}{x_q}\right)^{-1} \f] where $x_q$ are the values at the $Q$
     * quadrature points.
     *
     * - Geometric averaging: Set the values of each output quantity at
     * every quadrature point to \f[ \bar x = \left(\prod_{q=1}^Q
     * x_q\right)^{1/Q} \f] where $x_q$ are the values at the $Q$ quadrature
     * points.
     *
     * - Pick largest: Set the values of each output quantity at every
     * quadrature point to \f[ \bar x = \max_{1\le q\le Q} x_q \f] where $x_q$
     * are the values at the $Q$ quadrature points.
     *
     * - Log average: Set the values of each output quantity at every
     * quadrature point to \f[ \bar x = {10}^{\frac 1Q \sum_{q=1}^Q \log_{10}
     * x_q} \f] where $x_q$ are the values at the $Q$ quadrature points.
     *
     * - NWD Arithmetic averaging: Set the values of each output quantity at
     * every quadrature point to \f[ \bar x = \frac {\sum_{q=1}^Q W_q * x_q}
     * {\sum_{q=1}^Q W_q} \f] where $x_q$ are the values and $w$ the weights
     * at the $Q$ quadrature points.
     *
     * - NWD Harmonic averaging: Set the values of each output quantity at every
     * quadrature point to \f[ \bar x = \frac{\sum_{q=1}^Q w_q }{ \sum_{q=1}^Q
     * \frac{w_q}{x_q}} \f] where $x_q$ are the values and $w$ the weights at
     * the $Q$ quadrature points.
     *
     * - NWD Geometric averaging: Set the values of each output quantity at
     * every quadrature point to \f[ \bar x = \frac{ \sum_{q=1}^Q w_q x_q}
     * {\sum_{q=1}^Q w_q} \f] where $x_q$ are the values and $w$ the weights
     * at the $Q$ quadrature points.
     */
    enum AveragingOperation
    {
      none,
      arithmetic_average,
      harmonic_average,
      geometric_average,
      pick_largest,
      log_average,
      nwd_arithmetic_average,
      nwd_harmonic_average,
      nwd_geometric_average
    };

    /**
     * A material model that applies an average of the quadrature points in a cell  to
     * a ''base model'' chosen from any of the other available material models.
     * @ingroup MaterialModels
     */

    template <int dim>
    class Averaging : public MaterialModel::Interface<dim>, public ::aspect::SimulatorAccess<dim>
    {
      public:
        /**
         * Initialize the base model at the beginning of the run.
         */
        void initialize() override;

        /**
         * Update the base model at the beginning of each time step.
         */
        void update() override;

        /**
         * Function to compute the material properties in @p out given the
         * inputs in @p in.
         */
        void
        evaluate (const typename Interface<dim>::MaterialModelInputs &in,
                  typename Interface<dim>::MaterialModelOutputs &out) const override;
        /**
         * Method to declare parameters related to depth-dependent model
         */
        static void
        declare_parameters (ParameterHandler &prm);

        /**
         * Method to parse parameters related to depth-dependent model
         */
        void
        parse_parameters (ParameterHandler &prm) override;

        /**
         * Method that indicates whether material is compressible. Depth dependent model is compressible
         * if and only if base model is compressible.
         */
        bool is_compressible () const override;



      private:

        /**
         * Parse a string representing one of the options returned by
         * get_averaging_operation_names(), and return the corresponding
         * AveragingOperation value.
         */
        AveragingOperation
        parse_averaging_operation_name (const std::string &s);

        /**
         * Given the averaging @p operation, a description of where the
         * quadrature points are located on the given cell, and a mapping,
         * perform this operation on all elements of the @p values structure.
         */
        void
        average (const AveragingOperation averaging_operation,
                 const std::vector<Point<dim>>    &position,
                 std::vector<double>           &values_out) const;

        void
        create_additional_named_outputs (MaterialModel::MaterialModelOutputs<dim> &out) const override;

        /**
         * The bell shape limit variable stores the maximum extend of the bell
         * shape for the Normalized Weighed Distance (NWD) averages.
         *
         * This variable is read from the parameter file through a parameter called 'Bell shape limit'.
         */
        double bell_shape_limit;
        /**
         * The averaging operation variable stores the chosen averaging
         * operation.
         *
         * This variable is read from the parameter file through a parameter called 'Averaging operation'.
         */
        AveragingOperation averaging_operation;
        /**
         * Pointer to the material model used as the base model
         */
        std::unique_ptr<MaterialModel::Interface<dim>> base_model;
    };
  }
}

#endif
