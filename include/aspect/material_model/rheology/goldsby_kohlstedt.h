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

#ifndef _aspect_material_model_rheology_goldsby_kohlstedt_h
#define _aspect_material_model_rheology_goldsby_kohlstedt_h

#include <aspect/global.h>
#include <aspect/simulator_access.h>

namespace aspect
{
  namespace MaterialModel
  {
    namespace Rheology
    {
      /**
       * A class that computes the viscosity of ice I from the composite
       * flow law of Goldsby and Kohlstedt (2001), J. Geophys. Res. 106(B6),
       * 11017-11030, doi: 10.1029/2000JB900336, eq. 3:
       *
       *   edot = edot_diff + (1/edot_basal + 1/edot_gbs)^(-1) + edot_disl,
       *
       * where all four mechanisms are evaluated at the same stress. Each
       * mechanism i except diffusional flow follows the power law
       *
       *   edot_i = A_i sigma^n_i d^(-p_i) exp(-(Q_i + PV)/(RT)),
       *
       * and the parameters of dislocation creep and grain boundary sliding
       * change above a transition temperature. Diffusional flow follows
       * eq. 4 of the paper, which combines volume and grain boundary
       * diffusion:
       *
       *   edot_diff = 42 sigma V_m/(R T d^2) (D_v + pi delta D_b / d) exp(-PV/(RT)).
       *
       * The flow law is formulated in terms of the differential stress
       * sigma and axial strain rate edot of the uniaxial experiments. They
       * are converted to the square roots of the second invariants of the
       * deviatoric stress and strain rate tensors, tau_ii and edot_ii,
       * assuming uniaxial deformation of an incompressible material:
       * sigma = sqrt(3) tau_ii and edot = 2/sqrt(3) edot_ii.
       *
       * Because the stress exponents of the mechanisms differ, the stress
       * that produces a given strain rate is computed iteratively.
       */
      template <int dim>
      class GoldsbyKohlstedt : public ::aspect::SimulatorAccess<dim>
      {
        public:
          /**
           * Constructor.
           */
          GoldsbyKohlstedt();

          /**
           * Declare the parameters this class takes through input files.
           * The parameters are declared in a subsection `Goldsby Kohlstedt'
           * of the current subsection.
           */
          static
          void
          declare_parameters (ParameterHandler &prm);

          /**
           * Read the parameters from the parameter file.
           */
          void
          parse_parameters (ParameterHandler &prm);

          /**
           * Compute the viscosity for the square root of the second
           * invariant of the deviatoric strain rate tensor @p strain_rate.
           * The viscosity is defined as tau_ii / (2 edot_ii), where tau_ii is
           * the square root of the second invariant of the deviatoric stress
           * tensor that produces this strain rate.
           */
          double
          compute_viscosity (const double strain_rate,
                             const double pressure,
                             const double temperature,
                             const unsigned int composition) const;

          /**
           * Compute the square root of the second invariant of the deviatoric
           * strain rate tensor for the square root of the second invariant
           * of the deviatoric stress tensor @p stress. This is the inverse of
           * the relation used in compute_viscosity().
           */
          double
          compute_strain_rate (const double stress,
                               const double pressure,
                               const double temperature,
                               const unsigned int composition) const;

        private:
          /**
           * The logarithms of the factors B_i in edot_i = B_i sigma^n_i
           * for each of the four mechanisms at a given pressure, temperature
           * and composition, and the stress exponents n_i. Strain rates
           * and differential stresses are in SI units.
           */
          struct LogCoefficients
          {
            double log_B_diffusion;
            double log_B_dislocation;
            double log_B_grain_boundary_sliding;
            double log_B_basal_slip;
            double n_dislocation;
            double n_grain_boundary_sliding;
            double n_basal_slip;
          };

          /**
           * Compute the coefficients of the flow law at the given conditions.
           */
          LogCoefficients
          compute_log_coefficients (const double pressure,
                                    const double temperature,
                                    const unsigned int composition) const;

          /**
           * Compute the logarithm of the axial strain rate of the composite
           * flow law for the logarithm of the differential stress
           * @p log_stress, and the derivative of this logarithm with
           * respect to @p log_stress.
           */
          std::pair<double, double>
          compute_log_strain_rate (const double log_stress,
                                   const LogCoefficients &c) const;

          /**
           * Grain size d.
           */
          std::vector<double> grain_sizes;

          /**
           * Diffusional flow parameters: molar volume V_m, prefactors and
           * activation energies of the volume and grain boundary diffusion
           * coefficients, and grain boundary width delta.
           */
          std::vector<double> molar_volumes;
          std::vector<double> volume_diffusion_prefactors;
          std::vector<double> volume_diffusion_activation_energies;
          std::vector<double> grain_boundary_widths;
          std::vector<double> grain_boundary_diffusion_prefactors;
          std::vector<double> grain_boundary_diffusion_activation_energies;

          /**
           * Dislocation creep parameters below and above the transition
           * temperature.
           */
          std::vector<double> dislocation_prefactors;
          std::vector<double> dislocation_activation_energies;
          std::vector<double> dislocation_prefactors_above_transition;
          std::vector<double> dislocation_activation_energies_above_transition;
          std::vector<double> dislocation_stress_exponents;
          std::vector<double> dislocation_transition_temperatures;

          /**
           * Grain boundary sliding parameters below and above the transition
           * temperature.
           */
          std::vector<double> gbs_prefactors;
          std::vector<double> gbs_activation_energies;
          std::vector<double> gbs_prefactors_above_transition;
          std::vector<double> gbs_activation_energies_above_transition;
          std::vector<double> gbs_stress_exponents;
          std::vector<double> gbs_grain_size_exponents;
          std::vector<double> gbs_transition_temperatures;

          /**
           * Basal slip parameters.
           */
          std::vector<double> basal_slip_prefactors;
          std::vector<double> basal_slip_activation_energies;
          std::vector<double> basal_slip_stress_exponents;

          /**
           * Activation volume V, used for all mechanisms.
           */
          std::vector<double> activation_volumes;
      };
    }
  }
}
#endif
