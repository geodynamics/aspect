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


#include <aspect/material_model/rheology/goldsby_kohlstedt.h>
#include <aspect/utilities.h>

#include <deal.II/base/parameter_handler.h>

#include <array>


namespace aspect
{
  namespace MaterialModel
  {
    namespace Rheology
    {
      namespace
      {
        /**
         * Compute log(sum(exp(a_i))) without overflow or underflow.
         */
        template <std::size_t N>
        double
        log_sum_exp (const std::array<double, N> &a)
        {
          const double a_max = *std::max_element(a.begin(), a.end());
          double sum = 0.;
          for (const double a_i : a)
            sum += std::exp(a_i - a_max);
          return a_max + std::log(sum);
        }
      }



      template <int dim>
      GoldsbyKohlstedt<dim>::GoldsbyKohlstedt ()
        = default;



      template <int dim>
      typename GoldsbyKohlstedt<dim>::LogCoefficients
      GoldsbyKohlstedt<dim>::compute_log_coefficients (const double pressure,
                                                       const double temperature,
                                                       const unsigned int composition) const
      {
        const unsigned int j = composition;
        const double RT = constants::gas_constant * temperature;
        const double PV = pressure * activation_volumes[j];
        const double d = grain_sizes[j];

        LogCoefficients c;

        // Diffusional flow (eq. 4 of Goldsby and Kohlstedt, 2001), with the
        // pressure dependence of the other mechanisms.
        const double volume_diffusivity = volume_diffusion_prefactors[j]
                                          * std::exp(-volume_diffusion_activation_energies[j] / RT);
        const double grain_boundary_diffusivity = grain_boundary_diffusion_prefactors[j]
                                                  * std::exp(-grain_boundary_diffusion_activation_energies[j] / RT);
        c.log_B_diffusion = std::log(42. * molar_volumes[j] / (RT * d * d)
                                     * (volume_diffusivity + numbers::PI * grain_boundary_widths[j] / d * grain_boundary_diffusivity))
                            - PV / RT;

        // Dislocation creep
        const bool dislocation_above_transition = (temperature >= dislocation_transition_temperatures[j]);
        const double dislocation_prefactor = (dislocation_above_transition
                                              ?
                                              dislocation_prefactors_above_transition[j]
                                              :
                                              dislocation_prefactors[j]);
        const double dislocation_activation_energy = (dislocation_above_transition
                                                      ?
                                                      dislocation_activation_energies_above_transition[j]
                                                      :
                                                      dislocation_activation_energies[j]);
        c.log_B_dislocation = std::log(dislocation_prefactor) - (dislocation_activation_energy + PV) / RT;
        c.n_dislocation = dislocation_stress_exponents[j];

        // Grain boundary sliding
        const bool gbs_above_transition = (temperature >= gbs_transition_temperatures[j]);
        const double gbs_prefactor = (gbs_above_transition
                                      ?
                                      gbs_prefactors_above_transition[j]
                                      :
                                      gbs_prefactors[j]);
        const double gbs_activation_energy = (gbs_above_transition
                                              ?
                                              gbs_activation_energies_above_transition[j]
                                              :
                                              gbs_activation_energies[j]);
        c.log_B_grain_boundary_sliding = std::log(gbs_prefactor) - gbs_grain_size_exponents[j] * std::log(d)
                                         - (gbs_activation_energy + PV) / RT;
        c.n_grain_boundary_sliding = gbs_stress_exponents[j];

        // Basal slip
        c.log_B_basal_slip = std::log(basal_slip_prefactors[j]) - (basal_slip_activation_energies[j] + PV) / RT;
        c.n_basal_slip = basal_slip_stress_exponents[j];

        return c;
      }



      template <int dim>
      std::pair<double, double>
      GoldsbyKohlstedt<dim>::compute_log_strain_rate (const double log_stress,
                                                      const LogCoefficients &c) const
      {
        // Logarithms of the strain rates of the individual mechanisms.
        const double l_diffusion = c.log_B_diffusion + log_stress;
        const double l_dislocation = c.log_B_dislocation + c.n_dislocation * log_stress;
        const double l_gbs = c.log_B_grain_boundary_sliding + c.n_grain_boundary_sliding * log_stress;
        const double l_basal = c.log_B_basal_slip + c.n_basal_slip * log_stress;

        // Basal slip and grain boundary sliding act sequentially:
        // edot_h = (1/edot_basal + 1/edot_gbs)^(-1). Its logarithmic
        // derivative is the weighted mean of the two stress exponents.
        const double l_sequential = -log_sum_exp(std::array<double, 2> {{-l_basal, -l_gbs}});
        const double w_basal = std::exp(-l_basal + l_sequential);
        const double w_gbs = std::exp(-l_gbs + l_sequential);
        const double n_sequential = c.n_basal_slip * w_basal + c.n_grain_boundary_sliding * w_gbs;

        // The total strain rate is the sum of diffusional flow, the sequential
        // mechanism, and dislocation creep.
        const double l_total = log_sum_exp(std::array<double, 3> {{l_diffusion, l_sequential, l_dislocation}});
        const double dl_total = 1.0 * std::exp(l_diffusion - l_total)
                                + n_sequential * std::exp(l_sequential - l_total)
                                + c.n_dislocation * std::exp(l_dislocation - l_total);

        return std::make_pair(l_total, dl_total);
      }



      template <int dim>
      double
      GoldsbyKohlstedt<dim>::compute_strain_rate (const double stress,
                                                  const double pressure,
                                                  const double temperature,
                                                  const unsigned int composition) const
      {
        // Convert from the second invariant to the differential stress and back
        // from the axial strain rate to the second invariant.
        const LogCoefficients c = compute_log_coefficients(pressure, temperature, composition);
        const double log_axial_strain_rate = compute_log_strain_rate(std::log(std::sqrt(3.) * stress), c).first;
        return 0.5 * std::sqrt(3.) * std::exp(log_axial_strain_rate);
      }



      template <int dim>
      double
      GoldsbyKohlstedt<dim>::compute_viscosity (const double strain_rate,
                                                const double pressure,
                                                const double temperature,
                                                const unsigned int composition) const
      {
        Assert (strain_rate > 0., ExcMessage("The strain rate needs to be positive."));
        Assert (temperature > 0., ExcMessage("The temperature needs to be positive."));

        const LogCoefficients c = compute_log_coefficients(pressure, temperature, composition);

        // The axial strain rate that corresponds to the given second invariant.
        const double log_target = std::log(2. / std::sqrt(3.) * strain_rate);

        // We look for the root of g(x) = ln(edot(exp(x))) - ln(edot_target),
        // where x is the logarithm of the differential stress. g is strictly
        // increasing, so we bracket the root and use Newton's method, falling
        // back to bisection whenever a Newton step leaves the bracket.
        //
        // Upper bound: the total strain rate is at least that of diffusional
        // flow, of dislocation creep, and of the sequential mechanism, and the
        // sequential mechanism is at least half as fast as the slower of
        // basal slip and grain boundary sliding.
        const double log_2 = std::log(2.);
        double x_upper = std::min({log_target - c.log_B_diffusion,
                                   (log_target - c.log_B_dislocation) / c.n_dislocation,
                                   std::max((log_target + log_2 - c.log_B_basal_slip) / c.n_basal_slip,
                                            (log_target + log_2 - c.log_B_grain_boundary_sliding) / c.n_grain_boundary_sliding)
                                  });

        // Lower bound: the total strain rate is at most the sum of diffusional
        // flow, dislocation creep and grain boundary sliding, so it is below
        // the target if each of them is below a third of the target.
        const double log_3 = std::log(3.);
        double x_lower = std::min({log_target - log_3 - c.log_B_diffusion,
                                   (log_target - log_3 - c.log_B_dislocation) / c.n_dislocation,
                                   (log_target - log_3 - c.log_B_grain_boundary_sliding) / c.n_grain_boundary_sliding
                                  });

        double x = x_upper;
        const unsigned int max_iterations = 200;
        unsigned int iteration = 0;
        for (; iteration < max_iterations; ++iteration)
          {
            const std::pair<double, double> log_strain_rate = compute_log_strain_rate(x, c);
            const double g = log_strain_rate.first - log_target;

            if (std::abs(g) < 1e-12)
              break;

            if (g > 0.)
              x_upper = x;
            else
              x_lower = x;

            double x_new = x - g / log_strain_rate.second;
            if (!(x_new > x_lower && x_new < x_upper))
              x_new = 0.5 * (x_lower + x_upper);

            if (std::abs(x_new - x) < 1e-14 * std::max(1., std::abs(x)))
              {
                x = x_new;
                break;
              }
            x = x_new;
          }

        AssertThrow (iteration < max_iterations,
                     ExcMessage ("The stress in the Goldsby-Kohlstedt flow law did not converge within "
                                 + Utilities::to_string(max_iterations) + " iterations. Temperature, "
                                 "pressure and strain rate are " + Utilities::to_string(temperature) + " K, "
                                 + Utilities::to_string(pressure) + " Pa, " + Utilities::to_string(strain_rate) + " 1/s."));

        // Convert the differential stress to the second invariant of the deviatoric stress.
        const double stress = std::exp(x) / std::sqrt(3.);
        return 0.5 * stress / strain_rate;
      }



      template <int dim>
      void
      GoldsbyKohlstedt<dim>::declare_parameters (ParameterHandler &prm)
      {
        prm.enter_subsection("Goldsby Kohlstedt");
        {
          const std::string list_description = "List of values for background material and compositional "
                                               "fields, for a total of N+1 values, where N is the number of all "
                                               "compositional fields or only those corresponding to chemical "
                                               "compositions. If only one value is given, then all use the same value. ";

          prm.declare_entry ("Grain sizes", "6.55e-4",
                             Patterns::List(Patterns::Double (0.)),
                             "The grain size $d$. " + list_description +
                             "The default value gives a diffusional flow viscosity of "
                             "\\SI{1e14}{\\pascal\\second} at \\SI{273}{\\kelvin} and zero pressure "
                             "with the default parameters. "
                             "Units: \\si{\\meter}.");

          // Diffusional flow, eq. 4 and Table 6 of Goldsby and Kohlstedt (2001)
          prm.declare_entry ("Molar volumes", "1.97e-5",
                             Patterns::List(Patterns::Double (0.)),
                             "The molar volume $V_m$ in the diffusional flow law. " + list_description +
                             "Units: \\si{\\meter\\cubed\\per\\mole}.");
          prm.declare_entry ("Volume diffusion prefactors", "9.10e-4",
                             Patterns::List(Patterns::Double (0.)),
                             "The prefactor $D_{0,v}$ of the volume diffusion coefficient. " + list_description +
                             "Units: \\si{\\meter\\squared\\per\\second}.");
          prm.declare_entry ("Volume diffusion activation energies", "59.4e3",
                             Patterns::List(Patterns::Double (0.)),
                             "The activation energy $Q_v$ of the volume diffusion coefficient. " + list_description +
                             "Units: \\si{\\joule\\per\\mole}.");
          prm.declare_entry ("Grain boundary widths", "9.04e-10",
                             Patterns::List(Patterns::Double (0.)),
                             "The grain boundary width $\\delta$. " + list_description +
                             "Units: \\si{\\meter}.");
          prm.declare_entry ("Grain boundary diffusion prefactors", "6e-4",
                             Patterns::List(Patterns::Double (0.)),
                             "The prefactor $D_{0,b}$ of the grain boundary diffusion coefficient. "
                             "Goldsby and Kohlstedt (2001) estimate upper bounds of "
                             "\\SI{5.8e-4}{\\meter\\squared\\per\\second} and "
                             "\\SI{8.4e-4}{\\meter\\squared\\per\\second} from their experiments, "
                             "and use \\SI{6e-4}{\\meter\\squared\\per\\second}. " + list_description +
                             "Units: \\si{\\meter\\squared\\per\\second}.");
          prm.declare_entry ("Grain boundary diffusion activation energies", "49e3",
                             Patterns::List(Patterns::Double (0.)),
                             "The activation energy $Q_b$ of the grain boundary diffusion coefficient. " + list_description +
                             "Units: \\si{\\joule\\per\\mole}.");

          // Dislocation creep, Table 5
          prm.declare_entry ("Prefactors for dislocation creep", "4e-19",
                             Patterns::List(Patterns::Double (0.)),
                             "The prefactor $A$ of dislocation creep below the transition temperature. "
                             "The default value is \\SI{4.0e5}{\\mega\\pascal}$^{-4}$ \\si{\\per\\second} "
                             "converted to units of \\si{\\pascal}. " + list_description +
                             "Units: \\si{\\pascal}$^{-n}$ \\si{\\per\\second}.");
          prm.declare_entry ("Activation energies for dislocation creep", "60e3",
                             Patterns::List(Patterns::Double (0.)),
                             "The activation energy $Q$ of dislocation creep below the transition temperature. "
                             + list_description +
                             "Units: \\si{\\joule\\per\\mole}.");
          prm.declare_entry ("Prefactors for dislocation creep above transition temperature", "6e4",
                             Patterns::List(Patterns::Double (0.)),
                             "The prefactor $A$ of dislocation creep above the transition temperature. "
                             "The default value is \\SI{6.0e28}{\\mega\\pascal}$^{-4}$ \\si{\\per\\second} "
                             "converted to units of \\si{\\pascal}. " + list_description +
                             "Units: \\si{\\pascal}$^{-n}$ \\si{\\per\\second}.");
          prm.declare_entry ("Activation energies for dislocation creep above transition temperature", "180e3",
                             Patterns::List(Patterns::Double (0.)),
                             "The activation energy $Q$ of dislocation creep above the transition temperature. "
                             "Table 5 of Goldsby and Kohlstedt (2001) lists 18 kJ/mol, but their text and "
                             "Figure 6 give about 180 kJ/mol. " + list_description +
                             "Units: \\si{\\joule\\per\\mole}.");
          prm.declare_entry ("Stress exponents for dislocation creep", "4.0",
                             Patterns::List(Patterns::Double (0.)),
                             "The stress exponent $n$ of dislocation creep. " + list_description +
                             "Units: None.");
          prm.declare_entry ("Transition temperatures for dislocation creep", "258",
                             Patterns::List(Patterns::Double (0.)),
                             "The temperature above which the dislocation creep parameters for high "
                             "temperatures are used. The viscosity is discontinuous at this temperature. "
                             + list_description +
                             "Units: \\si{\\kelvin}.");

          // Grain boundary sliding, Table 5
          prm.declare_entry ("Prefactors for grain boundary sliding", "6.18108e-14",
                             Patterns::List(Patterns::Double (0.)),
                             "The prefactor $A$ of grain boundary sliding below the transition temperature. "
                             "The default value is \\SI{3.9e-3}{\\mega\\pascal}$^{-1.8}$ "
                             "\\si{\\meter}$^{1.4}$ \\si{\\per\\second} converted to units of \\si{\\pascal}. "
                             + list_description +
                             "Units: \\si{\\pascal}$^{-n}$ \\si{\\meter}$^{p}$ \\si{\\per\\second}.");
          prm.declare_entry ("Activation energies for grain boundary sliding", "49e3",
                             Patterns::List(Patterns::Double (0.)),
                             "The activation energy $Q$ of grain boundary sliding below the transition "
                             "temperature. " + list_description +
                             "Units: \\si{\\joule\\per\\mole}.");
          prm.declare_entry ("Prefactors for grain boundary sliding above transition temperature", "4.75468e15",
                             Patterns::List(Patterns::Double (0.)),
                             "The prefactor $A$ of grain boundary sliding above the transition temperature. "
                             "The default value is \\SI{3.0e26}{\\mega\\pascal}$^{-1.8}$ "
                             "\\si{\\meter}$^{1.4}$ \\si{\\per\\second} converted to units of \\si{\\pascal}. "
                             + list_description +
                             "Units: \\si{\\pascal}$^{-n}$ \\si{\\meter}$^{p}$ \\si{\\per\\second}.");
          prm.declare_entry ("Activation energies for grain boundary sliding above transition temperature", "192e3",
                             Patterns::List(Patterns::Double (0.)),
                             "The activation energy $Q$ of grain boundary sliding above the transition "
                             "temperature. " + list_description +
                             "Units: \\si{\\joule\\per\\mole}.");
          prm.declare_entry ("Stress exponents for grain boundary sliding", "1.8",
                             Patterns::List(Patterns::Double (0.)),
                             "The stress exponent $n$ of grain boundary sliding. " + list_description +
                             "Units: None.");
          prm.declare_entry ("Grain size exponents for grain boundary sliding", "1.4",
                             Patterns::List(Patterns::Double (0.)),
                             "The grain size exponent $p$ of grain boundary sliding. " + list_description +
                             "Units: None.");
          prm.declare_entry ("Transition temperatures for grain boundary sliding", "255",
                             Patterns::List(Patterns::Double (0.)),
                             "The temperature above which the grain boundary sliding parameters for high "
                             "temperatures are used. The viscosity is discontinuous at this temperature. "
                             + list_description +
                             "Units: \\si{\\kelvin}.");

          // Basal slip, Table 5
          prm.declare_entry ("Prefactors for basal slip", "2.18959e-7",
                             Patterns::List(Patterns::Double (0.)),
                             "The prefactor $A$ of basal slip. The default value is "
                             "\\SI{5.5e7}{\\mega\\pascal}$^{-2.4}$ \\si{\\per\\second} converted to "
                             "units of \\si{\\pascal}. " + list_description +
                             "Units: \\si{\\pascal}$^{-n}$ \\si{\\per\\second}.");
          prm.declare_entry ("Activation energies for basal slip", "60e3",
                             Patterns::List(Patterns::Double (0.)),
                             "The activation energy $Q$ of basal slip. " + list_description +
                             "Units: \\si{\\joule\\per\\mole}.");
          prm.declare_entry ("Stress exponents for basal slip", "2.4",
                             Patterns::List(Patterns::Double (0.)),
                             "The stress exponent $n$ of basal slip. " + list_description +
                             "Units: None.");

          prm.declare_entry ("Activation volumes", "0",
                             Patterns::List(Patterns::Double ()),
                             "The activation volume $V$, used for all four mechanisms. Goldsby and "
                             "Kohlstedt (2001) do not include an activation volume in their flow "
                             "laws, so the default is zero. They use a value of "
                             "\\SI{-13e-6}{\\meter\\cubed\\per\\mole} from Kirby et al. "
                             "(1987) only to normalize high-pressure data for dislocation creep to "
                             "atmospheric pressure. A negative activation volume makes ice weaker "
                             "with increasing pressure. " + list_description +
                             "Units: \\si{\\meter\\cubed\\per\\mole}.");
        }
        prm.leave_subsection();
      }



      template <int dim>
      void
      GoldsbyKohlstedt<dim>::parse_parameters (ParameterHandler &prm)
      {
        prm.enter_subsection("Goldsby Kohlstedt");
        {
          // Retrieve the list of composition names
          std::vector<std::string> compositional_field_names = this->introspection().get_composition_names();

          // Retrieve the list of names of fields that represent chemical compositions, and not, e.g.,
          // plastic strain
          std::vector<std::string> chemical_field_names = this->introspection().chemical_composition_field_names();

          // Establish that a background field is required here
          compositional_field_names.insert(compositional_field_names.begin(), "background");
          chemical_field_names.insert(chemical_field_names.begin(), "background");

          Utilities::MapParsing::Options options(chemical_field_names, "");
          options.list_of_allowed_keys = compositional_field_names;

          const auto parse = [&](const std::string &name) -> std::vector<double>
          {
            options.property_name = name;
            return Utilities::MapParsing::parse_map_to_double_array(prm.get(name), options);
          };

          grain_sizes = parse("Grain sizes");

          molar_volumes = parse("Molar volumes");
          volume_diffusion_prefactors = parse("Volume diffusion prefactors");
          volume_diffusion_activation_energies = parse("Volume diffusion activation energies");
          grain_boundary_widths = parse("Grain boundary widths");
          grain_boundary_diffusion_prefactors = parse("Grain boundary diffusion prefactors");
          grain_boundary_diffusion_activation_energies = parse("Grain boundary diffusion activation energies");

          dislocation_prefactors = parse("Prefactors for dislocation creep");
          dislocation_activation_energies = parse("Activation energies for dislocation creep");
          dislocation_prefactors_above_transition = parse("Prefactors for dislocation creep above transition temperature");
          dislocation_activation_energies_above_transition = parse("Activation energies for dislocation creep above transition temperature");
          dislocation_stress_exponents = parse("Stress exponents for dislocation creep");
          dislocation_transition_temperatures = parse("Transition temperatures for dislocation creep");

          gbs_prefactors = parse("Prefactors for grain boundary sliding");
          gbs_activation_energies = parse("Activation energies for grain boundary sliding");
          gbs_prefactors_above_transition = parse("Prefactors for grain boundary sliding above transition temperature");
          gbs_activation_energies_above_transition = parse("Activation energies for grain boundary sliding above transition temperature");
          gbs_stress_exponents = parse("Stress exponents for grain boundary sliding");
          gbs_grain_size_exponents = parse("Grain size exponents for grain boundary sliding");
          gbs_transition_temperatures = parse("Transition temperatures for grain boundary sliding");

          basal_slip_prefactors = parse("Prefactors for basal slip");
          basal_slip_activation_energies = parse("Activation energies for basal slip");
          basal_slip_stress_exponents = parse("Stress exponents for basal slip");

          activation_volumes = parse("Activation volumes");

          // Values of zero would lead to logarithms of zero or divisions by zero.
          for (const std::vector<double> *values :
          {
            &grain_sizes, &molar_volumes,
            &dislocation_prefactors, &dislocation_prefactors_above_transition,
            &dislocation_stress_exponents,
            &gbs_prefactors, &gbs_prefactors_above_transition, &gbs_stress_exponents,
            &basal_slip_prefactors, &basal_slip_stress_exponents
          })
          for (const double value : *values)
            AssertThrow(value > 0.,
                        ExcMessage("The grain sizes, molar volumes, prefactors and stress exponents of the "
                                   "Goldsby-Kohlstedt flow law need to be larger than zero."));
        }
        prm.leave_subsection();
      }
    }
  }
}

// explicit instantiations
namespace aspect
{
  namespace MaterialModel
  {
    namespace Rheology
    {
#define INSTANTIATE(dim) \
  template class GoldsbyKohlstedt<dim>;

      ASPECT_INSTANTIATE(INSTANTIATE)

#undef INSTANTIATE
    }
  }
}
