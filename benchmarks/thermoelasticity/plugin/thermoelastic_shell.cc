/*
  Copyright (C) 2026 by the authors of the ASPECT code.

  This file is part of ASPECT.

  ASPECT is free software; you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation; either version 2, or (at your option)
  any later version.

  ASPECT is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with ASPECT; see the file LICENSE.  If not see
  <http://www.gnu.org/licenses/>.
*/

#include <aspect/postprocess/interface.h>
#include <aspect/simulator_access.h>
#include <aspect/geometry_model/spherical_shell.h>
#include <aspect/utilities.h>

#include <deal.II/base/quadrature_lib.h>
#include <deal.II/fe/fe_values.h>

namespace aspect
{
  namespace Postprocess
  {
    /**
     * A postprocessor that computes the L2 errors of the temperature and of
     * the stress in the thermoelastic hollow sphere benchmark, compared with
     * the steady-state solution of Timoshenko and Goodier (1970, Theory of
     * Elasticity, section 151).
     *
     * The steady temperature with T(a) = T0 and T(b) = T0 + dT is
     *   T(r) - T0 = C (1/a - 1/r),  C = dT / (1/a - 1/b),
     * and with J(r) = int_a^r (T - T0) r'^2 dr' the stresses are
     *   sigma_rr = 2 c [ (r^3 - a^3) J(b) / ((b^3 - a^3) r^3) - J(r) / r^3 ],
     *   sigma_tt = c [ (2 r^3 + a^3) J(b) / ((b^3 - a^3) r^3) + J(r) / r^3 - (T - T0) ],
     * where c = alpha_L E / (1 - nu) and alpha_L = alpha / 3 is the linear
     * thermal expansion coefficient.
     *
     * The numerical stress is sigma_h = -p I + tau, where tau is the
     * deviatoric stress stored in the compositional fields ve_stress_*.
     */
    template <int dim>
    class ThermoelasticShellErrors : public Interface<dim>, public ::aspect::SimulatorAccess<dim>
    {
      public:
        std::pair<std::string,std::string>
        execute (TableHandler &statistics) override;

        static void declare_parameters (ParameterHandler &prm);
        void parse_parameters (ParameterHandler &prm) override;

      private:
        void exact_solution (const Point<dim> &position,
                             double &temperature,
                             SymmetricTensor<2,dim> &stress) const;

        double reference_temperature;
        double temperature_change;
        double shear_modulus;
        double compressibility;
        double thermal_expansion_coefficient;
    };



    template <int dim>
    void
    ThermoelasticShellErrors<dim>::exact_solution (const Point<dim> &position,
                                                   double &temperature,
                                                   SymmetricTensor<2,dim> &stress) const
    {
      const GeometryModel::SphericalShell<dim> &geometry
        = Plugins::get_plugin_as_type<const GeometryModel::SphericalShell<dim>>(this->get_geometry_model());
      const double a = geometry.inner_radius();
      const double b = geometry.outer_radius();

      const double bulk_modulus = 1. / compressibility;
      const double E = 9. * bulk_modulus * shear_modulus / (3. * bulk_modulus + shear_modulus);
      const double nu = (3. * bulk_modulus - 2. * shear_modulus) / (2. * (3. * bulk_modulus + shear_modulus));
      const double c = thermal_expansion_coefficient / 3. * E / (1. - nu);

      const double r = position.norm();
      const double C = temperature_change / (1. / a - 1. / b);
      const double dT = C * (1. / a - 1. / r);

      const auto J = [&](const double rr)
      {
        return C * ((rr*rr*rr - a*a*a) / (3. * a) - (rr*rr - a*a) / 2.);
      };

      const double Jb = J(b);
      const double Jr = J(r);
      const double r3 = r*r*r;
      const double a3 = a*a*a;
      const double b3 = b*b*b;

      const double sigma_rr = 2. * c * ((r3 - a3) * Jb / ((b3 - a3) * r3) - Jr / r3);
      const double sigma_tt = c * ((2. * r3 + a3) * Jb / ((b3 - a3) * r3) + Jr / r3 - dT);

      const Tensor<1,dim> n = position / r;
      const SymmetricTensor<2,dim> nn = symmetrize(outer_product(n, n));

      temperature = reference_temperature + dT;
      stress = sigma_rr * nn + sigma_tt * (unit_symmetric_tensor<dim>() - nn);
    }



    template <int dim>
    std::pair<std::string,std::string>
    ThermoelasticShellErrors<dim>::execute (TableHandler &statistics)
    {
      const unsigned int n_independent_components = SymmetricTensor<2,dim>::n_independent_components;
      const std::vector<unsigned int> stress_indices
        = this->introspection().get_indices_for_fields_of_type(CompositionalFieldDescription::stress);
      AssertThrow(stress_indices.size() >= n_independent_components,
                  ExcMessage("The thermoelastic shell errors postprocessor needs the ve_stress_* fields."));

      const QGauss<dim> quadrature_formula (this->introspection().polynomial_degree.velocities + 2);
      FEValues<dim> fe_values (this->get_mapping(),
                               this->get_fe(),
                               quadrature_formula,
                               update_values | update_quadrature_points | update_JxW_values);
      const unsigned int n_q_points = quadrature_formula.size();

      std::vector<double> pressure_values (n_q_points);
      std::vector<double> temperature_values (n_q_points);
      std::vector<std::vector<double>> stress_values (n_independent_components, std::vector<double>(n_q_points));

      // Squared integrals: errors, then norms of the exact solution.
      enum {temperature_error, stress_error, radial_stress_error, tangential_stress_error, pressure_error,
            temperature_norm, stress_norm, radial_stress_norm, tangential_stress_norm, pressure_norm, n_integrals
           };
      std::vector<double> local_integrals (n_integrals, 0.);

      for (const auto &cell : this->get_dof_handler().active_cell_iterators())
        if (cell->is_locally_owned())
          {
            fe_values.reinit (cell);
            fe_values[this->introspection().extractors.pressure].get_function_values (this->get_solution(), pressure_values);
            fe_values[this->introspection().extractors.temperature].get_function_values (this->get_solution(), temperature_values);
            for (unsigned int c=0; c<n_independent_components; ++c)
              fe_values[this->introspection().extractors.compositional_fields[stress_indices[c]]]
              .get_function_values (this->get_solution(), stress_values[c]);

            for (unsigned int q=0; q<n_q_points; ++q)
              {
                const Point<dim> position = fe_values.quadrature_point(q);
                const double JxW = fe_values.JxW(q);

                double exact_temperature;
                SymmetricTensor<2,dim> exact_stress;
                exact_solution (position, exact_temperature, exact_stress);

                // The stress fields are ordered xx, yy, (zz,) xy, (xz, yz),
                // which is the ordering of unrolled symmetric tensors.
                SymmetricTensor<2,dim> tau;
                for (unsigned int c=0; c<n_independent_components; ++c)
                  tau[SymmetricTensor<2,dim>::unrolled_to_component_indices(c)] = stress_values[c][q];
                const SymmetricTensor<2,dim> stress = -pressure_values[q] * unit_symmetric_tensor<dim>() + tau;

                const Tensor<1,dim> n = position / position.norm();
                const SymmetricTensor<2,dim> nn = symmetrize(outer_product(n, n));
                const SymmetricTensor<2,dim> projection = unit_symmetric_tensor<dim>() - nn;

                const SymmetricTensor<2,dim> stress_difference = stress - exact_stress;
                const double radial_difference = n * (stress_difference * n);
                const double radial_exact = n * (exact_stress * n);
                // mean normal stress in the tangential plane
                const double tangential_difference = (projection * stress_difference) / (dim - 1);
                const double tangential_exact = (projection * exact_stress) / (dim - 1);
                const double pressure_exact = -trace(exact_stress) / dim;

                local_integrals[temperature_error] += Utilities::fixed_power<2>(temperature_values[q] - exact_temperature) * JxW;
                local_integrals[stress_error] += (stress_difference * stress_difference) * JxW;
                local_integrals[radial_stress_error] += Utilities::fixed_power<2>(radial_difference) * JxW;
                local_integrals[tangential_stress_error] += Utilities::fixed_power<2>(tangential_difference) * JxW;
                local_integrals[pressure_error] += Utilities::fixed_power<2>(pressure_values[q] - pressure_exact) * JxW;

                local_integrals[temperature_norm] += Utilities::fixed_power<2>(exact_temperature - reference_temperature) * JxW;
                local_integrals[stress_norm] += (exact_stress * exact_stress) * JxW;
                local_integrals[radial_stress_norm] += Utilities::fixed_power<2>(radial_exact) * JxW;
                local_integrals[tangential_stress_norm] += Utilities::fixed_power<2>(tangential_exact) * JxW;
                local_integrals[pressure_norm] += Utilities::fixed_power<2>(pressure_exact) * JxW;
              }
          }

      std::vector<double> integrals (n_integrals);
      Utilities::MPI::sum (local_integrals, this->get_mpi_communicator(), integrals);

      const std::vector<std::pair<std::string,unsigned int>> outputs =
      {
        {"L2 error temperature (K)", temperature_error},
        {"Relative L2 error temperature change", temperature_error},
        {"Relative L2 error stress", stress_error},
        {"Relative L2 error radial stress", radial_stress_error},
        {"Relative L2 error tangential stress", tangential_stress_error},
        {"Relative L2 error pressure", pressure_error}
      };

      std::ostringstream screen_output;
      for (unsigned int k=0; k<outputs.size(); ++k)
        {
          const unsigned int error_index = outputs[k].second;
          const double error = std::sqrt(integrals[error_index]);
          // the first output is the absolute temperature error, all others are relative
          const double value = (k == 0 ? error : error / std::sqrt(integrals[error_index + temperature_norm]));

          statistics.add_value (outputs[k].first, value);
          statistics.set_precision (outputs[k].first, 8);
          statistics.set_scientific (outputs[k].first, true);

          if (k > 1)
            screen_output << (k > 2 ? ", " : "") << std::scientific << std::setprecision(4) << value;
        }

      return std::make_pair ("Relative L2 errors stress, radial, tangential, pressure:", screen_output.str());
    }



    template <int dim>
    void
    ThermoelasticShellErrors<dim>::declare_parameters (ParameterHandler &prm)
    {
      prm.enter_subsection("Postprocess");
      {
        prm.enter_subsection("Thermoelastic shell errors");
        {
          prm.declare_entry ("Reference temperature", "1000.", Patterns::Double (),
                             "Initial temperature and temperature of the inner surface. Units: K.");
          prm.declare_entry ("Temperature change", "100.", Patterns::Double (),
                             "Temperature change of the outer surface. Units: K.");
          prm.declare_entry ("Shear modulus", "3e10", Patterns::Double (0.),
                             "Elastic shear modulus. Units: Pa.");
          prm.declare_entry ("Compressibility", "2e-11", Patterns::Double (0.),
                             "Compressibility, i.e., the inverse of the bulk modulus. Units: 1/Pa.");
          prm.declare_entry ("Thermal expansion coefficient", "3e-5", Patterns::Double (0.),
                             "Volumetric thermal expansion coefficient. Units: 1/K.");
        }
        prm.leave_subsection();
      }
      prm.leave_subsection();
    }



    template <int dim>
    void
    ThermoelasticShellErrors<dim>::parse_parameters (ParameterHandler &prm)
    {
      prm.enter_subsection("Postprocess");
      {
        prm.enter_subsection("Thermoelastic shell errors");
        {
          reference_temperature = prm.get_double ("Reference temperature");
          temperature_change = prm.get_double ("Temperature change");
          shear_modulus = prm.get_double ("Shear modulus");
          compressibility = prm.get_double ("Compressibility");
          thermal_expansion_coefficient = prm.get_double ("Thermal expansion coefficient");
        }
        prm.leave_subsection();
      }
      prm.leave_subsection();
    }
  }
}



namespace aspect
{
  namespace Postprocess
  {
    ASPECT_REGISTER_POSTPROCESSOR(ThermoelasticShellErrors,
                                  "thermoelastic shell errors",
                                  "A postprocessor that computes the L2 errors of the temperature, "
                                  "the stress, its radial and tangential components, and the pressure "
                                  "in the thermoelastic hollow sphere benchmark, compared with the "
                                  "steady-state solution of Timoshenko and Goodier (1970). All "
                                  "errors except the first temperature error are relative to the "
                                  "L2 norm of the exact solution (for the temperature, of the "
                                  "exact temperature change).")
  }
}
