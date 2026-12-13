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

#include <aspect/postprocess/interface.h>
#include <aspect/simulator_access.h>
#include <aspect/material_model/interface.h>
#include <aspect/material_model/rheology/goldsby_kohlstedt.h>

#include <deal.II/base/parameter_handler.h>

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace aspect
{
  namespace GoldsbyKohlstedtBenchmark
  {
    using namespace dealii;

    /**
     * A postprocessor that evaluates the Goldsby-Kohlstedt flow law of
     * ASPECT for the grain sizes and temperatures of figures 2, 4 and 7 of
     * Goldsby and Kohlstedt (2001), so that the curves of the paper can be
     * reproduced. For each curve it writes a table with the differential
     * stress and axial strain rate, the quantities plotted in the paper.
     *
     * The flow law is evaluated with instances of
     * MaterialModel::Rheology::GoldsbyKohlstedt that are set up through the
     * parameter declaration and parsing functions of that class, with all
     * parameters at their default values except the grain size. Each curve
     * is computed twice: with the full flow law, and without diffusional
     * flow (with zero diffusion prefactors), since the curves in the
     * figures of the paper appear not to include it. For each point the
     * postprocessor also
     * - inverts the flow law with compute_viscosity(), and records the
     *   relative error of the stress this reproduces, and
     * - if the grain size of the curve is the one given in the input file,
     *   evaluates the material model of the simulation (the visco plastic
     *   model with the Goldsby-Kohlstedt flow law) and records the relative
     *   difference between its viscosity and that of the rheology.
     */
    template <int dim>
    class Curves : public Postprocess::Interface<dim>, public ::aspect::SimulatorAccess<dim>
    {
      public:
        std::pair<std::string,std::string>
        execute (TableHandler &statistics) override;

        void
        parse_parameters (ParameterHandler &prm) override;

      private:
        struct StressCurve
        {
          std::string figure;
          double grain_size;          // m
          double temperature;         // K
          double min_stress;          // MPa, differential stress
          double max_stress;          // MPa
        };

        struct TemperatureCurve
        {
          std::string figure;
          double grain_size;          // m
          double stress;              // MPa, differential stress
          double min_temperature;     // K
          double max_temperature;     // K
        };

        /**
         * Create a Goldsby-Kohlstedt rheology with default parameters and
         * the given grain size, with or without diffusional flow.
         */
        std::unique_ptr<MaterialModel::Rheology::GoldsbyKohlstedt<dim>>
                                                                     create_rheology (const double grain_size,
                                                                                      const bool with_diffusion) const;

        /**
         * Viscosity of the material model of the simulation at zero
         * pressure, for the given temperature and square root of the second
         * invariant of the deviatoric strain rate.
         */
        double
        material_model_viscosity (const double strain_rate_ii,
                                  const double temperature) const;

        /**
         * Write one line of the output tables: the differential stress
         * (MPa), axial strain rate (1/s), temperature (K), grain size (m),
         * the viscosity (Pa s), the relative error of the stress obtained by
         * inverting the flow law, and the relative difference between the
         * viscosities of the material model and of the rheology (or nan).
         */
        void
        write_point (std::ostream &out,
                     const MaterialModel::Rheology::GoldsbyKohlstedt<dim> &rheology,
                     const double differential_stress,
                     const double temperature,
                     const double grain_size,
                     const bool compare_with_material_model) const;

        /**
         * Grain size of the visco plastic model in the input file.
         */
        double input_file_grain_size;

        /**
         * Largest errors found, for the statistics.
         */
        mutable double max_inversion_error;
        mutable double max_material_model_difference;
    };



    template <int dim>
    std::unique_ptr<MaterialModel::Rheology::GoldsbyKohlstedt<dim>>
                                                                 Curves<dim>::create_rheology (const double grain_size,
                                                                     const bool with_diffusion) const
    {
      ParameterHandler prm;
      MaterialModel::Rheology::GoldsbyKohlstedt<dim>::declare_parameters(prm);
      prm.enter_subsection("Goldsby Kohlstedt");
      {
        std::ostringstream s;
        s << std::setprecision(17) << grain_size;
        prm.set("Grain sizes", s.str());
        if (with_diffusion == false)
          {
            prm.set("Volume diffusion prefactors", "0");
            prm.set("Grain boundary diffusion prefactors", "0");
          }
      }
      prm.leave_subsection();

      auto rheology = std::make_unique<MaterialModel::Rheology::GoldsbyKohlstedt<dim>>();
      rheology->initialize_simulator(this->get_simulator());
      rheology->parse_parameters(prm);
      return rheology;
    }



    template <int dim>
    double
    Curves<dim>::material_model_viscosity (const double strain_rate_ii,
                                           const double temperature) const
    {
      const unsigned int n_compositional_fields = this->n_compositional_fields();
      MaterialModel::MaterialModelInputs<dim> in(1, n_compositional_fields);
      MaterialModel::MaterialModelOutputs<dim> out(1, n_compositional_fields);

      in.position[0] = Point<dim>();
      in.temperature[0] = temperature;
      in.pressure[0] = 0.;
      in.velocity[0] = Tensor<1,dim>();
      in.pressure_gradient[0] = Tensor<1,dim>();

      // Simple shear: the square root of the second invariant of the
      // deviatoric strain rate tensor is its off-diagonal component.
      SymmetricTensor<2,dim> strain_rate;
      strain_rate[0][1] = strain_rate_ii;
      in.strain_rate[0] = strain_rate;

      in.requested_properties = MaterialModel::MaterialProperties::viscosity;

      this->get_material_model().evaluate(in, out);
      return out.viscosities[0];
    }



    template <int dim>
    void
    Curves<dim>::write_point (std::ostream &out,
                              const MaterialModel::Rheology::GoldsbyKohlstedt<dim> &rheology,
                              const double differential_stress,
                              const double temperature,
                              const double grain_size,
                              const bool compare_with_material_model) const
    {
      // The flow law is written in terms of the second invariants, and the
      // paper in terms of the differential stress and axial strain rate of
      // uniaxial experiments: sigma = sqrt(3) tau_ii, edot = 2/sqrt(3) edot_ii.
      const double stress_ii = differential_stress * 1e6 / std::sqrt(3.);
      const double strain_rate_ii = rheology.compute_strain_rate(stress_ii, 0., temperature, 0);
      const double axial_strain_rate = 2. / std::sqrt(3.) * strain_rate_ii;

      // Invert the flow law, which is what the material model does.
      const double viscosity = rheology.compute_viscosity(strain_rate_ii, 0., temperature, 0);
      const double inversion_error = std::abs(2. * viscosity * strain_rate_ii - stress_ii) / stress_ii;
      max_inversion_error = std::max(max_inversion_error, inversion_error);

      double material_model_difference = std::numeric_limits<double>::quiet_NaN();
      if (compare_with_material_model)
        {
          const double eta = material_model_viscosity(strain_rate_ii, temperature);
          material_model_difference = std::abs(eta - viscosity) / viscosity;
          max_material_model_difference = std::max(max_material_model_difference,
                                                   material_model_difference);
        }

      out << std::setprecision(10)
          << differential_stress << ' '
          << axial_strain_rate << ' '
          << temperature << ' '
          << grain_size << ' '
          << viscosity << ' '
          << inversion_error << ' '
          << material_model_difference << '\n';
    }



    template <int dim>
    std::pair<std::string,std::string>
    Curves<dim>::execute (TableHandler &statistics)
    {
      // The visco plastic model uses the reference strain rate instead of
      // the actual one in the first nonlinear iteration of the first time
      // step, so the comparison with the material model is only meaningful
      // afterwards.
      AssertThrow(!(this->get_timestep_number() == 0 && this->get_nonlinear_iteration() == 0),
                  ExcMessage("This postprocessor needs to run after the first nonlinear "
                             "iteration of the first time step. Use an iterated "
                             "nonlinear solver scheme with at least two iterations."));

      max_inversion_error = 0.;
      max_material_model_difference = 0.;

      // Curves of log strain rate versus log differential stress in
      // figures 2 and 7 of Goldsby and Kohlstedt (2001), computed there
      // with their eq. 3.
      const std::vector<StressCurve> stress_curves =
      {
        // Figure 2a: fine-grained samples at 236 K.
        {"fig2a", 8e-6, 236., 0.03, 30.},
        {"fig2a", 26e-6, 236., 0.03, 30.},
        {"fig2a", 40e-6, 236., 0.03, 30.},
        {"fig2a", 89e-6, 236., 0.03, 30.},
        {"fig2a", 175e-6, 236., 0.03, 30.},
        // Figure 2b: grain sizes of 3-5 micrometers at 193 and 208 K.
        {"fig2b", 4e-6, 208., 0.8, 25.},
        {"fig2b", 4e-6, 193., 0.8, 25.},
        // Figure 7a: 258-264 K.
        {"fig7a", 1e-3, 264., 1e-4, 100.},
        {"fig7a", 1e-3, 258., 1e-4, 100.},
        // Figure 7b: 265-269 K.
        {"fig7b", 0.2e-3, 268., 1e-4, 100.},
        {"fig7b", 1e-3, 269., 1e-4, 100.},
        {"fig7b", 1e-3, 265., 1e-4, 100.},
        {"fig7b", 10e-3, 265., 1e-4, 100.},
        // Figure 7c: 271-273 K.
        {"fig7c", 1e-3, 273., 1e-4, 100.},
        {"fig7c", 3e-3, 271., 1e-4, 100.},
        {"fig7c", 10e-3, 271., 1e-4, 100.},
        {"fig7c", 100e-3, 271., 1e-4, 100.}
      };

      // Arrhenius plot of figure 4: grain size of 73 micrometers at a
      // differential stress of 0.54 MPa.
      const std::vector<TemperatureCurve> temperature_curves =
      {
        {"fig4", 73e-6, 0.54, 182., 273.}
      };

      const unsigned int n_points = 241;

      std::ofstream stress_file(this->get_output_directory() + "goldsby_kohlstedt_stress_curves.txt");
      stress_file << "# figure with_diffusion differential_stress(MPa) axial_strain_rate(1/s) temperature(K) "
                  "grain_size(m) viscosity(Pa*s) inversion_error material_model_difference\n";
      for (const auto &curve : stress_curves)
        for (const bool with_diffusion :
        {
          true, false
        })
      {
        const auto rheology = create_rheology(curve.grain_size, with_diffusion);
        // The material model includes diffusional flow.
        const bool compare = (with_diffusion && curve.grain_size == input_file_grain_size);
        for (unsigned int i=0; i<n_points; ++i)
          {
            const double log_stress = std::log10(curve.min_stress)
                                      + (std::log10(curve.max_stress) - std::log10(curve.min_stress)) * i / (n_points - 1);
            stress_file << curve.figure << ' ' << with_diffusion << ' ';
            write_point(stress_file, *rheology, std::pow(10., log_stress),
                        curve.temperature, curve.grain_size, compare);
          }
      }

      std::ofstream temperature_file(this->get_output_directory() + "goldsby_kohlstedt_temperature_curves.txt");
      temperature_file << "# figure with_diffusion differential_stress(MPa) axial_strain_rate(1/s) temperature(K) "
                       "grain_size(m) viscosity(Pa*s) inversion_error material_model_difference\n";
      for (const auto &curve : temperature_curves)
        for (const bool with_diffusion :
        {
          true, false
        })
      {
        const auto rheology = create_rheology(curve.grain_size, with_diffusion);
        const bool compare = (with_diffusion && curve.grain_size == input_file_grain_size);
        // Include the transition temperatures exactly, and points just
        // below them, to resolve the jumps of the flow law.
        std::vector<double> temperatures;
        for (unsigned int i=0; i<n_points; ++i)
          temperatures.push_back(curve.min_temperature
                                 + (curve.max_temperature - curve.min_temperature) * i / (n_points - 1));
        for (const double t :
        {
          255., 258.
        })
        {
          temperatures.push_back(t);
          temperatures.push_back(t - 1e-6);
        }
        std::sort(temperatures.begin(), temperatures.end());
        for (const double t : temperatures)
          {
            temperature_file << curve.figure << ' ' << with_diffusion << ' ';
            write_point(temperature_file, *rheology, curve.stress, t, curve.grain_size, compare);
          }
      }

      statistics.add_value("Max G-K inversion error", max_inversion_error);
      statistics.add_value("Max G-K material model difference", max_material_model_difference);
      statistics.set_scientific("Max G-K inversion error", true);
      statistics.set_scientific("Max G-K material model difference", true);

      std::ostringstream screen;
      screen << max_inversion_error << ", " << max_material_model_difference;
      return {"Max G-K inversion error, material model difference:", screen.str()};
    }



    template <int dim>
    void
    Curves<dim>::parse_parameters (ParameterHandler &prm)
    {
      prm.enter_subsection("Material model");
      {
        prm.enter_subsection("Visco Plastic");
        {
          prm.enter_subsection("Goldsby Kohlstedt");
          {
            input_file_grain_size = Utilities::string_to_double(prm.get("Grain sizes"));
          }
          prm.leave_subsection();
        }
        prm.leave_subsection();
      }
      prm.leave_subsection();
    }
  }
}



namespace aspect
{
  namespace GoldsbyKohlstedtBenchmark
  {
    ASPECT_REGISTER_POSTPROCESSOR(Curves,
                                  "goldsby kohlstedt curves",
                                  "A postprocessor that evaluates the Goldsby-Kohlstedt flow law "
                                  "for the conditions of figures 2, 4 and 7 of Goldsby and "
                                  "Kohlstedt (2001), and checks the inversion of the flow law and "
                                  "the visco plastic material model against it.")
  }
}
