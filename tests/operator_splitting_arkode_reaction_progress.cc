/*
  Copyright (C) 2022 - 2026 by the authors of the ASPECT code.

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

#include <aspect/material_model/visco_plastic.h>
#include <aspect/simulator_access.h>
#include <aspect/simulator_signals.h>

#include <algorithm>

namespace aspect
{
  namespace MaterialModel
  {
    template <int dim>
    class ViscoPlasticWithReactionRates : public ViscoPlastic<dim>
    {
      public:
        void create_additional_named_outputs(MaterialModelOutputs<dim> &out) const override
        {
          ViscoPlastic<dim>::create_additional_named_outputs(out);
          if (!out.template has_additional_output_object<ReactionRateOutputs<dim>>())
            out.additional_outputs.push_back(
              std::make_unique<ReactionRateOutputs<dim>>(out.n_evaluation_points(), this->n_compositional_fields()));
        }
    };

    ASPECT_REGISTER_MATERIAL_MODEL(ViscoPlasticWithReactionRates,
                                   "visco plastic with reaction rates",
                                   "Visco Plastic with reaction-rate outputs for testing operator splitting.")
  }

  namespace
  {
    double reaction_rate_multiplier = 1.0;
    bool bound_reaction_rate_inputs = false;

    void declare_reaction_parameters(const unsigned int, ParameterHandler &prm)
    {
      prm.declare_entry("Test reaction rate multiplier", "1", Patterns::Double(0),
                        "Multiplier applied to both first-order reaction rates.");
      prm.declare_entry("Bound test reaction rate inputs", "false", Patterns::Bool(),
                        "Use progress in [0, 1] to evaluate the forward reaction rates.");
    }

    template <int dim>
    void parse_reaction_parameters(const Parameters<dim> &, ParameterHandler &prm)
    {
      reaction_rate_multiplier = prm.get_double("Test reaction rate multiplier");
      bound_reaction_rate_inputs = prm.get_bool("Bound test reaction rate inputs");
    }

    void connect_reaction_parameters()
    {
      SimulatorSignals<2>::declare_additional_parameters.connect(&declare_reaction_parameters);
      SimulatorSignals<3>::declare_additional_parameters.connect(&declare_reaction_parameters);
      SimulatorSignals<2>::parse_additional_parameters.connect(&parse_reaction_parameters<2>);
      SimulatorSignals<3>::parse_additional_parameters.connect(&parse_reaction_parameters<3>);
    }

    template <int dim>
    void prescribe_reaction_rates(const SimulatorAccess<dim> &simulator_access,
                                  const MaterialModel::MaterialModelInputs<dim> &in,
                                  MaterialModel::MaterialModelOutputs<dim> &out)
    {
      const auto reaction_rates = out.template get_additional_output_object<MaterialModel::ReactionRateOutputs<dim>>();
      AssertThrow(reaction_rates != nullptr, ExcInternalError());

      const auto &introspection = simulator_access.introspection();
      const unsigned int tracer = introspection.compositional_index_for_name("tracer");
      const unsigned int first_reaction = introspection.compositional_index_for_name("reaction_progress_1");
      const unsigned int second_reaction = introspection.compositional_index_for_name("reaction_progress_2");

      // The exact solution for zero initial progress is 1 - exp(-k*t).
      const double first_rate = reaction_rate_multiplier * 0.1 / constants::year_in_seconds;
      const double second_rate = reaction_rate_multiplier * 0.05 / constants::year_in_seconds;
      for (unsigned int q = 0; q < in.n_evaluation_points(); ++q)
        {
          double first_progress = in.composition[q][first_reaction];
          double second_progress = in.composition[q][second_reaction];
          if (bound_reaction_rate_inputs)
            {
              first_progress = std::clamp(first_progress, 0.0, 1.0);
              second_progress = std::clamp(second_progress, 0.0, 1.0);
            }

          reaction_rates->reaction_rates[q][tracer] = 0.0;
          reaction_rates->reaction_rates[q][first_reaction] = first_rate * (1.0 - first_progress);
          reaction_rates->reaction_rates[q][second_reaction] = second_rate * (1.0 - second_progress);
        }
    }

    template <int dim>
    void connect_reaction_rates(SimulatorSignals<dim> &signals)
    {
      signals.modify_reactions.connect(&prescribe_reaction_rates<dim>);
    }
  }

  ASPECT_REGISTER_SIGNALS_PARAMETER_CONNECTOR(connect_reaction_parameters)

  ASPECT_REGISTER_SIGNALS_CONNECTOR(connect_reaction_rates<2>,
                                    connect_reaction_rates<3>)
}
