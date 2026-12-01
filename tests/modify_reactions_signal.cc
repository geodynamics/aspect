// ------------------------------------------------------
//
// SPDX-License-Identifier: GPL-2.0-or-later
//
// SPDX-FileCopyrightText: Copyright (C) 2022-2026 by the ASPECT authors.
//
// This file is part of ASPECT.
//
// Detailed license information governing the source code and
// contributions can be found in the folder LICENSES and in
// LICENSE and CONTRIBUTING.md at the top level directory.
//
// ------------------------------------------------------

#include <aspect/simulator_signals.h>
#include <aspect/simulator_access.h>

using namespace aspect;


template <int dim>
void modify_reactions (const SimulatorAccess<dim> &simulator_access,
                       const MaterialModel::MaterialModelInputs<dim> &in,
                       MaterialModel::MaterialModelOutputs<dim> &out)
{
  // If the current cell being processed in compute_reactions is not valid or locally owned, skip.
  if (in.current_cell.state() != IteratorState::valid || !in.current_cell->is_locally_owned())
    return;

  // Get the reaction rate outputs so that we can modify it's entries
  const std::shared_ptr<MaterialModel::ReactionRateOutputs<dim>> reaction_rate_outputs
    = out.template get_additional_output_object<MaterialModel::ReactionRateOutputs<dim>>();
  const unsigned int porosity_idx = simulator_access.introspection().compositional_index_for_name("porosity");
  const unsigned int bound_fluid_idx = simulator_access.introspection().compositional_index_for_name("bound_fluid");

  for (unsigned int q=0; q<in.n_evaluation_points(); ++q)
    {
      reaction_rate_outputs->reaction_rates[q][porosity_idx] = 0;
      reaction_rate_outputs->reaction_rates[q][bound_fluid_idx] = 0;
    }
}


template <int dim>
void signal_connector (SimulatorSignals<dim> &signals)
{
  signals.modify_reactions.connect (&modify_reactions<dim>);
}


ASPECT_REGISTER_SIGNALS_CONNECTOR(signal_connector<2>,
                                  signal_connector<3>)
