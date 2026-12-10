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



#include <aspect/postprocess/visualization/stress_second_invariant.h>

#include <aspect/material_model/rheology/elasticity.h>
#include <aspect/utilities.h>

namespace aspect
{
  namespace Postprocess
  {
    namespace VisualizationPostprocessors
    {
      template <int dim>
      StressSecondInvariant<dim>::
      StressSecondInvariant ()
        :
        DataPostprocessorScalar<dim> ("stress_second_invariant",
                                      update_values | update_gradients | update_quadrature_points),
        Interface<dim>("Pa")
      {}



      template <int dim>
      void
      StressSecondInvariant<dim>::
      evaluate_vector_field(const DataPostprocessorInputs::Vector<dim> &input_data,
                            std::vector<Vector<double>> &computed_quantities) const
      {
        if (this->get_parameters().enable_elasticity)
          AssertThrow (this->get_parameters().run_postprocessors_on_nonlinear_iterations == false,
                       ExcMessage("A stress visualization postprocessor is run on each nonlinear iteration instead of after the final nonlinear iteration only. "
                                  "If elasticity is enabled, this postprocessor will output stresses that do not include the full stress update of the current time step. "
                                  "Only the stress rotation and advection are included during the nonlinear iterations, not the update from system evolution. "
                                  "However, if absolutely necessary, this AssertThrow can safely be removed with this caveat in mind."));

        const unsigned int n_quadrature_points = input_data.solution_values.size();
        Assert(computed_quantities.size() == n_quadrature_points, ExcInternalError());
        Assert(computed_quantities[0].size() == 1, ExcInternalError());
        Assert(input_data.solution_values[0].size() == this->introspection().n_components, ExcInternalError());
        Assert(input_data.solution_gradients[0].size() == this->introspection().n_components, ExcInternalError());

        // Create the material model inputs and outputs to
        // retrieve the current viscosity.
        MaterialModel::MaterialModelInputs<dim> in(input_data,
                                                   this->introspection());

        in.requested_properties = MaterialModel::MaterialProperties::viscosity;

        MaterialModel::MaterialModelOutputs<dim> out(n_quadrature_points,
                                                     this->n_compositional_fields());

        this->get_material_model().evaluate(in, out);

        for (unsigned int q = 0; q < n_quadrature_points; ++q)
          {
            // Compressive stress is negative by the sign convention
            // used by the engineering community, and as input and used
            // internally by ASPECT.
            // Here, we change the sign of the stress to match the
            // sign convention used by the geoscience community.
            // TODO Instead of first assembling the total stress
            // and then taking the deviator, we could only assemble
            // the deviatoric stress.
            SymmetricTensor<2,dim> stress = in.pressure[q] * unit_symmetric_tensor<dim>();

            // If elasticity is enabled, the deviatoric stress is stored
            // in compositional fields, otherwise the deviatoric stress
            // can be obtained from the viscosity and strain rate.
            if (this->get_parameters().enable_elasticity == true)
              {
                stress -= (Utilities::Tensors::to_symmetric_tensor<dim>(&in.composition[q][this->introspection().compositional_index_for_name("ve_stress_xx")],
                                                                        &in.composition[q][this->introspection().compositional_index_for_name("ve_stress_xx")]+SymmetricTensor<2, dim>::n_independent_components));
              }
            else
              {
                const SymmetricTensor<2,dim> strain_rate = in.strain_rate[q];
                const SymmetricTensor<2,dim> deviatoric_strain_rate
                  = (this->get_material_model().is_compressible()
                     ?
                     strain_rate - 1./3 * trace(strain_rate) * unit_symmetric_tensor<dim>()
                     :
                     strain_rate);

                const double eta = out.viscosities[q];
                stress -= 2. * eta * deviatoric_strain_rate;
              }

            // Compute the deviatoric stress tensor after elastic stresses were added.
            const SymmetricTensor<2, dim> deviatoric_stress = Utilities::Tensors::consistent_deviator(stress);


            // Compute the second moment invariant of the deviatoric stress
            // in the same way as the second moment invariant of the deviatoric
            // strain rate is computed in the viscoplastic material model.
            // TODO check that this is valid for the compressible case.
            const double stress_invariant = std::sqrt(std::max(-Utilities::Tensors::consistent_second_invariant_of_deviatoric_tensor(deviatoric_stress), 0.));

            computed_quantities[q](0) = stress_invariant;
          }

        // average the values if requested
        const auto &viz = this->get_postprocess_manager().template get_matching_active_plugin<Postprocess::Visualization<dim>>();
        if (!viz.output_pointwise_stress_and_strain())
          average_quantities(computed_quantities);
      }
    }
  }
}



// explicit instantiations
namespace aspect
{
  namespace Postprocess
  {
    namespace VisualizationPostprocessors
    {
      ASPECT_REGISTER_VISUALIZATION_POSTPROCESSOR(StressSecondInvariant,
                                                  "stress second invariant",
                                                  "A visualization output object that outputs "
                                                  "the second moment invariant of the deviatoric stress tensor."
                                                  "\n\n"
                                                  "Physical units: $\\text{Pa}$.")
    }
  }
}
