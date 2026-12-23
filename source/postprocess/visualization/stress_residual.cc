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


#include <aspect/postprocess/visualization/stress_residual.h>
#include <aspect/material_model/visco_plastic.h>
#include <aspect/utilities.h>

namespace aspect
{
  namespace Postprocess
  {
    namespace VisualizationPostprocessors
    {
      template <int dim>
      StressResidual<dim>::
      StressResidual ()
        :
        DataPostprocessorScalar<dim> ("stress_residual",
                                      update_values | update_gradients | update_quadrature_points)
      {}



      template <int dim>
      void
      StressResidual<dim>::
      evaluate_vector_field(const DataPostprocessorInputs::Vector<dim> &input_data,
                            std::vector<Vector<double>> &computed_quantities) const
      {
        AssertThrow(Plugins::plugin_type_matches<const MaterialModel::ViscoPlastic<dim>>(this->get_material_model()),
                    ExcMessage("This postprocessor only works with the viscoplastic material model. "));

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

        MaterialModel::MaterialModelInputs<dim> in(input_data,
                                                   this->introspection());
        MaterialModel::MaterialModelOutputs<dim> out(n_quadrature_points,
                                                     this->n_compositional_fields());

        in.requested_properties = MaterialModel::MaterialProperties::viscosity;
        in.current_cell = input_data.template get_cell<dim>();

        // Get the viscosity
        this->get_material_model().evaluate(in, out);

        for (unsigned int q = 0; q < n_quadrature_points; ++q)
          {
            const SymmetricTensor<2, dim> strain_rate = in.strain_rate[q];
            const SymmetricTensor<2, dim> deviatoric_strain_rate = (this->get_material_model().is_compressible()
                                                                    ? strain_rate - 1. / 3 * trace(strain_rate) * unit_symmetric_tensor<dim>()
                                                                    : strain_rate);

            const double eta = out.viscosities[q];

            // Compressive stress is positive in geoscience applications.
            SymmetricTensor<2, dim> deviatoric_stress = -2. * eta * deviatoric_strain_rate;

            if (this->get_parameters().enable_elasticity == true)
              {
                deviatoric_stress = -(Utilities::Tensors::to_symmetric_tensor<dim>(&in.composition[q][this->introspection().compositional_index_for_name("ve_stress_xx")],
                                                                                   &in.composition[q][this->introspection().compositional_index_for_name("ve_stress_xx")]+SymmetricTensor<2, dim>::n_independent_components));
              }

            // Compute the second moment invariant of the deviatoric stress
            const double stress_invariant = std::sqrt(std::fabs(Utilities::Tensors::consistent_second_invariant_of_deviatoric_tensor(deviatoric_stress)));

            // Get the current yield_stress
            const std::shared_ptr<const MaterialModel::PlasticAdditionalOutputs<dim>> plastic_output
              = out.template get_additional_output_object<MaterialModel::PlasticAdditionalOutputs<dim>>();
            const double yield_stress = plastic_output->yield_stresses[q];

            // Compute the difference between the second stress invariant and the yield stress
            computed_quantities[q](0) = stress_invariant - yield_stress;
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
      ASPECT_REGISTER_VISUALIZATION_POSTPROCESSOR(StressResidual,
                                                  "stress residual",
                                                  "A visualization output object that generates output "
                                                  "for the difference between the second moment invariant "
                                                  "of the deviatoric stress tensor and the yield stress. "
                                                  "Note that this plugin currently only works when the "
                                                  "'visco plastic' material model is used. ")
    }
  }
}
