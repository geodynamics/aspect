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


#include <aspect/boundary_traction/ocean_pressure.h>
#include <aspect/gravity_model/interface.h>


namespace aspect
{
  namespace BoundaryTraction
  {
    template <int dim>
    Tensor<1,dim>
    OceanPressure<dim>::
    boundary_traction (const types::boundary_id,
                       const Point<dim> &position,
                       const Tensor<1,dim> &normal_vector) const
    {
      const Tensor<1,dim> gravity = this->get_gravity_model().gravity_vector(position);
      const double gravity_norm = gravity.norm();
      AssertThrow (gravity_norm > 0.0,
                   ExcMessage("The `ocean pressure' boundary traction model needs a "
                              "nonzero gravity to define the hydrostatic pressure."));

      // Height measured against the direction of gravity.
      const double height = -(gravity / gravity_norm) * position;

      const double pressure = reference_pressure
                              + fluid_density * gravity_norm * (reference_height - height);

      return -pressure * normal_vector;
    }



    template <int dim>
    void
    OceanPressure<dim>::declare_parameters (ParameterHandler &prm)
    {
      prm.enter_subsection ("Boundary traction model");
      {
        prm.enter_subsection ("Ocean pressure");
        {
          prm.declare_entry ("Fluid density", "1000.",
                             Patterns::Double (0.),
                             "The density of the fluid on the other side of the "
                             "boundary. Units: \\si{\\kilogram\\per\\meter\\cubed}.");
          prm.declare_entry ("Reference height", "0.",
                             Patterns::Double (),
                             "The height, measured against the direction of gravity, "
                             "at which the fluid pressure is the reference pressure. "
                             "This is the $y$ (2d) or $z$ (3d) coordinate in a box "
                             "with vertical gravity, and the radius for radial "
                             "gravity. Units: \\si{\\meter}.");
          prm.declare_entry ("Reference pressure", "0.",
                             Patterns::Double (),
                             "The fluid pressure at the reference height. "
                             "Units: \\si{\\pascal}.");
        }
        prm.leave_subsection ();
      }
      prm.leave_subsection ();
    }



    template <int dim>
    void
    OceanPressure<dim>::parse_parameters (ParameterHandler &prm)
    {
      prm.enter_subsection ("Boundary traction model");
      {
        prm.enter_subsection ("Ocean pressure");
        {
          fluid_density = prm.get_double ("Fluid density");
          reference_height = prm.get_double ("Reference height");
          reference_pressure = prm.get_double ("Reference pressure");
        }
        prm.leave_subsection ();
      }
      prm.leave_subsection ();
    }
  }
}

// explicit instantiations
namespace aspect
{
  namespace BoundaryTraction
  {
    ASPECT_REGISTER_BOUNDARY_TRACTION_MODEL(OceanPressure,
                                            "ocean pressure",
                                            "The traction exerted by a fluid in hydrostatic "
                                            "equilibrium on the other side of the boundary, for "
                                            "example an ocean below an ice shell: the traction is "
                                            "$-p \\mathbf n$, normal to the deformed boundary, with "
                                            "$p = p_\\text{ref} + \\rho_f |\\mathbf g| (z_\\text{ref} - z)$, "
                                            "where $z = -\\hat{\\mathbf g} \\cdot \\mathbf x$ is the "
                                            "height measured against the direction of gravity. Where "
                                            "the boundary is deflected downward, the fluid pressure is "
                                            "larger. Together with a deforming boundary (for example "
                                            "the `stefan' or `free surface' mesh deformation plugins), "
                                            "this lets the boundary find its isostatic position, and "
                                            "the density difference between the fluid and the "
                                            "material above it resists topography on the boundary.")
  }
}
