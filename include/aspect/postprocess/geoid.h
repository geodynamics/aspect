// ------------------------------------------------------
//
// SPDX-License-Identifier: GPL-2.0-or-later
//
// SPDX-FileCopyrightText: Copyright (C) 2015-2026 by the ASPECT authors.
//
// This file is part of ASPECT.
//
// Detailed license information governing the source code and
// contributions can be found in the folder LICENSES and in
// LICENSE and CONTRIBUTING.md at the top level directory.
//
// ------------------------------------------------------


#ifndef _aspect_postprocess_geoid_h
#define _aspect_postprocess_geoid_h

#include <aspect/postprocess/interface.h>
#include <aspect/simulator_access.h>


namespace aspect
{
  namespace Postprocess
  {
    /**
     * A postprocessor that computes the geoid anomaly at the surface.
     *
     * @ingroup Postprocessing
     */
    template <int dim>
    class Geoid : public Interface<dim>, public ::aspect::SimulatorAccess<dim>
    {
      public:
        /**
         * Evaluate the solution for the geoid in spherical harmonics and then transfer it to grid output.
         */
        std::pair<std::string,std::string>
        execute (TableHandler &statistics) override;

        /**
         * Register with the simulator the other postprocessors that we need
         * (namely: dynamic topography).
         */
        std::list<std::string>
        required_other_postprocessors() const override;

        /**
         * Declare the parameters this class takes through input files.
         */
        static
        void
        declare_parameters (ParameterHandler &prm);

        /**
         * Read the parameters this class declares from the parameter file.
         */
        void
        parse_parameters (ParameterHandler &prm) override;

        /**
         * Find if the top or bottom boundaries are free surfaces.
         */
        void initialize() override;

        /**
         * Evaluate the geoid solution at a point. The evaluation point
         * must be outside of the model domain, and it must be called
         * after execute().
         */
        double
        evaluate (const Point<dim> &) const;

      private:
        /**
         * Maximum degree when computing geoid from spherical harmonics.
         *
         * This variable is read from the parameter file through a parameter called 'Maximum degree'.
         */
        unsigned int max_degree;

        /**
         * Minimum degree when computing geoid from spherical harmonics.
         * This variable is read from the parameter file through a parameter called 'Minimum degree'.
         */
        unsigned int min_degree;

        /**
         * A parameter to control whether to output the data in geographical coordinates.
         * If true, output the data in longitudes and latitudes; if false, output data in x y z.
         * This variable is read from the parameter file through a parameter called 'Output data in geographical coordinates'.
         */
        bool output_in_lat_lon;

        /**
         * A parameter to control whether to output the spherical harmonic coefficients of the geoid anomaly
         * This variable is read from the parameter file through a parameter called 'Output geoid anomaly coefficients'.
         */
        bool output_geoid_anomaly_SH_coes;

        /**
         * A parameter to control whether to output the spherical harmonic coefficients of the surface topography contribution
         * This variable is read from the parameter file through a parameter called 'Output surface topography contribution coefficients'.
         */
        bool output_surface_topo_contribution_SH_coes;

        /**
         * A parameter to control whether to output the spherical harmonic coefficients of the CMB topography contribution
         * This variable is read from the parameter file through a parameter called 'Output CMB topography contribution coefficients'.
         */
        bool output_CMB_topo_contribution_SH_coes;

        /**
         * A parameter to control whether to output the spherical harmonic coefficients of the density anomaly
         * This variable is read from the parameter file through a parameter called 'Output density anomaly contribution coefficients'.
         */
        bool output_density_anomaly_contribution_SH_coes;

        /**
         * A parameter to control whether to output the free-air gravity anomaly
         * This variable is read from the parameter file through a parameter called 'Output gravity anomaly'.
         */
        bool output_gravity_anomaly;

        /**
         * Density value outside the surface boundary.
         * This variable is read from the parameter file through a parameter called 'Density above'.
         */
        double density_above;

        /**
         * Density value outside the CMB boundary.
         * This variable is read from the parameter file through a parameter called 'Density below'.
         */
        double density_below;

        /**
         * A parameter to control whether to include the surface topography contribution on geoid
         * This variable is read from the parameter file through a parameter called 'Include surface topography contribution'.
         */
        bool include_surface_topo_contribution;

        /**
         * A parameter to control whether to include the CMB topography contribution on geoid
         *
         * This variable is read from the parameter file through a parameter called 'Include CMB topography contribution'.
         */
        bool include_CMB_topo_contribution;

        /**
         * A parameter to control whether the topography used for the geoid accounts for self-gravitation,
         * i.e., for the deflection of the equipotential surfaces at the surface and CMB.
         *
         * This variable is read from the parameter file through a parameter called 'Include self gravitation'.
         */
        bool include_self_gravitation;

        /**
         * A parameter to specify if the top boundary is an active free surface
         */
        bool use_free_surface_topography;

        /**
         * A parameter to specify if the bottom boundary is an active free surface
         */
        bool use_free_CMB_topography;

        /**
         * Function to compute the real spherical harmonic coefficients (cos and sin part) from min degree to max degree
         * The input spherical_function is a vector of vectors.
         * The inner vector stores theta, phi, spherical infinitesimal, and function value on a spherical surface.
         * The outer vector stores the inner vector associated with each quadrature point on a spherical surface.
         */
        std::pair<std::vector<double>,std::vector<double>>
        to_spherical_harmonic_coefficients(const std::vector<std::vector<double>> &spherical_function) const;

        /**
         * Function to compute the density contribution in spherical harmonic expansion throughout the mantle
         * The input evaluation radius is the radius at which the gravitational potential of the density is needed.
         * It has to be either the outer radius of the model domain (if @p evaluate_at_surface is true, so that all of
         * the density lies below the evaluation radius), or the inner radius (if it is false, so that all of the
         * density lies above it).
         * This function returns a pair containing real spherical harmonics of density integral (cos and sin part) from min degree to max degree.
         */
        std::pair<std::vector<double>,std::vector<double>>
        density_contribution (const double evaluation_radius,
                              const bool evaluate_at_surface) const;

        /**
         * Function to add the effect of self-gravitation to the topography coefficients.
         *
         * The dynamic topography postprocessor computes the topography that balances the flow-induced normal stress
         * under a purely radial gravity. In a self-gravitating planet, the density anomalies and the topography
         * also perturb the gravitational potential, and the topography follows the perturbed equipotential
         * surfaces: $h_i = h_i^\text{dyn} + U_i/g_i$ at the surface and the CMB. Because $U_i$ depends on the topography
         * of both boundaries, this is a linear system with two unknowns for each spherical harmonic coefficient.
         *
         * This follows \cite{ZMTMG08}. The perturbed gravity $\nabla U$ adds the force $\rho_0 \nabla U$ to the
         * momentum equation. For a constant reference density $\rho_0$, this force is the gradient of $\rho_0 U$ and only
         * changes the pressure: The pressure computed without the force is the reduced pressure $P = p - \rho_0 U$,
         * and the velocity is the same. The topography has to balance the stress that contains the actual pressure $p$, and
         * the fluid on the other side of the boundary is also subject to $U$. With the stress $\tilde\sigma_{rr}$
         * that contains $P$, this leads to $h = \tilde\sigma_{rr}/(\Delta\rho g) + U/g$ at the CMB (their equation 33) and
         * $h = -\tilde\sigma_{rr}/(\Delta\rho g) + U/g$ at the surface (their equation 28, if the density above the surface is zero),
         * where the first terms are $h^\text{dyn}$.
         *
         * The topography coefficients of degrees two and higher in @p surface_topography and @p CMB_topography
         * are replaced by the solution of this system. Topography that is not included in the geoid
         * stays zero. The input @p surface_density_integral contains the result of
         * density_contribution() for the surface.
         */
        void
        add_self_gravitation (const double outer_radius,
                              const double inner_radius,
                              const double surface_gravity,
                              const double CMB_gravity,
                              const double surface_delta_rho,
                              const double CMB_delta_rho,
                              const std::pair<std::vector<double>,std::vector<double>> &surface_density_integral,
                              std::pair<std::vector<double>,std::vector<double>> &surface_topography,
                              std::pair<std::vector<double>,std::vector<double>> &CMB_topography) const;

        /**
         * Function to compute the surface and CMB topography contribution in spherical harmonic expansion
         * The input inner and outer radius are used to calculate spherical infinitesimal area, i.e., sin(theta)*d_theta*d_phi
         * associated with each quadrature point on surface and bottom respectively.
         * This function returns a pair containing surface and CMB topography's real spherical harmonic coefficients (cos and sin part)
         * from min degree to max degree. The surface and CMB average density are also included as the first single element of each subpair respectively.
         * The topography is based on the dynamic topography postprocessor in case of no free surface,
         * and based on the real surface from the geometry model in case of a free surface.
         */
        std::pair<std::pair<double, std::pair<std::vector<double>,std::vector<double>>>, std::pair<double, std::pair<std::vector<double>,std::vector<double>>>>
        topography_contribution(const double &outer_radius,
                                const double &inner_radius) const;

        /**
         * A vector to store the cosine terms of the geoid anomaly spherical harmonic coefficients.
         *
         * These coefficients are computed afresh by execute() and are subsequently
         * accessed through evaluate(), for example by the sea level postprocessor.
         * Consequently, they do not need to be serialized for checkpoint/restart:
         * execute() recomputes them before dependent postprocessors use them.
         */
        std::vector<double> geoid_coecos;

        /**
         * A vector to store the sine terms of the geoid anomaly spherical harmonic coefficients.
         *
         * See geoid_coecos for why these runtime values are not serialized.
         */
        std::vector<double> geoid_coesin;
    };
  }
}


#endif
