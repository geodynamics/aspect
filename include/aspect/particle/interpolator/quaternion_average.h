// ------------------------------------------------------
//
// SPDX-License-Identifier: GPL-2.0-or-later
//
// SPDX-FileCopyrightText: Copyright (C) 2026-2027 by the ASPECT authors.
//
// This file is part of ASPECT.
//
// Detailed license information governing the source code and
// contributions can be found in the folder LICENSES and in
// LICENSE and CONTRIBUTING.md at the top level directory.
//
// ------------------------------------------------------

#ifndef _aspect_particle_interpolator_quaternion_average_h
#define _aspect_particle_interpolator_quaternion_average_h

#include <aspect/particle/interpolator/interface.h>
#include <aspect/simulator_access.h>

namespace aspect
{
  namespace Particle
  {
    namespace Interpolator
    {

      /**
       * @brief Symmetry group of the underlying orientations that are supposed to be averaged.
       * This determines which symmetry operators are used to project rotations
       * into the fundamental zone of the respective symmetry group.
       * triclinic: equates to no symmetry or the identity as the only symmetry operator.
       * In this case a standard average for rotations represented by quaternions is used.
       * orthorhombic: symmetry group with 4 symmetry elements.
       * In this case an experimental algorithm to take into account crystal symmetries is used.
       */
      enum class SymmetryGroup
      {
        triclinic, orthorhombic
      };

      /**
       * Return the averaged properties of all particles on the given cell.
       *
       * @ingroup ParticleInterpolators
       */
      template <int dim>
      class QuaternionAverage : public Interface<dim>, public aspect::SimulatorAccess<dim>
      {
        public:
          /**
           * Return the average rotation or crystal orientation per mineral of all quaternion component fields.
           * Also returns the interpolated properties of all not quaternion properties using a base interpolation scheme.
           */
          std::vector<std::vector<double>>
          properties_at_points(const ParticleHandler<dim> &particle_handler,
                               const std::vector<Point<dim>> &positions,
                               const ComponentMask &selected_properties,
                               const typename parallel::distributed::Triangulation<dim>::active_cell_iterator &cell) const override;

          // avoid -Woverloaded-virtual:
          using Interface<dim>::properties_at_points;

          /**
           * @copydoc Interface<dim>::declare_parameters()
           */
          static
          void
          declare_parameters (ParameterHandler &prm);

          /**
           * @copydoc Interface<dim>::parse_parameters()
           */
          void
          parse_parameters (ParameterHandler &prm) override;

          /**
           * enable setting the symmetry group for testing purposes
           */
          void set_symmetry_group(const SymmetryGroup group);

          /**
           * Average over the reduced space of rotations $SO(3)/G_{cr}$,
           * where $G_{cr} \subset SO(3)$ is the symmetry group that contains the rotations under which a crystal stays invariant.
           * (e.g. Man 2022 (https://doi.org/10.1007/s10659-022-09882-8), Chapter 6)
           * The average is taken by iteratively projecting all rotations into the fundamental zone around a proposed mean value.
           */
          std::array<double,4>
          symmetry_average(const std::vector<std::array<double,4>> &quaternions, const std::vector<double> &weights) const;

          /**
           * An average for weighted rotations based on minimizing the weighted squared Frobenius norm between rotations.
           * Corresponds to $\mathbf{R}_{\mathrm{mean}} = \mathrm{argmin}_{\mathbf{R}} (\sum_i w_i||\mathbf{R}_i - \mathbf{R}||_F^2)$, represented by a quaternion.
           * Returns the output as a quaternion in the half-space where q.w $\geq$ 0.
           * See Markley et al. 2007 (doi:10.2514/1.28949).
           */
          std::array<double,4>
          markley_average(const std::vector<std::array<double,4>> &quaternions, const std::vector<double> &weights) const;

        private:

          /**
           * Returns the Euclidean distance between two rotations, each represented by a quaternion.
           * Euclidean here means the shortest path in the ambient space M(3), the space of all 3x3 matrices.
           * This metric is equivalent to the Frobenius norm between two matrices $||R_1 - R_2||_F$
           * and lies in the interval $[0,2\sqrt{2}]$.
           * For a comparison of different metrics, see Huynh 2009 (https://doi.org/10.1007%2Fs10851-009-0161-2).
           */
          double
          SO3_euclidean_metric(const std::array<double,4> &quaternion1, const std::array<double,4> &quaternion2) const;

          /**
           * Sends a quaternion into the fundamental zone of the reference quaternion.
           * The fundamental zone contains only one representation of any crystal orientation.
           * In this case, the representation closest to the reference quaternion is chosen.
           * In this function, all possible representations of a crystal orientation for one rotation are hard-coded and can be expanded for any other symmetry group.
           */
          std::array<double,4>
          to_fundamental_zone(const std::array<double,4> &quaternion, const std::array<double,4> &reference_quaternion) const;

          /**
           * Objective function to be minimized by the algorithm in symmetry_average
           * Gives the weighted squared Euclidean distance between all rotations given by quaternions
           * and a proposed average given by mean_quat
           * Corresponds to $\sum_i w_i||\mathbf{R}_i - \mathbf{R}||_F^2$
           * written in terms of quaternions.
           */
          double
          objective_function(const std::array<double,4> &mean_quaternion, const std::vector<std::array<double,4>> &quaternion_distribution, const std::vector<double> &weights) const;

          /**
           * Number of minerals present, each is averaged separately.
           * Read from the minerals specified in crystal preferred orientation.
           */
          unsigned int n_minerals;

          /**
           * The symmetry group of the orientations that are supposed to be averaged.
           * This variable is read from the parameter file through a parameter
           * called 'Symmetry group'.
           */
          SymmetryGroup symmetry_group;

          /**
           * Stores the data position of the first quaternion component for each mineral
           * used such that one does not have to sift through all particle properties
           * to find the quaternions.
           */
          std::vector<unsigned int> quaternion_data_pos;

          /**
           * A component mask that determines whether a given particle property is not a quaternion.
           * The properties that are not quaternions and are interpolated from particles to the field are passed to the base interpolator.
           */
          ComponentMask not_quaternion_properties;

          /**
           * Particle interpolator that is used to interpolate all particle properties but quaternions.
           */
          std::unique_ptr<Interface<dim>> base_interpolator;

      };
    }
  }
}

#endif
