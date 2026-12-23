// ------------------------------------------------------
//
// SPDX-License-Identifier: GPL-2.0-or-later
//
// SPDX-FileCopyrightText: Copyright (C) 2023-2026 by the ASPECT authors.
//
// This file is part of ASPECT.
//
// Detailed license information governing the source code and
// contributions can be found in the folder LICENSES and in
// LICENSE and CONTRIBUTING.md at the top level directory.
//
// ------------------------------------------------------

#include <aspect/particle/property/cpo_bingham_average.h>

#include <aspect/particle/manager.h>
#include <aspect/particle/property/interface.h>
#include <aspect/particle/property/crystal_preferred_orientation.h>

#include <aspect/utilities.h>

namespace aspect
{
  namespace Particle
  {
    namespace Property
    {
      template <int dim>
      void
      CpoBinghamAverage<dim>::initialize ()
      {
        const unsigned int my_rank = Utilities::MPI::this_mpi_process(MPI_COMM_WORLD);
        this->random_number_generator.seed(random_number_seed+my_rank);
        const auto &manager = this->get_particle_manager(this->get_particle_manager_index()).get_property_manager();
        AssertThrow(manager.plugin_name_exists("crystal preferred orientation"),
                    ExcMessage("No crystal preferred orientation property plugin found."));

        AssertThrow(manager.check_plugin_order("crystal preferred orientation","cpo bingham average"),
                    ExcMessage("To use the cpo bingham average plugin, the cpo plugin need to be defined before this plugin."));

        cpo_data_position = manager.get_data_info().get_position_by_plugin_index(manager.get_plugin_index_by_name("crystal preferred orientation"));

      }



      template <int dim>
      void
      CpoBinghamAverage<dim>::update ()
      {
        // Set the random number generator seed to a different value for each MPI process and
        // timestep to ensure that the random numbers are different for each process and timestep,
        // but at the same time reproducible for each process and timestep. With this trick,
        // we don't have to serialize the random number generator.
        const unsigned int my_rank = Utilities::MPI::this_mpi_process(MPI_COMM_WORLD);
        this->random_number_generator.seed(random_number_seed + my_rank + this->get_timestep_number());
      }



      template <int dim>
      void
      CpoBinghamAverage<dim>::initialize_one_particle_property(const Point<dim> &,
                                                               std::vector<double> &data) const
      {
        std::vector<double> volume_fractions_grains(n_grains);
        std::vector<Tensor<2,3>> rotation_matrices_grains(n_grains);
        for (unsigned int mineral_i = 0; mineral_i < n_minerals; ++mineral_i)
          {
            // create volume fractions and rotation matrix vectors in the order that it is stored in the data array
            for (unsigned int grain_i = 0; grain_i < n_grains; ++grain_i)
              {
                volume_fractions_grains[grain_i] = cpo_particle_property->get_volume_fractions_grains(cpo_data_position,data,mineral_i,grain_i);
                rotation_matrices_grains[grain_i] = cpo_particle_property->get_rotation_matrix_grains(cpo_data_position,data,mineral_i,grain_i);
              }

            const std::vector<Tensor<2,3>> weighted_rotation_matrices =
              Utilities::rotation_matrices_random_draw_volume_weighting(volume_fractions_grains,
                                                                        rotation_matrices_grains,
                                                                        n_samples,
                                                                        this->random_number_generator);

            switch (rotation_format)
              {
                case RotationFormat::full_matrix:
                {
                  const std::array<std::array<double,6>,3> bingham_average = compute_bingham_average(weighted_rotation_matrices, std::integral_constant<int,6> {});
                  for (unsigned int i = 0; i < 3; ++i)
                    for (unsigned int j = 0; j < 6; ++j)
                      data.emplace_back(bingham_average[i][j]);
                  break;
                }
                case RotationFormat::euler_angles:
                {
                  const std::array<std::array<double,4>,3> bingham_average = compute_bingham_average(weighted_rotation_matrices, std::integral_constant<int,4> {});
                  for (unsigned int i = 0; i < 3; ++i)
                    for (unsigned int j = 0; j < 4; ++j)
                      data.emplace_back(bingham_average[i][j]);
                  break;
                }
                case RotationFormat::quaternion:
                {
                  const std::pair<std::array<double, 4>, std::array<std::array<double,2>,3>> bingham_average = compute_bingham_average(weighted_rotation_matrices, std::integral_constant<int,2> {});

                  for (unsigned int i = 0; i < 4; ++i)
                    data.emplace_back(bingham_average.first[i]);

                  for (unsigned int i = 0; i < 3; ++i)
                    for (unsigned int j = 0; j < 2; ++j)
                      data.emplace_back(bingham_average.second[i][j]);
                  break;
                }
              }

          }
      }



      namespace
      {
        // Generate a combined, deterministic random number seed out of the given inputs.
        template <int dim>
        std::seed_seq
        generate_seed(const unsigned int random_number_seed,
                      const unsigned int timestep_number,
                      const typename DoFHandler<dim>::active_cell_iterator &cell)
        {
          // Use a stable cell identity instead of a rank-local active cell index.
          // Mix the seed inputs rather than adding them, so different combinations
          // of cell and time step numbers do not trivially give the same seed.
          const auto cell_id = cell->id().template to_binary<dim>();
          small_vector<unsigned int,10> seed_data {random_number_seed, timestep_number};
          for (unsigned int i = 0; i < cell_id.size(); ++i)
            {
              // Split each entry into low and high 32-bit words for std::seed_seq.
              // Cast to unsigned long long int (at least 64 bits) before shifting:
              // older deal.II versions use 32-bit entries, for which shifting
              // by 32 would be undefined.
              // The unsigned int casts extract each word in the seed input type.
              seed_data.push_back(static_cast<unsigned int>(cell_id[i]));
              seed_data.push_back(static_cast<unsigned int>(static_cast<unsigned long long int>(cell_id[i]) >> 32));
            }

          return std::seed_seq(seed_data.begin(), seed_data.end());
        }
      }



      template <int dim>
      void
      CpoBinghamAverage<dim>::update_particle_properties(const ParticleUpdateInputs<dim> &inputs,
                                                         typename ParticleHandler<dim>::particle_iterator_range &particles) const
      {
        std::seed_seq seed = generate_seed<dim>(random_number_seed, this->get_timestep_number(), inputs.current_cell);
        std::mt19937 random_number_generator(seed);
        std::vector<double> volume_fractions_grains(n_grains);
        std::vector<Tensor<2,3>> rotation_matrices_grains(n_grains);

        for (auto &particle: particles)
          {
            ArrayView<double> data = particle.get_properties();
            for (unsigned int mineral_i = 0; mineral_i < n_minerals; ++mineral_i)
              {
                // create volume fractions and rotation matrix vectors in the order that it is stored in the data array
                for (unsigned int grain_i = 0; grain_i < n_grains; ++grain_i)
                  {
                    volume_fractions_grains[grain_i] = cpo_particle_property->get_volume_fractions_grains(cpo_data_position,data,mineral_i,grain_i);
                    rotation_matrices_grains[grain_i] = cpo_particle_property->get_rotation_matrix_grains(cpo_data_position,data,mineral_i,grain_i);
                  }

                const std::vector<Tensor<2,3>> weighted_rotation_matrices = Utilities::rotation_matrices_random_draw_volume_weighting(volume_fractions_grains, rotation_matrices_grains, n_samples, random_number_generator);

                switch (rotation_format)
                  {
                    case RotationFormat::full_matrix:
                    {
                      std::array<std::array<double,6>,3> bingham_average = compute_bingham_average(weighted_rotation_matrices, std::integral_constant<int,6> {});

                      for (unsigned int i = 0; i < 3; ++i)
                        for (unsigned int j = 0; j < 6; ++j)
                          data[this->data_position + mineral_i*18 + i*6 + j] = bingham_average[i][j];
                      break;
                    }
                    case RotationFormat::euler_angles:
                    {
                      std::array<std::array<double,4>,3> bingham_average = compute_bingham_average(weighted_rotation_matrices, std::integral_constant<int,4> {});

                      for (unsigned int i = 0; i < 3; ++i)
                        for (unsigned int j = 0; j < 4; ++j)
                          data[this->data_position + mineral_i*12 + i*4 + j] = bingham_average[i][j];
                      break;
                    }
                    case RotationFormat::quaternion:
                    {
                      std::pair<std::array<double, 4>, std::array<std::array<double,2>,3>> bingham_average = compute_bingham_average(weighted_rotation_matrices, std::integral_constant<int,2> {});

                      for (unsigned int i=0; i<4; ++i)
                        data[this->data_position + mineral_i*10 + i] = bingham_average.first[i];

                      for (unsigned int i = 0; i < 3; ++i)
                        for (unsigned int j = 0; j < 2; ++j)
                          data[this->data_position + mineral_i*10 + 4 + i*2+j] = bingham_average.second[i][j];
                      break;
                    }
                  }
              }
          }
      }



      template <int dim>
      std::array<std::array<double,6>,3>
      CpoBinghamAverage<dim>::compute_bingham_average(std::vector<Tensor<2,3>> matrices, std::integral_constant<int,6>) const
      {
        AssertThrow(rotation_format == RotationFormat::full_matrix, ExcMessage("Must use full matrix when array length == 6"));

        SymmetricTensor<2,3> sum_matrix_a;
        SymmetricTensor<2,3> sum_matrix_b;
        SymmetricTensor<2,3> sum_matrix_c;

        // extracting the a, b and c orientations from the olivine a matrix
        // see https://courses.eas.ualberta.ca/eas421/lecturepages/orientation.html
        const unsigned int n_matrices = matrices.size();
        for (unsigned int i_grain = 0; i_grain < n_matrices; ++i_grain)
          {
            sum_matrix_a[0][0] += matrices[i_grain][0][0] * matrices[i_grain][0][0]; // SUM(l^2)
            sum_matrix_a[1][1] += matrices[i_grain][0][1] * matrices[i_grain][0][1]; // SUM(m^2)
            sum_matrix_a[2][2] += matrices[i_grain][0][2] * matrices[i_grain][0][2]; // SUM(n^2)
            sum_matrix_a[0][1] += matrices[i_grain][0][0] * matrices[i_grain][0][1]; // SUM(l*m)
            sum_matrix_a[0][2] += matrices[i_grain][0][0] * matrices[i_grain][0][2]; // SUM(l*n)
            sum_matrix_a[1][2] += matrices[i_grain][0][1] * matrices[i_grain][0][2]; // SUM(m*n)


            sum_matrix_b[0][0] += matrices[i_grain][1][0] * matrices[i_grain][1][0]; // SUM(l^2)
            sum_matrix_b[1][1] += matrices[i_grain][1][1] * matrices[i_grain][1][1]; // SUM(m^2)
            sum_matrix_b[2][2] += matrices[i_grain][1][2] * matrices[i_grain][1][2]; // SUM(n^2)
            sum_matrix_b[0][1] += matrices[i_grain][1][0] * matrices[i_grain][1][1]; // SUM(l*m)
            sum_matrix_b[0][2] += matrices[i_grain][1][0] * matrices[i_grain][1][2]; // SUM(l*n)
            sum_matrix_b[1][2] += matrices[i_grain][1][1] * matrices[i_grain][1][2]; // SUM(m*n)


            sum_matrix_c[0][0] += matrices[i_grain][2][0] * matrices[i_grain][2][0]; // SUM(l^2)
            sum_matrix_c[1][1] += matrices[i_grain][2][1] * matrices[i_grain][2][1]; // SUM(m^2)
            sum_matrix_c[2][2] += matrices[i_grain][2][2] * matrices[i_grain][2][2]; // SUM(n^2)
            sum_matrix_c[0][1] += matrices[i_grain][2][0] * matrices[i_grain][2][1]; // SUM(l*m)
            sum_matrix_c[0][2] += matrices[i_grain][2][0] * matrices[i_grain][2][2]; // SUM(l*n)
            sum_matrix_c[1][2] += matrices[i_grain][2][1] * matrices[i_grain][2][2]; // SUM(m*n)

          }
        const std::array<std::pair<double,Tensor<1,3,double>>, 3> eigenvectors_a = eigenvectors(sum_matrix_a, SymmetricTensorEigenvectorMethod::jacobi);
        const std::array<std::pair<double,Tensor<1,3,double>>, 3> eigenvectors_b = eigenvectors(sum_matrix_b, SymmetricTensorEigenvectorMethod::jacobi);
        const std::array<std::pair<double,Tensor<1,3,double>>, 3> eigenvectors_c = eigenvectors(sum_matrix_c, SymmetricTensorEigenvectorMethod::jacobi);

        // average axis = eigenvector * largest eigenvalue
        const Tensor<1,3,double> averaged_a = eigenvectors_a[0].second * eigenvectors_a[0].first;
        const Tensor<1,3,double> averaged_b = eigenvectors_b[0].second * eigenvectors_b[0].first;
        const Tensor<1,3,double> averaged_c = eigenvectors_c[0].second * eigenvectors_a[0].first;

        // eigenvalues of all axes, used in the anisotropic viscosity material model to compute Hill's coefficients
        const double eigenvalue_a1 = eigenvectors_a[0].first/matrices.size();
        const double eigenvalue_a2 = eigenvectors_a[1].first/matrices.size();
        const double eigenvalue_a3 = eigenvectors_a[2].first/matrices.size();
        const double eigenvalue_b1 = eigenvectors_b[0].first/matrices.size();
        const double eigenvalue_b2 = eigenvectors_b[1].first/matrices.size();
        const double eigenvalue_b3 = eigenvectors_b[2].first/matrices.size();
        const double eigenvalue_c1 = eigenvectors_c[0].first/matrices.size();
        const double eigenvalue_c2 = eigenvectors_c[1].first/matrices.size();
        const double eigenvalue_c3 = eigenvectors_c[2].first/matrices.size();

        return
        {
          {
            {{averaged_a[0],averaged_a[1],averaged_a[2], eigenvalue_a1, eigenvalue_a2, eigenvalue_a3}},
            {{averaged_b[0],averaged_b[1],averaged_b[2], eigenvalue_b1, eigenvalue_b2, eigenvalue_b3}},
            {{averaged_c[0],averaged_c[1],averaged_c[2], eigenvalue_c1, eigenvalue_c2, eigenvalue_c3}}
          }
        };

      }



      template <int dim>
      std::array<std::array<double,4>,3>
      CpoBinghamAverage<dim>::compute_bingham_average(std::vector<Tensor<2,3>> matrices, std::integral_constant<int,4>) const
      {
        AssertThrow(rotation_format == RotationFormat::euler_angles, ExcMessage("Must use euler angles when array length == 4"));

        SymmetricTensor<2,3> sum_matrix_a;
        SymmetricTensor<2,3> sum_matrix_b;
        SymmetricTensor<2,3> sum_matrix_c;

        // extracting the a, b and c orientations from the olivine a matrix
        // see https://courses.eas.ualberta.ca/eas421/lecturepages/orientation.html
        const unsigned int n_matrices = matrices.size();
        for (unsigned int i_grain = 0; i_grain < n_matrices; ++i_grain)
          {
            sum_matrix_a[0][0] += matrices[i_grain][0][0] * matrices[i_grain][0][0]; // SUM(l^2)
            sum_matrix_a[1][1] += matrices[i_grain][0][1] * matrices[i_grain][0][1]; // SUM(m^2)
            sum_matrix_a[2][2] += matrices[i_grain][0][2] * matrices[i_grain][0][2]; // SUM(n^2)
            sum_matrix_a[0][1] += matrices[i_grain][0][0] * matrices[i_grain][0][1]; // SUM(l*m)
            sum_matrix_a[0][2] += matrices[i_grain][0][0] * matrices[i_grain][0][2]; // SUM(l*n)
            sum_matrix_a[1][2] += matrices[i_grain][0][1] * matrices[i_grain][0][2]; // SUM(m*n)


            sum_matrix_b[0][0] += matrices[i_grain][1][0] * matrices[i_grain][1][0]; // SUM(l^2)
            sum_matrix_b[1][1] += matrices[i_grain][1][1] * matrices[i_grain][1][1]; // SUM(m^2)
            sum_matrix_b[2][2] += matrices[i_grain][1][2] * matrices[i_grain][1][2]; // SUM(n^2)
            sum_matrix_b[0][1] += matrices[i_grain][1][0] * matrices[i_grain][1][1]; // SUM(l*m)
            sum_matrix_b[0][2] += matrices[i_grain][1][0] * matrices[i_grain][1][2]; // SUM(l*n)
            sum_matrix_b[1][2] += matrices[i_grain][1][1] * matrices[i_grain][1][2]; // SUM(m*n)


            sum_matrix_c[0][0] += matrices[i_grain][2][0] * matrices[i_grain][2][0]; // SUM(l^2)
            sum_matrix_c[1][1] += matrices[i_grain][2][1] * matrices[i_grain][2][1]; // SUM(m^2)
            sum_matrix_c[2][2] += matrices[i_grain][2][2] * matrices[i_grain][2][2]; // SUM(n^2)
            sum_matrix_c[0][1] += matrices[i_grain][2][0] * matrices[i_grain][2][1]; // SUM(l*m)
            sum_matrix_c[0][2] += matrices[i_grain][2][0] * matrices[i_grain][2][2]; // SUM(l*n)
            sum_matrix_c[1][2] += matrices[i_grain][2][1] * matrices[i_grain][2][2]; // SUM(m*n)

          }
        const std::array<std::pair<double,Tensor<1,3,double>>, 3> eigenvectors_a = eigenvectors(sum_matrix_a, SymmetricTensorEigenvectorMethod::jacobi);
        const std::array<std::pair<double,Tensor<1,3,double>>, 3> eigenvectors_b = eigenvectors(sum_matrix_b, SymmetricTensorEigenvectorMethod::jacobi);
        const std::array<std::pair<double,Tensor<1,3,double>>, 3> eigenvectors_c = eigenvectors(sum_matrix_c, SymmetricTensorEigenvectorMethod::jacobi);

        // eigenvalues of all axes, used in the anisotropic viscosity material model to compute Hill's coefficients
        const double eigenvalue_a1 = eigenvectors_a[0].first/matrices.size();
        const double eigenvalue_a2 = eigenvectors_a[1].first/matrices.size();
        const double eigenvalue_a3 = eigenvectors_a[2].first/matrices.size();
        const double eigenvalue_b1 = eigenvectors_b[0].first/matrices.size();
        const double eigenvalue_b2 = eigenvectors_b[1].first/matrices.size();
        const double eigenvalue_b3 = eigenvectors_b[2].first/matrices.size();
        const double eigenvalue_c1 = eigenvectors_c[0].first/matrices.size();
        const double eigenvalue_c2 = eigenvectors_c[1].first/matrices.size();
        const double eigenvalue_c3 = eigenvectors_c[2].first/matrices.size();

        const Tensor<1,3,double> eigvec_a = eigenvectors_a[0].second;
        const Tensor<1,3,double> eigvec_b = eigenvectors_b[0].second;
        const Tensor<1,3,double> eigvec_c = eigenvectors_c[0].second;

        // compute cross product to check for handedness of output rotation
        // this equals (a x b) * c = \epsilon_ijk a_i b_j c_k
        // where the levi civita symbol \epsilon is used to compute the cross product
        double handedness = 0;
        for (unsigned int i1=0; i1<3; i1++)
          for (unsigned int i2=0; i2<3; i2++)
            for (unsigned int i3=0; i3<3; i3++)
              handedness += Utilities::Tensors::levi_civita<3>()[i1][i2][i3]*eigvec_a[i1]*eigvec_b[i2]*eigvec_c[i3];

        // build rotation matrix from the eigen vectors
        Tensor<2,3> R_CPO;
        R_CPO[0][0] = eigvec_a[0];
        R_CPO[1][0] = eigvec_a[1];
        R_CPO[2][0] = eigvec_a[2];
        R_CPO[0][1] = eigvec_b[0];
        R_CPO[1][1] = eigvec_b[1];
        R_CPO[2][1] = eigvec_b[2];
        // ensure right-handedness
        if (handedness < 0)
          {
            R_CPO[0][2] = -eigvec_c[0];
            R_CPO[1][2] = -eigvec_c[1];
            R_CPO[2][2] = -eigvec_c[2];
          }
        else
          {
            R_CPO[0][2] = eigvec_c[0];
            R_CPO[1][2] = eigvec_c[1];
            R_CPO[2][2] = eigvec_c[2];
          }

        // convert rotation matrix to euler angles phi1, theta, phi2
        Tensor<2,3> Rot = transpose(R_CPO);
        Rot = dealii::project_onto_orthogonal_tensors(Rot);
        // save euler angles in radians
        std::array<double,3> EA = Utilities::zxz_euler_angles_from_rotation_matrix(Rot); // in degrees
        const double phi1 = EA[0]*constants::degree_to_radians;
        const double theta = EA[1]*constants::degree_to_radians;
        const double phi2 = EA[2]*constants::degree_to_radians;

        return
        {
          {
            {{phi1, eigenvalue_a1, eigenvalue_a2, eigenvalue_a3}},
            {{theta, eigenvalue_b1, eigenvalue_b2, eigenvalue_b3}},
            {{phi2, eigenvalue_c1, eigenvalue_c2, eigenvalue_c3}}
          }
        };

      }

      template <int dim>
      std::pair<std::array<double, 4>, std::array<std::array<double,2>,3>>
      CpoBinghamAverage<dim>::compute_bingham_average(std::vector<Tensor<2,3>> matrices, std::integral_constant<int,2>) const
      {
        AssertThrow(rotation_format == RotationFormat::quaternion, ExcMessage("must use quaternion when array length == 2"));

        SymmetricTensor<2,3> sum_matrix_a;
        SymmetricTensor<2,3> sum_matrix_b;
        SymmetricTensor<2,3> sum_matrix_c;

        // extracting the a, b and c orientations from the olivine a matrix
        // see https://courses.eas.ualberta.ca/eas421/lecturepages/orientation.html
        const unsigned int n_matrices = matrices.size();
        for (unsigned int i_grain = 0; i_grain < n_matrices; ++i_grain)
          {
            sum_matrix_a[0][0] += matrices[i_grain][0][0] * matrices[i_grain][0][0]; // SUM(l^2)
            sum_matrix_a[1][1] += matrices[i_grain][0][1] * matrices[i_grain][0][1]; // SUM(m^2)
            sum_matrix_a[2][2] += matrices[i_grain][0][2] * matrices[i_grain][0][2]; // SUM(n^2)
            sum_matrix_a[0][1] += matrices[i_grain][0][0] * matrices[i_grain][0][1]; // SUM(l*m)
            sum_matrix_a[0][2] += matrices[i_grain][0][0] * matrices[i_grain][0][2]; // SUM(l*n)
            sum_matrix_a[1][2] += matrices[i_grain][0][1] * matrices[i_grain][0][2]; // SUM(m*n)


            sum_matrix_b[0][0] += matrices[i_grain][1][0] * matrices[i_grain][1][0]; // SUM(l^2)
            sum_matrix_b[1][1] += matrices[i_grain][1][1] * matrices[i_grain][1][1]; // SUM(m^2)
            sum_matrix_b[2][2] += matrices[i_grain][1][2] * matrices[i_grain][1][2]; // SUM(n^2)
            sum_matrix_b[0][1] += matrices[i_grain][1][0] * matrices[i_grain][1][1]; // SUM(l*m)
            sum_matrix_b[0][2] += matrices[i_grain][1][0] * matrices[i_grain][1][2]; // SUM(l*n)
            sum_matrix_b[1][2] += matrices[i_grain][1][1] * matrices[i_grain][1][2]; // SUM(m*n)


            sum_matrix_c[0][0] += matrices[i_grain][2][0] * matrices[i_grain][2][0]; // SUM(l^2)
            sum_matrix_c[1][1] += matrices[i_grain][2][1] * matrices[i_grain][2][1]; // SUM(m^2)
            sum_matrix_c[2][2] += matrices[i_grain][2][2] * matrices[i_grain][2][2]; // SUM(n^2)
            sum_matrix_c[0][1] += matrices[i_grain][2][0] * matrices[i_grain][2][1]; // SUM(l*m)
            sum_matrix_c[0][2] += matrices[i_grain][2][0] * matrices[i_grain][2][2]; // SUM(l*n)
            sum_matrix_c[1][2] += matrices[i_grain][2][1] * matrices[i_grain][2][2]; // SUM(m*n)

          }
        const std::array<std::pair<double,Tensor<1,3,double>>, 3> eigenvectors_a = eigenvectors(sum_matrix_a, SymmetricTensorEigenvectorMethod::jacobi);
        const std::array<std::pair<double,Tensor<1,3,double>>, 3> eigenvectors_b = eigenvectors(sum_matrix_b, SymmetricTensorEigenvectorMethod::jacobi);
        const std::array<std::pair<double,Tensor<1,3,double>>, 3> eigenvectors_c = eigenvectors(sum_matrix_c, SymmetricTensorEigenvectorMethod::jacobi);

        // largest two eigenvalues of all axes, used in the anisotropic viscosity material model to compute Hill's coefficients
        const double eigenvalue_a1 = eigenvectors_a[0].first/matrices.size();
        const double eigenvalue_a2 = eigenvectors_a[1].first/matrices.size();
        const double eigenvalue_b1 = eigenvectors_b[0].first/matrices.size();
        const double eigenvalue_b2 = eigenvectors_b[1].first/matrices.size();
        const double eigenvalue_c1 = eigenvectors_c[0].first/matrices.size();
        const double eigenvalue_c2 = eigenvectors_c[1].first/matrices.size();

        const std::array<std::array<double,2>,3> evs = {{
            std::array<double,2>{{eigenvalue_a1, eigenvalue_a2}},
            std::array<double,2>{{eigenvalue_b1, eigenvalue_b2}},
            std::array<double,2>{{eigenvalue_c1, eigenvalue_c2}}
          }
        };

        const Tensor<1,3,double> eigvec_a = eigenvectors_a[0].second;
        const Tensor<1,3,double> eigvec_b = eigenvectors_b[0].second;
        Tensor<1,3,double> eigvec_c = eigenvectors_c[0].second;

        // compute (v1 x v2)*v3
        // in case this is negative (v1 x v2) and v3 approximately point in opposite directions
        // the rotation matrix then does not preserve orientation, but reverses it
        // (https://en.wikipedia.org/wiki/Cartesian_coordinate_system#Orientation_and_handedness)
        double handedness = 0;
        for (unsigned int i1=0; i1<3; i1++)
          for (unsigned int i2=0; i2<3; i2++)
            for (unsigned int i3=0; i3<3; i3++)
              handedness += Utilities::Tensors::levi_civita<3>()[i1][i2][i3]*eigvec_a[i1]*eigvec_b[i2]*eigvec_c[i3];

        // build an active rotation matrix from the eigenvectors
        Tensor<2,3> R_CPO;
        R_CPO[0][0] = eigvec_a[0];
        R_CPO[1][0] = eigvec_a[1];
        R_CPO[2][0] = eigvec_a[2];
        R_CPO[0][1] = eigvec_b[0];
        R_CPO[1][1] = eigvec_b[1];
        R_CPO[2][1] = eigvec_b[2];
        if (handedness < 0)
          {
            R_CPO[0][2] = -eigvec_c[0];
            R_CPO[1][2] = -eigvec_c[1];
            R_CPO[2][2] = -eigvec_c[2];
          }
        else
          {
            R_CPO[0][2] = eigvec_c[0];
            R_CPO[1][2] = eigvec_c[1];
            R_CPO[2][2] = eigvec_c[2];
          }

        // orthogonalize this rotation matrix
        Tensor<2,3> Rot = dealii::project_onto_orthogonal_tensors(R_CPO);
        // convert rotation matrix to quaternions
        std::array<double,4> quat = aspect::Utilities::Quaternions::rotation_matrix_to_quaternion(Rot, 1e-12);
        // only store evs 1 and 2 as sum_i \lambda_i = 1
        return std::make_pair(quat, evs);

      }



      template <int dim>
      UpdateTimeFlags
      CpoBinghamAverage<dim>::need_update() const
      {
        return update_output_step;
      }



      template <int dim>
      UpdateFlags
      CpoBinghamAverage<dim>::get_update_flags (const unsigned int /*component*/) const
      {
        return update_default;
      }



      template <int dim>
      std::vector<std::pair<std::string, unsigned int>>
      CpoBinghamAverage<dim>::get_property_information() const
      {
        std::vector<std::pair<std::string,unsigned int>> property_information;
        property_information.reserve(6*n_minerals);
        switch (rotation_format)
          {
            case RotationFormat::full_matrix:
            {
              for (unsigned int mineral_i = 0; mineral_i < n_minerals; ++mineral_i)
                {
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " bingham average a axis",3);
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " eigenvalues a axis",3);
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " bingham average b axis",3);
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " eigenvalues b axis",3);
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " bingham average c axis",3);
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " eigenvalues c axis",3);
                }
              break;
            }
            case RotationFormat::euler_angles:
            {
              for (unsigned int mineral_i = 0; mineral_i < n_minerals; ++mineral_i)
                {
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " phi1",1);
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " eigenvalues a axis",3);
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " theta",1);
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " eigenvalues b axis",3);
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " phi2",1);
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " eigenvalues c axis",3);
                }
              break;
            }
            case RotationFormat::quaternion:
            {
              for (unsigned int mineral_i = 0; mineral_i < n_minerals; ++mineral_i)
                {
                  // corresponds to cos(rotation_angle/2)
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " q.w",1);
                  // q.n corresponds to normalized rotation axis times sin(rotation_angle/2)
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " q.n",3);
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " eigenvalues a axis",2);
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " eigenvalues b axis",2);
                  property_information.emplace_back("cpo mineral " + std::to_string(mineral_i) + " eigenvalues c axis",2);
                }
              break;
            }
          }

        return property_information;
      }



      template <int dim>
      void
      CpoBinghamAverage<dim>::declare_parameters (ParameterHandler &prm)
      {
        prm.enter_subsection("CPO Bingham Average");
        {
          prm.declare_entry ("Random number seed", "1",
                             Patterns::Integer (0),
                             "The seed used to generate random numbers. This will make sure that "
                             "results are reproducible as long as the problem is run with the "
                             "same amount of MPI processes. It is implemented as final seed = "
                             "Random number seed + MPI Rank. ");
          prm.declare_entry ("Number of samples", "0",
                             Patterns::Double(0),
                             "This determines how many samples are taken when using the random "
                             "draw volume averaging. Setting it to zero means that the number of "
                             "samples is set to be equal to the number of grains.");
          prm.declare_entry ("Rotation format","full matrix",
                             Patterns::List(Patterns::Anything()),
                             "Options: full matrix, euler angles, quaternion. "
                             "This determines whether the orientations will be saved as: "
                             "full matrix: returns 3 eigenvectors, i.e. one full rotation matrix for each axis; "
                             "Euler angles: returns one set of 3 Euler angles in the zxz convention (not equivalent to the Bunge convention); "
                             "they represent a passive rotation matrix derived from the principal eigenvectors of each axis; "
                             "quaternion: returns a unit quaternion representing an active rotation matrix derived from the principal eigenvectors of each axis.");
        }
        prm.leave_subsection ();
      }



      template <int dim>
      void
      CpoBinghamAverage<dim>::parse_parameters (ParameterHandler &prm)
      {
        prm.enter_subsection("CPO Bingham Average");
        {
          // Get a pointer to the CPO particle property.
          cpo_particle_property = &this->get_particle_manager(this->get_particle_manager_index()).
                                  get_property_manager().template get_matching_active_plugin<Particle::Property::CrystalPreferredOrientation<dim>>();

          random_number_seed = prm.get_integer ("Random number seed");
          n_grains = cpo_particle_property->get_number_of_grains();
          n_minerals = cpo_particle_property->get_number_of_minerals();
          n_samples = prm.get_integer("Number of samples");
          if (n_samples == 0)
            n_samples = n_grains;

          const std::string temp_rotation_format = prm.get("Rotation format");

          if (temp_rotation_format == "full matrix")
            {
              rotation_format = RotationFormat::full_matrix;
            }
          else if (temp_rotation_format ==  "euler angles")
            {
              rotation_format = RotationFormat::euler_angles;
            }
          else if (temp_rotation_format ==  "quaternion")
            {
              rotation_format = RotationFormat::quaternion;
            }
          else
            {
              AssertThrow(false,
                          ExcMessage("The Rotation output format needs to be one of the following: "
                                     "full matrix, euler angles, quaternion"));
            }
        }
        prm.leave_subsection ();
      }
    }
  }
}

// explicit instantiations
namespace aspect
{
  namespace Particle
  {
    namespace Property
    {
      ASPECT_REGISTER_PARTICLE_PROPERTY(CpoBinghamAverage,
                                        "cpo bingham average",
                                        "This is a particle property plugin which computes the Bingham "
                                        "average for the Crystal Preferred Orientation particle property "
                                        "plugin so that it can be visualized.")
    }
  }
}
