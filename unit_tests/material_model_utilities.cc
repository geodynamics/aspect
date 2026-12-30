/*
  Copyright (C) 2026 by the authors of the ASPECT code.

  This file is part of ASPECT.

  SPDX-License-Identifier: GPL-2.0-or-later
*/

#include "common.h"
#include <aspect/material_model/interface.h>
#include <aspect/material_model/utilities.h>

#include <deal.II/base/signaling_nan.h>

#include <cfenv>
#include <cstdio>
#include <fstream>

TEST_CASE("Reaction progress modifies the phases next to the mapped phase transition")
{
  using namespace aspect::MaterialModel::MaterialUtilities;

  // Two compositions with one phase transition each: the phases of composition 1
  // are entries 2 and 3, and its phase transition has index 1.
  const std::vector<unsigned int> n_phase_transitions = {1, 1};
  const std::vector<double> reaction_progress = {0.25};
  const std::vector<unsigned int> mapping = {1};

  SECTION("Arithmetic")
  {
    std::vector<double> values = {1.0, 2.0, 3.0, 7.0};
    for (unsigned int composition=0; composition<2; ++composition)
      reaction_progress_modify_values(reaction_progress, mapping, n_phase_transitions, values, composition);

    CHECK(values[0] == Approx(1.0));
    CHECK(values[1] == Approx(2.0));
    CHECK(values[2] == Approx(3.0));
    CHECK(values[3] == Approx(4.0));
  }

  SECTION("Logarithmic")
  {
    // Use the first composition, where phase and phase transition indices agree.
    std::vector<double> values = {1e20, 1e24, 1.0, 1.0};
    reaction_progress_modify_values(reaction_progress, {0}, n_phase_transitions, values, 0,
                                    PhaseUtilities::logarithmic);
    CHECK(values[1] == Approx(1e21));
  }
}



#if defined(DEBUG) && defined(ASPECT_USE_FP_EXCEPTIONS)
TEST_CASE("Averaging of material properties keeps floating point exceptions enabled")
{
  using namespace aspect::MaterialModel::MaterialAveraging;

  const int enabled_exceptions = fegetexcept();
  feenableexcept(FE_DIVBYZERO|FE_INVALID);
  const dealii::FullMatrix<double> unused;

  std::vector<double> with_zero = {0.0, 1.0};
  average_property(harmonic_average, unused, unused, with_zero);
  const int after_zero = fegetexcept();
  feenableexcept(FE_DIVBYZERO|FE_INVALID);

  // Properties that were not requested contain signaling NaNs.
  std::vector<double> not_filled(2, dealii::numbers::signaling_nan<double>());
  average_property(harmonic_average, unused, unused, not_filled);
  const int after_not_filled = fegetexcept();

  // Leave the state as we found it before checking anything.
  fedisableexcept(FE_DIVBYZERO|FE_INVALID);
  feenableexcept(enabled_exceptions);

  CHECK((after_zero & FE_DIVBYZERO) != 0);
  CHECK((after_not_filled & FE_DIVBYZERO) != 0);
}
#endif



TEST_CASE("HeFESTo reader replaces entries it can not read by the previous entry")
{
  // Three temperatures and three pressures, where the pressure varies fastest. The density
  // at the second temperature and second pressure is missing.
  const std::string file_name = "hefesto_reader_unit_test.txt";
  {
    std::ofstream file(file_name);
    for (unsigned int t=0; t<3; ++t)
      for (unsigned int p=0; p<3; ++p)
        {
          file << 1 + p << " 0 " << 1000 + 100 * t << ' ';
          if (t==1 && p==1)
            file << "NaN";
          else
            file << 3 + 0.1 * t + 0.01 * p;
          file << " 8 4 8 4 8 1" << std::endl;
        }
  }

  const aspect::MaterialModel::MaterialUtilities::Lookup::HeFESToReader reader(file_name, "", true, MPI_COMM_SELF);
  std::remove(file_name.c_str());

  // This also requires that the lowest pressure in the file is found correctly.
  CHECK(reader.density(1000, 1e9) == Approx(3000));
  CHECK(reader.density(1100, 1e9) == Approx(3100));
  CHECK(reader.density(1100, 2e9) == Approx(3100));
  CHECK(reader.density(1000, 2e9) == Approx(3010));
}
