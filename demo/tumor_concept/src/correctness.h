// -----------------------------------------------------------------------------
//
// Copyright (C) 2021 CERN & University of Surrey for the benefit of the
// BioDynaMo collaboration. All Rights Reserved.
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
//
// See the LICENSE file distributed with this work for details.
// See the NOTICE file distributed with this work for additional information
// regarding copyright ownership.
//
// -----------------------------------------------------------------------------

#ifndef DEMO_TUMOR_CONCEPT_CORRECTNESS_H_
#define DEMO_TUMOR_CONCEPT_CORRECTNESS_H_

#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>

#include "biodynamo.h"
#include "sim-param.h"

namespace bdm {
namespace tumor_concept {

/// Checks the final state. There is no analytical solution, so this combines
///  - invariants that hold for every run: the ordinary cells neither grow,
///    divide nor disappear, all values are finite, and every cell is inside
///    the closed box. A daughter cell may be placed outside until the next
///    iteration moves it back, but by no more than one cell diameter;
///  - with one thread, the number of tumor cells, their total volume, and a
///    digest of the bits of the complete agent state. One thread leaves no
///    freedom in the order of operations, so these must match exactly;
///  - with several threads, the mean volume of a tumor cell. The thread that
///    processes a cell determines the random numbers it gets, so the size of the
///    tumor is random: it starts from one cell, grows exponentially, and may
///    even die out (each cell stops dividing with a probability of 20%).
/// The digest does not depend on the order of the agents in memory.
template <typename TCell>
inline bool CheckFinalState(Simulation* sim, uint64_t ordinary_cells,
                            real_t ordinary_diameter, int tumor_color) {
  const auto* param = sim->GetParam();
  const auto* sparam = param->Get<SimParam>();
  uint64_t ordinary = 0, tumor = 0, invalid = 0, digest = 0;
  uint64_t outside = 0;
  real_t volume = 0;

  sim->GetResourceManager()->ForEachAgent([&](Agent* agent) {
    auto* cell = dynamic_cast<TCell*>(agent);
    if (!cell) {
      invalid++;
      return;
    }
    const auto& pos = cell->GetPosition();
    const bool is_tumor = cell->GetCellColor() == tumor_color;
    bool ok = std::isfinite(cell->GetVolume()) && cell->GetVolume() > 0 &&
              std::isfinite(cell->GetDiameter());
    for (int i = 0; i < 3; i++) {  // NaN fails too
      ok = ok && pos[i] >= param->min_bound - 8 &&
           pos[i] <= param->max_bound + 8;
    }
    outside += !(pos[0] >= param->min_bound && pos[0] <= param->max_bound &&
                 pos[1] >= param->min_bound && pos[1] <= param->max_bound &&
                 pos[2] >= param->min_bound && pos[2] <= param->max_bound);
    if (is_tumor) {
      tumor++;
      volume += cell->GetVolume();
    } else {
      ordinary++;
      ok = ok && cell->GetDiameter() == ordinary_diameter;
    }
    invalid += !ok;

    uint64_t hash = 14695981039346656037ull;
    auto add = [&](auto value) {
      uint64_t bits = 0;
      static_assert(sizeof(value) <= sizeof(bits), "value too large");
      std::memcpy(&bits, &value, sizeof(value));
      hash = (hash ^ bits) * 1099511628211ull;
      hash ^= hash >> 32;
    };
    add(static_cast<uint64_t>(cell->GetUid()));
    for (int i = 0; i < 3; i++) {
      add(pos[i]);
      add(cell->GetTractorForce()[i]);
    }
    add(cell->GetDiameter());
    add(cell->GetVolume());
    add(cell->GetMass());
    add(cell->GetCellColor());
    add(static_cast<int>(cell->GetCanDivide()));
    add(static_cast<uint64_t>(cell->GetAllBehaviors().size()));
    digest += hash;
  });

  char digest_str[17];
  std::snprintf(digest_str, sizeof(digest_str), "%016" PRIx64, digest);
  auto near = [](real_t value, real_t expected, real_t tolerance) {
    return expected == 0 || std::abs(value - expected) <= tolerance * expected;
  };
  const real_t mean_volume = tumor == 0 ? 0 : volume / tumor;
  const bool state_ok = invalid == 0 && ordinary == ordinary_cells;
  const bool size_ok =
      near(tumor, static_cast<real_t>(sparam->expected_tumor_cells), 0) &&
      near(volume, sparam->expected_tumor_volume, sparam->tolerance);
  const bool compare_mean =
      tumor >= 1000 && sparam->expected_mean_cell_volume != 0;
  const bool mean_ok =
      !compare_mean || near(mean_volume, sparam->expected_mean_cell_volume,
                            sparam->mean_cell_volume_tolerance);
  const bool digest_ok =
      sparam->expected_digest.empty() || sparam->expected_digest == digest_str;
  const bool pass = state_ok && size_ok && mean_ok && digest_ok;

  std::printf("CHECK %s: invariants %s, tumor size %s, mean cell volume %s, "
              "digest %s\n",
              pass ? "PASS" : "FAIL", state_ok ? "ok" : "WRONG",
              !size_ok                                ? "WRONG"
              : sparam->expected_tumor_cells == 0 ? "not compared"
                                                      : "ok",
              !mean_ok        ? "WRONG"
              : !compare_mean ? "not compared"
                              : "ok",
              !digest_ok                        ? "WRONG"
              : sparam->expected_digest.empty() ? "not compared"
                                                : "ok");
  std::printf("CHECK steps %" PRIu64 " seed %" PRIu64 " ordinary %" PRIu64
              " tumor %" PRIu64 " volume %.17g mean %.6g invalid %" PRIu64
              " just outside %" PRIu64
              " digest %s\n",
              sim->GetScheduler()->GetSimulatedSteps(), param->random_seed,
              ordinary, tumor, static_cast<double>(volume),
              static_cast<double>(mean_volume), invalid, outside, digest_str);
  return pass;
}

}  // namespace tumor_concept
}  // namespace bdm

#endif  // DEMO_TUMOR_CONCEPT_CORRECTNESS_H_
