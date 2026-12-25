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

#ifndef DEMO_GENE_REGULATION_CORRECTNESS_H_
#define DEMO_GENE_REGULATION_CORRECTNESS_H_

#include <algorithm>
#include <array>
#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <cstring>

#include "biodynamo.h"

namespace bdm {

/// Concentrations after `steps` explicit Euler steps, written out separately
/// from the behavior that is being checked. Gene 2 (dx/dt = x^2 * t, x0 = 5)
/// has a singularity at t = sqrt(0.4) = 0.63: with the default time step 0.01
/// it exceeds the range of a double at step 76 and stays at +infinity.
inline std::array<real_t, 3> ReferenceConcentrations(uint64_t steps,
                                                     real_t dt) {
  std::array<real_t, 3> c = {1, 5, 7};
  for (uint64_t s = 0; s < steps; s++) {
    const real_t t = s * dt;
    c[0] += (t * c[0] + 0.2f) * dt;
    c[1] += (c[1] * c[1] * t) * dt;
    c[2] += (c[2] + t + 3) * dt;
  }
  return c;
}

/// Compares every gene of every cell with the reference. The model has no
/// randomness and the cells do not interact, so only floating-point rounding
/// may differ: a relative error of 1e-12 for finite values; infinity must be
/// matched exactly, and NaN never passes. The digest covers the bits of all
/// values and does not depend on the order of the agents, so it can be compared
/// between runs and thread counts.
inline bool CheckConcentrations(Simulation* sim, uint64_t expected_cells) {
  constexpr real_t kTolerance = 1e-12;
  const auto steps = sim->GetScheduler()->GetSimulatedSteps();
  const auto ref =
      ReferenceConcentrations(steps, sim->GetParam()->simulation_time_step);

  uint64_t cells = 0, wrong = 0, inexact = 0, digest = 0;
  real_t max_error = 0;
  sim->GetResourceManager()->ForEachAgent([&](Agent* agent) {
    cells++;
    const auto& behaviors = agent->GetAllBehaviors();
    auto* genes = behaviors.size() == 1
                      ? dynamic_cast<const GeneRegulation*>(behaviors[0])
                      : nullptr;
    if (!genes || genes->GetValues().size() != ref.size()) {
      wrong++;
      return;
    }
    uint64_t hash = 14695981039346656037ull;
    for (size_t i = 0; i < ref.size(); i++) {
      const real_t value = genes->GetValues()[i];
      uint64_t bits = 0;
      std::memcpy(&bits, &value, sizeof(value));
      hash = (hash ^ bits) * 1099511628211ull;
      if (value == ref[i]) {  // also true for two equal infinities
        continue;
      }
      inexact++;
      const real_t error = std::abs(value - ref[i]) / std::abs(ref[i]);
      if (!(error <= kTolerance)) {  // written so that NaN fails
        wrong++;
      } else {
        max_error = std::max(max_error, error);
      }
    }
    digest += hash;
  });

  const bool pass = wrong == 0 && cells == expected_cells;
  std::printf("CHECK %s: %" PRIu64 " cells (expected %" PRIu64 "), %" PRIu64
              " steps, reference %.17g %.17g %.17g\n",
              pass ? "PASS" : "FAIL", cells, expected_cells, steps,
              static_cast<double>(ref[0]), static_cast<double>(ref[1]),
              static_cast<double>(ref[2]));
  std::printf("CHECK wrong %" PRIu64 ", not bit-identical %" PRIu64
              ", max relative error %.3g, digest %016" PRIx64 "\n",
              wrong, inexact, static_cast<double>(max_error), digest);
  return pass;
}

}  // namespace bdm

#endif  // DEMO_GENE_REGULATION_CORRECTNESS_H_
