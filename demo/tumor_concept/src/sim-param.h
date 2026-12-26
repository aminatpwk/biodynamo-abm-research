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

#ifndef DEMO_TUMOR_CONCEPT_SIM_PARAM_H_
#define DEMO_TUMOR_CONCEPT_SIM_PARAM_H_

#include <string>
#include "core/param/param_group.h"

namespace bdm {

/// Parameters of this simulation
struct SimParam : public ParamGroup {
  BDM_PARAM_GROUP_HEADER(SimParam, 1);

  uint64_t number_of_iterations = 750;

  // Expected final state, see correctness.h. Zero or empty: not compared.
  // Count, volume and digest are only reproducible with one thread.
  uint64_t expected_tumor_cells = 0;
  real_t expected_tumor_volume = 0;
  /// Accepted relative deviation of tumor cells and volume
  real_t tolerance = 1e-12;
  /// Reproducible with any number of threads, for tumors of at least 1000 cells
  real_t expected_mean_cell_volume = 0;
  real_t mean_cell_volume_tolerance = 0.03;
  /// Digest of the complete agent state. Only meaningful with one thread.
  std::string expected_digest = "";
};

}  // namespace bdm

#endif  // DEMO_TUMOR_CONCEPT_SIM_PARAM_H_
