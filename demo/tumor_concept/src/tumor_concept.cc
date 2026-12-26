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

#include "tumor_concept.h"

namespace bdm {
const ParamGroupUid SimParam::kUid = ParamGroupUidGenerator::Get()->NewUid();
}  // namespace bdm

/// For tools that are preloaded and want to know the current population
extern "C" uint64_t bdm_num_agents() {
  return bdm::Simulation::GetActive()->GetResourceManager()->GetNumAgents();
}

int main(int argc, const char** argv) {
  return bdm::tumor_concept::Simulate(argc, argv);
}
