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

#ifndef DEMO_GENE_REGULATION_SIM_PARAM_H_
#define DEMO_GENE_REGULATION_SIM_PARAM_H_

#include "core/param/param_group.h"

namespace bdm {

/// Parameters of this simulation. The cells form a regular grid.
struct SimParam : public ParamGroup {
  BDM_PARAM_GROUP_HEADER(SimParam, 1);

  uint64_t number_of_iterations = 1000;
  uint64_t cells_x = 50;
  uint64_t cells_y = 50;
  uint64_t cells_z = 40;
  /// Distance between neighboring cells. The cells do not interact, but
  /// BioDynaMo still rebuilds its uniform grid in every iteration, and the
  /// spacing determines how many grid boxes that touches.
  real_t cell_spacing = 60;
};

}  // namespace bdm

#endif  // DEMO_GENE_REGULATION_SIM_PARAM_H_
