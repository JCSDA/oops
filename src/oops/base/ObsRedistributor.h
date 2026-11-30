// (C) Crown Copyright 2026 Met Office
//
// This software is licensed under the terms of the Apache Licence Version 2.0
// which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.

#pragma once

#include <cstddef>
#include <vector>

#include "oops/base/ObsBufferDescriptor.h"

namespace oops {

// GetValues interpolates to all the observation locations inside the MPI local
// model sub-domain in ascending source-task order. To achieve this the data is
// grouped into one vector per sampling method for interpolation, called the
// unified buffer. The interpolated values are then redistributed back to the
// obs-owning tasks for the observations. e.g. with a single sampling method:
//
//   Unified buffer:
//   [var A: values for task 0, values for task 1][var B: values for task 0, values for task 1]
//
//   Communication buffers:
//   task 0: [var A values][var B values]
//   task 1: [var A values][var B values]

/// \brief Split unified per-sampling-method buffers into one buffer per task.
/// \param layout    obs counts per task per sampling method.
/// \param levels_sm levels_sm[jsm][jf] = number of levels of variable `jf` in `jsm`.
/// \param values_sm values_sm[jsm] holds every task's obs, in ascending task order.
std::vector<std::vector<double>> splitByTask(
    const ObsBufferDescriptor & layout,
    const std::vector<std::vector<size_t>> & levels_sm,
    const std::vector<std::vector<double>> & values_sm);

/// \brief Join per-task buffers into unified per-sampling-method buffers. The inverse
///        of splitByTask.
std::vector<std::vector<double>> joinTasks(
    const ObsBufferDescriptor & layout,
    const std::vector<std::vector<size_t>> & levels_sm,
    const std::vector<std::vector<double>> & taskBuffers);

}  // namespace oops
