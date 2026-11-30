// (C) Crown Copyright 2026 Met Office
//
// This software is licensed under the terms of the Apache Licence Version 2.0
// which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.

#include "oops/base/ObsRedistributor.h"

#include <algorithm>
#include <numeric>

#include "eckit/exception/Exceptions.h"

namespace oops {

namespace {

std::vector<size_t> sumLevels(const std::vector<std::vector<size_t>> & levels_sm) {
  std::vector<size_t> varsizes_sm;
  varsizes_sm.reserve(levels_sm.size());
  for (const auto & levels : levels_sm) {
    varsizes_sm.push_back(std::accumulate(levels.begin(), levels.end(), size_t{0}));
  }
  return varsizes_sm;
}

/// Calls `op(jsm, jtask, unifiedPos, taskPos, count)` for every run, where the positions
/// are the start of the run in `unified[jsm]` and in `task[jtask]`; `count` may be zero.
template <typename Operation>
void forEachTaskRun(const ObsBufferDescriptor & layout,
                    const std::vector<std::vector<size_t>> & levels_sm,
                    const Operation & op) {
  ASSERT(levels_sm.size() == layout.nsms());
  const std::vector<size_t> varsizes_sm = sumLevels(levels_sm);
  // Next position in each task buffer including all sampling methods.
  std::vector<size_t> taskPos(layout.ntasks(), 0);
  for (size_t jsm = 0; jsm < layout.nsms(); ++jsm) {
    // Next position in the unified[jsm] buffer that restarts at zero for each sampling method.
    size_t unifiedPos = 0;
    for (const size_t nlevs : levels_sm[jsm]) {
      for (size_t jtask = 0; jtask < layout.ntasks(); ++jtask) {
        const size_t count = layout.obsCount(jtask, jsm) * nlevs;
        op(jsm, jtask, unifiedPos, taskPos[jtask], count);
        unifiedPos += count;
        taskPos[jtask] += count;
      }
    }
    ASSERT(unifiedPos == layout.totalObs(jsm) * varsizes_sm[jsm]);
  }
  for (size_t jtask = 0; jtask < layout.ntasks(); ++jtask) {
    ASSERT(taskPos[jtask] == layout.bufferSize(jtask, varsizes_sm));
  }
}

}  // namespace

// -----------------------------------------------------------------------------

std::vector<std::vector<double>> splitByTask(
    const ObsBufferDescriptor & layout,
    const std::vector<std::vector<size_t>> & levels_sm,
    const std::vector<std::vector<double>> & values_sm) {
  const std::vector<size_t> varsizes_sm = sumLevels(levels_sm);
  ASSERT(values_sm.size() == layout.nsms());
  for (size_t jsm = 0; jsm < layout.nsms(); ++jsm) {
    ASSERT(values_sm[jsm].size() == layout.totalObs(jsm) * varsizes_sm[jsm]);
  }

  std::vector<std::vector<double>> taskBuffers(layout.ntasks());
  for (size_t jtask = 0; jtask < layout.ntasks(); ++jtask) {
    taskBuffers[jtask].resize(layout.bufferSize(jtask, varsizes_sm));
  }
  forEachTaskRun(layout, levels_sm,
      [&values_sm, &taskBuffers](const size_t jsm, const size_t jtask, const size_t unifiedPos,
                                 const size_t taskPos, const size_t count) {
        std::copy_n(values_sm[jsm].data() + unifiedPos, count,
                    taskBuffers[jtask].data() + taskPos);
      });
  return taskBuffers;
}

// -----------------------------------------------------------------------------

std::vector<std::vector<double>> joinTasks(
    const ObsBufferDescriptor & layout,
    const std::vector<std::vector<size_t>> & levels_sm,
    const std::vector<std::vector<double>> & taskBuffers) {
  const std::vector<size_t> varsizes_sm = sumLevels(levels_sm);
  ASSERT(taskBuffers.size() == layout.ntasks());
  for (size_t jtask = 0; jtask < layout.ntasks(); ++jtask) {
    ASSERT(taskBuffers[jtask].size() == layout.bufferSize(jtask, varsizes_sm));
  }

  std::vector<std::vector<double>> values_sm(layout.nsms());
  for (size_t jsm = 0; jsm < layout.nsms(); ++jsm) {
    values_sm[jsm].resize(layout.totalObs(jsm) * varsizes_sm[jsm]);
  }
  forEachTaskRun(layout, levels_sm,
      [&values_sm, &taskBuffers](const size_t jsm, const size_t jtask, const size_t unifiedPos,
                                 const size_t taskPos, const size_t count) {
        std::copy_n(taskBuffers[jtask].data() + taskPos, count,
                    values_sm[jsm].data() + unifiedPos);
      });
  return values_sm;
}

}  // namespace oops
