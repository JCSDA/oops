/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <algorithm>
#include <vector>

#include "eckit/exception/Exceptions.h"
#include "eckit/mpi/Comm.h"

namespace oops {
namespace mpi {

// -----------------------------------------------------------------------------

/// Compute communicator sparsity
double sparsity(const eckit::mpi::Comm &,
                const std::vector<int> &);

// -----------------------------------------------------------------------------

/// Redistribute expanded array
template<typename T>
std::vector<std::vector<T>> redistribute(const eckit::mpi::Comm &,
                                         const std::vector<std::vector<T>> &,
                                         const std::vector<int> &,
                                         const std::vector<int> &,
                                         const int,
                                         const bool,
                                         const int tag = 0);

// -----------------------------------------------------------------------------

/// Redistribute flatten array
template<typename T>
std::vector<T> redistribute(const eckit::mpi::Comm &,
                            const std::vector<T> &,
                            const std::vector<int> &,
                            const std::vector<int> &,
                            const int,
                            const bool,
                            const int tag = 0);

// -----------------------------------------------------------------------------

}  // namespace mpi
}  // namespace oops
