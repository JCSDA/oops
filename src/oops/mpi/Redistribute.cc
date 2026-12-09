/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "oops/mpi/Redistribute.h"

#include <numeric>

namespace {

// -----------------------------------------------------------------------------

/// Flatten array
template<typename T>
std::vector<T> flatten(const std::vector<std::vector<T>> & v) {
  size_t size = 0;
  for (const auto& inner : v) {
    size += inner.size();
  }
  std::vector<T> flat(size);
  size_t start = 0;
  for (auto const & inner : v) {
    std::copy(inner.begin(), inner.end(), flat.begin() + start);
    start += inner.size();
  }
  return flat;
}

// -----------------------------------------------------------------------------

/// Expand array
template<typename T>
std::vector<std::vector<T>> expand(const std::vector<T> & v,
                                   const std::vector<int> & sizes) {
  std::vector<std::vector<T>> expanded;
  expanded.reserve(sizes.size());
  int start = 0;
  for (const auto size : sizes) {
    expanded.emplace_back(v.begin() + start, v.begin() + start + size);
    start += size;
  }
  return expanded;
}

// -----------------------------------------------------------------------------

/// Scale counts array
std::vector<int> scale(const std::vector<int> & v,
                       int scale) {
  std::vector<int> scaled(v.size());
  std::transform(v.begin(), v.end(), scaled.begin(),
    [scale](const auto& x) { return x * scale; });
  return scaled;
}

// -----------------------------------------------------------------------------

/// Compute displacements vector from counts vector
std::vector<int> displsFromCounts(const std::vector<int> & counts) {
  std::vector<int> displs(counts.size());
  displs[0] = 0;
  std::partial_sum(counts.begin(), counts.end() - 1, displs.begin() + 1);
  return displs;
}

// -----------------------------------------------------------------------------

/// Check array size
template<typename T>
bool hasGivenSizes(const std::vector<std::vector<T>> & v,
                   std::vector<int> test) {
  ASSERT(v.size() == test.size());
  auto testit = test.cbegin();
  return std::all_of(v.begin(), v.end(), [&testit](const auto& inner) {
      const auto is_same_size = inner.size() == static_cast<size_t>(*testit);
      ++testit;
      return is_same_size;
    });
}

// -----------------------------------------------------------------------------

// Explicit instantiations for int and double
template std::vector<int> flatten(const std::vector<std::vector<int>> &);
template std::vector<double> flatten(const std::vector<std::vector<double>> &);
template std::vector<std::vector<int>> expand(const std::vector<int> &,
                                              const std::vector<int> &);
template std::vector<std::vector<double>> expand(const std::vector<double> &,
                                                 const std::vector<int> &);
template bool hasGivenSizes(const std::vector<std::vector<int>> &,
                            std::vector<int>);
template bool hasGivenSizes(const std::vector<std::vector<double>> &,
                            std::vector<int>);

// -----------------------------------------------------------------------------

}  // namespace

namespace oops {
namespace mpi {

// -----------------------------------------------------------------------------

/// Compute communicator sparsity
double sparsity(const eckit::mpi::Comm & comm,
                const std::vector<int> & sendCounts) {
  // Compute the global fraction of empty (sender, receiver) pairs
  size_t local_empty = static_cast<size_t>(std::count(sendCounts.begin(), sendCounts.end(), 0));
  comm.allReduceInPlace(local_empty, eckit::mpi::sum());
  const double empty_fraction = static_cast<double>(local_empty)
                              / static_cast<double>(comm.size() * comm.size());
  return empty_fraction;
}

// -----------------------------------------------------------------------------

/// Redistribute expanded array
template<typename T>
std::vector<std::vector<T>> redistribute(const eckit::mpi::Comm & comm,
                                         const std::vector<std::vector<T>> & senddata,
                                         const std::vector<int> & sendcounts,
                                         const std::vector<int> & recvcounts,
                                         const int vec,
                                         const bool sparse,
                                         const int tag) {
  // Check sizes
  ASSERT(comm.size() == senddata.size() &&
         senddata.size() == sendcounts.size() &&
         sendcounts.size() == recvcounts.size());

  // Create scaled counts vectors
  const auto sendcounts_v = scale(sendcounts, static_cast<int>(vec));
  const auto recvcounts_v = scale(recvcounts, static_cast<int>(vec));

  // Check sent buffer size
  ASSERT(hasGivenSizes(senddata, sendcounts_v));

  if (sparse) {
    // Sparse communicator implementation

    // Create received data vector
    std::vector<std::vector<T>> recvdata(comm.size());

    // Allocate receive buffers and post non-blocking receives
    std::vector<eckit::mpi::Request> recvreqs;
    for (int src = 0; src < comm.size(); ++src) {
      if (recvcounts_v[src] > 0) {
        recvdata[src].resize(recvcounts_v[src]);
        recvreqs.push_back(comm.iReceive(recvdata[src].data(), recvcounts_v[src], src, tag));
      }
    }

    // Flatten send data and post non-blocking sends
    std::vector<eckit::mpi::Request> sendreqs;
    for (int dest = 0; dest < comm.size(); ++dest) {
      if (sendcounts_v[dest] > 0) {
        // senddata[dest] must not be destroyed until corresponding wait,
        // but that is ensured by the structure of the code that calls wait
        // just a few lines below.
        sendreqs.push_back(comm.iSend(senddata[dest].data(), sendcounts_v[dest], dest, tag));
      }
    }

    // Wait for all requests
    comm.waitAll(recvreqs);
    comm.waitAll(sendreqs);

    // Return received data vector
    return recvdata;
  } else {
    // Non-sparse communicator implementation

    // Create displacements vectors
    const auto senddispls_v = displsFromCounts(sendcounts_v);
    const auto recvdispls_v = displsFromCounts(recvcounts_v);

    // Total received size
    const auto recvcnt_v = recvdispls_v.back() + recvcounts_v.back();

    // Flatten sent data vector
    const auto sendbuf = flatten(senddata);

    // Create received buffer
    std::vector<T> recvbuf(recvcnt_v);

    // AllToAllv communication
    comm.allToAllv(sendbuf.data(), sendcounts_v.data(), senddispls_v.data(),
                   recvbuf.data(), recvcounts_v.data(), recvdispls_v.data());

    // Expand received buffer
    const auto recvdata = expand(recvbuf, recvcounts_v);

    // Return received data vector
    return recvdata;
  }
}

// -----------------------------------------------------------------------------

/// Redistribute flatten array
template<typename T>
std::vector<T> redistribute(const eckit::mpi::Comm & comm,
                            const std::vector<T> & sendbuf,
                            const std::vector<int> & sendcounts,
                            const std::vector<int> & recvcounts,
                            const int vec,
                            const bool sparse,
                            const int tag) {
  // Check sizes
  ASSERT(comm.size() == sendcounts.size() &&
         sendcounts.size() == recvcounts.size());

  // Create scaled counts vectors
  const auto sendcounts_v = scale(sendcounts, static_cast<int>(vec));
  const auto recvcounts_v = scale(recvcounts, static_cast<int>(vec));

  if (sparse) {
    // Sparse communicator implementation

    // Expand sent buffer
    const auto senddata = expand(sendbuf, sendcounts_v);

    // Check sent buffer size
    ASSERT(hasGivenSizes(senddata, sendcounts_v));

    // Allocate receive buffers and post non-blocking receives
    std::vector<std::vector<T>> recvdata(comm.size());
    std::vector<eckit::mpi::Request> recvreqs;
    for (int src = 0; src < comm.size(); ++src) {
      if (recvcounts_v[src] > 0) {
        recvdata[src].resize(recvcounts_v[src]);
        recvreqs.push_back(comm.iReceive(recvdata[src].data(), recvcounts_v[src], src, tag));
      }
    }

    // Flatten send data and post non-blocking sends
    std::vector<eckit::mpi::Request> sendreqs;
    for (int dest = 0; dest < comm.size(); ++dest) {
      if (sendcounts_v[dest] > 0) {
        // senddata[dest] must not be destroyed until corresponding wait,
        // but that is ensured by the structure of the code that calls wait
        // just a few lines below.
        sendreqs.push_back(comm.iSend(senddata[dest].data(), sendcounts_v[dest], dest, tag));
      }
    }

    // Wait for all requests
    comm.waitAll(recvreqs);
    comm.waitAll(sendreqs);

    // Flatten received data vector
    const auto recvbuf = flatten(recvdata);

    // Return received buffer
    return recvbuf;
  } else {
    // Non-sparse communicator implementation

    // Create displacements vectors
    const auto senddispls_v = displsFromCounts(sendcounts_v);
    const auto recvdispls_v = displsFromCounts(recvcounts_v);

    // Total received size
    const auto recvcnt_v = recvdispls_v.back() + recvcounts_v.back();

    // Create received buffer
    std::vector<T> recvbuf(recvcnt_v);

    // AllToAllv communication
    comm.allToAllv(sendbuf.data(), sendcounts_v.data(), senddispls_v.data(),
                   recvbuf.data(), recvcounts_v.data(), recvdispls_v.data());

    // Return received buffer
    return recvbuf;
  }
}

// -----------------------------------------------------------------------------

// Explicit instantiations for int and double
template std::vector<std::vector<int>> redistribute(const eckit::mpi::Comm &,
                                                    const std::vector<std::vector<int>> &,
                                                    const std::vector<int> &,
                                                    const std::vector<int> &,
                                                    const int,
                                                    const bool,
                                                    const int);
template std::vector<std::vector<double>> redistribute(const eckit::mpi::Comm &,
                                                       const std::vector<std::vector<double>> &,
                                                       const std::vector<int> &,
                                                       const std::vector<int> &,
                                                       const int,
                                                       const bool,
                                                       const int);
template std::vector<int> redistribute(const eckit::mpi::Comm &,
                                       const std::vector<int> &,
                                       const std::vector<int> &,
                                       const std::vector<int> &,
                                       const int,
                                       const bool,
                                       const int);
template std::vector<double> redistribute(const eckit::mpi::Comm &,
                                          const std::vector<double> &,
                                          const std::vector<int> &,
                                          const std::vector<int> &,
                                          const int,
                                          const bool,
                                          const int);

// -----------------------------------------------------------------------------

}  // namespace mpi
}  // namespace oops
