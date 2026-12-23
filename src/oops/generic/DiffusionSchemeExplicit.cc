/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

// The explicit horizontal and vertical schemes of oops::Diffusion (interface in
// DiffusionInternal.h).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "atlas/field.h"
#include "eckit/exception/Exceptions.h"

#include "oops/base/GeometryData.h"
#include "oops/generic/Diffusion.h"
#include "oops/generic/DiffusionInternal.h"
#include "oops/util/Logger.h"


namespace oops {
namespace detail {
namespace {

// --------------------------------------------------------------------------------------
// The schemes
// --------------------------------------------------------------------------------------

// The section of the explicit horizontal scheme.
class HzExplicitDiffusionSchemeParameters : public HzDiffusionSchemeParameters {
  OOPS_CONCRETE_PARAMETERS(HzExplicitDiffusionSchemeParameters, HzDiffusionSchemeParameters)
 public:
  // Setup fails if the length scales need more iterations than this.
  Parameter<int> maxIterations{"max iterations", 1000, this};
};

// The section of the explicit vertical scheme.
class VtExplicitDiffusionSchemeParameters : public DiffusionSchemeParameters {
  OOPS_CONCRETE_PARAMETERS(VtExplicitDiffusionSchemeParameters, DiffusionSchemeParameters)
 public:
  // Setup fails if the length scales need more iterations than this.
  Parameter<int> maxIterations{"max iterations", 1000, this};
};

// Explicit horizontal diffusion (Weaver & Courtier 2001), Gaussian kernel, no inverse. niter is
// even and set by the stability bound; each half step is niter/2 edge sweeps with a halo exchange
// each, and niter grows as (L/h)^2.
class HzExplicitDiffusionScheme : public DiffusionScheme {
 public:
  typedef HzExplicitDiffusionSchemeParameters Parameters_;
  static void validate(const Parameters_ & params) {
    if (params.batchLevels < 1) {
      throw eckit::BadParameter("Diffusion: horizontal batch levels must be >= 1", Here());
    }
    if (params.maxIterations < 2) {
      throw eckit::BadParameter("Diffusion: explicit horizontal max iterations must be >= 2",
                                Here());
    }
  }
  static std::shared_ptr<const DiffusionScheme> create(
      const GeometryData &, const std::shared_ptr<const Diffusion::DerivedGeom> &,
      const atlas::Field & hzScales, const Parameters_ &);

  // niter: the number of explicit iterations (even).
  HzExplicitDiffusionScheme(const HzEdgeCoefficients & edges, const int niter,
                            const size_t batchLevels);

  void multiplySqrt(atlas::Field &, bool symmetric) const override;
  bool levelsShared() const override {return levels_ == 1;}
  size_t batchLevels() const override {return batchLevels_;}

 private:
  const int iterations_;
  atlas::FunctionSpace fs_;
  std::shared_ptr<const Diffusion::DerivedGeom> derivedGeom_;
  // only the edges with a nonzero coefficient on some level are kept
  std::vector<int32_t> nodeA_;
  std::vector<int32_t> nodeB_;
  std::vector<double> aspectRatio_;
  std::vector<double> khdt_;  // [edge * levels_ + level], already divided by 2 niter
  size_t levels_;
  size_t batchLevels_;
};

// Explicit vertical diffusion, no inverse. Each half step is niter/2 sweeps over the columns, no
// communication; niter grows as L^2 (L in levels).
class VtExplicitDiffusionScheme : public DiffusionScheme {
 public:
  typedef VtExplicitDiffusionSchemeParameters Parameters_;
  static void validate(const Parameters_ & params) {
    if (params.maxIterations < 2) {
      throw eckit::BadParameter("Diffusion: explicit vertical max iterations must be >= 2",
                                Here());
    }
  }
  static std::shared_ptr<const DiffusionScheme> create(
      const GeometryData &, const std::shared_ptr<const Diffusion::DerivedGeom> &,
      const atlas::Field & vtScales, const Parameters_ &);

  // niter: the number of explicit iterations (even).
  VtExplicitDiffusionScheme(const atlas::Field & kvdt, const int niter)
    : iterations_(niter), kvdt_(kvdt) {}

  void multiplySqrt(atlas::Field &, bool /*symmetric*/) const override;

 private:
  const int iterations_;
  atlas::Field kvdt_;  // [node, interface], already divided by 2 niter
};

// --------------------------------------------------------------------------------------
// File-local helpers
// --------------------------------------------------------------------------------------

// The even iteration count that minItr needs, the max over ranks. Computed in double so that
// absurd scales cannot overflow an int, and refused above maxIterations (or if NaN).
int explicitIterations(const double minItr, const int maxIterations,
                       const std::string & direction, const eckit::mpi::Comm & comm) {
  double required = std::ceil(minItr / 2) * 2;
  comm.allReduceInPlace(required, eckit::mpi::Operation::MAX);
  if (!(required <= maxIterations)) {
    std::ostringstream msg;
    msg << "Diffusion: the explicit " << direction << " diffusion needs " << required
        << " iterations, above max iterations (" << maxIterations
        << "): check the length scales, raise max iterations, or use the implicit scheme.";
    throw eckit::UserError(msg.str(), Here());
  }
  return static_cast<int>(required);
}

// --------------------------------------------------------------------------------------
// Horizontal: setup, forward
// --------------------------------------------------------------------------------------

// Builds the scheme from the horizontal scales (m).
std::shared_ptr<const DiffusionScheme> HzExplicitDiffusionScheme::create(
    const GeometryData & geom, const std::shared_ptr<const Diffusion::DerivedGeom> & derivedGeom,
    const atlas::Field & hzScales, const Parameters_ & params) {
  const atlas::FunctionSpace & fs = geom.functionSpace();
  const std::vector<Diffusion::DerivedGeom::EdgeGeom> & edgeGeom = derivedGeom->edgeGeom;

  // calculate the actual min number of hz iterations, and the diffusion coefficients (khdt)
  const auto v_inv_area = atlas::array::make_view<double, 1>(derivedGeom->inv_area);
  const auto v_ghost = atlas::array::make_view<int, 1>(fs.ghost());
  // diffusion coefficients, not taking into account the number of iterations yet
  HzEdgeCoefficients edges = hzEdgeCoefficients(fs, derivedGeom, hzScales);
  std::vector<double> & khdt = edges.khdt;
  const int khdtLevels = edges.levels;

  // Per-node sum of s^2 * aspectRatio * inv_area over the node's edges, and the
  // per-edge maximum, for the stability bound below.
  std::vector<double> nodeSum(fs.size() * khdtLevels, 0.0);
  double minItr = 0;

  for (size_t e = 0; e < edgeGeom.size(); e++) {
    const auto nodeA = edgeGeom[e].nodeA;
    const auto nodeB = edgeGeom[e].nodeB;
    for (int level = 0; level < khdtLevels; level++) {
      if (khdt[e * khdtLevels + level] == 0.0) continue;  // masked or no area: does not diffuse
      const double c = khdt[e * khdtLevels + level] * edgeGeom[e].aspectRatio;
      nodeSum[nodeA * khdtLevels + level] += c * v_inv_area(nodeA);
      nodeSum[nodeB * khdtLevels + level] += c * v_inv_area(nodeB);
      minItr = std::max(2.0 * c * std::max(v_inv_area(nodeA), v_inv_area(nodeB)), minItr);
    }
  }

  // Min iterations for explicit stability, the larger of two bounds on the per-step
  // weights d_e = khdt_e * aspectRatio_e * inv_area_a of node a's edges:
  //  - sum_e d_e <= 1 at every node: keeps all weights non-negative, so the step is
  //    stable on any mesh (Gershgorin).
  //  - d_e <= 1/4 on every edge (computed above): the classic 2D bound; damps the
  //    grid-scale mode on anisotropic cells.
  // Only owned nodes see all of their edges.
  for (atlas::idx_t i = 0; i < fs.size(); i++) {
    if (v_ghost(i)) continue;
    for (int level = 0; level < khdtLevels; level++) {
      minItr = std::max(nodeSum[i * khdtLevels + level] / 2.0, minItr);
    }
  }
  const int niterHz = explicitIterations(minItr, params.maxIterations, "horizontal",
                                          geom.comm());
  oops::Log::info() << "Diffusion: horizontal iterations: " << niterHz << std::endl;
  if (niterHz == 0) return nullptr;

  // adjust the above calculated diffusion coefficients by the final number of
  // iterations
  for (double & k : khdt) {
    k *= 1.0 / (2.0 * niterHz);
  }
  // the scheme keeps only the edges that diffuse
  return std::make_shared<const HzExplicitDiffusionScheme>(edges, niterHz,
                                                           params.batchLevels.value());
}

HzExplicitDiffusionScheme::HzExplicitDiffusionScheme(const HzEdgeCoefficients & edges,
                                                     const int niter, const size_t batchLevels)
  : iterations_(niter), fs_(edges.fs), derivedGeom_(edges.derivedGeom),
    levels_(edges.levels), batchLevels_(batchLevels) {
  // repack the active edges into the flat arrays hzExplicitIteration streams through
  const std::vector<Diffusion::DerivedGeom::EdgeGeom> & edgeGeom = derivedGeom_->edgeGeom;
  ASSERT(fs_.size() <= std::numeric_limits<int32_t>::max());
  nodeA_.reserve(edgeGeom.size());
  nodeB_.reserve(edgeGeom.size());
  aspectRatio_.reserve(edgeGeom.size());
  khdt_.reserve(edges.khdt.size());
  for (size_t e = 0; e < edgeGeom.size(); e++) {
    // an edge with zero coefficients on every level (land, zero length scale) does nothing
    const auto kh = edges.khdt.begin() + e * levels_;
    if (std::count(kh, kh + levels_, 0.0) == static_cast<std::ptrdiff_t>(levels_)) continue;
    nodeA_.push_back(static_cast<int32_t>(edgeGeom[e].nodeA));
    nodeB_.push_back(static_cast<int32_t>(edgeGeom[e].nodeB));
    aspectRatio_.push_back(edgeGeom[e].aspectRatio);
    khdt_.insert(khdt_.end(), kh, kh + levels_);
  }
}

// One explicit iteration on x (nodes of nlev contiguous levels): the flux of every edge from the
// old values, then the update. khdt has one level (SharedLevels) or one per field level;
// OneLevel fixes nlev = 1 at compile time.
template <bool Symmetric, bool OneLevel, bool SharedLevels>
void hzExplicitIteration(const size_t nEdges, const size_t nlevField, const int32_t * nodeA,
                         const int32_t * nodeB, const double * aspectRatio, const double * khdt,
                         const size_t khdtLevels, const double * preWeight,
                         const double * postWeight, double * flux, double * x) {
  const size_t nlev = OneLevel ? 1 : nlevField;

  // calculate the diffusive flux at each edge.
  for (size_t e = 0; e < nEdges; e++) {
    const double * xa = x + nodeA[e] * nlev;
    const double * xb = x + nodeB[e] * nlev;
    const double * kh = khdt + e * khdtLevels;
    const double pa = preWeight[nodeA[e]];
    const double pb = preWeight[nodeB[e]];
    const double ar = aspectRatio[e];
    double * fe = flux + e * nlev;
    for (size_t level = 0; level < nlev; level++) {
      const double dv = Symmetric ? pa * xa[level] - pb * xb[level] : xa[level] - xb[level];
      fe[level] = (ar * dv) * kh[SharedLevels ? 0 : level];
    }
  }

  // time-step the diffusion terms.
  for (size_t e = 0; e < nEdges; e++) {
    double * xa = x + nodeA[e] * nlev;
    double * xb = x + nodeB[e] * nlev;
    const double qa = postWeight[nodeA[e]];
    const double qb = postWeight[nodeB[e]];
    const double * fe = flux + e * nlev;
    for (size_t level = 0; level < nlev; level++) {
      xa[level] -= qa * fe[level];
      xb[level] += qb * fe[level];
    }
  }
}

// The form of hzExplicitIteration for a field of nlev levels and khdt of khdtLevels levels: a
// one-level field, or khdt with one level, uses the first coefficient level for every level.
template <bool Symmetric>
auto selectHzExplicitIteration(const size_t nlev, const size_t khdtLevels) {
  if (nlev == 1) return &hzExplicitIteration<Symmetric, true, true>;
  if (khdtLevels == 1) return &hzExplicitIteration<Symmetric, false, true>;
  return &hzExplicitIteration<Symmetric, false, false>;
}

// Applies L^{1/2} = (I - W^{-1} K)^{M/2} (W the cell areas, K the edge stiffness): keeps
// constants, not symmetric. With `symmetric`, the symmetric form W^{1/2} L^{1/2} W^{-1/2},
// for covariances.
void HzExplicitDiffusionScheme::multiplySqrt(atlas::Field & field, bool symmetric) const {
  const size_t nlev = field.shape(1);
  ASSERT(field.shape(0) == fs_.size());
  ASSERT(levels_ == 1 || nlev <= levels_);
  ASSERT(field.contiguous());

  // symmetric: W^-1/2 before and after the flux; smoother: W^-1 after only (preWeight unused)
  const double * postWeight = atlas::array::make_view<const double, 1>(
      symmetric ? derivedGeom_->inv_area_sqrt : derivedGeom_->inv_area).data();
  const double * preWeight =
      atlas::array::make_view<const double, 1>(derivedGeom_->inv_area_sqrt).data();
  double * x = atlas::array::make_view<double, 2>(field).data();
  const size_t nEdges = nodeA_.size();
  std::unique_ptr<double[]> flux(new double[nEdges * nlev]);  // per edge and level, reused

  const auto iteration = symmetric ? selectHzExplicitIteration<true>(nlev, levels_)
                                   : selectHzExplicitIteration<false>(nlev, levels_);

  // The operator acts on owned values only, so refresh the halo even if it is marked clean.
  field.set_dirty();
  for (int itr = 0; itr < iterations_ / 2; itr++) {
    field.haloExchange();  // each sweep reads the neighbors' values from the last one
    iteration(nEdges, nlev, nodeA_.data(), nodeB_.data(), aspectRatio_.data(), khdt_.data(),
              levels_, preWeight, postWeight, flux.get(), x);
    field.set_dirty(true);
  }
}

// --------------------------------------------------------------------------------------
// Vertical: setup, forward
// --------------------------------------------------------------------------------------

// Builds the scheme from the vertical scales (levels).
std::shared_ptr<const DiffusionScheme> VtExplicitDiffusionScheme::create(
    const GeometryData & geom, const std::shared_ptr<const Diffusion::DerivedGeom> &,
    const atlas::Field & vtScales, const Parameters_ & params) {
  const atlas::FunctionSpace & fs = geom.functionSpace();
  const auto v_vtScales = atlas::array::make_view<double, 2>(vtScales);
  const atlas::idx_t nIface = v_vtScales.shape(1) - 1;

  // calculate the min number of vertical iterations, and the diffusion coefficients
  double minItr = 0;
  atlas::Field kvdt = fs.createField<double>(atlas::option::levels(nIface));
  auto v_kvdt = atlas::array::make_view<double, 2>(kvdt);
  for (atlas::idx_t i = 0; i < kvdt.shape(0); i++) {
    for (atlas::idx_t level = 0; level < kvdt.shape(1); level++) {
      if (v_vtScales(i, level) == 0.0 || v_vtScales(i, level+1) == 0.0) {
        // one of the nodes is masked out, don't diffuse with it.
        v_kvdt(i, level) = 0.0;
      } else {
        // calculate the diffusion coefficient (not taking into account the number of
        // iterations.. yet)
        double s = (v_vtScales(i, level) + v_vtScales(i, level+1)) / 2;
        v_kvdt(i, level) = s * s;

        // calculate the minimum number of iterations needed to be computationally stable
        // on this PE
        minItr = std::max(2.0 * s * s, minItr);
      }
    }
  }
  const int niterVt = explicitIterations(minItr, params.maxIterations, "vertical", geom.comm());
  oops::Log::info() << "Diffusion: vertical iterations (explicit): " << niterVt << std::endl;
  if (niterVt == 0) return nullptr;

  // adjust the above calculated diffusion coefficients by the final number of
  // iterations
  for (atlas::idx_t i = 0; i < kvdt.shape(0); i++) {
    for (atlas::idx_t lvl = 0; lvl < kvdt.shape(1); lvl++) {
      v_kvdt(i, lvl) *= 1.0 / (2.0 * niterVt);
    }
  }
  return std::make_shared<const VtExplicitDiffusionScheme>(kvdt, niterVt);
}

// Levels have unit spacing, so no metric is needed for symmetry.
void VtExplicitDiffusionScheme::multiplySqrt(atlas::Field & field, bool /*symmetric*/) const {
  if (field.shape(1) <= 1) return;  // early exit for 2D fields

  // make sure input field is correct shape
  ASSERT(field.shape(0) == kvdt_.shape(0));
  ASSERT(field.shape(1) == kvdt_.shape(1)+1);

  field.haloExchange();
  auto v_field = atlas::array::make_view<double, 2>(field);
  const auto & v_kvdt = atlas::array::make_view<double, 2>(kvdt_);

  const int nz = field.shape(1);
  std::vector<double> flux(nz-1, 0.0);  // 1 less level than field
                                        // since this is flux between levels

  for (int itr = 0; itr < iterations_ / 2; itr++) {
    for (atlas::idx_t i = 0; i < field.shape(0); i++) {
      // calculate diffusive flux
      for (size_t level = 0; level < flux.size(); level++) {
        flux[level] = v_kvdt(i, level) * (v_field(i, level) - v_field(i, level+1));
      }

      // time-step diffusion terms
      for (int level = 0; level < nz-1; level++) {
        v_field(i, level) -= flux[level];
        v_field(i, level+1) += flux[level];
      }
    }
  }
}

}  // namespace

// --------------------------------------------------------------------------------------

std::shared_ptr<const DiffusionScheme> hzExplicitScheme(
    const eckit::Configuration & section, const GeometryData & geom,
    const std::shared_ptr<const Diffusion::DerivedGeom> & derivedGeom,
    const atlas::Field * scales) {
  return makeScheme<HzExplicitDiffusionScheme>(section, "the horizontal explicit section", geom,
                                               derivedGeom, scales);
}

std::shared_ptr<const DiffusionScheme> vtExplicitScheme(
    const eckit::Configuration & section, const GeometryData & geom,
    const std::shared_ptr<const Diffusion::DerivedGeom> & derivedGeom,
    const atlas::Field * scales) {
  return makeScheme<VtExplicitDiffusionScheme>(section, "the vertical explicit section", geom,
                                               derivedGeom, scales);
}

}  // namespace detail
}  // namespace oops
