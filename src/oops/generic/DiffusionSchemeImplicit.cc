/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

// The implicit schemes of oops::Diffusion (interface in DiffusionInternal.h).

#include <memory>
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
// The vertical scheme
// --------------------------------------------------------------------------------------

// The section of the implicit vertical scheme.
class VtImplicitDiffusionSchemeParameters : public DiffusionSchemeParameters {
  OOPS_CONCRETE_PARAMETERS(VtImplicitDiffusionSchemeParameters, DiffusionSchemeParameters)
 public:
  Parameter<int> iterations{"iterations", 4, this};
};

// Implicit vertical diffusion (Mirouze & Weaver 2010), Matern-M kernel, no inverse. Each half
// step is M/2 tridiagonal solves per column with A = I - alpha Delta, using an LDL^T
// factorization computed once at setup.
class VtImplicitDiffusionScheme : public DiffusionScheme {
 public:
  typedef VtImplicitDiffusionSchemeParameters Parameters_;
  static void validate(const Parameters_ &);
  static std::shared_ptr<const DiffusionScheme> create(
      const GeometryData &, const std::shared_ptr<const Diffusion::DerivedGeom> &,
      const atlas::Field & vtScales, const Parameters_ &);

  // M: the number of implicit steps (even).
  VtImplicitDiffusionScheme(const atlas::Field & D, const atlas::Field & subDiag, const int M)
    : iterations_(M), D_(D), subDiag_(subDiag) {}

  void multiplySqrt(atlas::Field &, bool /*symmetric*/) const override;

 private:
  const int iterations_;
  atlas::Field D_;        // [node, nz], diagonal of D
  atlas::Field subDiag_;  // [node, nz-1], strict subdiagonal of L
};

// --------------------------------------------------------------------------------------
// Vertical: setup, forward
// --------------------------------------------------------------------------------------

void VtImplicitDiffusionScheme::validate(const Parameters_ & params) {
  if (params.iterations < 2 || params.iterations % 2 != 0) {
    throw eckit::BadParameter("Diffusion: implicit vertical iterations must be an even integer"
                              " >= 2", Here());
  }
}

// Builds the scheme from the vertical scales (levels).
std::shared_ptr<const DiffusionScheme> VtImplicitDiffusionScheme::create(
    const GeometryData & geom, const std::shared_ptr<const Diffusion::DerivedGeom> &,
    const atlas::Field & vtScales, const Parameters_ & params) {
  const int M = params.iterations;
  const atlas::FunctionSpace & fs = geom.functionSpace();
  const auto v_vtScales = atlas::array::make_view<double, 2>(vtScales);
  const atlas::idx_t nz     = v_vtScales.shape(1);
  const atlas::idx_t nIface = nz - 1;

  // A = I - alpha Delta per column (Delta the Neumann second difference), factorized as LDL^T.
  // alpha = s^2 / (2M - 3) makes s the Daley length of the 1D Matern kernel of M steps.
  const double invC = 1.0 / (2.0 * M - 3.0);

  atlas::Field D       = fs.createField<double>(atlas::option::levels(nz));
  atlas::Field subDiag = fs.createField<double>(atlas::option::levels(nIface));
  auto v_D = atlas::array::make_view<double, 2>(D);
  auto v_L = atlas::array::make_view<double, 2>(subDiag);

  std::vector<double> alpha(nIface);  // per interface between levels k and k+1
  for (atlas::idx_t i = 0; i < v_vtScales.shape(0); i++) {
    // diffusivity of each interface, from the mean scale of its two levels
    for (atlas::idx_t k = 0; k < nIface; k++) {
      if (v_vtScales(i, k) == 0.0 || v_vtScales(i, k+1) == 0.0) {
        alpha[k] = 0.0;  // masked points decouple
      } else {
        const double s = (v_vtScales(i, k) + v_vtScales(i, k+1)) / 2.0;
        alpha[k] = s * s * invC;
      }
    }

    // LDL^T of the tridiagonal A: each row k eliminates its subdiagonal with the pivot above
    v_D(i, 0) = (nIface > 0) ? 1.0 + alpha[0] : 1.0;
    for (atlas::idx_t k = 1; k < nz; k++) {
      const double a = -alpha[k-1];  // A(k, k-1)
      // A(k, k): the end rows have one neighbor (Neumann boundary)
      const double dk_raw = (k < nz - 1)
                            ? 1.0 + alpha[k-1] + alpha[k]
                            : 1.0 + alpha[k-1];
      const double Lk = a / v_D(i, k-1);
      v_L(i, k-1) = Lk;
      v_D(i, k)   = dk_raw - Lk * a;
    }
  }

  oops::Log::info() << "Diffusion: vertical iterations (implicit): " << M << std::endl;
  return std::make_shared<const VtImplicitDiffusionScheme>(D, subDiag, M);
}

// Apply M/2 solves of the pre-factored A = L D L^T to deliver the square root
// of the implicit vertical diffusion. The discrete A is SPD by construction, so
// each solve is exactly self-adjoint and this single routine serves as both
// square-root TL and AD. See jedi-docs for the derivation. Levels have unit spacing, so
// no metric is needed for symmetry.
void VtImplicitDiffusionScheme::multiplySqrt(atlas::Field & field, bool /*symmetric*/) const {
  if (field.shape(1) <= 1) return;  // early exit for 2D fields
  ASSERT(field.shape(0) == D_.shape(0));
  ASSERT(field.shape(1) == D_.shape(1));
  ASSERT(subDiag_.shape(1) == field.shape(1) - 1);

  field.haloExchange();
  auto v_field = atlas::array::make_view<double, 2>(field);
  const auto v_D = atlas::array::make_view<double, 2>(D_);
  const auto v_L = atlas::array::make_view<double, 2>(subDiag_);

  const atlas::idx_t nz = field.shape(1);

  // each pass solves A x = b in place, column by column
  for (int itr = 0; itr < iterations_ / 2; itr++) {
    for (atlas::idx_t i = 0; i < field.shape(0); i++) {
      // forward substitution
      for (atlas::idx_t k = 1; k < nz; k++) {
        v_field(i, k) -= v_L(i, k-1) * v_field(i, k-1);
      }
      // diagonal
      for (atlas::idx_t k = 0; k < nz; k++) {
        v_field(i, k) /= v_D(i, k);
      }
      // backward substitution
      for (atlas::idx_t k = nz - 2; k >= 0; k--) {
        v_field(i, k) -= v_L(i, k) * v_field(i, k+1);
      }
    }
  }

  field.set_dirty(true);
}

}  // namespace

// --------------------------------------------------------------------------------------

std::shared_ptr<const DiffusionScheme> vtImplicitScheme(
    const eckit::Configuration & section, const GeometryData & geom,
    const std::shared_ptr<const Diffusion::DerivedGeom> & derivedGeom,
    const atlas::Field * scales) {
  return makeScheme<VtImplicitDiffusionScheme>(section, "the vertical implicit section", geom,
                                               derivedGeom, scales);
}

}  // namespace detail
}  // namespace oops
