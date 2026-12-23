/*
 * (C) Copyright 2024-2024 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <memory>
#include <string>

#include "atlas/field.h"
#include "eckit/config/LocalConfiguration.h"

#include "oops/util/ObjectCounter.h"

// --------------------------------------------------------------------------------------
// forward declarations
namespace oops {
  class GeometryData;
  namespace detail {
    class DiffusionScheme;
  }
}

// --------------------------------------------------------------------------------------

namespace oops {

/// A pseudo-diffusion smoothing operator, with a choice of scheme in each direction.
/// Diffusion builds the derived geometry (edges, areas) shared by all schemes and delegates
/// each direction to its scheme (DiffusionScheme*.cc); normalization to unit variance sits
/// one level up, in NormalizedDiffusion.
/// See the oops Diffusion page of jedi-docs for the schemes, their keys and how to choose them.
class Diffusion :  private util::ObjectCounter<Diffusion>  {
 public:
  static const std::string classname() {return "oops::Diffusion";}

  /// The type of diffusion to perform (2D, 3D, etc..).
  enum class Mode {
    Split3D,  ///< A 3D diffusion where horizontal and vertical are handled separately (default)
    HorizontalOnly,  ///< Only horizontal diffusion is used
    VerticalOnly  ///< Only vertical diffusion is used
  };

  // derived grid geometry
  struct DerivedGeom;

  /// Initialize the geometry used by the diffusion operator.
  /// @param derivedGeom if provided, the derived geometry will not be recalculated.
  explicit Diffusion(const oops::GeometryData &,
                     const std::shared_ptr<DerivedGeom> & derivedGeom = nullptr);

  /// Calculate the derived geometry needed by Diffusion. This typically only
  /// needs to be done once for a given geometry, and can be shared among
  /// multiple Diffusion classes
  static std::shared_ptr<DerivedGeom> calculateDerivedGeom(const oops::GeometryData &);

  /// The per-node inverse control-volume area (1/area) used by the finite-volume
  /// diffusion. Exposed for verification of the area estimate on irregular meshes.
  const atlas::Field & inverseArea() const;

  /// Set the parameters used by the diffusion operator.
  /// TODO(Travis) expand `parameters` to also take precalculated diffusion constants / niter,
  /// and/or modulation fields.
  /// @param parameters contains 1 or both of the following fields:
  ///   - "hzScales" A 3D or 2D field with the horizontal length scales (units: meters).
  ///                If a 2D field is given the same scales are used on each level.
  ///   - "vtScales" A 3D field with the vertical length scales (units: number of levels)
  /// @param config the scheme of each direction, in two optional sections `horizontal` and
  ///   `vertical`, each selecting its scheme with `method`. For the keys
  ///   and defaults, check the parameters of Diffusion (Diffusion.cc) and of each scheme
  ///   (DiffusionScheme*.cc).
  /// Each call replaces all previous state; a direction runs only if its scales are given.
  void setParameters(const atlas::FieldSet & parameters,
                     const eckit::Configuration & config = eckit::LocalConfiguration());

  /// Perform diffusion smoothing of the input fields.
  /// @param symmetric
  ///   - false (default): a smoother L. Preserves constants and the area-weighted integral,
  ///     but is not a symmetric matrix where cell areas vary. Use for smoothing fields.
  ///   - true: W^{1/2} L W^{-1/2} (W = cell areas), a symmetric matrix equal to
  ///     `multiplySqrt(multiplySqrtAD())`, but does not preserve constants. Use for covariances.
  void multiply(atlas::FieldSet &, Mode mode = Mode::Split3D, bool symmetric = false) const;

  /// Perform the square root of the diffusion.
  /// (i.e. with half of the number of iterations compared with `multiply()`)
  /// multiplySqrt(multiplySqrtAD(x)) = multiply(x, mode, true).
  void multiplySqrt(atlas::FieldSet &, Mode mode = Mode::Split3D) const;

  /// Perform the adjoint of `multiplySqrt()`.
  void multiplySqrtAD(atlas::FieldSet &, Mode mode = Mode::Split3D) const;

  /// Apply the exact inverse of `multiply(fset, mode, symmetric)`. Throws
  /// eckit::NotImplemented if `mode` includes an active scheme without an
  /// inverse (e.g. the explicit schemes).
  void inverseMultiply(atlas::FieldSet &, Mode mode = Mode::Split3D,
                       bool symmetric = false) const;

  /// Root-mean-square gain of the inverse on pseudo-random noise. The inverse undoes strong
  /// smoothing, so it amplifies roundoff in the short scales and could blow up.
  /// This indicates if the inverse is actually usable.
  /// Returns +infinity if `mode` includes a scheme without an inverse.
  /// Collective: measured on the first call and cached, so call it on every rank.
  double inverseNoiseGain(Mode mode = Mode::Split3D) const;

 private:
  const oops::GeometryData & geom_;
  std::shared_ptr<DerivedGeom> derivedGeom_;

  // The scheme of each direction (see DiffusionInternal.h), null when that direction is off.
  std::shared_ptr<const detail::DiffusionScheme> hz_;
  std::shared_ptr<const detail::DiffusionScheme> vt_;
};

// --------------------------------------------------------------------------------------

}  // namespace oops
