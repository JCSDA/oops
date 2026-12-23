/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <memory>
#include <string>

#include "atlas/field.h"
#include "eckit/config/Configuration.h"

#include "oops/generic/Diffusion.h"
#include "oops/util/ObjectCounter.h"

// --------------------------------------------------------------------------------------
// forward declarations
namespace oops {
  class GeometryData;
}

// --------------------------------------------------------------------------------------

namespace oops {

// --------------------------------------------------------------------------------------

/// A unit-variance correlation operator on top of a configured Diffusion: with S =
/// Diffusion::multiplySqrt (symmetric form) and G = diag(1 / sigma), sigma^2 = diag(S S^T),
///   multiply        = G S S^T G
///   multiplySqrt    = G S
///   multiplySqrtAD  = S^T G
///   inverseMultiply = G^-1 (S S^T)^-1 G^-1.
/// G is the product of a horizontal factor (field "hzNorm") and a vertical factor ("vtNorm"),
/// each applied only when `mode` includes its direction. The product is exact in Split3D when
/// the vertical and horizontal diffusion commute (2D horizontal scales, column-homogeneous
/// vertical scales), an approximation otherwise.
///
/// "hzNorm" has one level (the same on every field level) or at least as many levels as the
/// fields it scales; "vtNorm" has the fields' levels and is not applied to one-level fields.
/// Points with no variance (sigma = 0) keep G = 1.
class NormalizedDiffusion : private util::ObjectCounter<NormalizedDiffusion> {
 public:
  typedef Diffusion::Mode Mode;
  static const std::string classname() {return "oops::NormalizedDiffusion";}

  /// Build its own Diffusion with Diffusion::setParameters(scales, config).
  /// Normalization is uninitialized until calibrate() or setNormalization().
  /// @param derivedGeom if given, shared instead of recalculated.
  NormalizedDiffusion(const GeometryData &, const atlas::FieldSet & scales,
                      const eckit::Configuration & config,
                      const std::shared_ptr<Diffusion::DerivedGeom> & derivedGeom = nullptr);

  /// Build from the scales and normalization factors that write() wrote. `files` has an
  /// optional `horizontal` and `vertical` section (util::readFieldSet keys, plus `levels`, the
  /// levels of that direction's fields); both can name the one file write() wrote.
  static std::unique_ptr<NormalizedDiffusion> read(
      const GeometryData &, const eckit::Configuration & files,
      const eckit::Configuration & config,
      const std::shared_ptr<Diffusion::DerivedGeom> & derivedGeom = nullptr);

  /// Write the scales and normalization factors to one file (keys of util::writeFieldSet).
  /// Throws eckit::UserError if a direction with scales has no normalization yet.
  void write(const eckit::Configuration & conf) const;

  /// Calibrate G for the directions that have scales: horizontal by `method` (default
  /// randomization), vertical exactly.
  void calibrate(const eckit::Configuration & config);

  /// The normalization factors: "hzNorm" and/or "vtNorm", as calibrated or set.
  const atlas::FieldSet & normalization() const {return norm_;}

  /// Replace the normalization factors by "hzNorm" and/or "vtNorm" from `norm` (shared), e.g.
  /// read from a file. Other fields are ignored.
  void setNormalization(const atlas::FieldSet & norm);

  /// G S S^T G.
  void multiply(atlas::FieldSet &, Mode mode = Mode::Split3D) const;

  /// G S.
  void multiplySqrt(atlas::FieldSet &, Mode mode = Mode::Split3D) const;

  /// S^T G, the adjoint of multiplySqrt.
  void multiplySqrtAD(atlas::FieldSet &, Mode mode = Mode::Split3D) const;

  /// The diffusion smoother L (Diffusion::multiply, not symmetric), without the normalization:
  /// preserves constants, for smoothing fields.
  void filter(atlas::FieldSet &, Mode mode = Mode::Split3D) const;

  /// G^-1 (S S^T)^-1 G^-1. See Diffusion::inverseMultiply for when it throws and its accuracy.
  void inverseMultiply(atlas::FieldSet &, Mode mode = Mode::Split3D) const;

  /// See Diffusion::inverseNoiseGain.
  double inverseNoiseGain(Mode mode = Mode::Split3D) const;

  /// The scales the diffusion was built with.
  const atlas::FieldSet & scales() const {return scales_;}

 private:
  // Horizontal factor from the sample variance of S_h z over random z.
  void calibrateHorizontalRandomization(size_t levels, int samples);

  // Vertical factor, exact: S_v S_v^T applied to each level's indicator.
  void calibrateVertical(size_t levels);

  // Apply G, or with `inverse` G^-1, to field for the directions in mode.
  void applyNorm(atlas::Field & field, Mode mode, bool inverse = false) const;

  const GeometryData & geom_;
  std::shared_ptr<const Diffusion> diffusion_;
  atlas::FieldSet scales_;
  atlas::FieldSet norm_;
};

// --------------------------------------------------------------------------------------

}  // namespace oops
