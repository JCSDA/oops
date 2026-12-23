/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "oops/generic/NormalizedDiffusion.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "atlas/array.h"
#include "eckit/config/LocalConfiguration.h"
#include "eckit/exception/Exceptions.h"

#include "oops/base/GeometryData.h"
#include "oops/util/FieldSetHelpers.h"
#include "oops/util/Logger.h"
#include "oops/util/Timer.h"

namespace oops {

namespace {

// Whether a mode includes each direction.
bool horizontalIn(const Diffusion::Mode mode) {
  return mode == Diffusion::Mode::HorizontalOnly || mode == Diffusion::Mode::Split3D;
}
bool verticalIn(const Diffusion::Mode mode) {
  return mode == Diffusion::Mode::VerticalOnly || mode == Diffusion::Mode::Split3D;
}
}  // namespace

// --------------------------------------------------------------------------------------

NormalizedDiffusion::NormalizedDiffusion(
    const GeometryData & geom, const atlas::FieldSet & scales,
    const eckit::Configuration & config,
    const std::shared_ptr<Diffusion::DerivedGeom> & derivedGeom)
  : geom_(geom), scales_(scales) {
  // built non-const, then held const: the operator does not change after setParameters
  auto diffusion = std::make_shared<Diffusion>(geom, derivedGeom);
  diffusion->setParameters(scales, config);
  diffusion_ = diffusion;
}

// --------------------------------------------------------------------------------------

std::unique_ptr<NormalizedDiffusion> NormalizedDiffusion::read(
    const GeometryData & geom, const eckit::Configuration & files,
    const eckit::Configuration & config,
    const std::shared_ptr<Diffusion::DerivedGeom> & derivedGeom) {
  // each direction's file holds its scales and its factors
  atlas::FieldSet scales, norm;
  for (const std::string dir : {"horizontal", "vertical"}) {
    if (!files.has(dir)) continue;
    const eckit::LocalConfiguration conf(files, dir);
    // TODO(Travis) make util::readFieldSet infer the number of levels.
    const size_t levels = conf.getInt("levels", 1);
    const std::string prefix = dir == "horizontal" ? "hz" : "vt";
    atlas::FieldSet fields;
    util::readFieldSet(geom.comm(), geom.functionSpace(), {levels, levels},
                       {prefix + "Scales", prefix + "Norm"}, conf, fields);
    fields.haloExchange();
    scales.add(fields[prefix + "Scales"]);
    norm.add(fields[prefix + "Norm"]);
  }
  auto normalized = std::make_unique<NormalizedDiffusion>(geom, scales, config, derivedGeom);
  normalized->setNormalization(norm);
  return normalized;
}

// --------------------------------------------------------------------------------------

void NormalizedDiffusion::write(const eckit::Configuration & conf) const {
  // scales and factors together, so read() can rebuild the operator
  for (const std::string prefix : {"hz", "vt"}) {
    if (scales_.has(prefix + "Scales") && !norm_.has(prefix + "Norm")) {
      throw eckit::UserError("NormalizedDiffusion::write: no " + prefix + "Norm; calibrate() or"
                             " setNormalization() first", Here());
    }
  }
  atlas::FieldSet fields = util::shareFields(scales_);
  util::shareFields(norm_, fields);
  util::writeFieldSet(geom_.comm(), conf, fields);
}

// --------------------------------------------------------------------------------------

void NormalizedDiffusion::calibrate(const eckit::Configuration & config) {
  // check the whole configuration before any calibration runs.
  // The horizontal method is randomization; the vertical factor is always exact.
  const std::string method = config.getString("method", "randomization");
  if (method != "randomization") {
    throw eckit::BadParameter("NormalizedDiffusion: unknown normalization method '" + method
                              + "'", Here());
  }
  for (const std::string & key : config.keys()) {
    if (key != "method" && key != "iterations") {
      throw eckit::BadParameter("NormalizedDiffusion: unknown normalization key '" + key
                                + "'", Here());
    }
  }
  // each direction that has scales
  if (scales_.has("hzScales")) {
    if (!config.has("iterations")) {
      throw eckit::BadParameter("NormalizedDiffusion: randomization needs 'iterations'", Here());
    }
    // calculate the horizontal normalization
    calibrateHorizontalRandomization(scales_["hzScales"].shape(1), config.getInt("iterations"));
  }
  if (scales_.has("vtScales")) {
    oops::Log::info() << "NormalizedDiffusion: vertical normalization" << std::endl;

    // calculate the vertical normalization
    calibrateVertical(scales_["vtScales"].shape(1));
  }
}

// --------------------------------------------------------------------------------------

void NormalizedDiffusion::calibrateHorizontalRandomization(const size_t levels,
                                                           const int samples) {
  util::Timer timer(classname(), "calibrateHorizontalRandomization");
  if (samples < 2) {
    throw eckit::BadParameter("NormalizedDiffusion: horizontal randomization needs at least 2"
                              " samples (got " + std::to_string(samples) + ")", Here());
  }
  const atlas::FunctionSpace & fs = geom_.functionSpace();
  atlas::Field normHz = fs.createField<double>(atlas::option::levels(levels)
                                               | atlas::option::name("hzNorm"));
  auto v_norm = atlas::array::make_view<double, 2>(normHz);
  v_norm.assign(1.0);  // kept where the variance is 0

  // running mean m and sum of squared deviations s (Welford 1962)
  atlas::Field m = fs.createField<double>(atlas::option::levels(levels));
  atlas::Field s = fs.createField<double>(atlas::option::levels(levels));
  auto v_m = atlas::array::make_view<double, 2>(m);
  auto v_s = atlas::array::make_view<double, 2>(s);
  v_m.assign(0.0);
  v_s.assign(0.0);

  oops::Log::info() << "NormalizedDiffusion: horizontal randomization, " << samples
                    << " samples" << std::endl;
  const int tenth = std::max(1, samples / 10);
  for (int itr = 1; itr <= samples; itr++) {
    if (itr % tenth == 0) {
      oops::Log::info() << "  " << 100 * itr / samples << "%" << std::endl;
    }
    // one member per call from the process-wide generator: the draw order sets the answers
    atlas::FieldSet rand = util::createRandomFieldSet(geom_.comm(), fs,
        std::vector<size_t>{levels}, std::vector<std::string>{"rand"});
    diffusion_->multiplySqrt(rand, Mode::HorizontalOnly);

    // update the running mean and squared deviations with this sample
    const auto v_rand = atlas::array::make_view<double, 2>(rand["rand"]);
    for (atlas::idx_t i = 0; i < fs.size(); i++) {
      for (size_t lvl = 0; lvl < levels; lvl++) {
        const double mOld = v_m(i, lvl);
        const double f = v_rand(i, lvl);
        const double mNew = mOld + (f - mOld) / itr;
        v_s(i, lvl) += (f - mOld) * (f - mNew);
        v_m(i, lvl) = mNew;
      }
    }
  }

  // G = 1 / standard deviation (unbiased sample variance)
  for (atlas::idx_t i = 0; i < fs.size(); i++) {
    for (size_t lvl = 0; lvl < levels; lvl++) {
      if (v_s(i, lvl) > 0.0) v_norm(i, lvl) = 1.0 / std::sqrt(v_s(i, lvl) / (samples - 1));
    }
  }
  fs.haloExchange(normHz);

  // replace any earlier factor
  if (norm_.has("hzNorm")) {
    norm_["hzNorm"] = normHz;
  } else {
    norm_.add(normHz);
  }
}

// --------------------------------------------------------------------------------------

void NormalizedDiffusion::calibrateVertical(const size_t levels) {
  util::Timer timer(classname(), "calibrateVertical");
  const atlas::FunctionSpace & fs = geom_.functionSpace();
  atlas::Field normVt = fs.createField<double>(atlas::option::levels(levels)
                                               | atlas::option::name("vtNorm"));
  auto v_norm = atlas::array::make_view<double, 2>(normVt);
  v_norm.assign(1.0);  // kept where the variance is 0

  // columns are independent, so one field with level lvl set to 1 everywhere gives the
  // variance of level lvl at every column at once
  atlas::FieldSet dirac = util::createFieldSet(fs, std::vector<size_t>{levels},
                                               std::vector<std::string>{"dirac"});
  auto v_dirac = atlas::array::make_view<double, 2>(dirac["dirac"]);
  for (size_t lvl = 0; lvl < levels; lvl++) {
    v_dirac.assign(0.0);
    for (atlas::idx_t i = 0; i < fs.size(); i++) v_dirac(i, lvl) = 1.0;
    diffusion_->multiply(dirac, Mode::VerticalOnly, true);
    for (atlas::idx_t i = 0; i < fs.size(); i++) {
      // the result at level lvl is the variance there; G = 1 / standard deviation
      if (v_dirac(i, lvl) > 0.0) v_norm(i, lvl) = 1.0 / std::sqrt(v_dirac(i, lvl));
    }
  }
  // replace any earlier factor
  if (norm_.has("vtNorm")) {
    norm_["vtNorm"] = normVt;
  } else {
    norm_.add(normVt);
  }
}

// --------------------------------------------------------------------------------------

void NormalizedDiffusion::setNormalization(const atlas::FieldSet & norm) {
  // share each factor given, replacing any earlier one; other fields are ignored
  for (const std::string name : {"hzNorm", "vtNorm"}) {
    if (!norm.has(name)) continue;
    ASSERT(norm[name].shape(0) == geom_.functionSpace().size());
    norm[name].haloExchange();
    if (norm_.has(name)) {
      norm_[name] = norm[name];
    } else {
      norm_.add(norm[name]);
    }
  }
}

// --------------------------------------------------------------------------------------

void NormalizedDiffusion::applyNorm(atlas::Field & field, const Mode mode,
                                    const bool inverse) const {
  // halo exchange first, so halo points are scaled consistently with their owners
  field.haloExchange();

  auto view = atlas::array::make_view<double, 2>(field);
  const atlas::idx_t n = field.shape(0);
  const atlas::idx_t nlev = field.shape(1);

  // apply horizontal normalization, if present
  if (horizontalIn(mode) && norm_.has("hzNorm")) {
    const atlas::Field & norm = norm_["hzNorm"];
    ASSERT(norm.shape(0) == n);
    ASSERT(norm.shape(1) == 1 || norm.shape(1) >= nlev);
    const auto v_norm = atlas::array::make_view<const double, 2>(norm);
    for (atlas::idx_t i = 0; i < n; i++) {
      for (atlas::idx_t lvl = 0; lvl < nlev; lvl++) {
        // a one-level factor applies to every level
        const double g = v_norm(i, std::min(norm.shape(1) - 1, lvl));
        if (inverse) {
          view(i, lvl) /= g;
        } else {
          view(i, lvl) *= g;
        }
      }
    }
  }
  // apply vertical normalization, if present and more than one level
  if (verticalIn(mode) && norm_.has("vtNorm") && nlev > 1) {
    const atlas::Field & norm = norm_["vtNorm"];
    ASSERT(norm.shape(0) == n);
    ASSERT(norm.shape(1) == nlev);
    const auto v_norm = atlas::array::make_view<const double, 2>(norm);
    for (atlas::idx_t i = 0; i < n; i++) {
      for (atlas::idx_t lvl = 0; lvl < nlev; lvl++) {
        if (inverse) {
          view(i, lvl) /= v_norm(i, lvl);
        } else {
          view(i, lvl) *= v_norm(i, lvl);
        }
      }
    }
  }
}

// --------------------------------------------------------------------------------------

void NormalizedDiffusion::multiply(atlas::FieldSet & fset, const Mode mode) const {
  util::Timer timer(classname(), "multiply");
  for (atlas::Field & field : fset) applyNorm(field, mode);
  diffusion_->multiply(fset, mode, true);
  for (atlas::Field & field : fset) applyNorm(field, mode);
}

// --------------------------------------------------------------------------------------

void NormalizedDiffusion::multiplySqrt(atlas::FieldSet & fset, const Mode mode) const {
  util::Timer timer(classname(), "multiplySqrt");
  diffusion_->multiplySqrt(fset, mode);
  for (atlas::Field & field : fset) applyNorm(field, mode);
}

// --------------------------------------------------------------------------------------

void NormalizedDiffusion::multiplySqrtAD(atlas::FieldSet & fset, const Mode mode) const {
  util::Timer timer(classname(), "multiplySqrtAD");
  for (atlas::Field & field : fset) applyNorm(field, mode);
  diffusion_->multiplySqrtAD(fset, mode);
}

// --------------------------------------------------------------------------------------

void NormalizedDiffusion::filter(atlas::FieldSet & fset, const Mode mode) const {
  util::Timer timer(classname(), "filter");
  // no normalization: the smoother keeps constants
  diffusion_->multiply(fset, mode);
}

// --------------------------------------------------------------------------------------

void NormalizedDiffusion::inverseMultiply(atlas::FieldSet & fset, const Mode mode) const {
  util::Timer timer(classname(), "inverseMultiply");
  for (atlas::Field & field : fset) applyNorm(field, mode, /*inverse=*/true);
  diffusion_->inverseMultiply(fset, mode, true);
  for (atlas::Field & field : fset) applyNorm(field, mode, /*inverse=*/true);
}

// --------------------------------------------------------------------------------------

double NormalizedDiffusion::inverseNoiseGain(const Mode mode) const {
  return diffusion_->inverseNoiseGain(mode);
}

// --------------------------------------------------------------------------------------

}  // namespace oops
