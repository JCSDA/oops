/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

// Internal to oops::Diffusion; not part of the public interface. What Diffusion.cc shares
// with the scheme files (DiffusionScheme*.cc): the derived geometry (areas and edges, built
// once per Diffusion), the DiffusionScheme interface each direction implements, the checking
// of each scheme's configuration section, and the per-edge coefficients the horizontal
// schemes are built from.

#include <cmath>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "atlas/field.h"
#include "atlas/functionspace.h"
#include "eckit/config/Configuration.h"
#include "eckit/exception/Exceptions.h"

#include "oops/generic/Diffusion.h"
#include "oops/util/parameters/Parameter.h"
#include "oops/util/parameters/Parameters.h"

namespace oops {

// --------------------------------------------------------------------------------------

// derived grid geometry. This struct is initialized at Diffusion constructor time,
// is independent of the desired diffusion scales, and can be copied in the
// Diffusion copy constructor. The way it is initialized depends on the type of
// atlas function space being used. It is shared by every scheme built on this geometry; each
// scheme repacks what it needs into the layout that is fastest for it.
struct Diffusion::DerivedGeom {
  atlas::Field inv_area;  // Inverse of grid area
  atlas::Field inv_area_sqrt;  // Square root of inv_area
  struct EdgeGeom {
    size_t nodeA, nodeB;  // The two atlas nodes that this edge connects.
    double edgeLength;  // length between 2 atlas mesh nodes (i.e. between two model grid centers)
    double aspectRatio;  // control-volume face length (between cell centers) / edgeLength
  };
  std::vector<EdgeGeom> edgeGeom;
};

// --------------------------------------------------------------------------------------

namespace detail {

// One direction's diffusion, built by setParameters and not changed after.
class DiffusionScheme {
 public:
  virtual ~DiffusionScheme() = default;

  // Half of the full diffusion; with `symmetric` its self-adjoint form.
  virtual void multiplySqrt(atlas::Field &, bool symmetric) const = 0;

  // The inverse of multiplySqrt; the default throws eckit::NotImplemented.
  virtual void inverseMultiplySqrt(atlas::Field &, bool /*symmetric*/) const {
    throw eckit::NotImplemented("Diffusion: this scheme has no inverse", Here());
  }
  virtual bool hasInverse() const {return false;}

  // RMS gain of the full inverse on noise, measured on the first call (collective) and cached;
  // +infinity without an inverse.
  double inverseNoiseGain() const {
    if (!hasInverse()) return std::numeric_limits<double>::infinity();
    if (std::isnan(inverseNoiseGain_)) inverseNoiseGain_ = measureInverseNoiseGain();
    return inverseNoiseGain_;
  }

  // Same coefficients on every level, so fields can be batched as the levels of one field,
  // at most batchLevels() levels per batch.
  virtual bool levelsShared() const {return false;}
  virtual size_t batchLevels() const {return 1;}

 protected:
  // Called once, only if hasInverse().
  virtual double measureInverseNoiseGain() const {
    throw eckit::NotImplemented("Diffusion: this scheme has no inverse", Here());
  }

 private:
  mutable double inverseNoiseGain_ = std::numeric_limits<double>::quiet_NaN();  // until measured
};


// The keys common to every scheme's section of setParameters. Each scheme's Parameters class
// derives from this.
class DiffusionSchemeParameters : public Parameters {
  OOPS_ABSTRACT_PARAMETERS(DiffusionSchemeParameters, Parameters)
 public:
  Parameter<std::string> method{"method", "explicit", this};
};

// The keys common to every horizontal scheme's section.
class HzDiffusionSchemeParameters : public DiffusionSchemeParameters {
  OOPS_ABSTRACT_PARAMETERS(HzDiffusionSchemeParameters, DiffusionSchemeParameters)
 public:
  // Most levels per batch (see DiffusionScheme::levelsShared), at least 1: speed only, machine
  // dependent.
  Parameter<int> batchLevels{"batch levels", 16, this};
};

// Each scheme from its section of setParameters, for `scales`. The section is checked first
// (unknown keys and invalid values throw eckit::BadParameter); without scales (null) only the
// check is made and the result is null.
std::shared_ptr<const DiffusionScheme> hzExplicitScheme(
    const eckit::Configuration & section, const GeometryData &,
    const std::shared_ptr<const Diffusion::DerivedGeom> &, const atlas::Field * scales);
std::shared_ptr<const DiffusionScheme> vtExplicitScheme(
    const eckit::Configuration & section, const GeometryData &,
    const std::shared_ptr<const Diffusion::DerivedGeom> &, const atlas::Field * scales);
std::shared_ptr<const DiffusionScheme> vtImplicitScheme(
    const eckit::Configuration & section, const GeometryData &,
    const std::shared_ptr<const Diffusion::DerivedGeom> &, const atlas::Field * scales);

// The horizontal edge state a horizontal scheme is built from: the geometry the edges live on
// and one coefficient per edge and level for `levels` levels (1: the same on every field level),
// khdt[edge * levels + level].
struct HzEdgeCoefficients {
  atlas::FunctionSpace fs;
  std::shared_ptr<const Diffusion::DerivedGeom> derivedGeom;
  std::vector<double> khdt;
  int levels;
};

// The edge state with khdt the squared mean scale of the edge's two nodes (0 if either is masked
// or has no area); each scheme scales it to its coefficient.
HzEdgeCoefficients hzEdgeCoefficients(
    const atlas::FunctionSpace & fs, const std::shared_ptr<const Diffusion::DerivedGeom> &,
    const atlas::Field & hzScales);

// Check the validity of the configuration passed in
inline void checkKnownKeys(const eckit::Configuration & config, const Parameters & known,
                           const std::string & where) {
  const eckit::LocalConfiguration knownKeys = known.toConfiguration();
  for (const std::string & key : config.keys()) {
    if (knownKeys.has(key)) continue;
    std::ostringstream msg;
    msg << "Diffusion: unknown key '" << key << "' in " << where << " (known:";
    std::string sep = " ";
    for (const std::string & k : knownKeys.keys()) {
      msg << sep << "'" << k << "'";
      sep = ", ";
    }
    msg << ")";
    throw eckit::BadParameter(msg.str(), Here());
  }
}

// The common body of the scheme factories above.
template <class T>
std::shared_ptr<const DiffusionScheme> makeScheme(
    const eckit::Configuration & section, const std::string & where, const GeometryData & geom,
    const std::shared_ptr<const Diffusion::DerivedGeom> & derivedGeom,
    const atlas::Field * scales) {
  typename T::Parameters_ params;
  params.validateAndDeserialize(section);
  checkKnownKeys(section, params, where);
  T::validate(params);
  if (!scales) return nullptr;
  return T::create(geom, derivedGeom, *scales, params);
}

}  // namespace detail

// --------------------------------------------------------------------------------------

}  // namespace oops
