/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

// oops::Diffusion: the properties every scheme must satisfy (geometry, dirac shape, adjoints,
// symmetry and conservation where cell areas vary, batching, configuration, inverse). Each
// property is a function of the scheme configuration, run by one single-line CASE per scheme
// named "<property>, <scheme>": a new scheme adds one CASE line per property here.
// Scheme-specific behaviour is tested in diffusionExplicit.cc and diffusionImplicit.cc.

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "atlas/array.h"
#include "atlas/field.h"
#include "atlas/functionspace.h"
#include "eckit/config/LocalConfiguration.h"
#include "eckit/exception/Exceptions.h"
#include "eckit/runtime/Main.h"
#include "eckit/testing/Test.h"

#include "oops/base/GeometryData.h"
#include "oops/generic/Diffusion.h"
#include "oops/mpi/mpi.h"
#include "oops/util/Logger.h"
#include "test/generic/DiffusionTestHelpers.h"

namespace test {

namespace {

using Mode = oops::Diffusion::Mode;

// The properties, each run by the cases for every scheme; defined below the cases.
void suppliedAreaMasked(const Schemes & schemes);
void vtDirac(const Schemes & schemes);
void vtAdjoint(const Schemes & schemes);
void varyingAreaSymmetry(const Schemes & schemes);
void varyingAreaConservation(const Schemes & schemes);
void split3DAdjoint(const Schemes & schemes);
void split3DSmoother(const Schemes & schemes);
void sharedDerivedGeom(const Schemes & schemes);
void batching(const Schemes & schemes);

atlas::FieldSet split3DScales(const VaryingAreaCase & c);
double areaIntegral(const atlas::FieldSet & f, const oops::Diffusion & d,
                    const atlas::FunctionSpace & fs, int k);

}  // namespace

// -----------------------------------------------------------------------------
// Geometry
// -----------------------------------------------------------------------------

CASE("geometry: estimated node area matches the median-dual reference on an irregular mesh") {
  std::unique_ptr<UnstructuredGeom> g = makeUnstructuredGeom(irregularHub(), oops::mpi::myself());
  const std::vector<double> area = operatorArea(*g->geom);
  MeshRef ref = analyzeMesh(g->mesh);

  int checked = 0, minDeg = 1000, maxDeg = 0;
  for (size_t i = 0; i < ref.dualArea.size(); ++i) {
    if (ref.dualArea[i] <= 0.0) continue;
    // the per-node area is the median-dual reference whatever the node degree
    EXPECT(std::abs(area[i] - ref.dualArea[i]) < 1e-6 * ref.dualArea[i]);
    minDeg = std::min(minDeg, ref.cells[i]);
    maxDeg = std::max(maxDeg, ref.cells[i]);
    ++checked;
  }
  oops::Log::info() << "[hub] nodes checked=" << checked
                    << " degree range=" << minDeg << ".." << maxDeg << std::endl;
  EXPECT(checked > 0);
  EXPECT(minDeg < maxDeg);                   // a real spread of node degrees
  EXPECT(ref.cells[0] >= 7);                 // hub reaches high degree
  EXPECT_EQUAL(ref.edges[0], ref.cells[0]);  // and is interior (#edges == #cells)
}

CASE("geometry: model-supplied area, masked nodes, explicit") {
  suppliedAreaMasked(explicitSchemes());
}

// -----------------------------------------------------------------------------
// Vertical
// -----------------------------------------------------------------------------

CASE("vertical: dirac kernel, explicit") { vtDirac(explicitSchemes()); }
CASE("vertical: dirac kernel, implicit") { vtDirac(vtImplicitSchemes(4)); }

CASE("vertical: Sqrt and SqrtAD are adjoints, explicit") { vtAdjoint(explicitSchemes()); }
CASE("vertical: Sqrt and SqrtAD are adjoints, implicit") { vtAdjoint(vtImplicitSchemes(4)); }

// -----------------------------------------------------------------------------
// Varying cell areas - because weird geometries are common in unstructured
// meshes and cause edge case problems
// -----------------------------------------------------------------------------

CASE("varying areas: Sqrt self-adjoint, SqrtAD Sqrt = W^1/2 M W^-1/2, explicit") {
  varyingAreaSymmetry(explicitSchemes());
}

CASE("varying areas: smoother conserves the area integral, keeps constants, explicit") {
  varyingAreaConservation(explicitSchemes());
}

CASE("varying areas: Split3D Sqrt and SqrtAD are adjoints, explicit") {
  split3DAdjoint(explicitSchemes());
}
CASE("varying areas: Split3D Sqrt and SqrtAD are adjoints, implicit vertical") {
  split3DAdjoint(vtImplicitSchemes(4));
}

CASE("varying areas: Split3D smoother conserves the integral, keeps constants, explicit") {
  split3DSmoother(explicitSchemes());
}
CASE("varying areas: Split3D smoother conserves the integral, keeps constants, implicit vertical") {
  split3DSmoother(vtImplicitSchemes(4));
}

CASE("varying areas: a shared derived geometry gives the same operator, explicit") {
  sharedDerivedGeom(explicitSchemes());
}
CASE("varying areas: a shared derived geometry gives the same operator, implicit vertical") {
  sharedDerivedGeom(vtImplicitSchemes(4));
}

// -----------------------------------------------------------------------------
// Batching: horizontal fields packed as the levels of one field (a speed path); each comes
// out as if applied alone, to rounding
// -----------------------------------------------------------------------------

CASE("batching: fields applied together give each field applied alone, explicit") {
  batching(explicitSchemes());
}

CASE("batching: fields applied together give each field applied alone, 3 batch levels") {
  Schemes s;
  s.hz.set("batch levels", 3);
  batching(s);
}

// -----------------------------------------------------------------------------
// Configuration
// -----------------------------------------------------------------------------

CASE("configuration: unknown methods and keys and invalid values are refused") {
  std::unique_ptr<TinyGeom> tg = makeTinyGeom();
  const atlas::FunctionSpace & fs = tg->functionSpace;
  const int nz = 5;
  atlas::FieldSet params;
  params.add(makeField(fs, "hzScales", nz, [](atlas::idx_t, int) { return 3000.0e3; }));
  params.add(makeField(fs, "vtScales", nz, [](atlas::idx_t, int) { return 1.5; }));

  oops::Diffusion d(*tg->geom);
  const eckit::LocalConfiguration good = vtImplicitSchemes(4).config();

  // each row: keys set on the good configuration, and a part of the expected message
  struct Bad { std::vector<std::pair<std::string, std::string>> keys; std::string inMessage; };
  const std::vector<Bad> bad = {
      {{{"horizontal.method", "spectral"}}, "unknown horizontal method 'spectral'"},
      {{{"vertical.method", "implicitt"}}, "unknown vertical method 'implicitt'"},
      {{{"horizontal.method", "implicit"}}, "unknown horizontal method 'implicit'"},
      {{{"horizontal.iterations", "6"}},
       "unknown key 'iterations' in the horizontal explicit section"},
      {{{"vertical.iterations", "3"}}, "implicit vertical iterations must be an even integer"},
      {{{"vertical.iteratons", "4"}}, "unknown key 'iteratons' in the vertical implicit section"},
      {{{"horizontl.method", "explicit"}}, "unknown key 'horizontl' in the configuration"},
      {{{"horizontal.batch levels", "0"}}, "horizontal batch levels must be >= 1"},
      {{{"vertical.batch levels", "16"}},
       "unknown key 'batch levels' in the vertical implicit section"}};
  for (const Bad & b : bad) {
    eckit::LocalConfiguration config(good);
    for (const auto & [key, value] : b.keys) {
      const bool number = value.find_first_not_of("0123456789") == std::string::npos;
      if (number) {
        config.set(key, std::stoi(value));
      } else {
        config.set(key, value);
      }
    }
    std::string what;
    try {
      d.setParameters(params, config);
    } catch (const eckit::BadParameter & e) {
      what = e.what();
    }
    oops::Log::info() << "[configuration] " << what << std::endl;
    // refused with eckit::BadParameter, naming the offending method, key or value
    EXPECT(what.find(b.inMessage) != std::string::npos);
  }
}

CASE("configuration: missing keys take the documented defaults") {
  // Each configuration gives bitwise the operator of the one spelling out its defaults.
  std::unique_ptr<TinyGeom> tg = makeTinyGeom();
  const atlas::FunctionSpace & fs = tg->functionSpace;
  atlas::FieldSet params = hzScales(fs, 3000.0e3);
  params.add(makeField(fs, "vtScales", nLevels, [](atlas::idx_t, int) { return 1.5; }));
  const atlas::FieldSet x = testField(fs, 0.6);
  Schemes explicitBoth;
  explicitBoth.hz.set("method", "explicit");
  explicitBoth.vt.set("method", "explicit");
  Schemes vtImplicit;
  vtImplicit.vt.set("method", "implicit");
  const std::vector<std::pair<Schemes, Schemes>> pairs = {
      {Schemes(), explicitBoth}, {vtImplicit, vtImplicitSchemes(4)}};
  for (const auto & [given, spelled] : pairs) {
    oops::Diffusion a(*tg->geom), b(*tg->geom);
    setSchemes(a, params, given);
    setSchemes(b, params, spelled);
    for (bool symmetric : {false, true}) {
      atlas::FieldSet ya = copyOf(x), yb = copyOf(x);
      a.multiply(ya, Mode::Split3D, symmetric);
      b.multiply(yb, Mode::Split3D, symmetric);
      EXPECT_EQUAL(globalRelDiff(ya, yb, fs), 0.0);
    }
  }
}

// -----------------------------------------------------------------------------
// Inverse
// -----------------------------------------------------------------------------

CASE("inverse: refused for a mode with a scheme that has none") {
  // No scheme has an inverse: inverseMultiply throws for every mode with an active scheme, and
  // its noise gain is infinite.
  VaryingAreaGeoms g = makeVaryingAreaGeoms();
  const VaryingAreaCase & c = g.cases[0];
  const double inf = std::numeric_limits<double>::infinity();
  const atlas::FieldSet x = testField(c.fs, 0.1);
  auto inverse = [&](const oops::Diffusion & d, Mode mode) {
    for (bool symmetric : {false, true}) {
      atlas::FieldSet a = copyOf(x); d.inverseMultiply(a, mode, symmetric);
    }
  };
  atlas::FieldSet params = hzScales(c.fs, c.L);
  params.add(makeField(c.fs, "vtScales", nLevels, [](atlas::idx_t, int) { return 1.5; }));
  for (const Schemes & schemes : {explicitSchemes(), vtImplicitSchemes(4)}) {
    oops::Diffusion d(*c.geom);
    setSchemes(d, params, schemes);
    for (Mode mode : {Mode::Split3D, hzOnly, vtOnly}) {
      EXPECT_THROWS_AS(inverse(d, mode), eckit::NotImplemented);
      EXPECT_EQUAL(d.inverseNoiseGain(mode), inf);
    }
  }
}

namespace {

// -----------------------------------------------------------------------------
// Geometry
// -----------------------------------------------------------------------------

// A model "area" field (wrong on ghosts: Diffusion exchanges it) is the area used; nodes with
// zero scale are left alone, bitwise, by every operation; Sqrt is self-adjoint and is SqrtAD.
void suppliedAreaMasked(const Schemes & schemes) {
  std::unique_ptr<UnstructuredGeom> g =
      makeUnstructuredGeom(irregularHub(), oops::mpi::world(), true);
  const atlas::FunctionSpace fs = g->functionSpace;
  const auto ghost = atlas::array::make_view<int, 1>(fs.ghost());
  const auto lonlat = atlas::array::make_view<double, 2>(fs.lonlat());
  atlas::Field area = fs.createField<double>(atlas::option::name("area")
                                             | atlas::option::levels(1));
  auto va = atlas::array::make_view<double, 2>(area);
  for (atlas::idx_t i = 0; i < va.shape(0); ++i)
    va(i, 0) = ghost(i) ? 1.0 : 1.0e10 * (1.5 + std::sin(0.3 * lonlat(i, 0) + 0.2 * lonlat(i, 1)));
  g->fieldset.add(area);
  oops::GeometryData geom(fs, g->fieldset, true, oops::mpi::world());

  oops::Diffusion diffusion(geom);
  atlas::FieldSet params = hzScales(fs, 400.0e3);
  auto vp = atlas::array::make_view<double, 2>(params.field(0));
  auto masked = [&](atlas::idx_t i) { return std::abs(lonlat(i, 1) - 4.2) < 1.0; };
  for (atlas::idx_t i = 0; i < vp.shape(0); ++i) {
    if (!masked(i)) continue;
    for (int k = 0; k < nLevels; ++k) vp(i, k) = 0.0;
  }
  params.field(0).set_dirty();
  setSchemes(diffusion, params, schemes);

  const auto inv = atlas::array::make_view<double, 1>(diffusion.inverseArea());
  double areaErr = 0.0;
  for (atlas::idx_t i = 0; i < inv.shape(0); ++i)
    if (!ghost(i)) areaErr = std::max(areaErr, std::abs(inv(i) * va(i, 0) - 1.0));
  EXPECT(areaErr < 1e-14);

  const atlas::FieldSet x = testField(fs, 0.7);
  const atlas::FieldSet y = testField(fs, -0.3);
  atlas::FieldSet Sx = copyOf(x); diffusion.multiplySqrt(Sx, hzOnly);
  atlas::FieldSet Sy = copyOf(y); diffusion.multiplySqrt(Sy, hzOnly);
  atlas::FieldSet Ax = copyOf(x); diffusion.multiplySqrtAD(Ax, hzOnly);
  const double xSy = globalInner(x, Sy, fs);
  const double symErr = std::abs(xSy - globalInner(Sx, y, fs)) / std::abs(xSy);
  oops::Log::info() << "[supplied area, masked] sqrt sym err=" << symErr << std::endl;
  EXPECT(symErr < 1e-12);
  EXPECT_EQUAL(globalRelDiff(Sx, Ax, fs), 0.0);

  std::vector<atlas::FieldSet> out = {Sx, copyOf(x), copyOf(x)};
  diffusion.multiply(out[1], hzOnly);
  diffusion.multiply(out[2], hzOnly, true);
  const auto vx = atlas::array::make_view<double, 2>(x.field(0));
  int nMasked = 0;
  int moved = 0;
  for (const atlas::FieldSet & o : out) {
    const auto v = atlas::array::make_view<double, 2>(o.field(0));
    for (atlas::idx_t i = 0; i < vx.shape(0); ++i) {
      if (ghost(i) || !masked(i)) continue;
      ++nMasked;
      for (int k = 0; k < nLevels; ++k) moved += v(i, k) != vx(i, k);
    }
  }
  oops::mpi::world().allReduceInPlace(nMasked, eckit::mpi::Operation::SUM);
  oops::mpi::world().allReduceInPlace(moved, eckit::mpi::Operation::SUM);
  EXPECT(nMasked > 0);
  EXPECT_EQUAL(moved, 0);
}

// -----------------------------------------------------------------------------
// Vertical
// -----------------------------------------------------------------------------

// Dirac response in a column: peaked at the dirac, symmetric, non-negative, mass 1, and wider
// and lower as L grows.
void vtDirac(const Schemes & schemes) {
  std::unique_ptr<TinyGeom> tg = makeTinyGeom();
  const int nz = 51;
  const int dirac = nz / 2;
  double prevPeak = std::numeric_limits<double>::infinity();
  double prevHalfWidth = 0.0;
  for (double L : {1.0, 2.0, 5.0, 10.0}) {
    oops::Diffusion diffusion(*tg->geom);
    setSchemes(diffusion, makeVtScales(tg->functionSpace, nz, L), schemes);
    atlas::FieldSet state = makeDirac(tg->functionSpace, nz, dirac);
    diffusion.multiply(state, vtOnly);

    const std::vector<double> x = columnZero(state);
    EXPECT_EQUAL(argMaxAbs(x), dirac);
    for (int k = 1; k < dirac; ++k) {
      EXPECT(std::abs(x[dirac + k] - x[dirac - k])
             < 1e-10 * std::max(std::abs(x[dirac + k]), 1e-30));
    }
    double sum = 0.0;
    for (double v : x) {
      EXPECT(v >= -1e-14);
      sum += v;
    }
    const double hw = halfWidth(x, dirac);
    oops::Log::info() << "[vt dirac] L=" << L << "  peak=" << x[dirac] << "  sum=" << sum
                      << "  half width=" << hw << std::endl;
    EXPECT(std::abs(sum - 1.0) < 1e-9);
    EXPECT(x[dirac] < prevPeak + 1e-14);
    EXPECT(hw >= prevHalfWidth);
    prevPeak = x[dirac];
    prevHalfWidth = hw;
  }
}

// <x, Sqrt y> = <SqrtAD x, y> in a column.
void vtAdjoint(const Schemes & schemes) {
  std::unique_ptr<TinyGeom> tg = makeTinyGeom();
  const int nz = 50;
  for (double L : {1.0, 5.0, 10.0}) {
    oops::Diffusion diffusion(*tg->geom);
    setSchemes(diffusion, makeVtScales(tg->functionSpace, nz, L), schemes);
    const atlas::FieldSet x = makeSinusoid(tg->functionSpace, nz, 0.7);
    const atlas::FieldSet y = makeSinusoid(tg->functionSpace, nz, -0.3);
    atlas::FieldSet TLy = copyOf(y);
    diffusion.multiplySqrt(TLy, vtOnly);
    atlas::FieldSet ADx = copyOf(x);
    diffusion.multiplySqrtAD(ADx, vtOnly);
    const double lhs = globalInner(x, TLy, tg->functionSpace);
    const double rhs = globalInner(ADx, y, tg->functionSpace);
    const double err = std::abs(lhs - rhs) / std::max(std::abs(lhs), 1.0);
    oops::Log::info() << "[vt adjoint] L=" << L << "  rel diff=" << err << std::endl;
    EXPECT(err < 1e-12);
  }
}

// -----------------------------------------------------------------------------
// Partitioned geometries whose cell areas vary (W = cell areas)
// -----------------------------------------------------------------------------

// Horizontal: Sqrt is self-adjoint and equal to SqrtAD, bitwise; SqrtAD then Sqrt is
// multiply(symmetric) and W^1/2 M W^-1/2, M the smoother, which itself is not symmetric.
void varyingAreaSymmetry(const Schemes & schemes) {
  VaryingAreaGeoms g = makeVaryingAreaGeoms();
  for (const VaryingAreaCase & c : g.cases) {
    oops::Diffusion diffusion(*c.geom);
    setSchemes(diffusion, hzScales(c.fs, c.L), schemes);
    const auto inv = atlas::array::make_view<double, 1>(diffusion.inverseArea());
    const atlas::FieldSet x = testField(c.fs, 0.7);
    const atlas::FieldSet y = testField(c.fs, -0.3);

    atlas::FieldSet Sx = copyOf(x); diffusion.multiplySqrt(Sx, hzOnly);
    atlas::FieldSet Sy = copyOf(y); diffusion.multiplySqrt(Sy, hzOnly);
    const double xSy = globalInner(x, Sy, c.fs);
    const double symErr = std::abs(xSy - globalInner(Sx, y, c.fs)) / std::abs(xSy);
    atlas::FieldSet Ax = copyOf(x); diffusion.multiplySqrtAD(Ax, hzOnly);

    atlas::FieldSet Mx = copyOf(x); diffusion.multiply(Mx, hzOnly);
    atlas::FieldSet My = copyOf(y); diffusion.multiply(My, hzOnly);
    const double xMy = globalInner(x, My, c.fs);
    const double smootherErr = std::abs(xMy - globalInner(Mx, y, c.fs)) / std::abs(xMy);

    atlas::FieldSet Cx = copyOf(x); diffusion.multiply(Cx, hzOnly, true);
    atlas::FieldSet Cy = copyOf(y); diffusion.multiply(Cy, hzOnly, true);
    const double xCy = globalInner(x, Cy, c.fs);
    const double covErr = std::abs(xCy - globalInner(Cx, y, c.fs)) / std::abs(xCy);

    atlas::FieldSet pair = copyOf(x);
    diffusion.multiplySqrtAD(pair, hzOnly);
    diffusion.multiplySqrt(pair, hzOnly);
    atlas::FieldSet conj = copyOf(x);
    {
      auto v = atlas::array::make_view<double, 2>(conj.field(0));
      for (atlas::idx_t i = 0; i < v.shape(0); ++i)
        for (int k = 0; k < nLevels; ++k) v(i, k) *= std::sqrt(inv(i));
      conj.field(0).set_dirty();
    }
    diffusion.multiply(conj, hzOnly);
    {
      auto v = atlas::array::make_view<double, 2>(conj.field(0));
      for (atlas::idx_t i = 0; i < v.shape(0); ++i)
        for (int k = 0; k < nLevels; ++k) v(i, k) *= inv(i) > 0.0 ? 1.0 / std::sqrt(inv(i)) : 0.0;
    }
    const double conjErr = globalRelDiff(pair, conj, c.fs);
    const double pairErr = globalRelDiff(pair, Cx, c.fs);

    oops::Log::info() << "[" << c.name << "] sqrt sym err=" << symErr << "  smoother sym err="
                      << smootherErr << "  covariance sym err=" << covErr << "  pair vs W^1/2 M"
                      << " W^-1/2=" << conjErr << "  pair vs symmetric=" << pairErr << std::endl;
    EXPECT(symErr < 1e-12);
    EXPECT_EQUAL(globalRelDiff(Sx, Ax, c.fs), 0.0);
    // control: the smoother is not symmetric where cell areas vary
    EXPECT(smootherErr > 1e3 * symErr);
    EXPECT(covErr < 1e-12);
    EXPECT(conjErr < 1e-12);
    EXPECT(pairErr < 1e-12);
  }
}

// Horizontal: the smoother conserves the area-weighted integral of each level and keeps
// constants.
void varyingAreaConservation(const Schemes & schemes) {
  VaryingAreaGeoms g = makeVaryingAreaGeoms();
  for (const VaryingAreaCase & c : g.cases) {
    oops::Diffusion diffusion(*c.geom);
    setSchemes(diffusion, hzScales(c.fs, c.L), schemes);
    const atlas::FieldSet x = testField(c.fs, 1.1);
    atlas::FieldSet Mx = copyOf(x); diffusion.multiply(Mx, hzOnly);
    for (int k = 0; k < nLevels; ++k) {
      const double before = areaIntegral(x, diffusion, c.fs, k);
      const double after = areaIntegral(Mx, diffusion, c.fs, k);
      oops::Log::info() << "[" << c.name << "] level " << k << " area integral "
                        << before << " -> " << after << std::endl;
      EXPECT(std::abs(after - before) < 1e-12 * std::abs(before) + 1e-12);
    }
    atlas::FieldSet one =
        asFieldSet(makeField(c.fs, "x", nLevels, [](atlas::idx_t, int) { return 1.0; }));
    atlas::FieldSet Mone = copyOf(one); diffusion.multiply(Mone, hzOnly);
    EXPECT(globalRelDiff(one, Mone, c.fs) < 1e-13);
  }
}

// Split3D, scales by level and node (the directions do not commute): SqrtAD is the adjoint of
// Sqrt, and SqrtAD then Sqrt is multiply(symmetric).
void split3DAdjoint(const Schemes & schemes) {
  VaryingAreaGeoms g = makeVaryingAreaGeoms();
  for (const VaryingAreaCase & c : g.cases) {
    oops::Diffusion diffusion(*c.geom);
    setSchemes(diffusion, split3DScales(c), schemes);
    const atlas::FieldSet x = testField(c.fs, 0.4);
    const atlas::FieldSet y = testField(c.fs, -1.2);
    atlas::FieldSet TLy = copyOf(y); diffusion.multiplySqrt(TLy);
    atlas::FieldSet ADx = copyOf(x); diffusion.multiplySqrtAD(ADx);
    atlas::FieldSet TLx = copyOf(x); diffusion.multiplySqrt(TLx);
    const double lhs = globalInner(x, TLy, c.fs);
    const double err = std::abs(lhs - globalInner(ADx, y, c.fs)) / std::abs(lhs);
    const double nonCommute = globalRelDiff(TLx, ADx, c.fs);
    atlas::FieldSet pair = copyOf(x);
    diffusion.multiplySqrtAD(pair);
    diffusion.multiplySqrt(pair);
    atlas::FieldSet sym = copyOf(x);
    diffusion.multiply(sym, Mode::Split3D, true);
    const double symErr = globalRelDiff(pair, sym, c.fs);
    oops::Log::info() << "[" << c.name << "] adjoint err=" << err << "  |Sqrt x - SqrtAD x|/|.|="
                      << nonCommute << "  pair vs symmetric=" << symErr << std::endl;
    EXPECT(err < 1e-12);
    // control: Sqrt is not self-adjoint in Split3D
    EXPECT(nonCommute > 1e-6);
    EXPECT(symErr < 1e-12);
  }
}

// Split3D smoother, scales by level and node: conserves the total area-weighted integral and
// keeps constants.
void split3DSmoother(const Schemes & schemes) {
  VaryingAreaGeoms g = makeVaryingAreaGeoms();
  for (const VaryingAreaCase & c : g.cases) {
    oops::Diffusion diffusion(*c.geom);
    setSchemes(diffusion, split3DScales(c), schemes);
    const atlas::FieldSet x = testField(c.fs, 0.8);
    atlas::FieldSet Mx = copyOf(x); diffusion.multiply(Mx);
    const double before = areaIntegral(x, diffusion, c.fs, -1);
    const double after = areaIntegral(Mx, diffusion, c.fs, -1);
    atlas::FieldSet one =
        asFieldSet(makeField(c.fs, "x", nLevels, [](atlas::idx_t, int) { return 1.0; }));
    atlas::FieldSet Mone = copyOf(one); diffusion.multiply(Mone);
    const double constErr = globalRelDiff(one, Mone, c.fs);
    oops::Log::info() << "[" << c.name << "] Split3D area integral " << before << " -> " << after
                      << "  constant err=" << constErr << std::endl;
    EXPECT(std::abs(after - before) < 1e-12 * std::abs(before) + 1e-12);
    EXPECT(constErr < 1e-12);
  }
}

// A Diffusion given Diffusion::calculateDerivedGeom of its geometry, shared with another,
// applies bitwise as one that computes its own.
void sharedDerivedGeom(const Schemes & schemes) {
  VaryingAreaGeoms g = makeVaryingAreaGeoms();
  for (const VaryingAreaCase & c : g.cases) {
    const auto derived = oops::Diffusion::calculateDerivedGeom(*c.geom);
    oops::Diffusion own(*c.geom);
    oops::Diffusion shared(*c.geom, derived);
    oops::Diffusion other(*c.geom, derived);
    const atlas::FieldSet params = split3DScales(c);
    setSchemes(own, params, schemes);
    setSchemes(shared, params, schemes);
    other.setParameters(hzScales(c.fs, 2.0 * c.L));
    const atlas::FieldSet x = testField(c.fs, 0.5);
    for (bool symmetric : {false, true}) {
      atlas::FieldSet a = copyOf(x);
      atlas::FieldSet b = copyOf(x);
      own.multiply(a, Mode::Split3D, symmetric);
      shared.multiply(b, Mode::Split3D, symmetric);
      EXPECT_EQUAL(globalRelDiff(a, b, c.fs), 0.0);
    }
    const auto invOwn = atlas::array::make_view<double, 1>(own.inverseArea());
    const auto invShared = atlas::array::make_view<double, 1>(shared.inverseArea());
    int differ = 0;
    for (atlas::idx_t i = 0; i < invOwn.shape(0); ++i) differ += invOwn(i) != invShared(i);
    EXPECT_EQUAL(differ, 0);
  }
}

// -----------------------------------------------------------------------------
// Batching
// -----------------------------------------------------------------------------

// With one level of horizontal scales the fields of a FieldSet are applied together, packed as
// the levels of one field; with per-level scales one at a time. Either way each field comes out
// as if applied alone, in every operation, including fields of different level counts: bitwise
// with strict floating point, to rounding where the compiler vectorizes by level count.
void batching(const Schemes & schemes) {
  VaryingAreaGeoms g = makeVaryingAreaGeoms();
  using Apply = std::function<void(const oops::Diffusion &, atlas::FieldSet &)>;
  const std::vector<Apply> ops = {
      [](const oops::Diffusion & d, atlas::FieldSet & f) {d.multiply(f);},
      [](const oops::Diffusion & d, atlas::FieldSet & f) {d.multiply(f, hzOnly, true);},
      [](const oops::Diffusion & d, atlas::FieldSet & f) {d.multiplySqrt(f);},
      [](const oops::Diffusion & d, atlas::FieldSet & f) {d.multiplySqrtAD(f);}};
  for (const VaryingAreaCase & c : g.cases) {
    for (const int hzLevels : {1, nLevels}) {
      oops::Diffusion diffusion(*c.geom);
      atlas::FieldSet params = asFieldSet(makeField(c.fs, "hzScales", hzLevels,
          [&](atlas::idx_t i, int k) { return c.L * (1.0 + 0.2 * k + 0.1 * (i % 3)); }));
      params.add(makeField(c.fs, "vtScales", nLevels, [](atlas::idx_t, int) { return 1.5; }));
      setSchemes(diffusion, params, schemes);
      // a second field with one level only where the scales allow it
      const int nlev2 = hzLevels == 1 ? 1 : nLevels;
      atlas::FieldSet both = testField(c.fs, 0.3);
      both.add(makeField(c.fs, "y", nlev2, [](atlas::idx_t i, int k) {
          return std::cos(0.21 * i + k); }));
      if (hzLevels == 1) {
        // enough one-level fields to fill more than one batch
        for (int f = 0; f < 14; f++) {
          both.add(makeField(c.fs, "z" + std::to_string(f), 1, [f](atlas::idx_t i, int) {
              return std::sin(0.13 * i + f); }));
        }
      }
      auto check = [&](const Apply & op, const atlas::FieldSet & fields) {
        atlas::FieldSet together = copyOf(fields);
        op(diffusion, together);
        for (int f = 0; f < fields.size(); f++) {
          atlas::FieldSet alone = asFieldSet(copyOf(fields).field(f));
          op(diffusion, alone);
          EXPECT(globalRelDiff(alone, asFieldSet(together.field(f)), c.fs) < 1e-12);
        }
      };
      for (const Apply & op : ops) check(op, both);
      if (hzLevels == 1) {
        // a field too deep to batch, horizontal only (the vertical scales have nLevels levels)
        atlas::FieldSet withDeep = copyOf(both);
        withDeep.add(makeField(c.fs, "deep", 16, [](atlas::idx_t i, int k) {
            return std::cos(0.17 * i - k); }));
        check(ops[1], withDeep);
      }
    }
  }
}

// -----------------------------------------------------------------------------
// Helpers
// -----------------------------------------------------------------------------

// hzScales by level and vtScales by node, so that the directions do not commute.
atlas::FieldSet split3DScales(const VaryingAreaCase & c) {
  atlas::FieldSet params = hzScales(c.fs, c.L);
  params.add(makeField(c.fs, "vtScales", nLevels,
    [](atlas::idx_t i, int) { return 1.0 + 0.5 * ((i % 5) / 4.0); }));
  return params;
}

// Owned-node sum over all ranks of area_i x_ik, at level k or (k < 0) over all levels.
double areaIntegral(const atlas::FieldSet & f, const oops::Diffusion & d,
                    const atlas::FunctionSpace & fs, int k) {
  const auto v = atlas::array::make_view<double, 2>(f.field(0));
  const auto inv = atlas::array::make_view<double, 1>(d.inverseArea());
  const auto ghost = atlas::array::make_view<int, 1>(fs.ghost());
  double s = 0.0;
  for (atlas::idx_t i = 0; i < v.shape(0); ++i) {
    if (ghost(i) || inv(i) == 0.0) continue;
    for (int l = 0; l < v.shape(1); ++l) {
      if (k < 0 || l == k) s += v(i, l) / inv(i);
    }
  }
  oops::mpi::world().allReduceInPlace(s, eckit::mpi::Operation::SUM);
  return s;
}

}  // namespace

}  // namespace test

int main(int argc, char **argv) {
  eckit::Main::initialise(argc, argv);
  return eckit::testing::run_tests(argc, argv);
}
