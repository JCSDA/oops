/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

// oops::NormalizedDiffusion: unit variance, calibration (randomization, vertical), set, read
// and write of the factors, and filter. oops::Diffusion itself is tested
// in diffusion.cc, diffusionExplicit.cc and diffusionImplicit.cc.

#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "atlas/array.h"
#include "atlas/field.h"
#include "atlas/functionspace.h"
#include "atlas/util/Earth.h"
#include "eckit/config/LocalConfiguration.h"
#include "eckit/exception/Exceptions.h"
#include "eckit/runtime/Main.h"
#include "eckit/testing/Test.h"

#include "oops/base/GeometryData.h"
#include "oops/generic/Diffusion.h"
#include "oops/generic/NormalizedDiffusion.h"
#include "oops/mpi/mpi.h"
#include "oops/util/Logger.h"
#include "test/generic/DiffusionTestHelpers.h"

namespace test {

namespace {

// A hex lattice of 0.5 degree spacing (about 55 km), 16 x 16 nodes split over all ranks.
const double spacing = 0.5;
const double h = atlas::util::Earth::radius() * spacing * M_PI / 180.0;
const int nz = 5;

// Function definitions are below the cases.
std::unique_ptr<UnstructuredGeom> lattice();
atlas::FieldSet scales(const atlas::FunctionSpace & fs);
atlas::FieldSet vtScales(const atlas::FunctionSpace & fs);
eckit::LocalConfiguration conf();
eckit::LocalConfiguration randomization(int iterations);
atlas::FieldSet field(const atlas::FunctionSpace & fs, int levels, double phase);
std::vector<double> levelDiagonal(const oops::NormalizedDiffusion & c,
                                  const atlas::FunctionSpace & fs, int levels, int stride);
atlas::gidx_t maxGlobalIndex(const atlas::FunctionSpace & fs);
double maxDev(const std::vector<double> & diag);
double meanDev(const std::vector<double> & diag);

}  // namespace

CASE("normalized diffusion: the vertical correlation has unit variance exactly") {
  std::unique_ptr<UnstructuredGeom> g = lattice();
  const atlas::FunctionSpace & fs = g->functionSpace;
  oops::NormalizedDiffusion c(*g->geom, vtScales(fs), conf());
  // vertical only: no method or iterations needed, one factor
  c.calibrate(eckit::LocalConfiguration());
  EXPECT_EQUAL(c.normalization().size(), 1);
  double maxErr = 0.0;
  for (int k = 0; k < nz; ++k) {
    // the indicator of level k: columns are independent, so level k holds C_kk
    atlas::FieldSet e = asFieldSet(makeField(fs, "e", nz, [&](atlas::idx_t, int l) {
      return l == k ? 1.0 : 0.0; }));
    c.multiply(e, vtOnly);
    const auto v = atlas::array::make_view<double, 2>(e.field(0));
    for (atlas::idx_t i = 0; i < fs.size(); ++i) maxErr = std::max(maxErr, std::abs(v(i, k) - 1.0));
  }
  oops::Log::info() << "[normalized vt] max |diag - 1| " << maxErr << std::endl;
  EXPECT(maxErr < 1e-12);
}

CASE("normalized diffusion: horizontal randomization gives unit variance to its sampling error") {
  // 2000 samples: the variance has a relative error of about sqrt(2 / 2000) = 3%; every point
  // within 5 standard deviations, and no bias. Two levels of scales, whose longer scales on the
  // upper level leave fewer independent estimates for the mean.
  std::unique_ptr<UnstructuredGeom> g = lattice();
  const atlas::FunctionSpace & fs = g->functionSpace;
  oops::NormalizedDiffusion c(*g->geom, hzScales(fs, 2.5 * h, 2), conf());
  c.calibrate(randomization(2000));
  const std::vector<double> diag = levelDiagonal(c, fs, 2, 2);
  oops::Log::info() << "[normalized hz] max |diag - 1| " << maxDev(diag) << ", mean "
                    << meanDev(diag) << std::endl;
  EXPECT(maxDev(diag) < 0.16);
  EXPECT(std::abs(meanDev(diag)) < 0.02);
}

CASE("normalized diffusion: Split3D has unit variance where the directions commute") {
  // 2D hz scales and column-homogeneous vt scales: the Split3D variance at each node and level
  // is the horizontal one at the node, to roundoff, since the vertical one is 1 exactly.
  std::unique_ptr<UnstructuredGeom> g = lattice();
  const atlas::FunctionSpace & fs = g->functionSpace;
  const auto gidx = atlas::array::make_view<atlas::gidx_t, 1>(fs.global_index());
  const auto ghost = atlas::array::make_view<int, 1>(fs.ghost());
  oops::NormalizedDiffusion c(*g->geom, scales(fs), conf());
  c.calibrate(randomization(50));
  const atlas::gidx_t nGlobal = maxGlobalIndex(fs);
  const int stride = 17;
  double err = 0.0;
  for (atlas::gidx_t g0 = 1; g0 <= nGlobal; g0 += stride) {
    atlas::FieldSet hz = asFieldSet(makeField(fs, "e", 1, [&](atlas::idx_t i, int) {
      return gidx(i) == g0 ? 1.0 : 0.0; }));
    c.multiply(hz, hzOnly);
    const auto vh = atlas::array::make_view<double, 2>(hz.field(0));
    for (int k = 0; k < nz; ++k) {
      atlas::FieldSet e = asFieldSet(makeField(fs, "e", nz, [&](atlas::idx_t i, int l) {
        return gidx(i) == g0 && l == k ? 1.0 : 0.0; }));
      c.multiply(e);
      const auto v = atlas::array::make_view<double, 2>(e.field(0));
      for (atlas::idx_t i = 0; i < fs.size(); ++i) {
        if (!ghost(i) && gidx(i) == g0) err = std::max(err, std::abs(v(i, k) - vh(i, 0)));
      }
    }
  }
  oops::mpi::world().allReduceInPlace(err, eckit::mpi::Operation::MAX);
  oops::Log::info() << "[normalized Split3D] max |diag - hz diag| " << err << std::endl;
  EXPECT(err < 1e-10);
}

CASE("normalized diffusion: multiply is multiplySqrt of multiplySqrtAD, and they are adjoints") {
  // In every mode: multiply equals multiplySqrt(multiplySqrtAD) to roundoff, and the adjoint
  // test holds.
  std::unique_ptr<UnstructuredGeom> g = lattice();
  const atlas::FunctionSpace & fs = g->functionSpace;
  oops::NormalizedDiffusion c(*g->geom, scales(g->functionSpace), conf());
  c.calibrate(randomization(50));
  for (oops::Diffusion::Mode mode : {oops::Diffusion::Mode::Split3D, hzOnly, vtOnly}) {
    const atlas::FieldSet x = field(fs, nz, 0.3);
    const atlas::FieldSet y = field(fs, nz, -1.1);
    atlas::FieldSet Cx = copyOf(x);
    c.multiply(Cx, mode);
    atlas::FieldSet SSx = copyOf(x);
    c.multiplySqrtAD(SSx, mode);
    c.multiplySqrt(SSx, mode);
    atlas::FieldSet Sx = copyOf(x);
    c.multiplySqrt(Sx, mode);
    atlas::FieldSet Ay = copyOf(y);
    c.multiplySqrtAD(Ay, mode);
    const double a = globalInner(Sx, y, fs), b = globalInner(x, Ay, fs);
    oops::Log::info() << "[normalized adjoint] mode " << static_cast<int>(mode)
                      << "  sqrt pair err=" << globalRelDiff(Cx, SSx, fs)
                      << "  adjoint err=" << std::abs(a - b) / std::abs(a) << std::endl;
    EXPECT(globalRelDiff(Cx, SSx, fs) < 1e-14);
    EXPECT(std::abs(a - b) < 1e-12 * std::abs(a));
  }
}

CASE("normalized diffusion: filter is the diffusion smoother, keeping constants") {
  std::unique_ptr<UnstructuredGeom> g = lattice();
  const atlas::FunctionSpace & fs = g->functionSpace;
  oops::NormalizedDiffusion c(*g->geom, scales(fs), conf());
  c.calibrate(randomization(50));
  oops::Diffusion d(*g->geom);
  d.setParameters(scales(fs), conf());
  const atlas::FieldSet one = asFieldSet(makeField(fs, "x", nz, [](atlas::idx_t, int) {
    return 1.0; }));
  for (oops::Diffusion::Mode mode : {oops::Diffusion::Mode::Split3D, hzOnly, vtOnly}) {
    atlas::FieldSet a = field(fs, nz, 0.6), b = field(fs, nz, 0.6);
    c.filter(a, mode);
    d.multiply(b, mode);
    // Diffusion::multiply(symmetric = false) with the same configuration, bitwise
    EXPECT_EQUAL(globalRelDiff(a, b, fs), 0.0);
    atlas::FieldSet f1 = copyOf(one);
    c.filter(f1, mode);
    EXPECT(globalRelDiff(one, f1, fs) < 1e-12);
  }
}

CASE("normalized diffusion: set and read factors act as calibrated ones") {
  // setNormalization ignores fields other than the factors; read gives back what write wrote.
  std::unique_ptr<UnstructuredGeom> g = lattice();
  const atlas::FunctionSpace & fs = g->functionSpace;
  oops::NormalizedDiffusion c(*g->geom, scales(fs), conf());
  c.calibrate(randomization(50));
  EXPECT(c.normalization().has("hzNorm") && c.normalization().has("vtNorm"));
  atlas::FieldSet norm = copyOf(c.normalization());
  norm.add(makeField(fs, "hzScales", 1, [](atlas::idx_t, int) { return -1.0; }));
  oops::NormalizedDiffusion set(*g->geom, scales(fs), conf());
  set.setNormalization(norm);
  EXPECT_EQUAL(set.normalization().size(), 2);

  eckit::LocalConfiguration file;
  file.set("filepath", "normalized_diffusion_io");
  file.set("one file per task", true);
  c.write(file);
  eckit::LocalConfiguration files;
  file.set("levels", 1);
  files.set("horizontal", file);
  file.set("levels", nz);
  files.set("vertical", file);
  std::unique_ptr<oops::NormalizedDiffusion> read = oops::NormalizedDiffusion::read(*g->geom,
      files, conf());
  EXPECT(read->scales().has("hzScales") && read->scales().has("vtScales"));

  atlas::FieldSet a = field(fs, nz, 0.4), b = field(fs, nz, 0.4), r = field(fs, nz, 0.4);
  c.multiply(a);
  set.multiply(b);
  read->multiply(r);
  EXPECT_EQUAL(globalRelDiff(a, b, fs), 0.0);
  EXPECT_EQUAL(globalRelDiff(a, r, fs), 0.0);
}

CASE("normalized diffusion: a shared derived geometry gives the same operator") {
  std::unique_ptr<UnstructuredGeom> g = lattice();
  const atlas::FunctionSpace & fs = g->functionSpace;
  oops::NormalizedDiffusion own(*g->geom, scales(fs), conf());
  oops::NormalizedDiffusion shared(*g->geom, scales(fs), conf(),
                                   oops::Diffusion::calculateDerivedGeom(*g->geom));
  own.calibrate(randomization(50));
  shared.setNormalization(own.normalization());
  atlas::FieldSet a = field(fs, nz, 0.8), b = field(fs, nz, 0.8);
  own.multiply(a);
  shared.multiply(b);
  EXPECT_EQUAL(globalRelDiff(a, b, fs), 0.0);
}

CASE("normalized diffusion: invalid calibration settings are refused") {
  std::unique_ptr<UnstructuredGeom> g = lattice();
  const atlas::FunctionSpace & fs = g->functionSpace;
  oops::NormalizedDiffusion c(*g->geom, scales(fs), conf());
  // fewer than 2 samples
  EXPECT_THROWS_AS(c.calibrate(randomization(1)), eckit::BadParameter);
  // an unknown method, an unknown key, and randomization without iterations
  eckit::LocalConfiguration bad = randomization(10);
  bad.set("method", "unknown");
  EXPECT_THROWS_AS(c.calibrate(bad), eckit::BadParameter);
  bad = randomization(10);
  bad.set("samples", 10);
  EXPECT_THROWS_AS(c.calibrate(bad), eckit::BadParameter);
  EXPECT_THROWS_AS(c.calibrate(eckit::LocalConfiguration()), eckit::BadParameter);
}

namespace {

std::unique_ptr<UnstructuredGeom> lattice() { return makeHexGeom(16, 16, spacing, 0.0, -4.0); }

// hz scales of 2.5 h (2D) and vt scales of 1.5 levels.
atlas::FieldSet scales(const atlas::FunctionSpace & fs) {
  atlas::FieldSet s = hzScales(fs, 2.5 * h, 1);
  s.add(makeField(fs, "vtScales", nz, [](atlas::idx_t, int) { return 1.5; }));
  return s;
}

// The diffusion configuration: hz explicit, vt implicit.
eckit::LocalConfiguration conf() {
  eckit::LocalConfiguration c;
  c.set("vertical.method", "implicit");
  return c;
}

// max |d - 1| over all ranks
double maxDev(const std::vector<double> & diag) {
  double m = 0.0;
  for (const double d : diag) m = std::max(m, std::abs(d - 1.0));
  oops::mpi::world().allReduceInPlace(m, eckit::mpi::Operation::MAX);
  return m;
}

// mean of d - 1 over all ranks
double meanDev(const std::vector<double> & diag) {
  double s[2] = {0.0, static_cast<double>(diag.size())};
  for (const double d : diag) s[0] += d - 1.0;
  oops::mpi::world().allReduceInPlace(s, s + 2, eckit::mpi::Operation::SUM);
  return s[0] / s[1];
}

// Field "x" defined from global index, so it does not depend on the partition.
atlas::FieldSet field(const atlas::FunctionSpace & fs, int levels, double phase) {
  const auto gidx = atlas::array::make_view<atlas::gidx_t, 1>(fs.global_index());
  return asFieldSet(makeField(fs, "x", levels, [&](atlas::idx_t i, int k) {
    return std::sin(0.37 * gidx(i) + phase) + 0.5 * std::cos(1.3 * k - 0.11 * gidx(i)); }));
}

// Largest global index on any rank (global indices run from 1).
atlas::gidx_t maxGlobalIndex(const atlas::FunctionSpace & fs) {
  const auto gidx = atlas::array::make_view<atlas::gidx_t, 1>(fs.global_index());
  atlas::gidx_t n = 0;
  for (atlas::idx_t i = 0; i < fs.size(); ++i) n = std::max(n, gidx(i));
  oops::mpi::world().allReduceInPlace(n, eckit::mpi::Operation::MAX);
  return n;
}

// diag of the horizontal correlation with `levels`-level scales, on every level at the owned
// nodes of global index 1, 1 + stride, ..., one dirac on all levels per apply.
std::vector<double> levelDiagonal(const oops::NormalizedDiffusion & c,
                                  const atlas::FunctionSpace & fs, int levels, int stride) {
  const auto gidx = atlas::array::make_view<atlas::gidx_t, 1>(fs.global_index());
  const auto ghost = atlas::array::make_view<int, 1>(fs.ghost());
  const atlas::gidx_t nGlobal = maxGlobalIndex(fs);
  std::vector<double> diag;
  for (atlas::gidx_t g0 = 1; g0 <= nGlobal; g0 += stride) {
    atlas::FieldSet e = asFieldSet(makeField(fs, "e", levels, [&](atlas::idx_t i, int) {
      return gidx(i) == g0 ? 1.0 : 0.0; }));
    c.multiply(e, hzOnly);
    const auto v = atlas::array::make_view<double, 2>(e.field(0));
    for (atlas::idx_t i = 0; i < fs.size(); ++i) {
      if (ghost(i) || gidx(i) != g0) continue;
      for (int k = 0; k < levels; ++k) diag.push_back(v(i, k));
    }
  }
  return diag;
}

// calibrate() configuration for randomization with `iterations` samples.
eckit::LocalConfiguration randomization(int iterations) {
  eckit::LocalConfiguration conf;
  conf.set("method", "randomization");
  conf.set("iterations", iterations);
  return conf;
}

// The vertical scales of scales(fs) alone.
atlas::FieldSet vtScales(const atlas::FunctionSpace & fs) {
  atlas::FieldSet vt;
  vt.add(scales(fs).field("vtScales"));
  return vt;
}

}  // namespace

}  // namespace test

int main(int argc, char **argv) {
  eckit::Main::initialise(argc, argv);
  return eckit::testing::run_tests(argc, argv);
}
