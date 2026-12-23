/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

// What only the explicit schemes of oops::Diffusion promise: the Gaussian kernel shape, no new
// extrema, and the iteration limit. Properties shared by every scheme are in diffusion.cc.

#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "atlas/array.h"
#include "atlas/field.h"
#include "atlas/functionspace.h"
#include "eckit/exception/Exceptions.h"
#include "eckit/runtime/Main.h"
#include "eckit/testing/Test.h"

#include "oops/base/GeometryData.h"
#include "oops/generic/Diffusion.h"
#include "oops/mpi/mpi.h"
#include "oops/util/Logger.h"
#include "test/generic/DiffusionTestHelpers.h"

namespace test {

// Serial hex lattice (MeshRef indices are the operator's), L = 4 mean edges: the response peaks
// at the dirac, is non-negative, and is within 0.03 (discretization error at L/h = 4) of the
// Gaussian exp(-r^2 / 2L^2) at the interior node nearest r = L.
CASE("explicit horizontal: dirac kernel is stable and matches the Gaussian at a resolved scale") {
  std::unique_ptr<UnstructuredGeom> g =
      makeUnstructuredGeom(hexLattice(21, 21, 2.0, -20.0, -20.0), oops::mpi::myself());
  MeshRef ref = analyzeMesh(g->mesh);
  const atlas::FunctionSpace fs = g->functionSpace;
  const int n = static_cast<int>(ref.dualArea.size());
  auto interior = [&](int i) { return ref.edges[i] == ref.cells[i] && ref.cells[i] == 6; };
  auto dist = [&](int a, int b) {
    const double dx = ref.x[a]-ref.x[b], dy = ref.y[a]-ref.y[b], dz = ref.z[a]-ref.z[b];
    return std::sqrt(dx*dx + dy*dy + dz*dz);
  };

  // mean interior edge length -> a well-resolved (4-edge) length scale
  const auto & e2n = g->mesh.edges().node_connectivity();
  double esum = 0.0; int ecnt = 0;
  for (atlas::idx_t e = 0; e < g->mesh.edges().size(); ++e) {
    const int a = e2n(e, 0), b = e2n(e, 1);
    if (ref.cells[a] == 6 && ref.cells[b] == 6) { esum += dist(a, b); ++ecnt; }
  }
  const double L = 4.0 * esum / ecnt;

  // dirac at the interior node nearest the patch centre
  const auto lonlat = atlas::array::make_view<double, 2>(g->mesh.nodes().lonlat());
  int p = -1; double best = 1e30;
  for (int i = 0; i < n; ++i) {
    if (!interior(i)) continue;
    const double d = lonlat(i, 0)*lonlat(i, 0) + lonlat(i, 1)*lonlat(i, 1);
    if (d < best) { best = d; p = i; }
  }
  EXPECT(p >= 0);

  oops::Diffusion diffusion(*g->geom);
  atlas::Field hz = fs.createField<double>(atlas::option::name("hzScales")
                                           | atlas::option::levels(1));
  atlas::array::make_view<double, 2>(hz).assign(L);
  atlas::FieldSet scales; scales.add(hz);
  diffusion.setParameters(scales);

  atlas::Field fld = fs.createField<double>(atlas::option::name("f") | atlas::option::levels(1));
  auto v = atlas::array::make_view<double, 2>(fld);
  v.assign(0.0); v(p, 0) = 1.0;
  atlas::FieldSet x; x.add(fld);
  diffusion.multiply(x, hzOnly);
  const auto vv = atlas::array::make_view<double, 2>(x.field("f"));

  const double peak = vv(p, 0);
  EXPECT(peak > 0.0);
  double maxVal = peak, minVal = peak; int q = -1; double qErr = 1e30;
  for (int i = 0; i < n; ++i) {
    if (!interior(i)) continue;
    maxVal = std::max(maxVal, vv(i, 0));
    minVal = std::min(minVal, vv(i, 0));
    const double e = std::abs(dist(p, i) - L);
    if (i != p && e < qErr) { qErr = e; q = i; }
  }
  EXPECT_EQUAL(maxVal, peak);       // peak stays at the dirac
  EXPECT(minVal >= 0.0);            // non-negative weights, so no ringing

  const double corr = vv(q, 0) / peak;
  const double target = std::exp(-0.5 * dist(p, q)*dist(p, q) / (L * L));
  oops::Log::info() << "[dirac] r/L=" << dist(p, q)/L << " corr=" << corr
                    << " target=" << target << std::endl;
  EXPECT(std::abs(corr - target) < 0.03);
}

// Grid-scale noise on partitioned meshes stays within its input range on every level: the
// explicit weights are non-negative (a discrete maximum principle).
CASE("explicit horizontal: smoothing creates no new extrema on hex, irregular, Gaussian meshes") {
  std::unique_ptr<UnstructuredGeom> hex = makeHexGeom(21, 21, 2.0, -20.0, -20.0);
  VaryingAreaGeoms g = makeVaryingAreaGeoms();
  g.cases.push_back({"hex", hex->functionSpace, hex->geom.get(), 400.0e3});
  for (const VaryingAreaCase & c : g.cases) {
    oops::Diffusion diffusion(*c.geom);
    diffusion.setParameters(hzScales(c.fs, c.L));
    const auto ghost = atlas::array::make_view<int, 1>(c.fs.ghost());
    const auto lonlat = atlas::array::make_view<double, 2>(c.fs.lonlat());

    // grid-scale noise, defined from position so ghosts match their owners
    const atlas::FieldSet x = asFieldSet(makeField(c.fs, "x", nLevels, [&](atlas::idx_t i, int k) {
      return std::sin(97.0 * lonlat(i, 0) + 89.0 * lonlat(i, 1) + k); }));
    atlas::FieldSet Mx = copyOf(x);
    diffusion.multiply(Mx, hzOnly);

    const auto vx = atlas::array::make_view<double, 2>(x.field(0));
    const auto vm = atlas::array::make_view<double, 2>(Mx.field(0));
    double over = 0.0;
    for (int k = 0; k < nLevels; ++k) {
      double xmin = 1e300, xmax = -1e300, mmin = 1e300, mmax = -1e300;
      for (atlas::idx_t i = 0; i < vx.shape(0); ++i) {
        if (ghost(i)) continue;
        xmin = std::min(xmin, vx(i, k)); xmax = std::max(xmax, vx(i, k));
        mmin = std::min(mmin, vm(i, k)); mmax = std::max(mmax, vm(i, k));
      }
      oops::mpi::world().allReduceInPlace(xmin, eckit::mpi::Operation::MIN);
      oops::mpi::world().allReduceInPlace(mmin, eckit::mpi::Operation::MIN);
      oops::mpi::world().allReduceInPlace(xmax, eckit::mpi::Operation::MAX);
      oops::mpi::world().allReduceInPlace(mmax, eckit::mpi::Operation::MAX);
      over = std::max({over, mmax - xmax, xmin - mmin});
    }
    oops::Log::info() << "[" << c.name << "] overshoot beyond input range=" << over << std::endl;
    EXPECT(over < 1e-12);
  }
}

CASE("explicit horizontal: over 1000 iterations is refused, in either direction") {
  // Past 1000 iterations setParameters throws a UserError naming the direction. L = 1e10 m
  // (h ~ 1e6 m) or 1e4 levels needs about 1e8 iterations; the other direction gets an ordinary
  // scale.
  std::unique_ptr<TinyGeom> tg = makeTinyGeom();
  const atlas::FunctionSpace & fs = tg->functionSpace;
  const int nz = 5;
  auto uniform = [&](const std::string & name, const double value) {
    return makeField(fs, name, nz, [=](atlas::idx_t, int) { return value; }); };
  for (const std::string direction : {"horizontal", "vertical"}) {
    oops::Diffusion d(*tg->geom);
    atlas::FieldSet params;
    params.add(uniform("hzScales", direction == "horizontal" ? 1.0e10 : 1.0e5));
    params.add(uniform("vtScales", direction == "vertical" ? 1.0e4 : 1.0));
    std::string what;
    try { d.setParameters(params); } catch (const eckit::UserError & e) { what = e.what(); }
    oops::Log::info() << "[iteration limit] " << what << std::endl;
    EXPECT(what.find("explicit " + direction) != std::string::npos);
    EXPECT(what.find("max iterations (1000)") != std::string::npos);
  }
}

}  // namespace test

int main(int argc, char **argv) {
  eckit::Main::initialise(argc, argv);
  return eckit::testing::run_tests(argc, argv);
}
