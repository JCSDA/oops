/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "atlas/array.h"
#include "atlas/field.h"
#include "atlas/functionspace.h"
#include "atlas/grid.h"
#include "atlas/mesh.h"
#include "atlas/mesh/actions/BuildEdges.h"
#include "atlas/mesh/actions/BuildXYZField.h"
#include "atlas/option.h"
#include "eckit/config/LocalConfiguration.h"

#include "oops/base/GeometryData.h"
#include "oops/generic/Diffusion.h"
#include "oops/mpi/mpi.h"
#include "oops/util/FieldSetHelpers.h"
#include "oops/util/FunctionSpaceHelpers.h"

// Shared geometries, field builders and reductions for the diffusion tests; no tests here.

namespace test {

// The modes most cases run in.
const oops::Diffusion::Mode hzOnly = oops::Diffusion::Mode::HorizontalOnly;
const oops::Diffusion::Mode vtOnly = oops::Diffusion::Mode::VerticalOnly;

// -----------------------------------------------------------------------------
// StructuredColumns geometry on a global grid, regular Gaussian N4 by default.
// -----------------------------------------------------------------------------
struct TinyGeom {
  atlas::Grid grid;
  atlas::grid::Partitioner partitioner;
  atlas::Mesh mesh;
  atlas::FunctionSpace functionSpace;
  atlas::FieldSet fieldset;
  std::unique_ptr<oops::GeometryData> geom;
};

inline std::unique_ptr<TinyGeom> makeTinyGeom(
    const eckit::LocalConfiguration & grid = eckit::LocalConfiguration()) {
  auto g = std::make_unique<TinyGeom>();
  eckit::LocalConfiguration config;
  eckit::LocalConfiguration gridCfg(grid);
  if (gridCfg.keys().empty()) {
    gridCfg.set("type", "regular_gaussian");
    gridCfg.set("N", 4);
  }
  config.set("grid", gridCfg);
  config.set("function space", "StructuredColumns");
  config.set("halo", 1);
  util::setupFunctionSpace(oops::mpi::world(), config,
                           g->grid, g->partitioner, g->mesh,
                           g->functionSpace, g->fieldset);
  g->geom.reset(new oops::GeometryData(g->functionSpace, g->fieldset,
                                       true, oops::mpi::world()));
  return g;
}

// -----------------------------------------------------------------------------
// Column fields, scheme configurations and column reductions
// -----------------------------------------------------------------------------

// Field "x" of nz levels: 1 at level dirac in every column, 0 elsewhere.
inline atlas::FieldSet makeDirac(const atlas::FunctionSpace & fs, int nz, int dirac) {
  atlas::FieldSet out;
  atlas::Field f = fs.createField<double>(atlas::option::name("x") | atlas::option::levels(nz));
  auto v = atlas::array::make_view<double, 2>(f);
  v.assign(0.0);
  for (atlas::idx_t i = 0; i < f.shape(0); ++i) v(i, dirac) = 1.0;
  out.add(f);
  return out;
}

// vtScales of nz levels, L (in levels) everywhere.
inline atlas::FieldSet makeVtScales(const atlas::FunctionSpace & fs, int nz, double L) {
  atlas::FieldSet out;
  atlas::Field f = fs.createField<double>(atlas::option::name("vtScales")
                                          | atlas::option::levels(nz));
  auto v = atlas::array::make_view<double, 2>(f);
  v.assign(L);
  out.add(f);
  return out;
}

// The horizontal and vertical sections of the setParameters configuration; empty is explicit.
struct Schemes {
  eckit::LocalConfiguration hz;
  eckit::LocalConfiguration vt;
  eckit::LocalConfiguration config() const {
    eckit::LocalConfiguration conf;
    if (!hz.keys().empty()) conf.set("horizontal", hz);
    if (!vt.keys().empty()) conf.set("vertical", vt);
    return conf;
  }
};

// setParameters with the configuration of s.
inline void setSchemes(oops::Diffusion & diffusion, const atlas::FieldSet & scales,
                       const Schemes & s) {
  diffusion.setParameters(scales, s.config());
}

// Explicit in both directions: the defaults, so no keys.
inline Schemes explicitSchemes() {return Schemes();}

// Implicit vertical with M iterations, explicit horizontal.
inline Schemes vtImplicitSchemes(int M) {
  Schemes s;
  s.vt.set("method", "implicit");
  s.vt.set("iterations", M);
  return s;
}

// Smooth field "x" of nz levels; different phases give independent test vectors.
inline atlas::FieldSet makeSinusoid(const atlas::FunctionSpace & fs, int nz, double phase) {
  atlas::FieldSet out;
  atlas::Field f = fs.createField<double>(atlas::option::name("x") | atlas::option::levels(nz));
  auto v = atlas::array::make_view<double, 2>(f);
  for (atlas::idx_t i = 0; i < f.shape(0); ++i)
    for (int k = 0; k < nz; ++k)
      v(i, k) = std::sin(0.13 * k + phase + 0.01 * i);
  out.add(f);
  return out;
}

// The column at local node 0 of the first field.
inline std::vector<double> columnZero(const atlas::FieldSet & fset) {
  const auto v = atlas::array::make_view<double, 2>(fset.field(0));
  std::vector<double> out(v.shape(1));
  for (int k = 0; k < v.shape(1); ++k) out[k] = v(0, k);
  return out;
}

// Index of the largest |v|.
inline int argMaxAbs(const std::vector<double> & v) {
  int best = 0;
  double bestVal = std::abs(v[0]);
  for (size_t k = 1; k < v.size(); ++k) {
    if (std::abs(v[k]) > bestVal) { bestVal = std::abs(v[k]); best = static_cast<int>(k); }
  }
  return best;
}

// Levels from peak to the first value below half the peak, on either side.
inline double halfWidth(const std::vector<double> & v, int peak) {
  const double peakVal = v[peak];
  if (peakVal <= 0.0) return 0.0;
  for (int k = 1; k < static_cast<int>(v.size()); ++k) {
    const int kUp   = std::min<int>(v.size() - 1, peak + k);
    const int kDown = std::max(0, peak - k);
    if (v[kUp] / peakVal < 0.5 || v[kDown] / peakVal < 0.5) return static_cast<double>(k);
  }
  return static_cast<double>(v.size());
}

// -----------------------------------------------------------------------------
// Unstructured (NodeColumns) geometries, and an independent median-dual
// reference for the node area Diffusion estimates when no model "area" field is
// supplied.
// -----------------------------------------------------------------------------

struct UnstructuredGeom {
  atlas::Grid grid;
  atlas::grid::Partitioner partitioner;
  atlas::Mesh mesh;
  atlas::FunctionSpace functionSpace;
  atlas::FieldSet fieldset;
  std::unique_ptr<oops::GeometryData> geom;
};

// Build a NodeColumns geometry from scattered locations (lonlat laid out
// [lon0, lat0, lon1, lat1, ...]). split=true partitions it over comm with a halo.
inline std::unique_ptr<UnstructuredGeom> makeUnstructuredGeom(const std::vector<double> & lonlat,
    const eckit::mpi::Comm & comm = oops::mpi::world(), bool split = false) {
  auto g = std::make_unique<UnstructuredGeom>();
  eckit::LocalConfiguration cfg;
  cfg.set("function space", "NodeColumns");
  cfg.set("grid.type", "unstructured");
  cfg.set("grid.xy", lonlat);
  cfg.set("partitioner", "equal_regions");
  if (split) {
    cfg.set("halo", 1);
  } else {
    cfg.set("no point on last task", true);
  }
  util::setupFunctionSpace(comm, cfg, g->grid, g->partitioner,
                           g->mesh, g->functionSpace, g->fieldset);
  g->geom.reset(new oops::GeometryData(g->functionSpace, g->fieldset, true, comm));
  return g;
}

// Hex-packed (triangular) lattice; interior nodes have degree 6.
inline std::vector<double> hexLattice(int nx, int ny, double d, double lon0, double lat0) {
  std::vector<double> p;
  for (int j = 0; j < ny; ++j) {
    const double lat = lat0 + j * d * std::sqrt(3.0) / 2.0;
    const double off = (j % 2) ? d / 2.0 : 0.0;
    for (int i = 0; i < nx; ++i) { p.push_back(lon0 + off + i * d); p.push_back(lat); }
  }
  return p;
}

// A hex lattice split over all ranks with a halo.
inline std::unique_ptr<UnstructuredGeom> makeHexGeom(int nx, int ny, double d, double lon0,
                                                     double lat0) {
  return makeUnstructuredGeom(hexLattice(nx, ny, d, lon0, lat0), oops::mpi::world(), true);
}

// A central hub ringed to degree 8 plus concentric rings, giving the spread of
// node degrees an irregular correlated-R obs network produces.
inline std::vector<double> irregularHub() {
  std::vector<double> p;
  auto add = [&](double lon, double lat) { p.push_back(lon); p.push_back(lat); };
  auto ring = [&](int n, double r, double phase) {
    for (int k = 0; k < n; ++k) {
      const double a = 2.0 * M_PI * (k + phase) / n;
      add(r * std::cos(a), r * std::sin(a));
    }
  };
  add(0.0, 0.0);
  ring(8, 2.0, 0.00); ring(14, 4.2, 0.30); ring(20, 7.0, 0.15);
  return p;
}

// Independent per-node reference: the median-dual area (sum of (cell area)/(n
// vertices) over incident cells), incident-cell count, incident-edge count, and
// node xyz, all in the same 3D chordal metric the operator uses.
struct MeshRef {
  std::vector<double> dualArea;
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
  std::vector<int> cells;
  std::vector<int> edges;
};

// MeshRef of a mesh from its own cells and edges (built if missing).
inline MeshRef analyzeMesh(atlas::Mesh & mesh) {
  if (!mesh.nodes().has_field("xyz")) atlas::mesh::actions::BuildXYZField()(mesh);
  if (mesh.edges().size() == 0) atlas::mesh::actions::build_edges(mesh);

  const int n = mesh.nodes().size();
  MeshRef r;
  r.dualArea.assign(n, 0.0); r.cells.assign(n, 0); r.edges.assign(n, 0);
  r.x.resize(n); r.y.resize(n); r.z.resize(n);
  const auto xyz = atlas::array::make_view<double, 2>(mesh.nodes().field("xyz"));
  for (int i = 0; i < n; ++i) { r.x[i] = xyz(i, 0); r.y[i] = xyz(i, 1); r.z[i] = xyz(i, 2); }

  const auto & c2n = mesh.cells().node_connectivity();
  for (atlas::idx_t c = 0; c < mesh.cells().size(); ++c) {
    const atlas::idx_t ncols = c2n.cols(c);
    if (ncols < 3) continue;
    const atlas::idx_t n0 = c2n(c, 0);
    double cellArea = 0.0;
    for (atlas::idx_t t = 1; t + 1 < ncols; ++t) {
      const atlas::idx_t a = c2n(c, t);
      const atlas::idx_t b = c2n(c, t + 1);
      const double ux = r.x[a]-r.x[n0];
      const double uy = r.y[a]-r.y[n0];
      const double uz = r.z[a]-r.z[n0];
      const double vx = r.x[b]-r.x[n0];
      const double vy = r.y[b]-r.y[n0];
      const double vz = r.z[b]-r.z[n0];
      const double cx = uy*vz-uz*vy;
      const double cy = uz*vx-ux*vz;
      const double cz = ux*vy-uy*vx;
      cellArea += 0.5 * std::sqrt(cx*cx + cy*cy + cz*cz);
    }
    const double share = cellArea / static_cast<double>(ncols);
    for (atlas::idx_t v = 0; v < ncols; ++v) {
      r.dualArea[c2n(c, v)] += share;
      r.cells[c2n(c, v)]++;
    }
  }

  const auto & e2n = mesh.edges().node_connectivity();
  for (atlas::idx_t e = 0; e < mesh.edges().size(); ++e) {
    r.edges[e2n(e, 0)]++;
    r.edges[e2n(e, 1)]++;
  }
  return r;
}

// The per-node area the operator actually computed (no area field supplied).
inline std::vector<double> operatorArea(oops::GeometryData & geom) {
  oops::Diffusion diffusion(geom);
  const auto v = atlas::array::make_view<double, 1>(diffusion.inverseArea());
  std::vector<double> a(v.shape(0));
  for (atlas::idx_t i = 0; i < v.shape(0); ++i) a[i] = (v(i) > 0.0) ? 1.0 / v(i) : 0.0;
  return a;
}

// -----------------------------------------------------------------------------
// Field builders and all-rank reductions
// -----------------------------------------------------------------------------

// Field `name` of nz levels with value f(node, level).
template <typename F>
atlas::Field makeField(const atlas::FunctionSpace & fs, const std::string & name, int nz, F f) {
  atlas::Field fld = fs.createField<double>(atlas::option::name(name) | atlas::option::levels(nz));
  auto v = atlas::array::make_view<double, 2>(fld);
  for (atlas::idx_t i = 0; i < fld.shape(0); ++i)
    for (int k = 0; k < nz; ++k) v(i, k) = f(i, k);
  return fld;
}

inline atlas::FieldSet asFieldSet(const atlas::Field & f) {
  atlas::FieldSet fs; fs.add(f); return fs;
}

// Deep copy: a copied atlas::FieldSet shares its fields.
inline atlas::FieldSet copyOf(const atlas::FieldSet & in) {
  atlas::FieldSet out; util::copyFieldSet(in, out); return out;
}

// Inner product over owned nodes, summed over all ranks: ghosts of the TL and AD outputs need
// not match, and including them breaks <x, Ay> = <A^T x, y>.
inline double globalInner(const atlas::FieldSet & a, const atlas::FieldSet & b,
                          const atlas::FunctionSpace & fs) {
  const auto va = atlas::array::make_view<double, 2>(a.field(0));
  const auto vb = atlas::array::make_view<double, 2>(b.field(0));
  const auto ghost = atlas::array::make_view<int, 1>(fs.ghost());
  double s = 0.0;
  for (atlas::idx_t i = 0; i < va.shape(0); ++i) {
    if (ghost(i)) continue;
    for (atlas::idx_t k = 0; k < va.shape(1); ++k) s += va(i, k) * vb(i, k);
  }
  oops::mpi::world().allReduceInPlace(s, eckit::mpi::Operation::SUM);
  return s;
}

// Max |a - b| over owned nodes on all ranks, relative to max |a|.
inline double globalRelDiff(const atlas::FieldSet & a, const atlas::FieldSet & b,
                            const atlas::FunctionSpace & fs) {
  const auto va = atlas::array::make_view<double, 2>(a.field(0));
  const auto vb = atlas::array::make_view<double, 2>(b.field(0));
  const auto ghost = atlas::array::make_view<int, 1>(fs.ghost());
  double diff = 0.0;
  double scale = 0.0;
  for (atlas::idx_t i = 0; i < va.shape(0); ++i) {
    if (ghost(i)) continue;
    for (atlas::idx_t k = 0; k < va.shape(1); ++k) {
      diff = std::max(diff, std::abs(va(i, k) - vb(i, k)));
      scale = std::max(scale, std::abs(va(i, k)));
    }
  }
  oops::mpi::world().allReduceInPlace(diff, eckit::mpi::Operation::MAX);
  oops::mpi::world().allReduceInPlace(scale, eckit::mpi::Operation::MAX);
  return scale > 0.0 ? diff / scale : diff;
}

// -----------------------------------------------------------------------------
// Partitioned geometries whose cell areas vary (W = cell areas), and their fields
// -----------------------------------------------------------------------------

// One geometry of the varying-area tests and its horizontal scale L (m).
struct VaryingAreaCase {
  std::string name;
  atlas::FunctionSpace fs;
  oops::GeometryData * geom;
  double L;
};

struct VaryingAreaGeoms {
  std::unique_ptr<UnstructuredGeom> hub;
  std::unique_ptr<TinyGeom> gauss;
  std::vector<VaryingAreaCase> cases;
};

// The irregular hub and Gaussian N4, both split over all ranks, each with L of one to two node
// spacings.
inline VaryingAreaGeoms makeVaryingAreaGeoms() {
  VaryingAreaGeoms g;
  g.hub = makeUnstructuredGeom(irregularHub(), oops::mpi::world(), true);
  g.gauss = makeTinyGeom();
  g.cases.push_back({"hub", g.hub->functionSpace, g.hub->geom.get(), 400.0e3});
  g.cases.push_back({"gauss", g.gauss->functionSpace, g.gauss->geom.get(), 3000.0e3});
  return g;
}

// Levels of testField and of the per-level hzScales.
const int nLevels = 3;

// Horizontal scales L (1 + 0.5 k) on level k: uniform L with one level.
inline atlas::FieldSet hzScales(const atlas::FunctionSpace & fs, double L, int levels = nLevels) {
  return asFieldSet(makeField(fs, "hzScales", levels,
    [&](atlas::idx_t, int k) { return L * (1.0 + 0.5 * k); }));
}

// Field "x" of nLevels levels varying by node and level; phase gives independent vectors.
inline atlas::FieldSet testField(const atlas::FunctionSpace & fs, double phase) {
  return asFieldSet(makeField(fs, "x", nLevels, [&](atlas::idx_t i, int k) {
    return std::sin(0.37 * i + phase) + 0.5 * std::cos(1.3 * k - 0.11 * i + phase); }));
}

}  // namespace test
