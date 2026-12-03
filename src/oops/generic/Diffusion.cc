/*
 * (C) Copyright 2024-2024 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */
#include <algorithm>
#include <cmath>
#include <set>
#include <utility>
#include <vector>

#include "atlas/mesh/actions/BuildCellCentres.h"
#include "atlas/mesh/actions/BuildEdges.h"
#include "atlas/mesh/actions/BuildXYZField.h"

#include "oops/base/GeometryData.h"
#include "oops/generic/Diffusion.h"
#include "oops/util/abor1_cpp.h"
#include "oops/util/Logger.h"
#include "oops/util/Timer.h"

namespace oops {

// --------------------------------------------------------------------------------------

// derived grid geometry. This struct is initialized at Diffusion constructor time,
// is independent of the desired diffusion scales, and can be copied in the
// Diffusion copy constructor. The way it is initialized depends on the type of
// atlas function space being used.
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

// Derived geometry for a NodeColumns function space, from its atlas mesh. The mesh nodes are
// the model grid points, and each mesh edge joins two of them.
//  - edgeLength: node to node distance
//  - area: the geometry's "area" field if given, otherwise the median-dual area from the mesh
//  - aspectRatio: face / edgeLength, where the face is the control-volume side crossing the
//    edge. This is the involved part, with a case for each kind of edge:
//    - interior edge: distance between the two cell centers (the circumcenter for triangles,
//      the centroid otherwise)
//    - boundary edge: the one cell mirrored across the edge, 0 if the angle opposite
//      the edge is >= 90 degrees
//    - edge with no cells: 1
//    - edge next to a triangle: capped at maxTriangleAspectRatio
//    - edgeLength < minLength: 0
std::unique_ptr<Diffusion::DerivedGeom> calculateDerivedGeom_NodeColumns(
    const atlas::functionspace::NodeColumns & fs, const oops::GeometryData & geom) {
  std::unique_ptr<Diffusion::DerivedGeom> derivedGeom = std::make_unique<Diffusion::DerivedGeom>();

  // to avoid floating point exceptions, this is the smallest grid length we'll consider
  const double minLength = 1e-6;
  // A triangle whose corner angle has sin^2 below this is treated as degenerate (collinear),
  // and its centroid is used in place of the circumcenter.
  const double minTriangleSin2 = 1e-12;
  // Cap on the aspect ratio of edges next to a triangle. Sliver triangles give very long
  // circumcenter faces, which would need many explicit iterations. Edges touching only quads
  // are not capped, a large ratio there is real (e.g. lat-lon grids near the poles).
  const double maxTriangleAspectRatio = 2.0;

  // make sure the mesh has what we need
  atlas::Mesh mesh(fs.mesh());
  try {
    atlas::mesh::actions::build_edges(mesh);
  } catch (...) {
    util::abor1_cpp("ERROR: oops::Diffusion() unable to build mesh edges. Make sure you"
                    " are running with > 1 PE, until oops is updated to use atlas version"
                    " >= 0.37", __FILE__, __LINE__);
  }
  atlas::mesh::actions::BuildXYZField()(mesh);
  atlas::mesh::actions::BuildCellCentres()(mesh);

  // An empty partition -- a rank that owns no mesh nodes, which can happen for
  // observation-space diffusion on more than one PE -- has no mesh edges. Skip the
  // edge-geometry build on such ranks, but still run the collective inv_area halo
  // exchange below so every rank stays in lockstep.
  if (mesh.edges().size() > 0) {
    // process the geometry. (Noting that the atlas mesh nodes are the center of
    // our model grid cell) For each pair of connecting nodes we need to calculate
    // the length of the edge connecting two nodes (easy) and the length of the
    // model grid box side that crosses this edge (not as easy).
    // ----------------------------------------------------------------------------------------------

    // get the fields we'll need later
    const auto ghost = atlas::array::make_view<int, 1>(mesh.nodes().ghost());
    const auto xyz = atlas::array::make_view<double, 2>(mesh.nodes().field("xyz"));
    const auto centroids = atlas::array::make_view<double, 2>(mesh.cells().field("centre"));
    const auto & cell2node = mesh.cells().node_connectivity();

    // helper functions for the edge loop below
    auto centroid = [&](atlas::idx_t c) {
      return atlas::Point3(centroids(c, 0), centroids(c, 1), centroids(c, 2));
    };
    auto isTriangle = [&](atlas::idx_t cell) { return cell2node.cols(cell) == 3; };

    // Cell corner of the control volumes: the circumcenter for triangles, and the centroid
    // otherwise. On skewed triangles the line between two centroids crosses the edge at a
    // slant, which makes the diffusion anisotropic; circumcenters keep the faces perpendicular
    // to the edges (Voronoi).
    auto cellCenter = [&](atlas::idx_t cell) {
      if (isTriangle(cell)) {
        auto node = [&](atlas::idx_t n) { return atlas::Point3(xyz(n, 0), xyz(n, 1), xyz(n, 2)); };
        const atlas::Point3 a = node(cell2node(cell, 0));
        const atlas::Point3 u = node(cell2node(cell, 1)) - a;
        const atlas::Point3 v = node(cell2node(cell, 2)) - a;
        const atlas::Point3 w = atlas::Point3::cross(u, v);
        const double ww = atlas::Point3::dot(w, w);
        const double uu = atlas::Point3::dot(u, u);
        const double vv = atlas::Point3::dot(v, v);
        if (ww > minTriangleSin2 * uu * vv) {
          const atlas::Point3 d = v * uu - u * vv;
          return atlas::Point3(a + atlas::Point3::cross(d, w) * (0.5 / ww));
        }
      }
      return centroid(cell);
    };

    // get the edge/node/cell connectivity
    const auto & edge2node = mesh.edges().node_connectivity();
    const auto & edge2cell = mesh.edges().cell_connectivity();

    // calculate the grid parameters we'll need later for diffusion.
    derivedGeom->edgeGeom.reserve(mesh.edges().size());
    for (atlas::idx_t i = 0; i < mesh.edges().size(); i++) {
      // get the node indexes
      ASSERT(edge2node.cols(i) == 2);
      const auto nodeA = edge2node(i, 0);
      const auto nodeB = edge2node(i, 1);
      ASSERT(nodeA != nodeB);

      // If both nodes are in the halo, don't bother adding this edge to the vector
      if (ghost(nodeA) && ghost(nodeB)) continue;

      // create edge in vector. Make sure the lowest value index is first for
      // reasons that I might care about later, maybe.
      Diffusion::DerivedGeom::EdgeGeom &edgeGeom = derivedGeom->edgeGeom.emplace_back();
      edgeGeom.nodeA = nodeA;
      edgeGeom.nodeB = nodeB;
      if (edgeGeom.nodeA > edgeGeom.nodeB) {
        std::swap(edgeGeom.nodeA, edgeGeom.nodeB);
      }

      // calculate the length of the mesh edge (i.e. length between two model grid cell centers)
      const auto & pointA = atlas::Point3(xyz(nodeA, 0), xyz(nodeA, 1), xyz(nodeA, 2));
      const auto & pointB = atlas::Point3(xyz(nodeB, 0), xyz(nodeB, 1), xyz(nodeB, 2));
      edgeGeom.edgeLength = atlas::Point3::distance(pointA, pointB);

      // get atlas mesh cell centers, and estimate length of original model grid cell edge
      // that passes through this atlas edge.
      ASSERT(edge2cell.cols(i) == 2);
      const atlas::idx_t cellA = edge2cell(i, 0);
      const atlas::idx_t cellB = edge2cell(i, 1);

      // NOTE atlas is returning a cell index of -1 if there is only 1 cell. Also,
      // at one point with some compilers I was getting very large cell indexes
      // for invalid cells, not sure if that is still a problem
      const bool validA = cellA >= 0 && cellA < mesh.cells().size();
      const bool validB = cellB >= 0 && cellB < mesh.cells().size();
      double face = 0.0;
      bool nextToTriangle = false;
      if (validA != validB) {
        // Boundary edge: mirror the one cell across the edge (the model cell continues past
        // the mesh boundary), so the face is twice the cell center to edge midpoint distance.
        // No face if the angle opposite the edge is >= 90 degrees (circumcenter past the edge).
        const atlas::idx_t cell = validA ? cellA : cellB;
        const atlas::Point3 center = cellCenter(cell);
        const atlas::Point3 midpoint = atlas::Point3::middle(pointA, pointB);
        if (atlas::Point3::dot(center - midpoint, centroid(cell) - midpoint) > 0.0) {
          face = 2.0 * atlas::Point3::distance(center, midpoint);
        }
        nextToTriangle = isTriangle(cell);
      } else if (!validA) {
        // No cell on either side, so just make up a reasonable value
        edgeGeom.aspectRatio = 1.0;
        continue;
      } else {
        face = atlas::Point3::distance(cellCenter(cellA), cellCenter(cellB));
        nextToTriangle = isTriangle(cellA) || isTriangle(cellB);
      }
      edgeGeom.aspectRatio = edgeGeom.edgeLength < minLength ? 0.0 : face / edgeGeom.edgeLength;
      if (nextToTriangle) {
        edgeGeom.aspectRatio = std::min(edgeGeom.aspectRatio, maxTriangleAspectRatio);
      }
    }
  }  // if (mesh.edges().size() > 0)

  // save other grid based constants that are used later. e.g. inv_area (1/area)
  derivedGeom->inv_area = fs.createField<double>();
  auto v_inv_area = atlas::array::make_view<double, 1>(derivedGeom->inv_area);
  if (geom.fieldSet().has("area")) {
    // yay, the model interface gave us an area.
    auto v_area = atlas::array::make_view<double, 2>(geom.fieldSet().field("area"));
    for (atlas::idx_t i = 0; i < fs.size(); i++) {
      v_inv_area(i) = v_area(i, 0) < minLength ? 0.0 : 1.0 / v_area(i, 0);
    }
  } else {
    // No precomputed area field, so estimate each node's control-volume area
    // from the mesh using the median-dual (barycentric lumped) area: every cell
    // contributes (cell area)/(n vertices) to each of its nodes. This scales with
    // node degree and local cell size, and reduces to (edge length)^2 on a
    // regular quad grid. Owned-node areas are summed from locally-incident cells,
    // then the halo exchange below copies them onto ghost nodes.
    oops::Log::warning() << "WARNING - oops::Diffusion needs the geometry's area but none is"
                            " given. Estimating it from the mesh (median-dual area)."
                            " Please provide an 'area' field in your geometry." << std::endl;

    auto area = fs.createField<double>();
    auto v_area = atlas::array::make_view<double, 1>(area);
    v_area.assign(0.0);
    const auto xyz = atlas::array::make_view<double, 2>(mesh.nodes().field("xyz"));
    const auto & cell2node = mesh.cells().node_connectivity();
    for (atlas::idx_t c = 0; c < mesh.cells().size(); c++) {
      const atlas::idx_t ncols = cell2node.cols(c);
      if (ncols < 3) continue;
      // total cell area by fan-triangulation from the cell's first node
      const atlas::idx_t n0 = cell2node(c, 0);
      double cellArea = 0.0;
      for (atlas::idx_t t = 1; t + 1 < ncols; t++) {
        const atlas::idx_t n1 = cell2node(c, t);
        const atlas::idx_t n2 = cell2node(c, t + 1);
        const double ux = xyz(n1, 0)-xyz(n0, 0), uy = xyz(n1, 1)-xyz(n0, 1);
        const double uz = xyz(n1, 2)-xyz(n0, 2);
        const double vx = xyz(n2, 0)-xyz(n0, 0), vy = xyz(n2, 1)-xyz(n0, 1);
        const double vz = xyz(n2, 2)-xyz(n0, 2);
        const double cx = uy*vz - uz*vy, cy = uz*vx - ux*vz, cz = ux*vy - uy*vx;
        cellArea += 0.5 * std::sqrt(cx*cx + cy*cy + cz*cz);
      }
      // barycentric lumping: split the cell area equally among its vertices
      const double share = cellArea / static_cast<double>(ncols);
      for (atlas::idx_t v = 0; v < ncols; v++) v_area(cell2node(c, v)) += share;
    }
    for (atlas::idx_t i = 0; i < fs.size(); i++) {
      v_inv_area(i) = v_area(i) < minLength ? 0.0 : 1.0 / v_area(i);
    }
  }
  derivedGeom->inv_area.set_dirty();
  derivedGeom->inv_area.haloExchange();

  return derivedGeom;
}

// --------------------------------------------------------------------------------------

// Derived geometry for a StructuredColumns function space (no mesh). Each grid point is joined
// to its i and j neighbors, giving an edge list of the same form as the NodeColumns version.
//  - dx, dy: half the distance between the neighbors on either side of a point
//  - edgeLength: point to point distance
//  - aspectRatio: mean dy (i edges) or dx (j edges) of the two points / edgeLength
//  - area: dx * dy
std::unique_ptr<Diffusion::DerivedGeom> calculateDerivedGeom_StructuredColumns(
    const atlas::functionspace::StructuredColumns & fs) {
  std::unique_ptr<Diffusion::DerivedGeom> derivedGeom = std::make_unique<Diffusion::DerivedGeom>();

  // Process the geometry. To keep the remainder of the Diffusion code generic
  // with respect to the NodeColumns function space, the StructuredColumns is
  // converted into a similar list of edges connecting two grid boxes. For each
  // edge, we calculate the length of the edge, and an estimate of the  length of
  // the model grid box side that crosses this edge.
  // ----------------------------------------------------------------------------------------------

  // make sure we have at least 1 halo available, otherwise this all breaks
  ASSERT(fs.halo() >= 1);

  // fields we'll need for later
  const auto lonlat = atlas::array::make_view<double, 2>(fs.lonlat());

  // calculate inverse area and temporary dx and dy fields
  auto dx = fs.createField<double>();
  auto vDx = atlas::array::make_view<double, 1>(dx);
  auto dy = fs.createField<double>();
  auto vDy = atlas::array::make_view<double, 1>(dy);
  derivedGeom->inv_area = fs.createField<double>();
  auto v_inv_area = atlas::array::make_view<double, 1>(derivedGeom->inv_area);
  eckit::geometry::SphereT<atlas::util::DatumIFS> earth;
  for (atlas::idx_t jj = fs.j_begin(); jj < fs.j_end(); jj++) {
    for (atlas::idx_t ii = fs.i_begin(jj); ii < fs.i_end(jj); ii++) {
      atlas::idx_t idx = fs.index(ii, jj);
      atlas::idx_t idx_im1 = fs.index(ii-1, jj);
      atlas::idx_t idx_ip1 = fs.index(ii+1, jj);
      atlas::idx_t idx_jm1 = fs.index(ii,   jj-1);
      atlas::idx_t idx_jp1 = fs.index(ii,   jj+1);

      // calculate dx / dy
      vDx(idx) = 0.5 * earth.distance(
        atlas::Point2(lonlat(idx_im1, 0), lonlat(idx_im1, 1)),
        atlas::Point2(lonlat(idx_ip1, 0), lonlat(idx_ip1, 1)));
      vDy(idx) = 0.5 * earth.distance(
        atlas::Point2(lonlat(idx_jm1, 0), lonlat(idx_jm1, 1)),
        atlas::Point2(lonlat(idx_jp1, 0), lonlat(idx_jp1, 1)));

      // calculate inverse area (with a divide by zero safety check)
      const double area = vDx(idx) * vDy(idx);
      v_inv_area(idx) = area > 0.0 ? 1.0 / area : 0.0;
    }
  }
  dx.haloExchange();
  dy.haloExchange();
  derivedGeom->inv_area.haloExchange();

  // for each grid box (excluding halo), create information about the
  // connections with it's neighbors. Since we are iterating over grid points
  // (and not iterating over edges like in the NodeColumn version), we need to
  // keep track of which edges have already been counted, using "usedConnections"
  derivedGeom->edgeGeom.reserve(fs.sizeOwned()*3);  // we don't need that many, but just round up
  std::set<std::pair<atlas::idx_t, atlas::idx_t>> usedConnections;
  for (atlas::idx_t jj = fs.j_begin(); jj < fs.j_end(); jj++) {
    for (atlas::idx_t ii = fs.i_begin(jj); ii < fs.i_end(jj); ii++) {
      // get index of self and neighbors
      atlas::idx_t idx = fs.index(ii, jj);
      atlas::idx_t idx_im1 = fs.index(ii-1, jj);
      atlas::idx_t idx_ip1 = fs.index(ii+1, jj);
      atlas::idx_t idx_jm1 = fs.index(ii,   jj-1);
      atlas::idx_t idx_jp1 = fs.index(ii,   jj+1);

      // helper function to calculated the grid information we need between two
      // neighboring points
      auto addConnection = [&](auto idx1, auto idx2, auto &normField) {
        // find out if this connection has already been counted, if so, skip
        atlas::idx_t nodeA = idx1;
        atlas::idx_t nodeB = idx2;
        if (nodeA > nodeB) std::swap(nodeA, nodeB);
        std::pair<atlas::idx_t, atlas::idx_t> connection(nodeA, nodeB);
        if (usedConnections.find(connection) != usedConnections.end()) return;
        usedConnections.insert(connection);

        // create edge in vector
        Diffusion::DerivedGeom::EdgeGeom &edgeGeom = derivedGeom->edgeGeom.emplace_back();
        edgeGeom.nodeA = nodeA;
        edgeGeom.nodeB = nodeB;

        // calculate the distance between the two points
        atlas::Point2 pointA(lonlat(edgeGeom.nodeA, 0), lonlat(edgeGeom.nodeA, 1));
        atlas::Point2 pointB(lonlat(edgeGeom.nodeB, 0), lonlat(edgeGeom.nodeB, 1));
        edgeGeom.edgeLength = earth.distance(pointA, pointB);

        // calculate the aspect ratio. We already have the distance between the
        // points, estimate the length of the edge that crosses the edge between
        // those points
        double dNorm = 0.5 * (normField(idx1) + normField(idx2));
        edgeGeom.aspectRatio = dNorm / edgeGeom.edgeLength;
      };
      // Calculate grid information with all of our neighbors.
      addConnection(idx, idx_im1, vDy);
      addConnection(idx, idx_ip1, vDy);
      addConnection(idx, idx_jm1, vDx);
      addConnection(idx, idx_jp1, vDx);
    }
  }

  return derivedGeom;
}

// --------------------------------------------------------------------------------------

std::shared_ptr<Diffusion::DerivedGeom> Diffusion::calculateDerivedGeom(
    const oops::GeometryData & geom) {
  oops::Log::trace() << "Diffusion::calculateDerivedGeom start" << std::endl;
  util::Timer timer("oops::Diffusion", "calculateDerivedGeom");

  std::unique_ptr<Diffusion::DerivedGeom> derivedGeom;

  // create the derived geometry needed by diffusion, the method used depends on the atlas
  // functionspace type.
  const atlas::FunctionSpace & fs = geom.functionSpace();
  if (fs.type() == "NodeColumns") {
    derivedGeom = calculateDerivedGeom_NodeColumns(fs, geom);
  } else if (fs.type() == "StructuredColumns") {
    derivedGeom = calculateDerivedGeom_StructuredColumns(fs);
  } else {
    util::abor1_cpp("ERROR in oops::Diffusion(), atlas function type \""
                    +fs.type()+"\" is not supported");
  }

  // calculate the sqrt of the inverse area
  derivedGeom->inv_area_sqrt = fs.createField<double>();
  const auto v_inv_area = atlas::array::make_view<double, 1>(derivedGeom->inv_area);
  auto v_inv_area_sqrt = atlas::array::make_view<double, 1>(derivedGeom->inv_area_sqrt);
  for (atlas::idx_t i = 0; i < v_inv_area_sqrt.shape(0); i++) {
    v_inv_area_sqrt(i) = std::sqrt(v_inv_area(i));
  }
  derivedGeom->inv_area_sqrt.set_dirty();
  derivedGeom->inv_area_sqrt.haloExchange();

  oops::Log::trace() << "Diffusion::calculateDerivedGeom end" << std::endl;
  return derivedGeom;
}

// --------------------------------------------------------------------------------------

const atlas::Field & Diffusion::inverseArea() const {
  return derivedGeom_->inv_area;
}

// --------------------------------------------------------------------------------------

Diffusion::Diffusion(const GeometryData & geometryData,
                     const std::shared_ptr<DerivedGeom> & derivedGeom)
  : geom_(geometryData), derivedGeom_(derivedGeom)
{
  oops::Log::trace() << "Diffusion::Diffusion start" << std::endl;
  util::Timer timer("oops::Diffusion", "Diffusion");

  if (derivedGeom_ == nullptr) {
    derivedGeom_ = Diffusion::calculateDerivedGeom(geom_);
  }

  oops::Log::trace() << "Diffusion::Diffusion end" << std::endl;
}

// --------------------------------------------------------------------------------------

void Diffusion::setParameters(const atlas::FieldSet & parameters,
                              VerticalMethod vtMethod,
                              int vtImplicitIterations) {
  oops::Log::trace() << "Diffusion::setParameters start" << std::endl;
  util::Timer timer("oops::Diffusion", "setParameters");

  vtMethod_ = vtMethod;

  const std::string hzScales = "hzScales";
  const std::string vtScales = "vtScales";

  parameters.haloExchange();

  // sanity check
  if (!parameters.has(hzScales) && !parameters.has(vtScales)) {
    util::abor1_cpp("Diffusion::setScales() neither 'hzScales' nor 'vtScales' was given.",
      __FILE__, __LINE__);
  }

  if (parameters.has(hzScales)) setParametersHzExplicit(parameters[hzScales]);
  if (parameters.has(vtScales)) {
    if (vtMethod_ == VerticalMethod::Explicit) {
      setParametersVtExplicit(parameters[vtScales]);
    } else {
      setParametersVtImplicit(parameters[vtScales], vtImplicitIterations);
    }
  }
  oops::Log::trace() << "Diffusion::setScales end" << std::endl;
}

// --------------------------------------------------------------------------------------

// Horizontal diffusion parameters (scales in units of m)
void Diffusion::setParametersHzExplicit(const atlas::Field & hzScales) {
  const atlas::FunctionSpace & fs = geom_.functionSpace();
  const std::vector<DerivedGeom::EdgeGeom> & edgeGeom = derivedGeom_->edgeGeom;

  // calculate the actual min number of hz iterations, and the diffusion coefficients (khdt_)
  const auto v_hzScales = atlas::array::make_view<double, 2>(hzScales);
  const auto v_inv_area = atlas::array::make_view<double, 1>(derivedGeom_->inv_area);
  const auto v_ghost = atlas::array::make_view<int, 1>(fs.ghost());
  khdtLevels_ = v_hzScales.shape(1);
  khdt_.resize(edgeGeom.size(), std::vector<double>(khdtLevels_));

  // Per-node sum of s^2 * aspectRatio * inv_area over the node's edges, and the
  // per-edge maximum, for the stability bound below.
  std::vector<double> nodeSum(fs.size() * khdtLevels_, 0.0);
  double minItr = 0;

  for (size_t e = 0; e < khdt_.size(); e++) {
    const auto nodeA = edgeGeom[e].nodeA;
    const auto nodeB = edgeGeom[e].nodeB;
    for (int level = 0; level < khdtLevels_; level++) {
      if (v_hzScales(nodeA, level) == 0.0 || v_hzScales(nodeB, level) == 0.0 ||
          v_inv_area(nodeA) == 0.0 || v_inv_area(nodeB) == 0.0) {
        // one of the nodes is masked out or has no area, dont diffuse with it
        khdt_[e][level] = 0.0;
      } else {
        // calculate diffusion coefficient (not taking into account the number of
        // iterations.. yet)
        const double s = (v_hzScales(nodeA, level) + v_hzScales(nodeB, level)) / 2.0;
        khdt_[e][level] = s * s;

        const double el = edgeGeom[e].edgeLength;
        if (el <= 0) {
          util::abor1_cpp("oops::Diffusion will not work with grids with degenerate points"
                          " that are not masked out", __FILE__, __LINE__);
        }
        const double c = s * s * edgeGeom[e].aspectRatio;
        nodeSum[nodeA * khdtLevels_ + level] += c * v_inv_area(nodeA);
        nodeSum[nodeB * khdtLevels_ + level] += c * v_inv_area(nodeB);
        minItr = std::max(2.0 * c * std::max(v_inv_area(nodeA), v_inv_area(nodeB)), minItr);
      }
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
    for (int level = 0; level < khdtLevels_; level++) {
      minItr = std::max(nodeSum[i * khdtLevels_ + level] / 2.0, minItr);
    }
  }
  niterHz_ = std::ceil(minItr/2) * 2;  // make sure number of iterations is even
  // get the global min number of iterations
  geom_.comm().allReduceInPlace(niterHz_, eckit::mpi::Operation::MAX);

  // TODO(Travis) do some error checking to make sure niterHz_ is not too big
  oops::Log::info() << "Diffusion: horizontal iterations: " << niterHz_ << std::endl;

  // adjust the above calculated diffusion coefficients by the final number of
  // iterations
  if (niterHz_ > 0) {
    for (size_t e = 0; e < khdt_.size(); e++) {
      for (int level = 0; level < khdtLevels_; level++) {
        khdt_[e][level] *= 1.0 / (2.0 * niterHz_);
      }
    }
  }
}

// --------------------------------------------------------------------------------------

// Vertical diffusion parameters (scales in units of # of levels), explicit scheme
void Diffusion::setParametersVtExplicit(const atlas::Field & vtScales) {
  const atlas::FunctionSpace & fs = geom_.functionSpace();
  const auto v_vtScales = atlas::array::make_view<double, 2>(vtScales);
  const atlas::idx_t nIface = v_vtScales.shape(1) - 1;

  // calculate the min number of vertical iterations, and the diffusion coefficients
  double minItr = 0;
  kvdt_ = fs.createField<double>(atlas::option::levels(nIface));
  auto v_kvdt = atlas::array::make_view<double, 2>(kvdt_);
  for (atlas::idx_t i = 0; i < kvdt_.shape(0); i++) {
    for (atlas::idx_t level = 0; level < kvdt_.shape(1); level++) {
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
  niterVt_ = std::ceil(minItr/2) * 2;  // make sure number of iterations is even
  // get the global min number of iterations
  geom_.comm().allReduceInPlace(niterVt_, eckit::mpi::Operation::MAX);

  // TODO(Travis) do some error checking to make sure niterVt_ is not too big
  oops::Log::info() << "Diffusion: vertical iterations (explicit): " << niterVt_ << std::endl;

  // adjust the above calculated diffusion coefficients by the final number of
  // iterations
  for (atlas::idx_t i = 0; i < kvdt_.shape(0); i++) {
    for (atlas::idx_t lvl = 0; lvl < kvdt_.shape(1); lvl++) {
      v_kvdt(i, lvl) *= 1.0 / (2.0 * niterVt_);
    }
  }
}

// --------------------------------------------------------------------------------------

// Vertical diffusion parameters (scales in units of # of levels), implicit scheme
void Diffusion::setParametersVtImplicit(const atlas::Field & vtScales,
                                        int vtImplicitIterations) {
  const atlas::FunctionSpace & fs = geom_.functionSpace();
  const auto v_vtScales = atlas::array::make_view<double, 2>(vtScales);
  const atlas::idx_t nz     = v_vtScales.shape(1);
  const atlas::idx_t nIface = nz - 1;

  // Implicit scheme: build (I - alpha*Laplacian) per column with Neumann BCs
  // and pre-factorize as LDL^T. See jedi-docs for the Matern-M derivation and
  // the alpha = s^2 / (2M - 3) formula linking user's length to Daley length.
  if (vtImplicitIterations < 2 || vtImplicitIterations % 2 != 0) {
    util::abor1_cpp("Diffusion: implicit vertical iterations must be an even integer >= 2",
                    __FILE__, __LINE__);
  }
  niterVt_ = vtImplicitIterations;
  const double invC = 1.0 / (2.0 * niterVt_ - 3.0);

  vtImplicitD_       = fs.createField<double>(atlas::option::levels(nz));
  vtImplicitSubDiag_ = fs.createField<double>(atlas::option::levels(nIface));
  auto v_D = atlas::array::make_view<double, 2>(vtImplicitD_);
  auto v_L = atlas::array::make_view<double, 2>(vtImplicitSubDiag_);

  std::vector<double> alpha(nIface);
  for (atlas::idx_t i = 0; i < v_vtScales.shape(0); i++) {
    for (atlas::idx_t k = 0; k < nIface; k++) {
      if (v_vtScales(i, k) == 0.0 || v_vtScales(i, k+1) == 0.0) {
        alpha[k] = 0.0;  // masked points decouple
      } else {
        const double s = (v_vtScales(i, k) + v_vtScales(i, k+1)) / 2.0;
        alpha[k] = s * s * invC;
      }
    }

    v_D(i, 0) = (nIface > 0) ? 1.0 + alpha[0] : 1.0;
    for (atlas::idx_t k = 1; k < nz; k++) {
      const double a = -alpha[k-1];
      const double dk_raw = (k < nz - 1)
                            ? 1.0 + alpha[k-1] + alpha[k]
                            : 1.0 + alpha[k-1];
      const double Lk = a / v_D(i, k-1);
      v_L(i, k-1) = Lk;
      v_D(i, k)   = dk_raw - Lk * a;
    }
  }

  oops::Log::info() << "Diffusion: vertical iterations (implicit): "
                    << niterVt_ << std::endl;
}

// --------------------------------------------------------------------------------------

void Diffusion::multiply(atlas::FieldSet &fset, Mode mode, bool symmetric) const {
  oops::Log::trace() << "Diffusion::multiply start" << std::endl;
  util::Timer timer("oops::Diffusion", "multiply");

  // We do not have the true 3D diffusion operator implemented (yet?)
  // force user to use the split Hz/vt instead
  if (mode == Mode::Joint3D) {
    throw eckit::NotImplemented(
      "Diffusion:multiply does not have \"HZVT_3D\" mode implemented, use \"HZVT_2D_1D instead.",
      Here());
  }

  for (atlas::Field & field : fset) {
    bool doVt = (mode == Mode::VerticalOnly || mode == Mode::Split3D) && niterVt_ > 0;
    bool doHz = (mode == Mode::HorizontalOnly || mode == Mode::Split3D) && niterHz_ > 0;

    // apply half the vertical diffusion iterations
    if (doVt) multiplyVtSqrt(field);

    // then all the horizontal diffusion iterations
    if (doHz) {
     multiplyHzExplicitSqrt(field, symmetric);
     multiplyHzExplicitSqrt(field, symmetric);
    }

    // then the other half of the vertical diffusion iterations
    if (doVt) multiplyVtSqrt(field);
  }

  oops::Log::trace() << "Diffusion::multiply end" << std::endl;
}

// --------------------------------------------------------------------------------------

void Diffusion::multiplySqrt(atlas::FieldSet &fset, Mode mode) const {
  oops::Log::trace() << "Diffusion::multiplySqrt start" << std::endl;
  util::Timer timer("oops::Diffusion", "multiplySqrt");

  // We do not have the true 3D diffusion operator implemented (yet?)
  // force user to use the split Hz/vt instead
  if (mode == Mode::Joint3D) {
    throw eckit::NotImplemented(
      "Diffusion:multiply does not have \"HZVT_3D\" mode implemented, use \"HZVT_2D_1D instead.",
      Here());
  }

  // for each field, diffuse!
  for (atlas::Field & field : fset) {
    bool doVt = (mode == Mode::VerticalOnly || mode == Mode::Split3D) && niterVt_ > 0;
    bool doHz = (mode == Mode::HorizontalOnly || mode == Mode::Split3D) && niterHz_ > 0;

    if (doHz) multiplyHzSqrt(field);
    if (doVt) multiplyVtSqrt(field);
  }
  oops::Log::trace() << "Diffusion::multiplySqrt end" << std::endl;
}

// --------------------------------------------------------------------------------------

void Diffusion::multiplySqrtAD(atlas::FieldSet &fset, Mode mode) const {
  oops::Log::trace() << "Diffusion::multiplySqrtAD start" << std::endl;
  util::Timer timer("oops::Diffusion", "multiplySqrtAD");

  // We do not have the true 3D diffusion operator implemented (yet?)
  // force user to use the split Hz/vt instead
  if (mode == Mode::Joint3D) {
    throw eckit::NotImplemented(
      "Diffusion:multiply does not have \"HZVT_3D\" mode implemented, use \"HZVT_2D_1D instead.",
      Here());
  }

  // for each field, diffuse!
  for (atlas::Field & field : fset) {
    bool doVt = (mode == Mode::VerticalOnly || mode == Mode::Split3D) && niterVt_ > 0;
    bool doHz = (mode == Mode::HorizontalOnly || mode == Mode::Split3D) && niterHz_ > 0;

    // the self-adjoint halves of multiplySqrt, in reverse order
    if (doVt) multiplyVtSqrt(field);
    if (doHz) multiplyHzSqrt(field);
  }
  oops::Log::trace() << "Diffusion::multiplySqrtAD end" << std::endl;
}

// --------------------------------------------------------------------------------------

void Diffusion::multiplyHzSqrt(atlas::Field & field) const {
  multiplyHzExplicitSqrt(field, true);
}

// --------------------------------------------------------------------------------------

// Levels have unit spacing, so the vertical schemes need no metric to be symmetric.
void Diffusion::multiplyVtSqrt(atlas::Field & field) const {
  if (vtMethod_ == VerticalMethod::Explicit) multiplyVtExplicitSqrt(field);
  else                                       multiplyVtImplicitSqrt(field);
}

// --------------------------------------------------------------------------------------
// Each call applies L^{1/2} = (I - W^{-1} K)^{M/2}, W the cell areas and K the symmetric
// edge stiffness (khdt and aspect ratio). L^{1/2} keeps constants and the area-weighted
// integral but is not symmetric. With `symmetric` it applies
// W^{1/2} L^{1/2} W^{-1/2} = (I - W^{-1/2} K W^{-1/2})^{M/2}, whose square
// W^{1/2} (L W^{-1}) W^{1/2} is the Weaver & Courtier (2001) correlation L W^{-1} up to a
// diagonal factor that normalization absorbs.
void Diffusion::multiplyHzExplicitSqrt(atlas::Field & field, bool symmetric) const {
  const atlas::FunctionSpace & fs = geom_.functionSpace();
  const std::vector<DerivedGeom::EdgeGeom> & edgeGeom = derivedGeom_->edgeGeom;

  ASSERT(field.shape(0) == fs.size());
  ASSERT(khdtLevels_ == 1 || field.shape(1) <= khdtLevels_);

  const auto postWeight = atlas::array::make_view<double, 1>(
      symmetric ? derivedGeom_->inv_area_sqrt : derivedGeom_->inv_area);
  const auto preWeight = atlas::array::make_view<double, 1>(derivedGeom_->inv_area_sqrt);
  auto fieldVal = atlas::array::make_view<double, 2>(field);
  std::vector<double> flux(edgeGeom.size()*field.shape(1), 0.0);
  int fluxIdx;

  // The operator acts on owned values only, so refresh the halo even if it is marked clean.
  field.set_dirty();
  for (atlas::idx_t itr = 0; itr < niterHz_/2; itr++) {
    field.haloExchange();

    // NOTE: for efficiency with Atlas, the following loops are ordered here so
    // that we loop over the edges first, then the levels.

    // calculate the diffusive flux at each edge.
    fluxIdx = 0;
    for (size_t e = 0; e < edgeGeom.size(); e++) {
      const auto nodeA = edgeGeom[e].nodeA;
      const auto nodeB = edgeGeom[e].nodeB;
      const auto edgeAR = edgeGeom[e].aspectRatio;

      for (atlas::idx_t level = 0; level < field.shape(1); level++) {
        // khdtLevels is the level to pull khdt from, this code will work with
        // either a 3D khdt field or a 2D khdt field.
        const atlas::idx_t khdtLevel = std::min(level, khdtLevels_-1);
        const double dv = symmetric
            ? preWeight(nodeA) * fieldVal(nodeA, level) - preWeight(nodeB) * fieldVal(nodeB, level)
            : fieldVal(nodeA, level) - fieldVal(nodeB, level);
        flux[fluxIdx++] = (edgeAR * dv) * khdt_[e][khdtLevel];
      }
    }

    // time-step the diffusion terms.
    fluxIdx = 0;
      for (size_t e = 0; e < edgeGeom.size(); e++) {
      const auto nodeA = edgeGeom[e].nodeA;
      const auto nodeB = edgeGeom[e].nodeB;

      for (atlas::idx_t level = 0; level < field.shape(1); level++) {
        fieldVal(nodeA, level) -= postWeight(nodeA) * flux[fluxIdx];
        fieldVal(nodeB, level) += postWeight(nodeB) * flux[fluxIdx++];
      }
    }

    field.set_dirty(true);
  }
}

// --------------------------------------------------------------------------------------

void Diffusion::multiplyVtExplicitSqrt(atlas::Field & field) const {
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

  for (int itr = 0; itr < niterVt_ / 2; itr++) {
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

// --------------------------------------------------------------------------------------
// Apply M/2 solves of the pre-factored A = L D L^T to deliver the square root
// of the implicit vertical diffusion. The discrete A is SPD by construction, so
// each solve is exactly self-adjoint and this single routine serves as both
// square-root TL and AD. See jedi-docs for the derivation.
void Diffusion::multiplyVtImplicitSqrt(atlas::Field & field) const {
  if (field.shape(1) <= 1) return;  // early exit for 2D fields
  ASSERT(field.shape(0) == vtImplicitD_.shape(0));
  ASSERT(field.shape(1) == vtImplicitD_.shape(1));
  ASSERT(vtImplicitSubDiag_.shape(1) == field.shape(1) - 1);

  field.haloExchange();
  auto v_field = atlas::array::make_view<double, 2>(field);
  const auto v_D = atlas::array::make_view<double, 2>(vtImplicitD_);
  const auto v_L = atlas::array::make_view<double, 2>(vtImplicitSubDiag_);

  const atlas::idx_t nz = field.shape(1);

  for (int itr = 0; itr < niterVt_ / 2; itr++) {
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

// --------------------------------------------------------------------------------------

}  // namespace oops
