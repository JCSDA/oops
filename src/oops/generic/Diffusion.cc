/*
 * (C) Copyright 2024-2024 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */
#include <algorithm>
#include <cmath>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "atlas/mesh/actions/BuildCellCentres.h"
#include "atlas/mesh/actions/BuildEdges.h"
#include "atlas/mesh/actions/BuildXYZField.h"
#include "eckit/config/LocalConfiguration.h"
#include "eckit/exception/Exceptions.h"

#include "oops/base/GeometryData.h"
#include "oops/generic/Diffusion.h"
#include "oops/generic/DiffusionInternal.h"
#include "oops/util/abor1_cpp.h"
#include "oops/util/Logger.h"
#include "oops/util/Timer.h"

namespace oops {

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
    // --------------------------------------------------------------------------------------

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

namespace {

// The configuration of setParameters: one optional section per direction, each selecting
// its scheme with `method`.
class DiffusionParameters : public Parameters {
  OOPS_CONCRETE_PARAMETERS(DiffusionParameters, Parameters)
 public:
  Parameter<eckit::LocalConfiguration> horizontal{"horizontal", eckit::LocalConfiguration(), this};
  Parameter<eckit::LocalConfiguration> vertical{"vertical", eckit::LocalConfiguration(), this};
};

// The scheme of `direction` ("horizontal" or "vertical") that the section's `method` selects,
// for `scales` (null: the section is only checked). Throws eckit::BadParameter for an unknown
// method.
std::shared_ptr<const detail::DiffusionScheme> selectScheme(
    const std::string & direction, const eckit::Configuration & section,
    const GeometryData & geom, const std::shared_ptr<const Diffusion::DerivedGeom> & derivedGeom,
    const atlas::Field * scales) {
  const bool hz = direction == "horizontal";
  const std::string method = section.getString("method", "explicit");

  // two methods only, so plain ifs rather than a factory
  if (method == "explicit") {
    return hz ? detail::hzExplicitScheme(section, geom, derivedGeom, scales)
              : detail::vtExplicitScheme(section, geom, derivedGeom, scales);
  }
  if (method == "implicit" && !hz) {
    return detail::vtImplicitScheme(section, geom, derivedGeom, scales);
  }
  throw eckit::BadParameter("Diffusion: unknown " + direction + " method '" + method
                            + (hz ? "' (known: explicit)" : "' (known: explicit, implicit)"),
                            Here());
}

// Whether a mode includes each direction.
bool horizontalIn(const Diffusion::Mode mode) {
  return mode == Diffusion::Mode::HorizontalOnly || mode == Diffusion::Mode::Split3D;
}
bool verticalIn(const Diffusion::Mode mode) {
  return mode == Diffusion::Mode::VerticalOnly || mode == Diffusion::Mode::Split3D;
}

// Applies the horizontal scheme to each field of fset. If its coefficients are the same on every
// level, fields are packed into batches of up to hz.batchLevels() levels, so one halo exchange
// serves the whole batch (fewer, larger halo exchanges).
template <typename Apply>
void applyHorizontalBatched(const detail::DiffusionScheme & hz, const atlas::FunctionSpace & fs,
                            atlas::FieldSet & fset, const Apply & apply) {
  const atlas::idx_t batchLevels = hz.batchLevels();
  // nothing to batch: per-level coefficients, or a single field
  if (!hz.levelsShared() || fset.size() < 2) {
    for (atlas::Field & field : fset) apply(field);
    return;
  }

  std::vector<atlas::Field> batch;  // fields waiting to be applied together
  atlas::idx_t nlev = 0;            // their total levels

  // apply the waiting fields: a single one directly, several packed as levels of one field
  auto flush = [&]() {
    if (batch.size() == 1) apply(batch[0]);
    if (batch.size() > 1) {
      atlas::Field packed = fs.createField<double>(atlas::option::levels(nlev));
      auto vPacked = atlas::array::make_view<double, 2>(packed);
      // copy the fields into (in) or out of the packed field, one after the other in levels
      auto copy = [&](const bool in) {
        atlas::idx_t offset = 0;
        for (atlas::Field & field : batch) {
          auto v = atlas::array::make_view<double, 2>(field);
          ASSERT(v.shape(0) == vPacked.shape(0));
          for (atlas::idx_t i = 0; i < v.shape(0); i++) {
            for (atlas::idx_t level = 0; level < v.shape(1); level++) {
              if (in) {
                vPacked(i, offset + level) = v(i, level);
              } else {
                v(i, level) = vPacked(i, offset + level);
              }
            }
          }
          if (!in) field.set_dirty();  // halos of the result are not exchanged
          offset += v.shape(1);
        }
      };
      copy(true);
      apply(packed);
      copy(false);
    }
    batch.clear();
    nlev = 0;
  };

  for (atlas::Field & field : fset) {
    // a field as deep as a batch goes alone
    if (field.shape(1) >= batchLevels) {
      apply(field);
      continue;
    }
    // start a new batch if this field would overfill the current one
    if (nlev + field.shape(1) > batchLevels) flush();
    batch.push_back(field);
    nlev += field.shape(1);
  }
  flush();  // the last partial batch
}

}  // namespace

// --------------------------------------------------------------------------------------

void Diffusion::setParameters(const atlas::FieldSet & parameters,
                              const eckit::Configuration & config) {
  oops::Log::trace() << "Diffusion::setParameters start" << std::endl;
  util::Timer timer("oops::Diffusion", "setParameters");

  // Check the configuration, then build the schemes.
  DiffusionParameters params;
  params.validateAndDeserialize(config);
  detail::checkKnownKeys(config, params, "the configuration");
  const eckit::LocalConfiguration hzSection = params.horizontal.value();
  const eckit::LocalConfiguration vtSection = params.vertical.value();
  selectScheme("horizontal", hzSection, geom_, derivedGeom_, nullptr);
  selectScheme("vertical", vtSection, geom_, derivedGeom_, nullptr);

  const std::string hzScales = "hzScales";
  const std::string vtScales = "vtScales";

  parameters.haloExchange();

  // sanity check
  if (!parameters.has(hzScales) && !parameters.has(vtScales)) {
    throw eckit::BadParameter(
        "Diffusion::setParameters: neither 'hzScales' nor 'vtScales' was given", Here());
  }

  const std::shared_ptr<const detail::DiffusionScheme> hz = selectScheme(
      "horizontal", hzSection, geom_, derivedGeom_,
      parameters.has(hzScales) ? &parameters[hzScales] : nullptr);
  const std::shared_ptr<const detail::DiffusionScheme> vt = selectScheme(
      "vertical", vtSection, geom_, derivedGeom_,
      parameters.has(vtScales) ? &parameters[vtScales] : nullptr);
  hz_ = hz;
  vt_ = vt;
  oops::Log::trace() << "Diffusion::setParameters end" << std::endl;
}

// --------------------------------------------------------------------------------------

void Diffusion::multiply(atlas::FieldSet &fset, Mode mode, bool symmetric) const {
  oops::Log::trace() << "Diffusion::multiply start" << std::endl;
  util::Timer timer("oops::Diffusion", "multiply");

  const detail::DiffusionScheme * hz = horizontalIn(mode) ? hz_.get() : nullptr;
  const detail::DiffusionScheme * vt = verticalIn(mode) ? vt_.get() : nullptr;
  // apply half the vertical diffusion iterations
  if (vt) {
    for (atlas::Field & field : fset) vt->multiplySqrt(field, symmetric);
  }

  // then all the horizontal diffusion iterations
  if (hz) {
    applyHorizontalBatched(*hz, geom_.functionSpace(), fset, [&](atlas::Field & field) {
      hz->multiplySqrt(field, symmetric);
      hz->multiplySqrt(field, symmetric);
    });
  }

  // then the other half of the vertical diffusion iterations
  if (vt) {
    for (atlas::Field & field : fset) vt->multiplySqrt(field, symmetric);
  }

  oops::Log::trace() << "Diffusion::multiply end" << std::endl;
}

// --------------------------------------------------------------------------------------

void Diffusion::multiplySqrt(atlas::FieldSet &fset, Mode mode) const {
  oops::Log::trace() << "Diffusion::multiplySqrt start" << std::endl;
  util::Timer timer("oops::Diffusion", "multiplySqrt");

  // diffuse!
  const detail::DiffusionScheme * hz = horizontalIn(mode) ? hz_.get() : nullptr;
  const detail::DiffusionScheme * vt = verticalIn(mode) ? vt_.get() : nullptr;
  if (hz) {
    applyHorizontalBatched(*hz, geom_.functionSpace(), fset,
                           [&](atlas::Field & field) {hz->multiplySqrt(field, true);});
  }
  if (vt) {
    for (atlas::Field & field : fset) vt->multiplySqrt(field, true);
  }
  oops::Log::trace() << "Diffusion::multiplySqrt end" << std::endl;
}

// --------------------------------------------------------------------------------------

void Diffusion::multiplySqrtAD(atlas::FieldSet &fset, Mode mode) const {
  oops::Log::trace() << "Diffusion::multiplySqrtAD start" << std::endl;
  util::Timer timer("oops::Diffusion", "multiplySqrtAD");

  // diffuse! the self-adjoint halves of multiplySqrt, in reverse order
  const detail::DiffusionScheme * hz = horizontalIn(mode) ? hz_.get() : nullptr;
  const detail::DiffusionScheme * vt = verticalIn(mode) ? vt_.get() : nullptr;
  if (vt) {
    for (atlas::Field & field : fset) vt->multiplySqrt(field, true);
  }
  if (hz) {
    applyHorizontalBatched(*hz, geom_.functionSpace(), fset,
                           [&](atlas::Field & field) {hz->multiplySqrt(field, true);});
  }
  oops::Log::trace() << "Diffusion::multiplySqrtAD end" << std::endl;
}

// --------------------------------------------------------------------------------------

double Diffusion::inverseNoiseGain(Mode mode) const {
  // The product of the active directions' gains; +infinity for one without an inverse.
  double gain = 1.0;
  if (verticalIn(mode) && vt_) gain *= vt_->inverseNoiseGain();
  if (horizontalIn(mode) && hz_) gain *= hz_->inverseNoiseGain();
  return gain;
}

// --------------------------------------------------------------------------------------

void Diffusion::inverseMultiply(atlas::FieldSet &fset, Mode mode, bool symmetric) const {
  oops::Log::trace() << "Diffusion::inverseMultiply start" << std::endl;
  util::Timer timer("oops::Diffusion", "inverseMultiply");

  // Refuse where the inverse does not exist.
  const detail::DiffusionScheme * hz = horizontalIn(mode) ? hz_.get() : nullptr;
  const detail::DiffusionScheme * vt = verticalIn(mode) ? vt_.get() : nullptr;
  if (hz && !hz->hasInverse()) {
    throw eckit::NotImplemented(
      "Diffusion: the selected horizontal scheme diffusion has no inverse", Here());
  }
  if (vt && !vt->hasInverse()) {
    throw eckit::NotImplemented(
      "Diffusion: the selected vertical diffusion scheme has no inverse", Here());
  }

  if (vt) {
    for (atlas::Field & field : fset) vt->inverseMultiplySqrt(field, symmetric);
  }
  if (hz) {
    applyHorizontalBatched(*hz, geom_.functionSpace(), fset, [&](atlas::Field & field) {
      hz->inverseMultiplySqrt(field, symmetric);
      hz->inverseMultiplySqrt(field, symmetric);
    });
  }
  if (vt) {
    for (atlas::Field & field : fset) vt->inverseMultiplySqrt(field, symmetric);
  }

  oops::Log::trace() << "Diffusion::inverseMultiply end" << std::endl;
}

// --------------------------------------------------------------------------------------

namespace detail {

// The scale-to-edge step that any horizontal scheme starts from: which edges are masked, the
// scale of each edge from its two nodes, and the degenerate-edge check. It depends only on the
// geometry and the scales, so it lives here; each scheme only scales the result into its own
// coefficient.
HzEdgeCoefficients hzEdgeCoefficients(
    const atlas::FunctionSpace & fs,
    const std::shared_ptr<const Diffusion::DerivedGeom> & derivedGeom,
    const atlas::Field & hzScales) {
  const std::vector<Diffusion::DerivedGeom::EdgeGeom> & edgeGeom = derivedGeom->edgeGeom;
  const auto v_hzScales = atlas::array::make_view<double, 2>(hzScales);
  const auto v_inv_area = atlas::array::make_view<double, 1>(derivedGeom->inv_area);
  const int nlev = v_hzScales.shape(1);
  std::vector s2(edgeGeom.size() * nlev, 0.0);
  for (size_t e = 0; e < edgeGeom.size(); e++) {
    const auto nodeA = edgeGeom[e].nodeA;
    const auto nodeB = edgeGeom[e].nodeB;
    for (int level = 0; level < nlev; level++) {
      // one of the nodes is masked out or has no area, dont diffuse with it
      if (v_hzScales(nodeA, level) == 0.0 || v_hzScales(nodeB, level) == 0.0 ||
          v_inv_area(nodeA) == 0.0 || v_inv_area(nodeB) == 0.0) continue;
      if (edgeGeom[e].edgeLength <= 0) {
        util::abor1_cpp("oops::Diffusion will not work with grids with degenerate points"
                        " that are not masked out", __FILE__, __LINE__);
      }
      const double s = (v_hzScales(nodeA, level) + v_hzScales(nodeB, level)) / 2.0;
      s2[e * nlev + level] = s * s;
    }
  }
  return HzEdgeCoefficients{fs, derivedGeom, std::move(s2), nlev};
}

}  // namespace detail

// --------------------------------------------------------------------------------------

}  // namespace oops
