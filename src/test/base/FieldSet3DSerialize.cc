/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <string>
#include <vector>

#include "atlas/array.h"
#include "atlas/field.h"
#include "atlas/functionspace.h"
#include "atlas/grid.h"
#include "atlas/mesh.h"
#include "atlas/meshgenerator.h"
#include "atlas/option.h"
#include "eckit/mpi/Comm.h"
#include "eckit/testing/Test.h"

#include "oops/base/FieldSet3D.h"
#include "oops/util/DateTime.h"

namespace {

const util::DateTime validTime("2020-01-01T00:00:00Z");
const double haloSentinel = -999.0;

// Builds a FieldSet3D holding one field named "var" taken from the function space.
oops::FieldSet3D makeFieldSet3D(const atlas::FunctionSpace & fs, const atlas::idx_t nlevels) {
  oops::FieldSet3D fset(validTime, eckit::mpi::comm());
  fset.add(fs.createField<double>(atlas::option::name("var") | atlas::option::levels(nlevels)));
  return fset;
}

// Writes a value that depends on the global index and the level into every owned point of the
// field, and the sentinel into every halo point.
void fillField(atlas::Field & field, const double offset) {
  const auto ghost = atlas::array::make_view<int, 1>(field.functionspace().ghost());
  const auto gidx = atlas::array::make_view<atlas::gidx_t, 1>(field.functionspace().global_index());
  auto view = atlas::array::make_view<double, 2>(field);
  for (atlas::idx_t jnode = 0; jnode < field.shape(0); ++jnode) {
    for (atlas::idx_t jlevel = 0; jlevel < field.shape(1); ++jlevel) {
      view(jnode, jlevel) = ghost(jnode) ? haloSentinel
                                         : offset + 100.0 * gidx(jnode) + jlevel;
    }
  }
}

size_t countOwned(const atlas::FunctionSpace & fs) {
  const auto ghost = atlas::array::make_view<int, 1>(fs.ghost());
  size_t nOwned = 0;
  for (atlas::idx_t jnode = 0; jnode < ghost.shape(0); ++jnode) {
    if (ghost(jnode) == 0) {
      ++nOwned;
    }
  }
  return nOwned;
}

// Checks that serialSize counts only owned points, then serializes source into target, whose
// owned points have the same global indices. Checks that owned values are copied, halo values
// are left unchanged, and the target field is marked dirty when it has a halo.
void checkOwnedRoundTrip(const atlas::FunctionSpace & sourceFs,
                         const atlas::FunctionSpace & targetFs) {
  const atlas::idx_t nlevels = 3;
  oops::FieldSet3D source = makeFieldSet3D(sourceFs, nlevels);
  oops::FieldSet3D target = makeFieldSet3D(targetFs, nlevels);
  fillField(source["var"], 1.0);
  fillField(target["var"], 2.0);
  target["var"].set_dirty(false);

  const size_t nOwned = countOwned(sourceFs);
  EXPECT_EQUAL(nOwned, countOwned(targetFs));
  EXPECT_EQUAL(source.serialSize(), validTime.serialSize() + 1 + 3 + nOwned * nlevels);
  EXPECT_EQUAL(source.serialSize(), target.serialSize());

  std::vector<double> buffer;
  source.serialize(buffer);
  EXPECT_EQUAL(buffer.size(), source.serialSize());
  size_t index = 0;
  target.deserialize(buffer, index);
  EXPECT_EQUAL(index, buffer.size());

  const atlas::Field & field = target["var"];
  const auto ghost = atlas::array::make_view<int, 1>(targetFs.ghost());
  const auto gidx = atlas::array::make_view<atlas::gidx_t, 1>(targetFs.global_index());
  const auto view = atlas::array::make_view<double, 2>(field);
  bool hasHalo = false;
  for (atlas::idx_t jnode = 0; jnode < field.shape(0); ++jnode) {
    for (atlas::idx_t jlevel = 0; jlevel < field.shape(1); ++jlevel) {
      if (ghost(jnode)) {
        hasHalo = true;
        EXPECT_EQUAL(view(jnode, jlevel), haloSentinel);
      } else {
        EXPECT_EQUAL(view(jnode, jlevel), 1.0 + 100.0 * gidx(jnode) + jlevel);
      }
    }
  }
  EXPECT(hasHalo);
  EXPECT(field.dirty());
}

// Round-trips a field on which every point is owned, and checks that it is not marked dirty.
void checkAllOwnedRoundTrip(const atlas::Field & sourceField, const atlas::Field & targetField) {
  oops::FieldSet3D source(validTime, eckit::mpi::comm());
  oops::FieldSet3D target(validTime, eckit::mpi::comm());
  source.add(sourceField);
  target.add(targetField);
  auto sourceView = atlas::array::make_view<double, 2>(source["var"]);
  for (atlas::idx_t jnode = 0; jnode < sourceView.shape(0); ++jnode) {
    for (atlas::idx_t jlevel = 0; jlevel < sourceView.shape(1); ++jlevel) {
      sourceView(jnode, jlevel) = 100.0 * jnode + jlevel;
    }
  }
  target["var"].set_dirty(false);

  EXPECT_EQUAL(source.serialSize(), validTime.serialSize() + 1 + 3
                                    + sourceField.shape(0) * sourceField.shape(1));
  std::vector<double> buffer;
  source.serialize(buffer);
  size_t index = 0;
  target.deserialize(buffer, index);
  EXPECT_EQUAL(index, buffer.size());

  const auto targetView = atlas::array::make_view<double, 2>(target["var"]);
  for (atlas::idx_t jnode = 0; jnode < targetView.shape(0); ++jnode) {
    for (atlas::idx_t jlevel = 0; jlevel < targetView.shape(1); ++jlevel) {
      EXPECT_EQUAL(targetView(jnode, jlevel), 100.0 * jnode + jlevel);
    }
  }
  EXPECT(!target["var"].dirty());
}

}  // namespace

CASE("FieldSet3D serializes only owned points of StructuredColumns, across halo widths") {
  const atlas::Grid grid("O8");
  const atlas::functionspace::StructuredColumns fsHalo1(grid, atlas::option::halo(1));
  const atlas::functionspace::StructuredColumns fsHalo2(grid, atlas::option::halo(2));
  checkOwnedRoundTrip(fsHalo1, fsHalo2);
  checkOwnedRoundTrip(fsHalo2, fsHalo1);
}

CASE("FieldSet3D serializes only owned points of NodeColumns with the halo at the end") {
  const atlas::Grid grid("O8");
  const atlas::MeshGenerator generator("structured", atlas::util::Config("ghost_at_end", true));
  const atlas::Mesh mesh = generator.generate(grid);
  const atlas::functionspace::NodeColumns fs(mesh, atlas::option::halo(1));
  checkOwnedRoundTrip(fs, fs);
}

CASE("FieldSet3D serializes only owned points of NodeColumns with interleaved ghost points") {
  const atlas::Grid grid("O8");
  const atlas::MeshGenerator generator("structured", atlas::util::Config("ghost_at_end", false));
  const atlas::Mesh mesh = generator.generate(grid);
  const atlas::functionspace::NodeColumns fs(mesh, atlas::option::halo(1));
  checkOwnedRoundTrip(fs, fs);
}

CASE("FieldSet3D serializes every point of a Spectral field") {
  const atlas::functionspace::Spectral fs(14, atlas::option::levels(3));
  checkAllOwnedRoundTrip(fs.createField<double>(atlas::option::name("var")),
                         fs.createField<double>(atlas::option::name("var")));
}

CASE("FieldSet3D serializes every point of a field without a function space") {
  const auto makeField = []() {
    return atlas::Field("var", atlas::array::make_datatype<double>(),
                        atlas::array::make_shape(7, 3));
  };
  checkAllOwnedRoundTrip(makeField(), makeField());
}

int main(int argc, char **argv) {
  return eckit::testing::run_tests(argc, argv);
}
