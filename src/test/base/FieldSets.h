/*
 * (C) Crown Copyright 2024 Met Office
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <iostream>
#include <memory>
#include <string>
#include <vector>

#define ECKIT_TESTING_SELF_REGISTER_CASES 0

#include "atlas/field.h"
#include "atlas/grid.h"

#include "eckit/config/LocalConfiguration.h"
#include "eckit/testing/Test.h"

#include "oops/base/FieldSet3D.h"
#include "oops/base/FieldSets.h"
#include "oops/base/Variables.h"
#include "oops/mpi/mpi.h"
#include "oops/runs/Test.h"
#include "oops/util/DateTime.h"
#include "oops/util/FieldSetOperations.h"
#include "oops/util/FunctionSpaceHelpers.h"
#include "oops/util/Logger.h"
#include "oops/util/ParallelFieldSetIO.h"
#include "test/TestEnvironment.h"

namespace test {

// -----------------------------------------------------------------------------
/// \brief Tests FieldSets read ctor
void testFieldSets() {
  const eckit::Configuration & config = TestEnvironment::config();

  // Setup atlas FunctionSpace
  const auto & commGeom = oops::mpi::world();

  const auto fspaceConfig(config.getSubConfiguration("functionspace"));

  atlas::Grid grid{};
  atlas::grid::Partitioner partitioner{};
  atlas::Mesh mesh{};
  atlas::FunctionSpace functionspace{};
  atlas::FieldSet fieldset{};

  util::setupFunctionSpace(commGeom, fspaceConfig, grid, partitioner,
                           mesh, functionspace, fieldset);

  // Read times
  const util::DateTime date(config.getString("date"));
  const std::vector<util::DateTime> dates({date});

  // Create two random oops FieldSet3D
  std::vector<std::string> varnames(config.getStringVector("variables"));
  std::vector<std::size_t> varSizes(config.getUnsignedVector("variable sizes"));
  oops::Variables vars;
  for (size_t ivar = 0; ivar < varnames.size(); ivar++) {
    eckit::LocalConfiguration conf;
    conf.set("levels", varSizes[ivar]);
    vars.push_back(oops::Variable(varnames[ivar], conf));
  }

  oops::Log::info() << "before init" << std::endl;
  oops::FieldSet3D fset1(date, commGeom);
  oops::Log::info() << "before rand" << std::endl;
  fset1.randomInit(functionspace, vars);
  oops::Log::info() << "before init" << std::endl;
  oops::FieldSet3D fset2(date, commGeom);
  oops::Log::info() << "before rand" << std::endl;
  fset2.randomInit(functionspace, vars);

  oops::FieldSet3D piofset1(date, commGeom);
  piofset1.deepCopy(fset1);
  oops::FieldSet3D piofset2(date, commGeom);
  piofset2.deepCopy(fset2);


  // Write to file
  const auto ioConfig = config.getSubConfiguration("input output members 1");
  const auto members = ioConfig.getSubConfigurations("members");
  ASSERT(members.size() == 2);
  fset1.write(members[0]);
  fset2.write(members[1]);

  // Write to file using parallel IO
  const auto pioConfig = config.getSubConfiguration("parallel io input output members 1");
  const auto piomembers = pioConfig.getSubConfigurations("members");
  // TODO(tom-j-h): once Atlas #264 available, use functionSpace rather than
  // casting to the underlying functionspace
  // See oops issue #2963
  auto fs = atlas::functionspace::StructuredColumns(functionspace);
  const auto io = util::ParallelFieldSetIO(fs, fs.grid().name());
  oops::Log::info() << "before pio write" << std::endl;
  piofset1.write(piomembers[0], io);
  piofset2.write(piomembers[1], io);

  oops::Log::info() << "before FieldSet() read ctor and member list" << std::endl;
  oops::FieldSets fsets(functionspace, vars, dates, ioConfig, commGeom);

  oops::Log::info() << "before FieldSet() pio read ctor and member list" << std::endl;
  oops::FieldSets piofsets(functionspace, vars, io, dates, pioConfig, commGeom);

  // Compare fieldsets
  ASSERT(dates.size() == 1);
  const size_t it = 0;
  fsets(it, 0) -= fset1;
  EXPECT_EQUAL(fsets(it, 0).norm(vars), 0.0);
  fsets(it, 1) -= fset2;
  EXPECT_EQUAL(fsets(it, 1).norm(vars), 0.0);

  piofsets(it, 0) -= piofset1;
  EXPECT_EQUAL(piofsets(it, 0).norm(vars), 0.0);
  piofsets(it, 1) -= piofset2;
  EXPECT_EQUAL(piofsets(it, 1).norm(vars), 0.0);

  // Read back in using FieldSets() read ctor and member template
  const auto ioConfig2 = config.getSubConfiguration("input output members 2");
  oops::Log::info() << "before FieldSet() read ctor and member template" << std::endl;
  oops::FieldSets fsets2(functionspace, vars, dates, ioConfig2, commGeom);

  const auto pioConfig2 = config.getSubConfiguration("parallel io input output members 2");
  oops::Log::info() << "before FieldSet() pio read ctor and member template" << std::endl;
  oops::FieldSets piofsets2(functionspace, vars, io, dates, pioConfig2, commGeom);

  // Compare fieldsets
  fsets2(it, 0) -= fset1;
  EXPECT_EQUAL(fsets2(it, 0).norm(vars), 0.0);
  fsets2(it, 1) -= fset2;
  EXPECT_EQUAL(fsets2(it, 1).norm(vars), 0.0);

  piofsets2(it, 0) -= fset1;
  EXPECT_EQUAL(fsets2(it, 0).norm(vars), 0.0);
  piofsets2(it, 1) -= fset2;
  EXPECT_EQUAL(fsets2(it, 1).norm(vars), 0.0);
}
// -----------------------------------------------------------------------------
/// \brief Tests FieldSet3D::deepCopy: in place when the fields match and are not shared,
///        by reallocation otherwise
void testDeepCopy() {
  const eckit::Configuration & config = TestEnvironment::config();
  const auto & commGeom = oops::mpi::world();

  atlas::Grid grid{};
  atlas::grid::Partitioner partitioner{};
  atlas::Mesh mesh{};
  atlas::FunctionSpace functionspace{};
  atlas::FieldSet fieldset{};
  util::setupFunctionSpace(commGeom, config.getSubConfiguration("functionspace"), grid,
                           partitioner, mesh, functionspace, fieldset);

  const util::DateTime date(config.getString("date"));
  std::vector<std::string> varnames(config.getStringVector("variables"));
  std::vector<std::size_t> varSizes(config.getUnsignedVector("variable sizes"));
  oops::Variables vars;
  for (size_t ivar = 0; ivar < varnames.size(); ivar++) {
    eckit::LocalConfiguration conf;
    conf.set("levels", varSizes[ivar]);
    vars.push_back(oops::Variable(varnames[ivar], conf));
  }

  oops::FieldSet3D source(date, commGeom);
  source.randomInit(functionspace, vars);
  source.fieldSet()[0].metadata().set("deep copy test", 1);
  source.fieldSet().metadata().set("deep copy test", 2);

  // Same fields, not shared: data copied into the existing arrays, metadata copied
  oops::FieldSet3D target(date, commGeom);
  target.init(functionspace, vars, 0.0);
  std::vector<void *> storage;
  for (auto & field : target.fieldSet()) {
    storage.push_back(field.storage());
  }
  target.fieldSet()[0].metadata().set("target only", true);
  source.fieldSet()[0].set_dirty(false);
  target.fieldSet()[0].set_dirty(true);
  target.deepCopy(source);
  for (size_t jf = 0; jf < storage.size(); ++jf) {
    EXPECT(target.fieldSet()[jf].storage() == storage[jf]);
  }
  EXPECT_EQUAL(target.fieldSet()[0].metadata().getInt("deep copy test"), 1);
  EXPECT_EQUAL(target.fieldSet().metadata().getInt("deep copy test"), 2);
  // The metadata are replaced as by a clone, so a key only the target had is dropped and the
  // dirty flag is the source's.
  EXPECT(!target.fieldSet()[0].metadata().has("target only"));
  EXPECT(!target.fieldSet()[0].dirty());
  target -= source;
  EXPECT_EQUAL(target.norm(vars), 0.0);

  // Fields shared with another FieldSet3D: reallocated, the other one is left untouched
  oops::FieldSet3D shared(date, commGeom);
  shared.init(functionspace, vars, 0.0);
  oops::FieldSet3D alias(date, commGeom);
  alias.shallowCopy(shared);
  shared.deepCopy(source);
  EXPECT(shared.fieldSet()[0].storage() != alias.fieldSet()[0].storage());
  EXPECT_EQUAL(alias.norm(vars), 0.0);
  shared -= source;
  EXPECT_EQUAL(shared.norm(vars), 0.0);

  // FieldSet held through another atlas::FieldSet handle: reallocated, the handle is left
  // untouched
  oops::FieldSet3D handled(date, commGeom);
  handled.init(functionspace, vars, 0.0);
  atlas::FieldSet handle = handled.fieldSet();
  handled.deepCopy(source);
  EXPECT(handled.fieldSet()[0].storage() != handle[0].storage());
  EXPECT_EQUAL(util::normFieldSet(handle, vars.variables(), commGeom), 0.0);

  // A single field shared with another FieldSet3D: reallocated, the shared field is left
  // untouched
  oops::FieldSet3D partial(date, commGeom);
  partial.init(functionspace, vars, 0.0);
  oops::FieldSet3D partialAlias(date, commGeom);
  partialAlias.add(partial.fieldSet()[1]);
  partial.deepCopy(source);
  EXPECT(partial.fieldSet()[1].storage() != partialAlias.fieldSet()[0].storage());
  EXPECT_EQUAL(partialAlias.norm(partialAlias.variables()), 0.0);

  // Different variables: the target takes the source's fields
  oops::Variables firstVar;
  firstVar.push_back(vars[0]);
  oops::FieldSet3D other(date, commGeom);
  other.init(functionspace, firstVar, 0.0);
  other.deepCopy(source);
  EXPECT(other.variables() == source.variables());
  other -= source;
  EXPECT_EQUAL(other.norm(vars), 0.0);

  // Copy onto itself
  oops::FieldSet3D self(source);
  std::vector<void *> selfStorage;
  for (auto & field : self.fieldSet()) {
    selfStorage.push_back(field.storage());
  }
  self.deepCopy(self);
  for (size_t jf = 0; jf < selfStorage.size(); ++jf) {
    EXPECT(self.fieldSet()[jf].storage() == selfStorage[jf]);
  }
  self -= source;
  EXPECT_EQUAL(self.norm(vars), 0.0);
}
// -----------------------------------------------------------------------------

class FieldSets : public oops::Test {
 public:
  using oops::Test::Test;
  virtual ~FieldSets() = default;

 private:
  std::string testid() const override {return "test::FieldSets";}

  void register_tests() const override {
    std::vector<eckit::testing::Test>& ts = eckit::testing::specification();

    ts.emplace_back(CASE("base/FieldSets/testFieldSets")
      { testFieldSets(); });
    ts.emplace_back(CASE("base/FieldSets/testDeepCopy")
      { testDeepCopy(); });
  }

  void clear() const override {}
};

// -----------------------------------------------------------------------------

}  // namespace test
