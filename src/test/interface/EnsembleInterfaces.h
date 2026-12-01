/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#ifndef TEST_INTERFACE_ENSEMBLEINTERFACES_H_
#define TEST_INTERFACE_ENSEMBLEINTERFACES_H_

#include <memory>
#include <string>
#include <vector>

#define ECKIT_TESTING_SELF_REGISTER_CASES 0

#include <boost/noncopyable.hpp>

#include "eckit/config/LocalConfiguration.h"
#include "eckit/exception/Exceptions.h"
#include "eckit/mpi/Comm.h"
#include "eckit/testing/Test.h"
#include "oops/base/Geometry.h"
#include "oops/base/Increment.h"
#include "oops/base/IncrementSet.h"
#include "oops/base/State.h"
#include "oops/base/StateSet.h"
#include "oops/base/Variables.h"
#include "oops/mpi/mpi.h"
#include "oops/runs/Test.h"
#include "oops/util/DateTime.h"
#include "oops/util/Logger.h"
#include "test/TestEnvironment.h"

namespace test {

// -----------------------------------------------------------------------------
/*! \brief Fixture for the tests of the State and Increment methods used by ensemble algorithms
 *
 * \details The test runs on T MPI tasks, set by the ctest, and builds ensembles of N members.
 * Every member is a full model field, so like any model field it is spread over several
 * tasks. The T tasks are split into E groups of T/E tasks, and each group holds N/E whole
 * members, spread over its own T/E tasks.
 *
 * Two required options under `ensemble interfaces test:` give these numbers. `ensemble tasks`
 * is E, which must be at least 2 and divide T. `members` is N, which must be a multiple of E.
 *
 * For example, with T = 4, E = 2 and N = 4:
 *
 *   task:      0     1     2     3
 *   group:     0     0     1     1      group 0 is tasks 0-1, group 1 is tasks 2-3
 *   members:   0,1   0,1   2,3   2,3    each group holds 2 members, split over its 2 tasks
 *   patch:     0     1     0     1      the piece of the domain each task holds
 *
 * Each group has its own communicator (comm_member_<group>), and the model's Geometry is built
 * on it. The top-level `geometry:` must therefore be written for T/E tasks. The tasks holding
 * the same patch in every group share an ensemble communicator (patch_member_<patch>) of size
 * E, and ensemble sums are reduced over it. This layout mirrors LocalEnsembleDA.
 */
template <typename MODEL>
class EnsembleInterfacesFixture : private boost::noncopyable {
  typedef oops::Geometry<MODEL> Geometry_;

 public:
  static const eckit::LocalConfiguration & test()       {return getInstance().test_;}
  static const Geometry_                 & memberGeom() {return *getInstance().memberGeom_;}
  static const eckit::mpi::Comm          & commMember() {return *getInstance().commMember_;}
  static const eckit::mpi::Comm          & commEns()    {return *getInstance().commEns_;}
  static const oops::Variables           & incvars()    {return *getInstance().incvars_;}
  static const util::DateTime            & time()       {return *getInstance().time_;}
  static size_t                            members()    {return getInstance().members_;}
  static double                            tolerance()  {return getInstance().tolerance_;}
  static void reset() {
    getInstance().memberGeom_.reset();
    getInstance().incvars_.reset();
    getInstance().time_.reset();
  }

 private:
  static EnsembleInterfacesFixture<MODEL> & getInstance() {
    static EnsembleInterfacesFixture<MODEL> theEnsembleInterfacesFixture;
    return theEnsembleInterfacesFixture;
  }

  EnsembleInterfacesFixture<MODEL>() {
    test_ = eckit::LocalConfiguration(TestEnvironment::config(), "ensemble interfaces test");

    // Split the test's tasks into ensemble task groups
    const eckit::mpi::Comm & world = oops::mpi::world();
    const int ntasks = static_cast<int>(world.size());
    const int ngroups = test_.getInt("ensemble tasks");
    if (ngroups < 2 || ntasks % ngroups != 0) {
      throw eckit::BadValue("ensemble interfaces test: ensemble tasks (" + std::to_string(ngroups)
                            + ") must be at least 2 and divide the number of tasks ("
                            + std::to_string(ntasks) + ")", Here());
    }
    const int nmembers = test_.getInt("members");
    if (nmembers < ngroups || nmembers % ngroups != 0) {
      throw eckit::BadValue("ensemble interfaces test: members (" + std::to_string(nmembers)
                            + ") must be a positive multiple of ensemble tasks ("
                            + std::to_string(ngroups) + ")", Here());
    }
    members_ = static_cast<size_t>(nmembers);
    const int tasksPerGroup = ntasks / ngroups;
    const int myGroup = static_cast<int>(world.rank()) / tasksPerGroup;
    const int myPatch = static_cast<int>(world.rank()) % tasksPerGroup;
    commMember_ = &world.split(myGroup, "comm_member_" + std::to_string(myGroup));
    commEns_ = &world.split(myPatch, "patch_member_" + std::to_string(myPatch));
    ASSERT(static_cast<int>(commMember_->size()) == tasksPerGroup);
    ASSERT(static_cast<int>(commEns_->size()) == ngroups);
    oops::Log::info() << "EnsembleInterfaces test: " << ngroups << " ensemble tasks of "
                      << tasksPerGroup << " tasks each, holding " << nmembers / ngroups
                      << " of the " << nmembers << " members each" << std::endl;

    const eckit::LocalConfiguration geomConf(TestEnvironment::config(), "geometry");
    memberGeom_ = std::make_unique<Geometry_>(geomConf, *commMember_);

    incvars_ = std::make_unique<oops::Variables>(test_, "increment variables");
    time_ = std::make_unique<util::DateTime>(test_.getString("date"));
    tolerance_ = test_.getDouble("tolerance");
  }

  ~EnsembleInterfacesFixture<MODEL>() {}

  eckit::LocalConfiguration          test_;
  const eckit::mpi::Comm *           commMember_ = nullptr;
  const eckit::mpi::Comm *           commEns_ = nullptr;
  std::unique_ptr<Geometry_>         memberGeom_;
  std::unique_ptr<oops::Variables>   incvars_;
  std::unique_ptr<util::DateTime>    time_;
  double                             tolerance_ = 0.0;
  size_t                             members_ = 0;
};

// -----------------------------------------------------------------------------
/// \brief Reads x0 on each member, then broadcasts it so that it is the same everywhere even
/// when a model's file I/O does not give every task the same data on a task-local geometry.
template <typename MODEL>
oops::State<MODEL> readBroadcastState() {
  typedef EnsembleInterfacesFixture<MODEL> Test_;
  oops::State<MODEL> x0(Test_::memberGeom(), eckit::LocalConfiguration(Test_::test(), "state"));
  oops::mpi::broadcast(Test_::commEns(), x0, 0);
  EXPECT(x0.norm() > 0.0);
  return x0;
}

// -----------------------------------------------------------------------------
/// \brief Draws r on member 0 and broadcasts it, so that it is the same everywhere whatever the
/// model's random seeding.
template <typename MODEL>
oops::Increment<MODEL> randomBroadcastIncrement() {
  typedef EnsembleInterfacesFixture<MODEL> Test_;
  oops::Increment<MODEL> rr(Test_::memberGeom(), Test_::incvars(), Test_::time());
  rr.random();
  oops::mpi::broadcast(Test_::commEns(), rr, 0);
  EXPECT(rr.norm() > 0.0);
  return rr;
}

// -----------------------------------------------------------------------------
/*! \brief State::allReduceInPlace test
 *
 * \details Member m (0-based) holds the State (m+1) x0 and sums over the ensemble
 * communicator. The result must be N(N+1)/2 x0 for N members.
 */
template <typename MODEL>
void testStateAllReduceInPlace() {
  typedef EnsembleInterfacesFixture<MODEL> Test_;
  typedef oops::State<MODEL>               State_;

  const eckit::mpi::Comm & commEns = Test_::commEns();
  const State_ x0 = readBroadcastState<MODEL>();

  const double nn = static_cast<double>(commEns.size());
  State_ xx(x0);
  xx.zero();
  xx.accumul(static_cast<double>(commEns.rank() + 1), x0);
  State_ expected(x0);
  expected.zero();
  expected.accumul(nn * (nn + 1.0) / 2.0, x0);

  xx.allReduceInPlace(commEns);

  xx.accumul(-1.0, expected);
  EXPECT(xx.norm() <= Test_::tolerance() * expected.norm());
}

// -----------------------------------------------------------------------------
/*! \brief Increment::allReduceInPlace test
 *
 * \details Member m (0-based) holds the Increment (m+1) r, with r random, and sums over the
 * ensemble communicator. The result must be N(N+1)/2 r for N members.
 */
template <typename MODEL>
void testIncrementAllReduceInPlace() {
  typedef EnsembleInterfacesFixture<MODEL> Test_;
  typedef oops::Increment<MODEL>           Increment_;

  const eckit::mpi::Comm & commEns = Test_::commEns();
  const Increment_ rr = randomBroadcastIncrement<MODEL>();

  const double nn = static_cast<double>(commEns.size());
  Increment_ dx(rr);
  dx *= static_cast<double>(commEns.rank() + 1);
  Increment_ expected(rr);
  expected *= nn * (nn + 1.0) / 2.0;

  dx.allReduceInPlace(commEns);

  dx -= expected;
  EXPECT(dx.norm() <= Test_::tolerance() * expected.norm());
}

// -----------------------------------------------------------------------------
/*! \brief StateSet::ens_mean test over members distributed across the ensemble communicator
 *
 * \details Member m (0-based) of an N-member StateSet, distributed over the ensemble tasks, is
 * (m+1) x0. The ensemble mean must be (N+1)/2 x0.
 */
template <typename MODEL>
void testStateSetEnsMean() {
  typedef EnsembleInterfacesFixture<MODEL> Test_;
  typedef oops::State<MODEL>               State_;
  typedef oops::StateSet<MODEL>            StateSet_;

  const eckit::mpi::Comm & commEns = Test_::commEns();
  const State_ x0 = readBroadcastState<MODEL>();

  const size_t nmembers = Test_::members();
  std::vector<int> members(nmembers);
  for (size_t jm = 0; jm < nmembers; ++jm) {
    members[jm] = static_cast<int>(jm);
  }
  StateSet_ ens(Test_::memberGeom(), x0.variables(), {x0.validTime()},
                oops::mpi::myself(), members, commEns);
  EXPECT(ens.local_ens_size() == nmembers / commEns.size());
  for (size_t jm = 0; jm < ens.local_ens_size(); ++jm) {
    ens(0, jm).zero();
    ens(0, jm).accumul(static_cast<double>(ens.local_ens()[jm] + 1), x0);
  }

  const StateSet_ mean = ens.ens_mean();

  const double nn = static_cast<double>(nmembers);
  State_ diff(mean[0]);
  diff.accumul(-(nn + 1.0) / 2.0, x0);
  EXPECT(diff.norm() <= Test_::tolerance() * mean[0].norm());
}

// -----------------------------------------------------------------------------
/*! \brief IncrementSet::ens_mean and ens_var test over members distributed across the
 * ensemble communicator
 *
 * \details Member m (0-based) of an N-member IncrementSet, distributed over the ensemble
 * tasks, is (m+1) r. The ensemble mean must be (N+1)/2 r, and the ensemble
 * variance, with the 1/(N-1) normalization, N(N+1)/12 r∘r.
 */
template <typename MODEL>
void testIncrementSetEnsMeanAndVar() {
  typedef EnsembleInterfacesFixture<MODEL> Test_;
  typedef oops::Increment<MODEL>           Increment_;
  typedef oops::IncrementSet<MODEL>        IncrementSet_;

  const eckit::mpi::Comm & commEns = Test_::commEns();
  const Increment_ rr = randomBroadcastIncrement<MODEL>();

  const size_t nmembers = Test_::members();
  std::vector<int> members(nmembers);
  for (size_t jm = 0; jm < nmembers; ++jm) {
    members[jm] = static_cast<int>(jm);
  }
  IncrementSet_ ens(Test_::memberGeom(), Test_::incvars(), {Test_::time()},
                    oops::mpi::myself(), members, commEns);
  EXPECT(ens.local_ens_size() == nmembers / commEns.size());
  for (size_t jm = 0; jm < ens.local_ens_size(); ++jm) {
    ens(0, jm) = rr;
    ens(0, jm) *= static_cast<double>(ens.local_ens()[jm] + 1);
  }

  const IncrementSet_ mean = ens.ens_mean();
  const IncrementSet_ var = ens.ens_var();

  const double nn = static_cast<double>(nmembers);
  Increment_ expectedMean(rr);
  expectedMean *= (nn + 1.0) / 2.0;
  Increment_ diffMean(mean[0]);
  diffMean -= expectedMean;
  EXPECT(diffMean.norm() <= Test_::tolerance() * expectedMean.norm());

  Increment_ expectedVar(rr);
  expectedVar.schur_product_with(rr);
  expectedVar *= nn * (nn + 1.0) / 12.0;
  Increment_ diffVar(var[0]);
  diffVar -= expectedVar;
  EXPECT(diffVar.norm() <= Test_::tolerance() * expectedVar.norm());
}

// =============================================================================

template <typename MODEL>
class EnsembleInterfaces : public oops::Test {
 public:
  using oops::Test::Test;
  virtual ~EnsembleInterfaces() {EnsembleInterfacesFixture<MODEL>::reset();}

 private:
  std::string testid() const override {return "test::EnsembleInterfaces<" + MODEL::name() + ">";}

  void register_tests() const override {
    std::vector<eckit::testing::Test>& ts = eckit::testing::specification();

    ts.emplace_back(CASE("interface/EnsembleInterfaces/testStateAllReduceInPlace")
      { testStateAllReduceInPlace<MODEL>(); });
    ts.emplace_back(CASE("interface/EnsembleInterfaces/testIncrementAllReduceInPlace")
      { testIncrementAllReduceInPlace<MODEL>(); });
    ts.emplace_back(CASE("interface/EnsembleInterfaces/testStateSetEnsMean")
      { testStateSetEnsMean<MODEL>(); });
    ts.emplace_back(CASE("interface/EnsembleInterfaces/testIncrementSetEnsMeanAndVar")
      { testIncrementSetEnsMeanAndVar<MODEL>(); });

    // TODO(core team): test State::transpose, which also needs the ensemble communicators, here.
  }

  void clear() const override {}
};

// -----------------------------------------------------------------------------

}  // namespace test

#endif  // TEST_INTERFACE_ENSEMBLEINTERFACES_H_
