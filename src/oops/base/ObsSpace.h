/*
 * (C) Copyright 2009-2016 ECMWF.
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#pragma once

#include "eckit/config/LocalConfiguration.h"
#include "eckit/mpi/Comm.h"

#include "oops/interface/ObsSpace.h"
#include "oops/util/DateTime.h"
#include "oops/util/Duration.h"
#include "oops/util/TimeWindow.h"

namespace oops {

// -----------------------------------------------------------------------------
/// Base class for observation spaces.
template <typename OBS>
class ObsSpace : public interface::ObsSpace<OBS> {
 public:
  ObsSpace(const eckit::Configuration &, const eckit::mpi::Comm &,
           const util::TimeWindow &, const eckit::Configuration &,
           const eckit::mpi::Comm & time = oops::mpi::myself());

  virtual ~ObsSpace() {}

  const eckit::Configuration & obs_config() const {return obsconf_;}

  eckit::LocalConfiguration operator_config() const {
    return eckit::LocalConfiguration(obsconf_, "obs operator");
  }

  const eckit::LocalConfiguration obserror_config() const {
    return obsconf_.getSubConfiguration("obs error");
  }

 private:
  eckit::LocalConfiguration obsconf_;
};

// -----------------------------------------------------------------------------

template <typename OBS>
ObsSpace<OBS>::ObsSpace(const eckit::Configuration & config, const eckit::mpi::Comm & comm,
                        const util::TimeWindow & timeWindow, const eckit::Configuration & oconf,
                        const eckit::mpi::Comm & time)
  : interface::ObsSpace<OBS>(config, comm, timeWindow, time), obsconf_(oconf)
{}

// -----------------------------------------------------------------------------

}  // namespace oops
