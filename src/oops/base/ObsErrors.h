/*
 * (C) Copyright 2009-2016 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#ifndef OOPS_BASE_OBSERRORS_H_
#define OOPS_BASE_OBSERRORS_H_

#include <memory>
#include <string>
#include <vector>

#include <boost/noncopyable.hpp>

#include "eckit/config/LocalConfiguration.h"

#include "oops/base/Departures.h"
#include "oops/base/ObsSpaces.h"
#include "oops/interface/ObsDataVector.h"
#include "oops/interface/ObsError.h"
#include "oops/interface/ObsVector.h"
#include "oops/util/Printable.h"

namespace oops {

// -----------------------------------------------------------------------------
/// \brief Container for ObsErrors for all observation types that are used in DA
template <typename OBS>
class ObsErrors : public util::Printable,
                  private boost::noncopyable {
  typedef Departures<OBS>                Departures_;
  typedef ObsDataVector<OBS, float>      ObsDataFloat_;
  typedef ObsDataVector<OBS, int>        ObsDataInt_;
  typedef ObsError<OBS>                  ObsError_;
  typedef ObsSpace<OBS>                  ObsSpace_;
  typedef ObsSpaces<OBS>                 ObsSpaces_;
  typedef ObsVector<OBS>                 ObsVector_;

 public:
  static const std::string classname() {return "oops::ObsErrors";}

  explicit ObsErrors(const ObsSpaces_ &,
                     const eckit::Configuration & groups = eckit::LocalConfiguration());

  /// Accessor and size
  size_t size() const {return err_.size();}
  ObsError_ & operator[](const size_t ii) {return err_.at(ii);}
  const ObsError_ & operator[](const size_t ii) const {return err_.at(ii);}

  /// Multiply a Departure by \f$R\f$
  void multiply(Departures_ &) const;
  /// Multiply a Departure by \f$R^{-1}\f$
  void inverseMultiply(Departures_ &) const;
  /// Generate random perturbation
  void randomize(Departures_ &) const;

  /// Finalize R
  void finalize();
  void obsAppended();

  /// returns inverse of observation error variance
  Departures_ inverseVariance() const;
  const std::vector<ObsDataInt_> & qcflags() const;

  /// Local R matrix
  void localize(Departures_ &) const;
  Eigen::MatrixXd localInverseMultiply(const Eigen::MatrixXf &) const;
  Eigen::VectorXd local_invVarR() const;

 private:
  void print(std::ostream &) const override;
  std::vector<ObsError_> err_;
  const ObsSpaces_ & os_;
  mutable std::vector<ObsDataInt_> qcflags_;  // extra copy to remove later
};

// -----------------------------------------------------------------------------

template <typename OBS>
ObsErrors<OBS>::ObsErrors(const ObsSpaces_ & os, const eckit::Configuration & groups)
  : err_(), os_(os)
{
  err_.reserve(os.size());
  for (const std::shared_ptr<ObsSpace_> & obspace : os) {
    eckit::LocalConfiguration errconf(obspace->obserror_config());
    for (const std::string key : {"initial obs error group", "initial qc group"}) {
      if (groups.has(key)) errconf.set(key, groups.getString(key));
    }
    err_.emplace_back(errconf, *obspace);
  }
}

// -----------------------------------------------------------------------------

template <typename OBS>
void ObsErrors<OBS>::multiply(Departures_ & dy) const {
  for (size_t jj = 0; jj < err_.size(); ++jj) {
    err_[jj].multiply(dy[jj]);
  }
}

// -----------------------------------------------------------------------------

template <typename OBS>
void ObsErrors<OBS>::inverseMultiply(Departures_ & dy) const {
  for (size_t jj = 0; jj < err_.size(); ++jj) {
    err_[jj].inverseMultiply(dy[jj]);
  }
}

// -----------------------------------------------------------------------------

template <typename OBS>
void ObsErrors<OBS>::randomize(Departures_ & dy) const {
  for (size_t jj = 0; jj < err_.size(); ++jj) {
    err_[jj].randomize(dy[jj]);
  }
}

// -----------------------------------------------------------------------------

template <typename OBS>
void ObsErrors<OBS>::obsAppended() {
  for (auto & err : err_) {
    err.obsAppended();
  }
}

// -----------------------------------------------------------------------------

template <typename OBS>
const std::vector<ObsDataVector<OBS, int>> & ObsErrors<OBS>::qcflags() const {
  qcflags_.clear();
  for (auto & err : err_) {
    qcflags_.push_back(err.qcflags());
  }
  return qcflags_;
}

// -----------------------------------------------------------------------------

template <typename OBS>
void ObsErrors<OBS>::finalize() {
  for (auto & err : err_) {
    err.finalize();
  }
}

// -----------------------------------------------------------------------------

template <typename OBS>
Departures<OBS> ObsErrors<OBS>::inverseVariance() const {
  Departures_ invvar(os_);
  for (size_t jj = 0; jj < err_.size(); ++jj) {
    invvar[jj] = err_[jj].inverseVariance();
  }
  return invvar;
}

// -----------------------------------------------------------------------------

template <typename OBS>
void ObsErrors<OBS>::localize(Departures_ & locvector) const {
  for (size_t jj = 0; jj < err_.size(); ++jj) {
    err_[jj].localize(locvector[jj]);
  }
}

// -----------------------------------------------------------------------------

template <typename OBS>
Eigen::MatrixXd ObsErrors<OBS>::localInverseMultiply(const Eigen::MatrixXf & zz) const {
  size_t i_obs = 0;
  Eigen::MatrixXf zz_jj;
  Eigen::MatrixXf zzRinv(zz.rows(), zz.cols());
  for (size_t jj = 0; jj < err_.size(); ++jj) {
    // get components of zz from this obs space.
    // Assumption is that ordering of obs spaces is consistent between
    // zz and this object.
    zz_jj = zz.block(0, i_obs, zz.rows(), err_[jj].localDim());
    zzRinv.block(0, i_obs, zz.rows(), err_[jj].localDim()) =
        err_[jj].localInverseMultiply(zz_jj);
    i_obs += err_[jj].localDim();
  }

  return zzRinv.cast<double>();
}

// -----------------------------------------------------------------------------

template <typename OBS>
Eigen::VectorXd ObsErrors<OBS>::local_invVarR() const {
  size_t size = 0;
  for (size_t jj = 0; jj < err_.size(); ++jj) {
    size += err_[jj].local_invVarR().size();
  }
  Eigen::VectorXd local_invVar(size);
  size_t offset = 0;
  for (size_t jj = 0; jj < err_.size(); ++jj) {
    size_t size_jj = err_[jj].local_invVarR().size();
    local_invVar.middleRows(offset, size_jj) = err_[jj].local_invVarR();
    offset += size_jj;
  }
  return local_invVar;
}

// -----------------------------------------------------------------------------

template<typename OBS>
void ObsErrors<OBS>::print(std::ostream & os) const {
  for (size_t jj = 0; jj < err_.size(); ++jj) os << err_[jj] << std::endl;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_OBSERRORS_H_
