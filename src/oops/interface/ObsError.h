/*
 * (C) Crown copyright 2021, Met Office
 * (C) Copyright 2025 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <memory>
#include <string>

#include "oops/base/ObsSpace.h"
#include "oops/base/ObsVector.h"
#include "oops/interface/GeoVaLs.h"
#include "oops/interface/ObsDataVector.h"
#include "oops/interface/ObsDiagnostics.h"
#include "oops/util/ObjectCounter.h"
#include "oops/util/Printable.h"

namespace oops {

// -----------------------------------------------------------------------------
/// \brief Wrapper class for OBS-specific implementations of the ObsError interface.
template <typename OBS>
class ObsError : public util::Printable,
                 private util::ObjectCounter<ObsError<OBS> > {
  typedef typename OBS::ObsError    ObsError_;
  typedef ObsDataVector<OBS, float> ObsDataFloat_;
  typedef ObsDataVector<OBS, int>   ObsDataInt_;
  typedef ObsDiagnostics<OBS>       ObsDiags_;
  typedef ObsSpace<OBS>             ObsSpace_;
  typedef ObsVector<OBS>            ObsVector_;
  typedef GeoVaLs<OBS>              GeoVaLs_;

 public:
  static const std::string classname() {return "oops::ObsError";}

  ObsError(const eckit::Configuration &, const ObsSpace_ &);
  ~ObsError();
  ObsError(const ObsError &) = delete;
  ObsError(ObsError &&) = default;
  ObsError& operator=(const ObsError &) = delete;
  ObsError& operator=(ObsError &&) = default;

  void multiply(ObsVector_ &) const;
  void inverseMultiply(ObsVector_ &) const;
  void randomize(ObsVector_ &) const;

  // filters
  void preFilter(const int);
  void priorFilter(const GeoVaLs_ &);
  void postFilter(const GeoVaLs_ &, const ObsVector_ &, const ObsVector_ &, const ObsDiags_ &);
  Variables requiredVars() const;
  ObsVariables requiredHdiagnostics() const;
  /// Finalize R once QC is complete
  void finalize();

  /// Called when new obs have been appended to the ObsSpace (continuous DA)
  void obsAppended();

  double getRMSE() const;
  ObsVector_ obserrors() const;
  ObsVector_ inverseVariance() const;
  ObsDataInt_ qcflags() const;

  void localize(ObsVector_ &) const;
  int localDim() const;
  Eigen::MatrixXf localInverseMultiply(const Eigen::MatrixXf &) const;
  Eigen::VectorXd local_invVarR() const;

 private:
  void print(std::ostream &) const;

  std::unique_ptr<ObsError_> error_;
  const ObsSpace_ & obspace_;
  const eckit::mpi::Comm & timeComm_;
  int iter_;
};

// -----------------------------------------------------------------------------

template <typename OBS>
ObsError<OBS>::ObsError(const eckit::Configuration & conf, const ObsSpace_ & os)
  : obspace_(os), timeComm_(os.timeComm()), iter_(-1)
{
  Log::trace() << "ObsError<OBS>::ObsError starting" << std::endl;
  util::Timer timer(classname(), "ObsError");
  error_ = std::make_unique<ObsError_> (conf, os.obsspace());
  Log::trace() << "ObsError<OBS>::ObsError done" << std::endl;
}

// -----------------------------------------------------------------------------

template <typename OBS>
ObsError<OBS>::~ObsError() {
  Log::trace() << "ObsError<OBS>::~ObsError starting" << std::endl;
  util::Timer timer(classname(), "~ObsError");
  error_.reset();
  Log::trace() << "ObsError<OBS>::~ObsError done" << std::endl;
}

// -----------------------------------------------------------------------------

template <typename OBS>
void ObsError<OBS>::multiply(ObsVector_ & dy) const {
  Log::trace() << "ObsError<OBS>::multiply starting" << std::endl;
  util::Timer timer(classname(), "multiply");
  error_->multiply(dy.obsvector());
  Log::trace() << "ObsError<OBS>::multiply done" << std::endl;
}

// -----------------------------------------------------------------------------

template <typename OBS>
void ObsError<OBS>::inverseMultiply(ObsVector_ & dy) const {
  Log::trace() << "ObsError<OBS>::inverseMultiply starting" << std::endl;
  util::Timer timer(classname(), "inverseMultiply");
  error_->inverseMultiply(dy.obsvector());
  Log::trace() << "ObsError<OBS>::inverseMultiply done" << std::endl;
}

// -----------------------------------------------------------------------------

template <typename OBS>
void ObsError<OBS>::randomize(ObsVector_ & dy) const {
  Log::trace() << "ObsError<OBS>::randomize starting" << std::endl;
  util::Timer timer(classname(), "randomize");
  error_->randomize(dy.obsvector());
  Log::trace() << "ObsError<OBS>::randomize done" << std::endl;
}

// -----------------------------------------------------------------------------

template <typename OBS>
void ObsError<OBS>::preFilter(const int iter) {
  Log::trace() << "ObsError<OBS>::preProcess starting" << std::endl;
  util::Timer timer(classname(), "preProcess");

  iter_ = iter;
  eckit::LocalConfiguration filterConf;
  eckit::LocalConfiguration tmpconf;
  for (const std::string key : {"obs filters", "obs pre filters",
                                "obs prior filters", "obs post filters"}) {
    if (obspace_.obs_config().get(key, tmpconf)) filterConf.set(key, tmpconf);
  }

  error_->preFilter(filterConf, iter);
  Log::trace() << "ObsError<OBS>::preProcess done" << std::endl;
}

// -----------------------------------------------------------------------------

template <typename OBS>
void ObsError<OBS>::priorFilter(const GeoVaLs_ & gv) {
  Log::trace() << "ObsError<OBS>::priorFilter starting" << std::endl;
  util::Timer timer(classname(), "priorFilter");
  error_->priorFilter(gv.geovals());
  Log::trace() << "ObsError<OBS>::priorFilter done" << std::endl;
}

// -----------------------------------------------------------------------------

template <typename OBS>
void ObsError<OBS>::postFilter(const GeoVaLs_ & gv, const ObsVector_ & hofx,
                               const ObsVector_ & bias, const ObsDiags_ & diags) {
  Log::trace() << "ObsError<OBS>::postFilter starting" << std::endl;
  util::Timer timer(classname(), "postFilter");
  error_->postFilter(gv.geovals(), hofx.obsvector(), bias.obsvector(), diags.obsdiagnostics());
  Log::trace() << "ObsError<OBS>::postFilter done" << std::endl;
}

// -----------------------------------------------------------------------------

template <typename OBS>
void ObsError<OBS>::finalize() {
  Log::trace() << "ObsError<OBS>::finalize starting" << std::endl;
  util::Timer timer(classname(), "finalize");
  error_->finalize();
  Log::trace() << "ObsError<OBS>::finalize done" << std::endl;
}

// -----------------------------------------------------------------------------

template <typename OBS>
Variables ObsError<OBS>::requiredVars() const {
  Log::trace() << "ObsError<OBS>::requiredVars starting" << std::endl;
  util::Timer timer(classname(), "requiredVars");
  return error_->requiredVars();
}

// -----------------------------------------------------------------------------

template <typename OBS>
ObsVariables ObsError<OBS>::requiredHdiagnostics() const {
  Log::trace() << "ObsError<OBS>::requiredHdiagnostics starting" << std::endl;
  util::Timer timer(classname(), "requiredHdiagnostics");
  return error_->requiredHdiagnostics();
}

// -----------------------------------------------------------------------------

template <typename OBS>
double ObsError<OBS>::getRMSE() const {
  Log::trace() << "ObsError<OBS>::getRMSE starting" << std::endl;
  util::Timer timer(classname(), "getRMSE");
  // get rmse from wrapped oops obsvector which knows how
  // to do time communication across 4denvar sub windows
  return this->obserrors().rms();
}

// -----------------------------------------------------------------------------

template <typename OBS>
ObsVector<OBS> ObsError<OBS>::obserrors() const {
  Log::trace() << "ObsError<OBS>::obserrors starting" << std::endl;
  util::Timer timer(classname(), "obserrors");
  return ObsVector<OBS>(error_->getObsErrors(), timeComm_);
}

// -----------------------------------------------------------------------------

template <typename OBS>
ObsDataVector<OBS, int> ObsError<OBS>::qcflags() const {
  Log::trace() << "ObsError<OBS>::qcflags starting" << std::endl;
  util::Timer timer(classname(), "qcflags");
  return ObsDataInt_(error_->qcflags());
}

// -----------------------------------------------------------------------------

template <typename OBS>
void ObsError<OBS>::obsAppended() {
  Log::trace() << "ObsError<OBS>::obsAppended starting" << std::endl;
  util::Timer timer(classname(), "obsAppended");
  error_->obsAppended();
  Log::trace() << "ObsError<OBS>::obsAppended done" << std::endl;
}

// -----------------------------------------------------------------------------

template <typename OBS>
ObsVector<OBS> ObsError<OBS>::inverseVariance() const {
  Log::trace() << "ObsError<OBS>::inverseVariance starting" << std::endl;
  util::Timer timer(classname(), "inverseVariance");
  return ObsVector<OBS>(error_->getInverseVariance(), timeComm_);
}

// -----------------------------------------------------------------------------

template <typename OBS>
void ObsError<OBS>::localize(ObsVector_ & locvector) const {
  Log::trace() << "ObsError<OBS>::localize starting" << std::endl;
  util::Timer timer(classname(), "localize");
  error_->localize(locvector.obsvector());
  Log::trace() << "ObsError<OBS>::localize done" << std::endl;
}

// -----------------------------------------------------------------------------

template <typename OBS>
int ObsError<OBS>::localDim() const {
  Log::trace() << "ObsError<OBS>::localDim starting" << std::endl;
  util::Timer timer(classname(), "localDim");
  return error_->localDim();
}

// -----------------------------------------------------------------------------

template <typename OBS>
Eigen::MatrixXf ObsError<OBS>::localInverseMultiply(const Eigen::MatrixXf & zz) const {
  Log::trace() << "ObsError<OBS>::localInverseMultiply starting" << std::endl;
  util::Timer timer(classname(), "localInverseMultiply");
  return error_->localInverseMultiply(zz);
}

// -----------------------------------------------------------------------------

template <typename OBS>
Eigen::VectorXd ObsError<OBS>::local_invVarR() const {
  Log::trace() << "ObsError<OBS>::local_invVarR starting" << std::endl;
  util::Timer timer(classname(), "local_invVarR");
  return error_->local_invVarR();
}

// -----------------------------------------------------------------------------

template<typename OBS>
void ObsError<OBS>::print(std::ostream & os) const {
  Log::trace() << "ObsError<OBS>::print starting" << std::endl;
  os << *error_;
  Log::trace() << "ObsError<OBS>::print done" << std::endl;
}

// -----------------------------------------------------------------------------

}  // namespace oops
