/*
 * (C) Copyright 2025 UCAR.
 * 
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0. 
 */

#ifndef LORENZ95_OBSERRORDIAGONAL95_H_
#define LORENZ95_OBSERRORDIAGONAL95_H_

#include <Eigen/Dense>
#include <memory>
#include <string>

#include <boost/noncopyable.hpp>

#include "eckit/config/Configuration.h"

#include "oops/base/ObsVariables.h"
#include "oops/base/ObsVector.h"
#include "oops/base/Variables.h"
#include "oops/util/ObjectCounter.h"
#include "oops/util/Printable.h"

#include "lorenz95/ObsData1D.h"
#include "lorenz95/ObsTable.h"
#include "lorenz95/ObsVec1D.h"

namespace lorenz95 {

// Forward declarations
class ObsDiags1D;
class GomL95;

class ObsErrorDiagonal95 : public util::Printable,
                           private boost::noncopyable,
                           private util::ObjectCounter<ObsErrorDiagonal95> {
 public:
  static const std::string classname() {return "lorenz95::ObsErrorDiagonal95";}

  ObsErrorDiagonal95(const eckit::Configuration &, const ObsTable &);
  ~ObsErrorDiagonal95() {}

  void multiply(ObsVec1D &) const;
  void inverseMultiply(ObsVec1D &) const;
  void randomize(ObsVec1D &) const;

  // QC
  void preFilter(const eckit::Configuration &, const int);
  void priorFilter(const GomL95 &);
  void postFilter(const GomL95 &, const ObsVec1D &, const ObsVec1D &, const ObsDiags1D &);

  oops::Variables requiredVars() const {return novars_;}
  oops::ObsVariables requiredHdiagnostics() const {return noobsvars_;}
  void finalize();
  void obsAppended() {}   // to be implemented

  // Get data
  double getRMSE() const;
  std::unique_ptr<ObsVec1D> getObsErrors() const;
  std::unique_ptr<ObsVec1D> getInverseVariance() const;
  std::unique_ptr<ObsData1D<int>> qcflags() const;

  // Localized
  void localize(ObsVec1D &) const;
  int localDim() const;
  Eigen::MatrixXf localInverseMultiply(const Eigen::MatrixXf &zz) const;
  Eigen::VectorXd local_invVarR() const {return local_inverseVariance_;}

 private:
  void print(std::ostream &) const override;
  void randomizeWithoutZeroEnsembleMean(ObsVec1D &) const;
  void randomizeWithZeroEnsembleMean(ObsVec1D &) const;

  const oops::Variables novars_;
  const oops::ObsVariables noobsvars_;
  const ObsTable & obsdb_;
  ObsVec1D stddev_;
  ObsVec1D inverseVariance_;
  ObsData1D<int> qcflags_;

  eckit::LocalConfiguration filterConf_;

  mutable Eigen::VectorXd local_inverseVariance_;

  double pert_;
  int member_;
  int numberOfMembers_;
  bool zeroMeanPert_;
  float threshold_;
};

}  // namespace lorenz95

#endif  // LORENZ95_OBSERRORDIAGONAL95_H_
