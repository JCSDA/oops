/*
 * (C) Copyright 2025 UCAR.
 * 
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0. 
 */

#ifndef QG_MODEL_OBSERRORDIAGQG_H_
#define QG_MODEL_OBSERRORDIAGQG_H_

#include <Eigen/Dense>
#include <memory>
#include <string>

#include <boost/noncopyable.hpp>

#include "eckit/config/Configuration.h"

#include "eckit/config/LocalConfiguration.h"

#include "model/ObsDataQG.h"
#include "model/ObsSpaceQG.h"
#include "model/ObsVecQG.h"
#include "oops/base/ObsVariables.h"
#include "oops/base/Variables.h"
#include "oops/util/Logger.h"
#include "oops/util/ObjectCounter.h"
#include "oops/util/Printable.h"

namespace qg {
class GomQG;
class ObsDiagsQG;
class ObsSpaceQG;
class ObsVecQG;

class ObsErrorDiagQG : public util::Printable,
                       private boost::noncopyable,
                       private util::ObjectCounter<ObsErrorDiagQG> {
 public:
  static const std::string classname() {return "qg::ObsErrorDiagQG";}

  ObsErrorDiagQG(const eckit::Configuration &, const ObsSpaceQG &);
  ~ObsErrorDiagQG() {}

  void multiply(ObsVecQG &) const;
  void inverseMultiply(ObsVecQG &) const;
  void randomize(ObsVecQG &) const;

  // QC
  void preFilter(const eckit::Configuration &, const int);
  void priorFilter(const GomQG &);
  void postFilter(const GomQG &, const ObsVecQG &, const ObsVecQG &, const ObsDiagsQG &) {}

  oops::Variables requiredVars() const {return novars_;}
  oops::ObsVariables requiredHdiagnostics() const {return noobsvars_;}
  void finalize();
  void obsAppended() {}

  // Get data
  double getRMSE() const;
  std::unique_ptr<ObsVecQG> getObsErrors() const;
  std::unique_ptr<ObsVecQG> getInverseVariance() const;
  std::unique_ptr<ObsDataQG<int>> qcflags() const;

  // Localized
  void localize(ObsVecQG &) const;
  int localDim() const;
  Eigen::MatrixXf localInverseMultiply(const Eigen::MatrixXf &zz) const;
  Eigen::VectorXd local_invVarR() const {return local_inverseVariance_;}

 private:
  void print(std::ostream &) const override;

  const oops::Variables novars_;
  const oops::ObsVariables noobsvars_;
  ObsVecQG stddev_;
  ObsVecQG inverseVariance_;
  ObsDataQG<int> qcflags_;
  eckit::LocalConfiguration filterConf_;
  mutable Eigen::VectorXd local_inverseVariance_;
  double pert_;
};

}  // end namespace qg

#endif  // QG_MODEL_OBSERRORDIAGQG_H_
