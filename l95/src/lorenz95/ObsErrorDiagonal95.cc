/*
 * (C) Copyright 2025 UCAR.
 * 
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0. 
 */

#include <cmath>
#include <sstream>
#include <vector>

#include "lorenz95/ObsErrorDiagonal95.h"

#include "eckit/config/Configuration.h"

#include "oops/util/Logger.h"
#include "oops/util/missingValues.h"

#include "lorenz95/GomL95.h"
#include "lorenz95/ObsData1D.h"
#include "lorenz95/ObsDiags1D.h"
#include "lorenz95/ObsTable.h"
#include "lorenz95/ObsVec1D.h"

// -----------------------------------------------------------------------------
namespace lorenz95 {
// -----------------------------------------------------------------------------

ObsErrorDiagonal95::ObsErrorDiagonal95(const eckit::Configuration & conf, const ObsTable & ot)
  : obsdb_(ot), stddev_(ot, conf.getString("initial obs error group", "ObsError")),
    inverseVariance_(ot, ""), qcflags_(ot, noobsvars_, ""),
    pert_(conf.getDouble("obs perturbations amplitude", 1.0)),
    member_(conf.getInt("member", 1)),
    numberOfMembers_(conf.getInt("number of members", 1)),
    zeroMeanPert_(conf.getBool("zero-mean perturbations", false)), threshold_(-1.0)
{
  oops::Log::trace() << this->classname() << " started" << std::endl;
  if (conf.has("initial qc group")) qcflags_.read(conf.getString("initial qc group"));
  inverseVariance_ = stddev_;
  inverseVariance_ *= stddev_;
  inverseVariance_.invert();
  oops::Log::trace() << this->classname() << " constructed" << std::endl;
}

// -----------------------------------------------------------------------------

void ObsErrorDiagonal95::multiply(ObsVec1D & dy) const {
  oops::Log::trace() << "ObsErrorDiagonal95::multiply started" << std::endl;
  dy /= inverseVariance_;
  oops::Log::trace() << "ObsErrorDiagonal95::multiply finished" << std::endl;
}

// -----------------------------------------------------------------------------

void ObsErrorDiagonal95::inverseMultiply(ObsVec1D & dy) const {
  oops::Log::trace() << "ObsErrorDiagonal95::inverseMultiply started" << std::endl;
  dy *= inverseVariance_;
  oops::Log::trace() << "ObsErrorDiagonal95::inverseMultiply finished" << std::endl;
}

// -----------------------------------------------------------------------------

void ObsErrorDiagonal95::randomize(ObsVec1D & dy) const {
  if (this->zeroMeanPert_) {
    randomizeWithZeroEnsembleMean(dy);
  } else {
    randomizeWithoutZeroEnsembleMean(dy);
  }
}

// -----------------------------------------------------------------------------

void ObsErrorDiagonal95::preFilter(const eckit::Configuration & conf, const int) {
  filterConf_ = conf.getSubConfiguration("obs filters");
  oops::Log::info() << "Filter config: " << conf << std::endl;
}

// -----------------------------------------------------------------------------

void ObsErrorDiagonal95::priorFilter(const GomL95 & gv) {
  if (filterConf_.getBool("save geovals", false)) {
    gv.write(filterConf_);
  }
}

// -----------------------------------------------------------------------------

void ObsErrorDiagonal95::postFilter(const GomL95 &, const ObsVec1D & hofx, const ObsVec1D &,
                                    const ObsDiags1D &) {
  if (filterConf_.has("threshold")) {
    threshold_ = filterConf_.getFloat("threshold", 0.0);
    const float inflation_ = filterConf_.getFloat("inflate obs error", -1.0);
    std::vector<float> yobs;
    obsdb_.getdb("ObsValue", yobs);
    size_t inflate = 0;
    size_t ireject = 0;
    for (size_t jj = 0; jj < yobs.size(); ++jj) {
      if (std::abs(yobs[jj] - hofx[jj]) > threshold_) {
        // inflate obs error variance
        if (inflation_ > 0.0) {
          stddev_[jj] *= inflation_;
          ++inflate;
        // or reject observation
        } else {
          qcflags_[jj] = 1;
          ++ireject;
        }
      }
    }
    oops::Log::info() << "ObsError::postFilter rejected = " << ireject
                      << ", inflated = " << inflate << std::endl;
  }
}

// -----------------------------------------------------------------------------

void ObsErrorDiagonal95::finalize() {
  stddev_.mask(qcflags_);
  inverseVariance_ = stddev_;
  inverseVariance_ *= stddev_;
  inverseVariance_.invert();
}

// -----------------------------------------------------------------------------

double ObsErrorDiagonal95::getRMSE() const {
  return stddev_.rms();
}

// -----------------------------------------------------------------------------

std::unique_ptr<ObsVec1D> ObsErrorDiagonal95::getObsErrors() const {
  return std::make_unique<ObsVec1D>(stddev_);
}

// -----------------------------------------------------------------------------

std::unique_ptr<ObsVec1D> ObsErrorDiagonal95::getInverseVariance() const {
  return std::make_unique<ObsVec1D>(inverseVariance_);
}

// -----------------------------------------------------------------------------

std::unique_ptr<ObsData1D<int>> ObsErrorDiagonal95::qcflags() const {
  return std::make_unique<ObsData1D<int>>(qcflags_);
}

// -----------------------------------------------------------------------------

void ObsErrorDiagonal95::localize(ObsVec1D & locvector) const {
  oops::Log::trace() << "lorenz95::ObsErrorDiagonal95::localize start" << std::endl;

  const double missing = util::missingValue<double>();

  assert(locvector.size() == inverseVariance_.size());
  std::vector<double> localinvvar;
  for (size_t jj = 0; jj < locvector.size(); ++jj) {
    if (locvector[jj] != missing && locvector[jj] <= 0) {
      throw eckit::BadValue("Localization weights must be positive. Use "
                            "oops::util::missingValue<double>() to indicate "
                            "an observation with a weight of zero.");
    }
    if (locvector[jj] != missing && stddev_[jj] != missing) {
      localinvvar.push_back(locvector[jj] * std::pow(stddev_[jj], -2.0));
    }
  }
  local_inverseVariance_ =
      Eigen::Map<Eigen::VectorXd>(localinvvar.data(), localinvvar.size());
}

// -----------------------------------------------------------------------------

Eigen::MatrixXf ObsErrorDiagonal95::localInverseMultiply(const Eigen::MatrixXf & zz) const {
  Eigen::MatrixXf zzRinv(zz.rows(), zz.cols());
  for (int ii = 0; ii < zz.rows(); ++ii) {
    zzRinv(ii, Eigen::placeholders::all) = zz(ii, Eigen::placeholders::all)
        .cwiseProduct(local_inverseVariance_.cast<float>().transpose());
  }
  return zzRinv;
}

// -----------------------------------------------------------------------------

int ObsErrorDiagonal95::localDim() const {
  return local_inverseVariance_.size();
}

// -----------------------------------------------------------------------------

void ObsErrorDiagonal95::print(std::ostream & os) const {
  os << "Diagonal l95 observation error covariance" << std::endl << stddev_;
  os << "L95 Background check with absolute threshold " << std::endl << threshold_;
}

// -----------------------------------------------------------------------------

void ObsErrorDiagonal95::randomizeWithoutZeroEnsembleMean(ObsVec1D & dy) const {
  dy.random();
  dy *= stddev_;
  dy *= this->pert_;
}

// -----------------------------------------------------------------------------

void ObsErrorDiagonal95::randomizeWithZeroEnsembleMean(ObsVec1D & dy) const {
  ObsVec1D perturbation(dy);
  ObsVec1D sum(dy);
  sum.zero();

  // Generate initial independent perturbations for all ensemble members.
  // Calculate their sum and store this member's perturbations in 'dy'.
  for (int member = 1; member <= this->numberOfMembers_; ++member) {
    perturbation.random();
    sum += perturbation;
    if (member == this->member_)
      dy = perturbation;
  }

  // Subtract the ensemble mean of perturbations from this member's perturbations.
  dy.axpy(-1.0 / this->numberOfMembers_, sum);

  // Scale perturbations to the requested amplitude.
  dy *= stddev_;
  dy *= std::sqrt(this->numberOfMembers_ / (this->numberOfMembers_ - 1.0)) * this->pert_;
}

// -----------------------------------------------------------------------------

}  // namespace lorenz95

