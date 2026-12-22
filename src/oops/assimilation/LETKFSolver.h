/*
 * (C) Copyright 2020-2025 UCAR.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */


#ifndef OOPS_ASSIMILATION_LETKFSOLVER_H_
#define OOPS_ASSIMILATION_LETKFSOLVER_H_

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <cfloat>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

#include "oops/assimilation/ETKFLinearAlgebra.h"
#include "oops/assimilation/LocalEnsembleSolver.h"
#include "oops/base/Departures.h"
#include "oops/base/DeparturesEnsemble.h"
#include "oops/base/Geometry.h"
#include "oops/base/IncrementSet.h"
#include "oops/base/ObsErrors.h"
#include "oops/base/ObsLocalizations.h"
#include "oops/base/ObsSpaces.h"
#include "oops/base/StateSet.h"
#include "oops/interface/GeometryIterator.h"
#include "oops/util/Logger.h"

namespace oops {
  class Variables;

/// Local Ensemble Tranform Kalman Filter solver
/*!
 * An implementation of the LETKF from Hunt et al. 2007
 * this version is implemented using Eigen algebra and
 * temporary Eigen matrices for Xa and Xb
 * this verion implements RTPP and RTPS.
 *
 * Hunt, B. R., Kostelich, E. J., & Szunyogh, I. (2007). Efficient data
 * assimilation for spatiotemporal chaos: A local ensemble transform Kalman
 * filter. Physica D: Nonlinear Phenomena, 230(1-2), 112-126.
 */
template <typename MODEL, typename OBS>
class DeterministicLETKF : public LocalEnsembleSolver<MODEL, OBS> {
  typedef Departures<OBS>             Departures_;
  typedef DeparturesEnsemble<OBS>     DeparturesEnsemble_;
  typedef Geometry<MODEL>             Geometry_;
  typedef GeometryIterator<MODEL>     GeometryIterator_;
  typedef IncrementSet<MODEL>         IncrementSet_;
  typedef ObsError<OBS>               ObsError_;
  typedef ObsErrors<OBS>              ObsErrors_;
  typedef ObsLocalizations<MODEL, OBS> ObsLocalizations_;
  typedef ObsSpaces<OBS>              ObsSpaces_;
  typedef StateSet<MODEL>             StateSet_;

 public:
  static const std::string classname() {return "oops::DeterministicLETKF";}

  DeterministicLETKF(ObsSpaces_ &,
                     const Geometry_ &,
                     const eckit::Configuration &,
                     size_t,
                     const StateSet_ &,
                     const Variables &);

  /// KF update + posterior inflation at a grid point location (GeometryIterator_)
  void measurementUpdate(const Eigen::VectorXd &,
                         const ObsErrors_ &,
                         const Departures_ &,
                         const IncrementSet_ &,
                         const GeometryIterator_ &,
                         IncrementSet_ &) override;


 protected:
  /// Computes weights for ensemble update with local observations
  /// \param[in] omb      Observation departures (nlocalobs)
  /// \param[in] Yb       Ensemble perturbations (nens, nlocalobs)
  /// \param[in] R        Observation error covariances (nlocalobs, nlocalobs)

  void computeWeights(const Eigen::VectorXd & omb,
                      const Eigen::MatrixXf & Yb,
                      const ObsErrors_ & R);

  /// Computes weights for ensemble update with local observations
  /// for a given set of projection matrices
  /// \param[in] omb                 Observation departures (nlocalobs)
  /// \param[in] Yb                  Ensemble perturbations (nens, nlocalobs)
  /// \param[in] YbRinvYbpI          Matrix equal to Y^T R^-1 Y + (nens-1)/infl I (nens, nens)
  /// \param[in] YbRinv              Observation perturbations minus original ensemble hofx
  ///                                perturbations multiplying inverse R (nens, nlocalobs)
  /// \param[in] R                   Observation error covariances (nlocalobs, nlocalobs)
  /// \param[in] excludedProjection  Projection matrix for the excluded
  ///                                subensemble members for cross validation (nens, nhat)
  /// \param[in] includedProjection  Projection matrix for the included
  ///                                subensemble members for cross validation (nens, nens)
  /// \param[in] computeMeanWeights  Boolean to compute mean weights matrix wa_
  virtual void computeWeights(const Eigen::VectorXd & omb,
                              const Eigen::MatrixXf & Yb,
                              const Eigen::MatrixXf & YbRinvYbpI,
                              const Eigen::MatrixXf & YbRinv,
                              const ObsErrors_ & R,
                              const Eigen::SparseMatrix<float> & excludedProjection,
                              const Eigen::SparseMatrix<float> & includedProjection,
                              const bool computeMeanWeights);

  /// Computes localised YbRinv and YbRinvYbpI and applies cross-validation
  /// \param[in] local_omb_vec       Observation departures (nlocalobs)
  /// \param[in] Yb                  Ensemble perturbations (nens, nlocalobs)
  /// \param[in]  R                  Observation error covariances (nlocalobs, nlocalobs)
  void computeWeightsWithCrossValidation(const Eigen::VectorXd & local_omb_vec,
                      const Eigen::MatrixXf & Yb,
                      const ObsErrors_ & R);

  /// Computes localised YbRinv and YbRinvYbpI
  /// \param[in]  local_Yb_mat_f     Localised ensemble perturbations (nens, nlocalobs)
  /// \param[in]  R                  Observation error covariances (nlocalobs, nlocalobs)
  /// \param[out] YbRinv             Observation perturbations minus original ensemble hofx
  ///                                perturbations multiplying inverse R (nens, nlocalobs)
  /// \param[out] YbRinvYbpI         Matrix equal to Y^T R^-1 Y + (nens-1)/infl I
  ///                                (nens, nens)
  const std::tuple<Eigen::MatrixXf, Eigen::MatrixXf>
        computeYbRinvMatrices(const Eigen::MatrixXf & local_Yb_mat_f,
                              const ObsErrors_ & R);

  /// Applies weights and adds posterior inflation
  virtual void applyWeights(const IncrementSet_ &,
                            IncrementSet_ &,
                            const GeometryIterator_ &);

  Eigen::MatrixXf Wa_;  // transformation matrix for ens. perts. Xa=Xf*Wa
  Eigen::VectorXf wa_;  // transformation matrix for ens. mean xa=xf*wa

  const size_t nens_;   // ensemble size
  bool fortranETKF_;
  const bool useSVD_;
  bool noLocalization_;
  bool weightsComputed_ = false;
  Eigen::MatrixXf local_Yb_mat_f_;
};

// -----------------------------------------------------------------------------

template <typename MODEL, typename OBS>
DeterministicLETKF<MODEL, OBS>::DeterministicLETKF(ObsSpaces_ & obspaces,
                                                   const Geometry_ & geometry,
                                                   const eckit::Configuration & config, size_t nens,
                                                   const StateSet_ & xbmean,
                                                   const Variables & incvars)
  : LocalEnsembleSolver<MODEL, OBS>(obspaces, geometry, config, nens, xbmean, incvars),
    nens_(nens),
    fortranETKF_(config.getBool("local ensemble DA.fortran ETKF", false)),
    useSVD_(this->svdRequested(config)) {
  Log::trace() << "DeterministicLETKF<MODEL, OBS>::create starting" << std::endl;
  Log::info() << "Using EIGEN implementation of LETKF" << std::endl;

  // pre-allocate transformation matrices
  Wa_.resize(nens_, nens_);
  wa_.resize(nens_);

  const eckit::LocalConfiguration localEnsConfig = config.getSubConfiguration("local ensemble DA");
  this->doCrossValidation = localEnsConfig.has("cross validation");

  if (this->doCrossValidation) {
    Log::trace() << "DeterministicLETKF<MODEL, OBS>::constructSubensembleSplitter starting"
                 << std::endl;
    const eckit::LocalConfiguration crossValidationConfig = localEnsConfig.getSubConfiguration(
                                                            "cross validation");
    this->SubensembleSplitter_ = std::make_unique<oops::SubensembleSplitter>(this->nens_,
                                                                            crossValidationConfig);
    this->SubensembleSplitter_->split();
    this->nsubens_ = crossValidationConfig.getUnsigned("number of subensembles");
    Log::trace() << "DeterministicLETKF<MODEL, OBS>::constructSubensembleSplitter done"
                 << std::endl;
  }

  this->noLocalization_ = this->obsloc().isNull();

  Log::trace() << "DeterministicLETKF<MODEL, OBS>::create done" << std::endl;
}

template <typename MODEL, typename OBS>
void DeterministicLETKF<MODEL, OBS>::computeWeightsWithCrossValidation(
                 const Eigen::VectorXd & local_omb_vec,
                 const Eigen::MatrixXf & local_Yb_mat_f,
                 const ObsErrors_ & R) {
    this->Wa_.setZero();
    const std::tuple<Eigen::MatrixXf, Eigen::MatrixXf>
    ETKFCoreMatrices = this->computeYbRinvMatrices(local_Yb_mat_f, R);
    const Eigen::MatrixXf & YbRinv = std::get<0>(ETKFCoreMatrices);
    const Eigen::MatrixXf & YbRinvYbpI = std::get<1>(ETKFCoreMatrices);
    const bool modulated = false;

    for (size_t isubens = 0; isubens < (this->nsubens_); ++isubens) {
      const std::tuple<Eigen::SparseMatrix<float>, Eigen::SparseMatrix<float>, std::vector<size_t>>
      projectionMatrices = this->SubensembleSplitter_->getProjectionMatrices(isubens, modulated);
      const Eigen::SparseMatrix<float> & excludedProjection = std::get<0>(projectionMatrices);
      const Eigen::SparseMatrix<float> & includedProjection = std::get<1>(projectionMatrices);
      this->computeWeights(local_omb_vec, local_Yb_mat_f, YbRinvYbpI, YbRinv, R,
                           excludedProjection, includedProjection, (isubens == 0));
    }
}

// -----------------------------------------------------------------------------

template <typename MODEL, typename OBS>
void DeterministicLETKF<MODEL, OBS>::measurementUpdate(const Eigen::VectorXd & local_omb_vec,
                                                       const ObsErrors_ & R,
                                                       const Departures_ & locvector,
                                                       const IncrementSet_ & bkg_pert,
                                                       const GeometryIterator_ & i,
                                                       IncrementSet_ & ana_pert) {
  if ( !this->noLocalization_ || !this->weightsComputed_ ) {
    local_Yb_mat_f_ = (this->Yb_)->packEigen(locvector);
    if (this->doCrossValidation) {
      this->computeWeightsWithCrossValidation(local_omb_vec, local_Yb_mat_f_, R);
    } else {
      this->computeWeights(local_omb_vec, local_Yb_mat_f_, R);
    }

    this->weightsComputed_ = true;
  }

  this->applyWeights(bkg_pert, ana_pert, i);

  // Calculate the DFS
  if (this->dfsCalculator_) {
    const Eigen::VectorXd local_invVarR_vec = R.local_invVarR();

    this->dfsCalculator_->accumulate(this->omb_,
                                     locvector,
                                     local_Yb_mat_f_,
                                     this->Wa_,
                                     local_invVarR_vec);
  }
}

// -----------------------------------------------------------------------------
template <typename MODEL, typename OBS>
void DeterministicLETKF<MODEL, OBS>::computeWeights(const Eigen::VectorXd & dy,
                                                    const Eigen::MatrixXf & Yb,
                                                    const ObsErrors_ & R) {
  // compute transformation matrix, save in Wa_, wa_
  // uses C++ eigen interface
  // implements LETKF from Hunt et al. 2007
  util::Timer timer(classname(), "computeWeights");

  const float infl = this->inflopt_.getFloat("mult", 1.0);

  if (fortranETKF_) {
    // cast eigen<double> to eigen<float>
    const Eigen::VectorXf dy_f = dy.cast<float>();
    const Eigen::VectorXd invVarR = R.local_invVarR();
    const Eigen::VectorXf invVarR_f = invVarR.cast<float>();

    // call into GSI interface to compute Wa and wa
    const int nobsl = dy.size();
    const int getkf_inflation = 0;
    const int denkf = 0;
    const int getkf = 0;
    const int neigv = 1;
    letkf_core_f90(nobsl, Yb.data(), Yb.data(), dy_f.data(),
                   this->wa_.data(), this->Wa_.data(),
                   invVarR_f.data(), this->nens_, neigv,
                   getkf_inflation, denkf, getkf, infl);
  } else {
    oops::detLETKF_computeWeights(dy.cast<float>(), Yb, R, (nens_ - 1) / infl, useSVD_, wa_, Wa_);
  }
}

// -----------------------------------------------------------------------------

template <typename MODEL, typename OBS>
void DeterministicLETKF<MODEL, OBS>::computeWeights(const Eigen::VectorXd & dy,
                                                    const Eigen::MatrixXf & Yb,
                                                    const Eigen::MatrixXf & YbRinvYbpI,
                                                    const Eigen::MatrixXf & YbRinv,
                                                    const ObsErrors_ & R,
                                                    const Eigen::SparseMatrix<float> &
                                                    excludedProjection,
                                                    const Eigen::SparseMatrix<float> &
                                                    includedProjection,
                                                    const bool computeMeanWeights ) {
    // compute transformation matrix, save in Wa_, wa_
    // uses C++ eigen interface
    // implements LETKF from Hunt et al. 2007
    util::Timer timer(classname(), "computeWeights");

  const float infl = this->inflopt_.getFloat("mult", 1.0);

  oops::detGETKF_computeWeights(
      dy.cast<float>(), Yb, YbRinvYbpI, YbRinv, Yb, R, infl,
      excludedProjection, includedProjection, computeMeanWeights, wa_, Wa_);
}

// -----------------------------------------------------------------------------

template <typename MODEL, typename OBS>
const std::tuple<Eigen::MatrixXf, Eigen::MatrixXf>
DeterministicLETKF<MODEL, OBS>::computeYbRinvMatrices(const Eigen::MatrixXf & local_Yb_mat_f,
                                                      const ObsErrors_ & R) {
  // Pre-calculate YbRinv and YbRinvYbpI
  const float infl = this->inflopt_.getFloat("mult", 1.0);
  const size_t nhat = this->nens_ - (this->nens_/this->nsubens_);
  const float scale = (nhat - 1) / infl;

  const Eigen::MatrixXf YbRinv = oops::ETKF_YbRinv(local_Yb_mat_f, R);
  const Eigen::MatrixXf YbRinvYbpI = oops::ETKF_YbRinvYbpI(local_Yb_mat_f, YbRinv, scale);

  return std::make_tuple(YbRinv, YbRinvYbpI);
}

// -----------------------------------------------------------------------------

template <typename MODEL, typename OBS>
void DeterministicLETKF<MODEL, OBS>::applyWeights(const IncrementSet_ & bkg_pert,
                                                  IncrementSet_ & ana_pert,
                                                  const GeometryIterator_ & i) {
  util::Timer timer(classname(), "applyWeights");

  oops::detETKF_applyWeights<MODEL>(bkg_pert,
                                    ana_pert,
                                    i,
                                    this->wa_,
                                    this->Wa_,
                                    this->inflopt_);
}

// -----------------------------------------------------------------------------

}  // namespace oops
#endif  // OOPS_ASSIMILATION_LETKFSOLVER_H_
