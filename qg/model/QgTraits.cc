/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <string>

#include "oops/base/LinearModelBase.h"
#include "oops/base/ModelBase.h"
#include "oops/base/ModelSpaceCovarianceBase.h"
#include "oops/interface/ErrorCovariance.h"
#include "oops/interface/LinearModel.h"
#include "oops/interface/Model.h"

#include "model/ErrorCovarianceQG.h"
#include "model/ModelQG.h"
#include "model/QgTraits.h"
#include "model/TlmQG.h"

namespace qg {

void QgTraits::registerModels() {
  static oops::ModelMaker<QgTraits, oops::interface::Model<QgTraits, ModelQG> > makerQG_("QG");
}

void QgTraits::registerLinearModels() {
  static oops::LinearModelMaker<QgTraits, oops::interface::LinearModel<QgTraits, TlmQG> >
      makerTlmQG_("QgTLM");
}

void QgTraits::registerCovariances() {
  static oops::CovarMaker<QgTraits, oops::ErrorCovariance<QgTraits, ErrorCovarianceQG> >
      makerQgError_("QgError");
}

}  // namespace qg

