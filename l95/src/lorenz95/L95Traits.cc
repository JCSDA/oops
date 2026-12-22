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

#include "lorenz95/ErrorCovarianceL95.h"
#include "lorenz95/L95Traits.h"
#include "lorenz95/ModelL95.h"
#include "lorenz95/TLML95.h"

namespace lorenz95 {

void L95Traits::registerModels() {
  static oops::ModelMaker<L95Traits, oops::interface::Model<L95Traits, ModelL95> > makerL95_("L95");
}

void L95Traits::registerLinearModels() {
  static oops::LinearModelMaker<L95Traits, oops::interface::LinearModel<L95Traits, TLML95> >
      makerTLML95_("L95TLM");
}

void L95Traits::registerCovariances() {
  static oops::CovarMaker<L95Traits, oops::ErrorCovariance<L95Traits, ErrorCovarianceL95> >
      makerL95Error_("L95Error");
}

}  // namespace lorenz95

