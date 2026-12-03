/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <string>

#include "oops/base/ModelBase.h"
#include "oops/interface/Model.h"

#include "lorenz95/L95Traits.h"
#include "lorenz95/ModelL95.h"

namespace lorenz95 {

void L95Traits::registerModels() {
  static oops::ModelMaker<L95Traits, oops::interface::Model<L95Traits, ModelL95> > makerL95_("L95");
}

}  // namespace lorenz95

