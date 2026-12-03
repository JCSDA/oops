/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <string>

#include "oops/base/ModelBase.h"
#include "oops/interface/Model.h"

#include "model/ModelQG.h"
#include "model/QgTraits.h"

namespace qg {

void QgTraits::registerModels() {
  static oops::ModelMaker<QgTraits, oops::interface::Model<QgTraits, ModelQG> > makerQG_("QG");
}

}  // namespace qg

