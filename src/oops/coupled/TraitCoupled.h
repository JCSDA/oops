/*
 * (C) Copyright 2021-2021 UCAR
 * (C) Crown Copyright 2026, Met Office UK
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <string>

#include "oops/base/LinearModelBase.h"
#include "oops/base/ModelBase.h"
#include "oops/coupled/AuxCoupledModel.h"
#include "oops/coupled/ErrorCovarianceCoupled.h"
#include "oops/coupled/GeometryCoupled.h"
#include "oops/coupled/IncrementCoupled.h"
#include "oops/coupled/LinearModelCoupled.h"
#include "oops/coupled/LinearVariableChangeCoupled.h"
#include "oops/coupled/ModelAuxCovarianceCoupled.h"
#include "oops/coupled/ModelAuxIncrementCoupled.h"
#include "oops/coupled/ModelCoupled.h"
#include "oops/coupled/ModelDataCoupled.h"
#include "oops/coupled/StateCoupled.h"
#include "oops/coupled/VariableChangeCoupled.h"
#include "oops/interface/LinearModel.h"
#include "oops/interface/Model.h"

namespace oops {

template <typename MODEL1, typename MODEL2>
struct TraitCoupled {
 public:
  static std::string name() {return "Coupled";}
  static std::string nameCovar() {return "Coupled";}
  static std::string nameCovar4D() {return "Coupled";}

  typedef GeometryCoupled<MODEL1, MODEL2>           Geometry;
  typedef IncrementCoupled<MODEL1, MODEL2>          Increment;
  typedef StateCoupled<MODEL1, MODEL2>              State;
  typedef AuxCoupledModel<MODEL1, MODEL2>           ModelAuxControl;
  typedef VariableChangeCoupled<MODEL1, MODEL2>     VariableChange;
  typedef ModelAuxIncrementCoupled<MODEL1, MODEL2>  ModelAuxIncrement;
  typedef ModelAuxCovarianceCoupled<MODEL1, MODEL2> ModelAuxCovariance;
  typedef LinearVariableChangeCoupled<MODEL1, MODEL2> LinearVariableChange;
  typedef ErrorCovarianceCoupled<MODEL1, MODEL2>    Covariance;
  typedef ModelDataCoupled<MODEL1, MODEL2>          ModelData;

  static void registerModels() {
    static ModelMaker<TraitCoupled, interface::Model<TraitCoupled, ModelCoupled<MODEL1, MODEL2>> >
        makerCouple_("Coupled");
  }

  static void registerLinearModels() {
    typedef LinearModelCoupled<MODEL1, MODEL2> LinearModelCoupled_;
    typedef interface::LinearModel<TraitCoupled, LinearModelCoupled_> LinearModelInterface_;
    static LinearModelMaker<TraitCoupled, LinearModelInterface_> makerTlmCouple_("Coupled");
  }

  static void registerNorms() {}
};

}  // namespace oops

