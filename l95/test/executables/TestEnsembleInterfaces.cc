/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "lorenz95/L95Traits.h"
#include "oops/runs/Run.h"
#include "test/interface/EnsembleInterfaces.h"

int main(int argc,  char ** argv) {
  oops::Run run(argc, argv);
  test::EnsembleInterfaces<lorenz95::L95Traits> tests;
  return run.execute(tests);
}
