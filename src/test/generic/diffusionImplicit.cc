/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

// What only the implicit vertical scheme of oops::Diffusion promises: the analytic kernel
// shape and its limit at long scales. Properties shared by every scheme are in diffusion.cc.

#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "atlas/array.h"
#include "atlas/field.h"
#include "atlas/functionspace.h"
#include "eckit/runtime/Main.h"
#include "eckit/testing/Test.h"

#include "oops/base/GeometryData.h"
#include "oops/generic/Diffusion.h"
#include "oops/mpi/mpi.h"
#include "oops/util/Logger.h"
#include "test/generic/DiffusionTestHelpers.h"

namespace test {

// -----------------------------------------------------------------------------
// Implicit vertical. Scales uniform across every column, so column 0 is
// representative of the whole field.
// -----------------------------------------------------------------------------

CASE("implicit vertical: user L is the Daley length of the output kernel (M=2 Matern-1)") {
  // M = 2 gives (1 + r/L) exp(-r/L); checked at r = L, 2L, 3L, the tolerance growing with r as
  // the discretization error accumulates in the tail.
  std::unique_ptr<TinyGeom> tg = makeTinyGeom();
  const int nz = 101;
  const int dirac = nz / 2;
  const double L = 10.0;
  const int M = 2;

  oops::Diffusion diffusion(*tg->geom);
  setSchemes(diffusion, makeVtScales(tg->functionSpace, nz, L), vtImplicitSchemes(M));

  atlas::FieldSet state = makeDirac(tg->functionSpace, nz, dirac);
  diffusion.multiply(state, vtOnly);
  const std::vector<double> x = columnZero(state);
  const double peak = x[dirac];

  struct { int offsetInL; double expected; } probes[] = {
    { 1, 2.0 / std::exp(1.0) },
    { 2, 3.0 / std::exp(2.0) },
    { 3, 4.0 / std::exp(3.0) },
  };
  for (const auto & p : probes) {
    const int r = p.offsetInL * static_cast<int>(L);
    const double actual = x[dirac + r] / peak;
    const double tol = 0.01 * p.offsetInL + 0.005;
    oops::Log::info() << "[implicit vt] M=2 L=" << L << " r=" << r
                      << " kernel=" << actual
                      << " analytic=" << p.expected
                      << " rel_err=" << std::abs(actual - p.expected) / p.expected
                      << std::endl;
    EXPECT(std::abs(actual - p.expected) < tol * p.expected);
  }
}

CASE("implicit vertical: L at or above the column depth spreads over it, finite, non-negative") {
  // The response to a mid-column dirac reaches both ends at over half its peak at L = nz, and
  // is flat within 1% at L = 10 nz.
  std::unique_ptr<TinyGeom> tg = makeTinyGeom();
  const int nz = 51;
  const int dirac = nz / 2;
  for (double L : {1.0 * nz, 2.0 * nz, 10.0 * nz}) {
    oops::Diffusion diffusion(*tg->geom);
    setSchemes(diffusion, makeVtScales(tg->functionSpace, nz, L), vtImplicitSchemes(2));
    atlas::FieldSet state = makeDirac(tg->functionSpace, nz, dirac);
    diffusion.multiply(state, vtOnly);
    const std::vector<double> x = columnZero(state);
    double maxVal = x[0], minVal = x[0];
    for (double v : x) {
      EXPECT(std::isfinite(v));
      maxVal = std::max(maxVal, v);
      minVal = std::min(minVal, v);
    }
    const double boundaryRatio = std::min(x[0], x[nz - 1]) / x[dirac];
    oops::Log::info() << "[implicit vt] L=" << L << "  boundary/peak=" << boundaryRatio
                      << "  min/max=" << minVal / maxVal << std::endl;
    EXPECT(minVal >= -1e-14);
    EXPECT(maxVal <= 1.0);
    EXPECT(boundaryRatio > 0.5);
    if (L >= 10.0 * nz) EXPECT(minVal / maxVal > 0.99);
  }
}

}  // namespace test

int main(int argc, char **argv) {
  eckit::Main::initialise(argc, argv);
  return eckit::testing::run_tests(argc, argv);
}
