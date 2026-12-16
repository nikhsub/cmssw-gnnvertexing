#include "PhysicsTools/SimpleVertexTable/interface/CovarianceValidity.h"

#include <array>
#include <cassert>
#include <limits>

int main() {
  using simplevertex::covarianceIsPositiveSemidefinite;

  // Nearly singular positive definite, plus exact positive-semidefinite.
  assert(covarianceIsPositiveSemidefinite(
      {{1.f, 0.9999990463256836f, 0.f, 1.f, 0.f, 9.094947017729282e-13f}}));
  assert(covarianceIsPositiveSemidefinite({{1.f, 1.f, 1.f, 1.f, 1.f, 1.f}}));

  // Reproduces the large-scale determinant-tolerance false positive from
  // production: eigenvalues are approximately (-1.57e-6, 2, 1170).
  assert(!covarianceIsPositiveSemidefinite(
      {{10.93214035f, 9.56068802f, 110.98691559f, 9.20686626f, 92.45802307f, 1151.86096191f}}));
  assert(!covarianceIsPositiveSemidefinite({{2.f, 3.f, 0.f, 2.f, 0.f, 1.f}}));

  // Well-conditioned positive definite and nonfinite input.
  assert(covarianceIsPositiveSemidefinite({{4.f, 0.25f, -0.125f, 3.f, 0.2f, 2.f}}));
  assert(!covarianceIsPositiveSemidefinite(
      {{1.f, 0.f, 0.f, 1.f, std::numeric_limits<float>::infinity(), 1.f}}));
}
