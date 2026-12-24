/**
 * Nullity test of Laplacian operator
 */

#include "mole.h"
#include <iostream>

// The 2-norm of v, and NaN if any of its entries is: Armadillo's norm gives 0
// for a vector whose only non-zero entries are NaN, which would pass the
// comparisons below
static Real norm_or_nan(const vec &v) {
  return v.has_nan() ? datum::nan : norm(v);
}

void run_nullity_test(int k, Real tol) {
  int m = 2 * k + 1;
  Real dx = 1;

  Laplacian L(k, m, dx);
  vec field(m + 2, fill::ones);

  vec sol = L * field;

  // Written so that a NaN fails too
  if (!(norm_or_nan(sol) <= tol)) {
    cout << "\033[1;31mTest FAILED!\033[0m\n";
    exit(1);
  }
}

int main() {
  Real tol = 1e-10;

  for (int k : {2, 4, 6, 8})
    run_nullity_test(k, tol);

  cout << "\033[1;32mTest PASSED!\033[0m\n";

  return 0;
}
