/**
 * Nullity test of Divergence operator, and its weights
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

  Divergence D(k, m, dx);
  vec field(m + 1, fill::ones);

  vec sol = D * field;

  // Written so that a NaN fails too
  if (!(norm_or_nan(sol) <= tol)) {
    cout << "\033[1;31mTest FAILED!\033[0m\n";
    exit(1);
  }
}

// The weights Q are those of the m+2 centers of the grid the operator was
// built on, and the two boundary points have none. Weighted by them, the rows
// of the divergence telescope: what is left is the difference between the two
// ends
void run_weights_test(int k, int m, Real dx) {
  Divergence D(k, m, dx);
  vec Q = D.getQ();
  mat rows = mat((sp_mat)D);

  vec expected(m + 1, fill::zeros);
  expected(0) = -1;
  expected(m) = 1;

  if (Q.n_elem != (u32)(m + 2) || Q(0) != 0 || Q(m + 1) != 0 ||
      !(norm_or_nan(rows.t() * Q - expected) <= 1e-12)) {
    cout << "\033[1;31mTest FAILED!\033[0m\n";
    exit(1);
  }
}

int main() {
  Real tol = 1e-10;

  for (int k : {2, 4, 6, 8}) {
    run_nullity_test(k, tol);
    // The smallest grid, and one long enough for the weights away from the
    // ends not to be solved for
    run_weights_test(k, 2 * k + 1, 1);
    run_weights_test(k, 75, 0.4);
  }

  cout << "\033[1;32mTest PASSED!\033[0m\n";

  return 0;
}
