/**
 * Nullity test of Divergence operator, and its weights
 */

#include "mole.h"
#include <iostream>

void run_nullity_test(int k, Real tol) {
  int m = 2 * k + 1;
  Real dx = 1;

  Divergence D(k, m, dx);
  vec field(m + 1, fill::ones);

  vec sol = D * field;

  // Written so that a NaN fails too
  if (!(norm(sol) <= tol)) {
    cout << "\033[1;31mTest FAILED!\033[0m\n";
    exit(1);
  }
}

// The weights Q are given for 2k+1 cells. Weighted by them, the rows of the
// divergence telescope: what is left is the difference between the two ends.
// The weights are stored to six digits
void run_weights_test(int k) {
  int m = 2 * k + 1;
  Real dx = 1;

  Divergence D(k, m, dx);
  vec Q = D.getQ();
  mat cells = mat((sp_mat)D).rows(1, m);

  vec expected(m + 1, fill::zeros);
  expected(0) = -1;
  expected(m) = 1;

  if (Q.n_elem != (u32)m || !(norm(cells.t() * Q - expected) <= 1e-5)) {
    cout << "\033[1;31mTest FAILED!\033[0m\n";
    exit(1);
  }
}

int main() {
  Real tol = 1e-10;

  for (int k : {2, 4, 6, 8}) {
    run_nullity_test(k, tol);
    run_weights_test(k);
  }

  cout << "\033[1;32mTest PASSED!\033[0m\n";

  return 0;
}
