/**
 * Tests for the sparse-matrix helpers of Utils
 *
 *   1. spkron is the Kronecker product, entry by entry from its definition
 *   2. spjoin_rows puts two or three blocks side by side, and spjoin_cols one
 *      above the other, blocks with no entries included
 *   3. The helpers, which call Armadillo's kron() and joins, give the same
 *      matrices as MOLE's own versions: the same size, the same stored
 *      entries and the same values
 */

#include "mole.h"
#include <iostream>

static void fail() {
  cout << "\033[1;31mTest FAILED!\033[0m\n";
  exit(1);
}

// Largest magnitude in A, and NaN if any of its entries is: max and the
// infinity norm skip a NaN. The comparisons below are written so that a NaN
// fails them
static Real maxabs(const mat &A) {
  return A.has_nan() ? datum::nan : abs(A).max();
}

// Whether the sparse matrix A is the dense matrix B, exactly
static bool is(const sp_mat &A, const mat &B) {
  return A.n_rows == B.n_rows && A.n_cols == B.n_cols &&
         maxabs(mat(A) - B) <= 0;
}

// Whether A and B have the same size, the same stored entries and the same
// values in them
static bool same(const sp_mat &A, const sp_mat &B) {
  if (A.n_rows != B.n_rows || A.n_cols != B.n_cols ||
      A.n_nonzero != B.n_nonzero)
    return false;

  sp_mat::const_iterator a = A.begin();
  sp_mat::const_iterator b = B.begin();
  for (; a != A.end(); ++a, ++b)
    if (a.row() != b.row() || a.col() != b.col() || !(*a == *b))
      return false;

  return true;
}

// The Kronecker product of A and B, from its definition
static mat kronecker(const sp_mat &A, const sp_mat &B) {
  mat a(A);
  mat b(B);
  mat K(a.n_rows * b.n_rows, a.n_cols * b.n_cols);

  for (uword i = 0; i < a.n_rows; i++)
    for (uword j = 0; j < a.n_cols; j++)
      for (uword r = 0; r < b.n_rows; r++)
        for (uword s = 0; s < b.n_cols; s++)
          K(i * b.n_rows + r, j * b.n_cols + s) = a(i, j) * b(r, s);

  return K;
}

int main() {
  u16 k = 4;
  u32 m = 9;
  u32 n = 10;

  // Pieces of the kind the library multiplies and joins
  Divergence D(k, m, 0.1);  // (m+2) x (m+1), first and last rows empty
  Gradient G(k, n, 0.2);    // (n+1) x (n+2)
  Interpol P(m, 0.3, true); // (m+1) x (m+2), first and last columns empty
  sp_mat In = speye(n, n);

  // Three blocks of m+2 rows, the last with no entries at all, and their
  // transposes
  sp_mat A = D;
  sp_mat B = sp_mat(P).t();
  sp_mat Z(m + 2, 3);
  sp_mat At = A.t();
  sp_mat Bt = B.t();
  sp_mat Zt = Z.t();

  mat a(A), b(B), z(Z), at(At), bt(Bt), zt(Zt);

  // Test 1: Kronecker product
  if (!is(Utils::spkron(D, G), kronecker(D, G)) ||
      !is(Utils::spkron(G, D), kronecker(G, D)) ||
      !is(Utils::spkron(In, D), kronecker(In, D)) ||
      !is(Utils::spkron(D, In), kronecker(D, In)) ||
      !is(Utils::spkron(Z, G), kronecker(Z, G)) ||
      !is(Utils::spkron(G, Z), kronecker(G, Z)))
    fail();

  // Test 2: Blocks side by side, and one above the other
  if (!is(Utils::spjoin_rows(A, B), join_rows(a, b)) ||
      !is(Utils::spjoin_rows(A, Z), join_rows(a, z)) ||
      !is(Utils::spjoin_rows(Z, A), join_rows(z, a)) ||
      !is(Utils::spjoin_rows(A, B, Z), join_rows(a, b, z)) ||
      !is(Utils::spjoin_rows(A, Z, B), join_rows(a, z, b)) ||
      !is(Utils::spjoin_rows(Z, A, B), join_rows(z, a, b)))
    fail();

  if (!is(Utils::spjoin_cols(At, Bt), join_cols(at, bt)) ||
      !is(Utils::spjoin_cols(At, Zt), join_cols(at, zt)) ||
      !is(Utils::spjoin_cols(Zt, At), join_cols(zt, at)) ||
      !is(Utils::spjoin_cols(At, Bt, Zt), join_cols(at, bt, zt)) ||
      !is(Utils::spjoin_cols(At, Zt, Bt), join_cols(at, zt, bt)) ||
      !is(Utils::spjoin_cols(Zt, At, Bt), join_cols(zt, at, bt)))
    fail();

  // Test 3: The same matrices as MOLE's own versions
  if (!same(Utils::spkron(D, G), Utils::spkron_mole(D, G)) ||
      !same(Utils::spkron(G, D), Utils::spkron_mole(G, D)) ||
      !same(Utils::spkron(In, D), Utils::spkron_mole(In, D)) ||
      !same(Utils::spkron(D, In), Utils::spkron_mole(D, In)) ||
      !same(Utils::spkron(Utils::spkron(In, G), D),
            Utils::spkron_mole(Utils::spkron_mole(In, G), D)))
    fail();

  if (!same(Utils::spjoin_rows(A, B), Utils::spjoin_rows_mole(A, B)) ||
      !same(Utils::spjoin_rows(A, Z), Utils::spjoin_rows_mole(A, Z)) ||
      !same(Utils::spjoin_rows(Z, A), Utils::spjoin_rows_mole(Z, A)) ||
      !same(Utils::spjoin_rows(A, Z, B),
            Utils::spjoin_rows_mole(Utils::spjoin_rows_mole(A, Z), B)))
    fail();

  if (!same(Utils::spjoin_cols(At, Bt), Utils::spjoin_cols_mole(At, Bt)) ||
      !same(Utils::spjoin_cols(At, Zt), Utils::spjoin_cols_mole(At, Zt)) ||
      !same(Utils::spjoin_cols(Zt, At), Utils::spjoin_cols_mole(Zt, At)) ||
      !same(Utils::spjoin_cols(At, Zt, Bt),
            Utils::spjoin_cols_mole(Utils::spjoin_cols_mole(At, Zt), Bt)))
    fail();

  cout << "\033[1;32mTest PASSED!\033[0m\n";

  return 0;
}
