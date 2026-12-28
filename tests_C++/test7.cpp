/**
 * Structure and nullity of the PERIODIC operators (1D, 2D and 3D)
 *
 *   1. D, G and L annihilate a constant field, as in the default operators
 *   2. The two boundary-node rows of a periodic Divergence are identical --
 *      they are the same physical point
 *   3. A periodic Gradient leaves the boundary columns empty: a periodic
 *      problem carries no independent boundary unknowns
 *   4. At its boundary nodes, a periodic Divergence in 2D and 3D takes the
 *      components along the other axes from across the seam at order k
 *   5. The periodic Laplacian is the periodic Divergence of the periodic
 *      Gradient
 *   6. A constructor call with a string or a floating-point number where the
 *      periodic flag goes does not compile
 *
 * The comparisons are written as !(... <= tol), so that a NaN fails them.
 */

#include "mole.h"
#include <iostream>
#include <type_traits>

static void fail() {
  cout << "\033[1;31mTest FAILED!\033[0m\n";
  exit(1);
}

// The 2-norm of v, and NaN if any of its entries is: Armadillo's norm gives 0
// for a vector whose only non-zero entries are NaN, which would pass the
// comparisons below
static Real norm_or_nan(const vec &v) {
  return v.has_nan() ? datum::nan : norm(v);
}

// Whether L is D*G: the largest difference, relative to the largest entry of
// L, is within tol. A NaN in either of them makes it false
static bool isProduct(const sp_mat &L, const sp_mat &D, const sp_mat &G,
                      Real tol) {
  sp_mat E = L - D * G;
  vec e(E.values, E.n_nonzero), l(L.values, L.n_nonzero);
  if (e.has_nan() || l.has_nan() || l.is_empty())
    return false;
  return e.is_empty() || abs(e).max() <= tol * abs(l).max();
}

// The periodic flag is a trailing bool, and a string or a floating-point
// number would be converted to one without a word: Op(k, m, dx, "none") would
// be the periodic operator, and Op(k, m, n, dx), a 2D call with dy left out,
// a periodic one in 1D. Whether those calls are refused by the compiler,
// while a bool or an integer as the flag is not
template <typename Op> static bool checksItsFlag() {
  typedef const char *str;
  using std::is_constructible;
  bool refused =
      !is_constructible<Op, u16, u32, Real, str>::value &&
      !is_constructible<Op, u16, u32, u32, Real>::value &&
      !is_constructible<Op, u16, u32, u32, Real, Real, str>::value &&
      !is_constructible<Op, u16, u32, u32, u32, Real, Real>::value &&
      !is_constructible<Op, u16, u32, u32, u32, Real, Real, Real, str>::value &&
      !is_constructible<Op, u16, u32, u32, u32, Real, Real, Real, Real>::value;
  bool accepted =
      is_constructible<Op, u16, u32, Real>::value &&
      is_constructible<Op, u16, u32, Real, bool>::value &&
      is_constructible<Op, u16, u32, Real, int>::value &&
      is_constructible<Op, u16, u32, u32, Real, Real>::value &&
      is_constructible<Op, u16, u32, u32, Real, Real, bool>::value &&
      is_constructible<Op, u16, u32, u32, Real, Real, int>::value &&
      is_constructible<Op, u16, u32, u32, u32, Real, Real, Real>::value &&
      is_constructible<Op, u16, u32, u32, u32, Real, Real, Real, bool>::value &&
      is_constructible<Op, u16, u32, u32, u32, Real, Real, Real, int>::value;
  return refused && accepted;
}

// The same for Interpol, which takes a string for the flag no more than the
// others do. With three arguments its last one is either the flag or the
// coefficient of the second type, so a number there is not refused
static bool interpolChecksItsFlag() {
  typedef const char *str;
  using std::is_constructible;
  bool refused =
      !is_constructible<Interpol, u32, Real, str>::value &&
      !is_constructible<Interpol, u32, u32, Real, Real, str>::value &&
      !is_constructible<Interpol, u32, u32, u32, Real, Real, Real, str>::value;
  bool accepted =
      is_constructible<Interpol, u32, Real>::value &&
      is_constructible<Interpol, u32, Real, bool>::value &&
      is_constructible<Interpol, u32, Real, int>::value &&
      is_constructible<Interpol, bool, u32, Real>::value &&
      is_constructible<Interpol, int, u32, Real>::value &&
      is_constructible<Interpol, u32, u32, Real, Real>::value &&
      is_constructible<Interpol, u32, u32, Real, Real, bool>::value &&
      is_constructible<Interpol, bool, u32, u32, Real, Real>::value &&
      is_constructible<Interpol, u32, u32, u32, Real, Real, Real>::value &&
      is_constructible<Interpol, u32, u32, u32, Real, Real, Real,
                       bool>::value &&
      is_constructible<Interpol, bool, u32, u32, u32, Real, Real, Real>::value;
  return refused && accepted;
}

int main() {
  Real tol = 1e-10;

  // ---- What is not taken for the periodic flag ----
  if (!checksItsFlag<Divergence>() || !checksItsFlag<Gradient>() ||
      !checksItsFlag<Laplacian>() || !interpolChecksItsFlag())
    fail();

  // ---- 1D ----
  for (int k : {2, 4, 6, 8}) {
    int m = 2 * k + 1;
    Real dx = 0.7;

    Divergence D(k, m, dx, true);
    Gradient G(k, m, dx, true);
    Laplacian L(k, m, dx, true);

    if (!(norm_or_nan((sp_mat)D * vec(m + 1, fill::ones)) <= tol))
      fail();
    if (!(norm_or_nan((sp_mat)G * vec(m + 2, fill::ones)) <= tol))
      fail();
    if (!(norm_or_nan((sp_mat)L * vec(m + 2, fill::ones)) <= tol))
      fail();

    // The west and east boundary nodes are the same point, so the rows agree
    sp_mat Ds = D;
    if (!(norm_or_nan(vec(mat(Ds.row(0) - Ds.row(m + 1)).t())) <= tol))
      fail();

    // No independent boundary unknowns, so those columns are empty
    sp_mat Gs = G;
    if (!(norm_or_nan(vec(mat(Gs.col(0)))) <= tol) ||
        !(norm_or_nan(vec(mat(Gs.col(m + 1)))) <= tol))
      fail();

    // The Laplacian is the divergence of the gradient, both of them periodic
    if (!isProduct(L, D, G, tol))
      fail();
  }

  // ---- 2D ----
  for (int k : {2, 4, 6, 8}) {
    int m = 2 * k + 1;
    int n = 2 * k + 3;
    Real dx = 0.7, dy = 1.3;

    Divergence D(k, m, n, dx, dy, true);
    Gradient G(k, m, n, dx, dy, true);
    Laplacian L(k, m, n, dx, dy, true);

    int nfaces = (m + 1) * n + m * (n + 1);
    int ncells = (m + 2) * (n + 2);

    if (D.n_rows != (u32)ncells || D.n_cols != (u32)nfaces)
      fail();
    if (G.n_rows != (u32)nfaces || G.n_cols != (u32)ncells)
      fail();

    if (!(norm_or_nan((sp_mat)D * vec(nfaces, fill::ones)) <= tol))
      fail();
    if (!(norm_or_nan((sp_mat)G * vec(ncells, fill::ones)) <= tol))
      fail();
    if (!(norm_or_nan((sp_mat)L * vec(ncells, fill::ones)) <= tol))
      fail();
    if (!isProduct(L, D, G, tol))
      fail();
  }

  // ---- 3D ----
  for (int k : {2, 4}) {
    int m = 2 * k + 1;
    int n = 2 * k + 2;
    int o = 2 * k + 3;
    Real dx = 0.7, dy = 1.3, dz = 0.9;

    Divergence D(k, m, n, o, dx, dy, dz, true);
    Gradient G(k, m, n, o, dx, dy, dz, true);
    Laplacian L(k, m, n, o, dx, dy, dz, true);

    int nfaces = (m + 1) * n * o + m * (n + 1) * o + m * n * (o + 1);
    int ncells = (m + 2) * (n + 2) * (o + 2);

    if (D.n_rows != (u32)ncells || D.n_cols != (u32)nfaces)
      fail();
    if (G.n_rows != (u32)nfaces || G.n_cols != (u32)ncells)
      fail();

    if (!(norm_or_nan((sp_mat)D * vec(nfaces, fill::ones)) <= tol))
      fail();
    if (!(norm_or_nan((sp_mat)G * vec(ncells, fill::ones)) <= tol))
      fail();
    if (!(norm_or_nan((sp_mat)L * vec(ncells, fill::ones)) <= tol))
      fail();
    if (!isProduct(L, D, G, tol))
      fail();
  }

  // ---- The boundary nodes of a periodic divergence ----
  // A boundary node of a periodic axis takes the components along the other
  // axes from the cells that straddle the seam, by a midpoint interpolation
  // of order k. Take one component as x*s^d and the others as zero, x running
  // along that component's own axis and s being the signed distance to the
  // seam of another one: at a node of that seam the divergence is 0^d for
  // d < k, and it is not for d = k
  for (int dim : {2, 3})
    for (int k : {2, 4, 6, 8}) {
      int N[3] = {2 * k + 1, 2 * k + 2, dim == 3 ? 2 * k + 3 : 1};
      Real h[3] = {0.7, 1.3, 0.9};

      sp_mat D;
      if (dim == 2)
        D = Divergence(k, N[0], N[1], h[0], h[1], true);
      else
        D = Divergence(k, N[0], N[1], N[2], h[0], h[1], h[2], true);
      sp_mat Dabs = abs(D);

      // Signed distance of the cell centers to the seam, and the faces
      vec s[3], xf[3];
      for (int a = 0; a < dim; ++a) {
        s[a].set_size(N[a]);
        for (int i = 0; i < N[a]; ++i) {
          s[a](i) = (i + 0.5) * h[a];
          if (s[a](i) > N[a] * h[a] / 2)
            s[a](i) -= N[a] * h[a];
        }
        xf[a].set_size(N[a] + 1);
        for (int i = 0; i <= N[a]; ++i)
          xf[a](i) = i * h[a];
      }

      Real worst = 0, least = datum::inf;
      u32 before = 0; // Faces of the components before this one
      for (int c = 0; c < dim; ++c) {
        // The faces of this component: nodes along c, centers across
        int F[3] = {1, 1, 1};
        for (int a = 0; a < dim; ++a)
          F[a] = N[a] + (a == c);

        for (int a = 0; a < dim; ++a) { // The periodic axis it is lifted along
          if (a == c)
            continue;
          for (int d = 0; d <= k; ++d) {
            vec f(D.n_cols, fill::zeros);
            for (int l = 0; l < F[2]; ++l)
              for (int j = 0; j < F[1]; ++j)
                for (int i = 0; i < F[0]; ++i) {
                  int idx[3] = {i, j, l};
                  f(before + i + F[0] * (j + F[1] * l)) =
                      xf[c](idx[c]) * std::pow(s[a](idx[a]), d);
                }
            vec v = D * f, scale = Dabs * abs(f);

            for (int e : {0, N[a] + 1}) {
              // A cell in the middle of the grid, but on the seam of a
              int idx[3] = {k + 1, k + 1, dim == 3 ? k + 1 : 0};
              idx[a] = e;
              u32 row = idx[0] + (N[0] + 2) * (idx[1] + (N[1] + 2) * idx[2]);
              if (d < k) {
                Real err =
                    std::abs(v(row) - (d == 0)) / std::max(scale(row), (Real)1);
                // The larger of the two, and a NaN if the error is one
                worst = err > worst || err != err ? err : worst;
              } else {
                Real rel = std::abs(v(row)) / scale(row);
                least = rel < least || rel != rel ? rel : least;
              }
            }
          }
        }
        before += F[0] * F[1] * F[2];
      }
      if (!(worst <= tol) || !(least > 1e-6))
        fail();
    }

  cout << "\033[1;32mTest PASSED!\033[0m\n";

  return 0;
}
