/**
 * Tests of the coupling of a refined grid to a coarse one
 * (Utils::interpolCoarseToFine and Utils::interpolFineToCoarse):
 *
 *   1. The interpolators, on the smallest grid: from the coarse grid to the
 *      fine one a polynomial of degree up to k+1 is reproduced to roundoff,
 *      and of degree up to k-1 the other way; the second one keeps the
 *      integral, Qc'*R = Qf'; and both are the identity for a ratio of 1
 *   2. The interpolators are those of the MATLAB library (test19.m)
 *   3. On a grid with a refined block a polynomial is solved exactly, and
 *      the flux balance holds to roundoff
 *   4. On such a grid the solution converges with order k, and the errors
 *      are those of the MATLAB library
 */

#include "mole.h"
#include <functional>
#include <iostream>
#include <vector>

typedef std::function<Real(Real, Real)> Field;

static void fail(const char *what, int k) {
  cout << "\033[1;31mTest FAILED!\033[0m (" << what << ", k = " << k << ")\n";
  exit(1);
}

// Largest magnitude in A, and NaN if any of its entries is: max skips a NaN.
// The comparisons below are written as !(... <= tol), so that a NaN fails
// them
static Real maxabs(const mat &A) {
  return A.has_nan() ? datum::nan : abs(A).max();
}

// The larger of two errors, and NaN if either is
static Real worse(Real a, Real b) {
  return (a != a || b != b) ? datum::nan : std::max(a, b);
}

// The weights of the cells of m cells of step d
static vec cells(u16 k, u32 m, Real d) {
  const vec q = Divergence(k, m, d).getQ();
  return q.subvec(1, m);
}

// Solves Laplacian(u) = f on a rectangle, with u given on its boundary, on a
// grid of which one block is refined: MATLAB's poissonRefined2D.m. The
// rectangle starts at the origin and is cut into blocks of sx[i] by sy[j]
// coarse cells of size h; block (patch_i, patch_j) has r fine cells per coarse
// one. err is the largest error at the cell centers. balance is the Laplacian
// added up over the cells with the weights Q, minus the flux through the
// boundary of the rectangle, over the size of that flux.
//
// Every block is a uniform grid with its own operators and Dirichlet rows.
// The values on a side that two blocks share are unknowns too, one per
// coarse face, and their equations are the flux balances across those faces:
//
//      [ blkdiag(A)  -T ] [ v ]   [ g ]
//      [ B            0 ] [ e ] = [ 0 ]
//
// T puts the edge values e on the side points of each block, and B is the
// flux of the block on one side of a face minus that of the block on the
// other; the refined block goes through the two interpolators. No operator
// reads the four corners of a block, which stay at zero.
//
// The equations of the cells are multiplied by the square of the cell size
// and the flux balances by h, so that every coefficient is of order one:
// neither SuperLU nor Eigen scales the rows, as MATLAB's \ does, and without
// it the solution loses three or four digits
static void poissonRefined(u16 k, const std::vector<u32> &sx,
                           const std::vector<u32> &sy, Real h, u32 patch_i,
                           u32 patch_j, u32 r, const Field &u, const Field &f,
                           Real &err, Real &balance) {
  const u32 nx = sx.size(), ny = sy.size();

  // Coarse cells before each strip of blocks
  std::vector<u32> cx(nx + 1, 0), cy(ny + 1, 0);
  for (u32 i = 0; i < nx; ++i)
    cx[i + 1] = cx[i] + sx[i];
  for (u32 j = 0; j < ny; ++j)
    cy[j + 1] = cy[j] + sy[j];

  // First edge value of the left side (ev) and of the bottom side (eh) of
  // each block, one per coarse face; -1 on the boundary of the rectangle.
  // And the first unknown and the cells of each block
  imat ev(nx + 1, ny), eh(nx, ny + 1);
  ev.fill(-1);
  eh.fill(-1);
  std::vector<u32> first(nx * ny + 1, 0), bm(nx * ny), bn(nx * ny);
  u32 ne = 0;
  for (u32 j = 0, b = 0; j < ny; ++j)
    for (u32 i = 0; i < nx; ++i, ++b) {
      if (i + 1 < nx) {
        ev(i + 1, j) = ne;
        ne += sy[j];
      }
      if (j + 1 < ny) {
        eh(i, j + 1) = ne;
        ne += sx[i];
      }
      const u32 q = (i == patch_i && j == patch_j) ? r : 1;
      bm[b] = q * sx[i];
      bn[b] = q * sy[j];
      first[b + 1] = first[b] + (bm[b] + 2) * (bn[b] + 2);
    }
  const u32 nv = first[nx * ny];

  // The matrix, from its entries
  std::vector<uword> rows, cols;
  std::vector<Real> vals;
  auto put = [&](uword i, uword j, Real a) {
    rows.push_back(i);
    cols.push_back(j);
    vals.push_back(a);
  };

  vec rhs(nv + ne, fill::zeros), exact(nv), inside(nv, fill::zeros);
  vec scale(nv + ne, fill::ones);
  for (u32 c = nv; c < nv + ne; ++c)
    scale(c) = h;
  // For the balance: the operators of each block, the weights of its cells
  // and those of its faces on the boundary of the rectangle
  std::vector<sp_mat> Ls, Gs;
  std::vector<vec> Qs, ws;

  for (u32 j = 0, b = 0; j < ny; ++j)
    for (u32 i = 0; i < nx; ++i, ++b) {
      const u32 m = bm[b], n = bn[b], q = m / sx[i], o = first[b];
      const Real d = h / q;

      const Laplacian L(k, m, n, d, d);
      const RobinBC BC(k, m, d, n, d, 1, 0);
      const Gradient G(k, m, n, d, d);
      const sp_mat A = L + BC;
      // Column c of Gt is row c of G
      const sp_mat Gt = static_cast<const sp_mat &>(G).t();
      const vec qx = Divergence(k, m, d).getQ();
      const vec qy = Divergence(k, n, d).getQ();

      for (sp_mat::const_iterator it = A.begin(); it != A.end(); ++it)
        put(o + it.row(), o + it.col(), *it);

      for (u32 jj = 0; jj <= n + 1; ++jj)
        for (u32 ii = 0; ii <= m + 1; ++ii) {
          const Real x = h * cx[i] + d * (ii == 0 ? 0 : ii > m ? m : ii - 0.5);
          const Real y = h * cy[j] + d * (jj == 0 ? 0 : jj > n ? n : jj - 0.5);
          const u32 c = o + ii + jj * (m + 2);
          exact(c) = u(x, y);
          if (ii > 0 && ii <= m && jj > 0 && jj <= n) {
            inside(c) = 1;
            rhs(c) = f(x, y);
            scale(c) = d * d;
          }
        }

      // The left, right, bottom and top sides
      vec w(G.n_rows, fill::zeros);
      for (int a = 0; a < 4; ++a) {
        const u32 len = a < 2 ? n : m;
        const sword e = a == 0   ? ev(i, j)
                        : a == 1 ? ev(i + 1, j)
                        : a == 2 ? eh(i, j)
                                 : eh(i, j + 1);
        const Real outward = a % 2 ? 1 : -1;
        const vec &weights = a < 2 ? qy : qx;
        // Point and face number l of the side, from 1
        auto point = [&](u32 l) -> u32 {
          return a == 0   ? l * (m + 2)
                 : a == 1 ? m + 1 + l * (m + 2)
                 : a == 2 ? l
                          : l + (n + 1) * (m + 2);
        };
        auto face = [&](u32 l) -> u32 {
          return a == 0   ? (l - 1) * (m + 1)
                 : a == 1 ? m + (l - 1) * (m + 1)
                 : a == 2 ? (m + 1) * n + l - 1
                          : (m + 1) * n + l - 1 + n * m;
        };

        if (e < 0) { // On the boundary of the rectangle
          for (u32 l = 1; l <= len; ++l) {
            rhs(o + point(l)) = exact(o + point(l));
            w(face(l)) = outward * weights(l);
          }
        } else if (q == 1) { // A coarse block
          for (u32 l = 1; l <= len; ++l) {
            put(o + point(l), nv + e + l - 1, -1);
            for (sp_mat::const_col_iterator it = Gt.begin_col(face(l));
                 it != Gt.end_col(face(l)); ++it)
              put(nv + e + l - 1, o + it.row(), outward * (*it));
          }
        } else { // The refined block
          const sp_mat P = Utils::interpolCoarseToFine(k, len / r, r);
          const sp_mat R = Utils::interpolFineToCoarse(k, len / r, r);
          for (sp_mat::const_iterator it = P.begin(); it != P.end(); ++it)
            put(o + point(it.row() + 1), nv + e + it.col(), -(*it));
          for (sp_mat::const_iterator it = R.begin(); it != R.end(); ++it)
            for (sp_mat::const_col_iterator g =
                     Gt.begin_col(face(it.col() + 1));
                 g != Gt.end_col(face(it.col() + 1)); ++g)
              put(nv + e + it.row(), o + g.row(), outward * (*it) * (*g));
        }
      }

      Ls.push_back(L);
      Gs.push_back(G);
      Qs.push_back(kron(qy, qx));
      ws.push_back(w);
    }

  umat locations(2, rows.size());
  for (uword i = 0; i < rows.size(); ++i) {
    locations(0, i) = rows[i];
    locations(1, i) = cols[i];
    vals[i] *= scale(rows[i]);
  }
  rhs %= scale;
  const sp_mat M(true, locations, vec(vals), nv + ne, nv + ne);

#ifdef EIGEN
  const vec z = Utils::spsolve_eigen(M, rhs);
#else
  const vec z = spsolve(M, rhs); // Will use SuperLU
#endif

  err = maxabs((z.head(nv) - exact) % inside);

  Real laplacian = 0, flux = 0, size = 0;
  for (u32 b = 0; b < nx * ny; ++b) {
    const vec v = z.subvec(first[b], first[b + 1] - 1);
    const vec t = ws[b] % (Gs[b] * v);
    laplacian += dot(Qs[b], Ls[b] * v);
    flux += accu(t);
    size += accu(abs(t));
  }
  balance = std::abs(laplacian - flux) / size;
}

int main() {
  const Real tol = 1e-12;

  // ---- 1. The interpolators ----
  for (u16 k : {2, 4, 6, 8}) {
    const u32 m = 2 * k + 1;
    for (u32 r : {1, 2, 4}) {
      const sp_mat P = Utils::interpolCoarseToFine(k, m, r);
      const sp_mat R = Utils::interpolFineToCoarse(k, m, r);
      if (P.n_rows != r * m || P.n_cols != m || R.n_rows != m ||
          R.n_cols != r * m)
        fail("size of the interpolators", k);

      // Cell centers of the two grids
      const vec xc = (regspace(1, m) - 0.5) / m;
      const vec xf = (regspace(1, r * m) - 0.5) / (r * m);
      Real e = 0;
      for (int i = 0; i <= k + 1; ++i)
        e = worse(e, maxabs(P * pow(xc, i) - pow(xf, i)));
      for (int i = 0; i <= k - 1; ++i)
        e = worse(e, maxabs(R * pow(xf, i) - pow(xc, i)));
      if (!(e <= tol))
        fail("exactness of the interpolators", k);

      if (!(maxabs(R.t() * cells(k, m, 1) - cells(k, r * m, 1.0 / r)) <= tol))
        fail("integral kept", k);

      if (r == 1 && !(worse(maxabs(mat(P) - eye(m, m)),
                            maxabs(mat(R) - eye(m, m))) <= tol))
        fail("identity for a ratio of 1", k);
    }
  }

  // ---- 2. The interpolators are the ones of the MATLAB library, whose
  //      test19 has these same entries (k = 4, 9 coarse cells, ratio 2) ----
  {
    const mat P(Utils::interpolCoarseToFine(4, 9, 2));
    const mat R(Utils::interpolFineToCoarse(4, 9, 2));
    const Real p1[6] = {1.6995849609375, -1.6995849609375, 1.888427734375,
                        -1.307373046875, 0.4998779296875,  -0.0809326171875};
    const Real p8[6] = {0.0093994140625, -0.0845947265625, 0.845947265625,
                        0.281982421875,  -0.0604248046875, 0.0076904296875};
    const Real r1[4] = {0.515062816706, 0.331381967527, 0.191245239240,
                        0.080742985883};
    const Real r5[4] = {2.857469434e-05, 0.520001142988, 0.520001142988,
                        2.857469434e-05};
    Real e = 0;
    for (int j = 0; j < 6; ++j) {
      e = worse(e, std::abs(P(0, j) - p1[j]));
      e = worse(e, std::abs(P(7, 1 + j) - p8[j]));
    }
    for (int j = 0; j < 4; ++j) {
      e = worse(e, std::abs(R(0, j) - r1[j]));
      e = worse(e, std::abs(R(4, 7 + j) - r5[j]));
    }
    if (!(e <= 1e-11))
      fail("interpolators of the MATLAB library", 4);
  }

  // ---- 3. A polynomial solved exactly. The unit square is cut into three
  //      by three blocks of 2k+1 coarse cells, and the middle one is
  //      refined. The flux balance holds to roundoff in every solve, here
  //      and below ----
  for (u16 k : {2, 4, 6, 8}) {
    const u32 c = 2 * k + 1;
    const int a = k - 1;
    const Field u = [a](Real x, Real y) {
      return (std::pow(x, a) + x + 1) * (std::pow(y, a) - 2 * y + 1);
    };
    const Field f = [a](Real x, Real y) {
      return a > 1 ? a * (a - 1) *
                         (std::pow(x, a - 2) * (std::pow(y, a) - 2 * y + 1) +
                          (std::pow(x, a) + x + 1) * std::pow(y, a - 2))
                   : 0.0;
    };
    for (u32 r : {2, 4}) {
      Real err, balance;
      poissonRefined(k, {c, c, c}, {c, c, c}, 1.0 / (3 * c), 1, 1, r, u, f, err,
                     balance);
      if (!(err <= 1e-9))
        fail("polynomial", k);
      if (!(balance <= 1e-11))
        fail("flux balance", k);
    }
  }

  // ---- 4. The order, with blocks of 2k+1 and of twice as many coarse
  //      cells, and the errors themselves: they are the ones of the MATLAB
  //      library too ----
  const Field u = [](Real x, Real y) {
    return std::sin(5 * x + 1) * std::cos(4 * y);
  };
  const Field f = [](Real x, Real y) {
    return -41 * std::sin(5 * x + 1) * std::cos(4 * y);
  };
  // r, k, error, error on the finer grid
  const Real ref[5][4] = {
      {2, 2, 4.6006e-3, 1.2650e-3},  {2, 4, 4.2250e-6, 2.6863e-7},
      {2, 6, 1.5038e-8, 1.5189e-10}, {4, 2, 4.5023e-3, 1.2340e-3},
      {4, 4, 4.5848e-6, 2.6741e-7},
  };
  for (int i = 0; i < 5; ++i) {
    const u32 r = ref[i][0];
    const u16 k = ref[i][1];
    Real err[2], balance;
    for (u32 j = 1; j <= 2; ++j) {
      const u32 c = j * (2 * k + 1);
      poissonRefined(k, {c, c, c}, {c, c, c}, 1.0 / (3 * c), 1, 1, r, u, f,
                     err[j - 1], balance);
      if (!(balance <= 1e-11))
        fail("flux balance", k);
    }
    if (!(std::log2(err[0] / err[1]) >= k - 0.5))
      fail("order of accuracy", k);
    if (!(worse(std::abs(err[0] / ref[i][2] - 1),
                std::abs(err[1] / ref[i][3] - 1)) <= 0.01))
      fail("errors of the MATLAB library", k);
  }

  cout << "\033[1;32mTest PASSED!\033[0m\n";

  return 0;
}
