/**
 * Tests of the interpolators of order k between the centers, the faces and
 * the nodes of a staggered grid (Utils::interpolCentersToFacesD,
 * interpolFacesToCentersG, interpolCentersToNodes and
 * interpolNodesToCenters):
 *
 *   1. In 1-D a row holds the weights of the polynomial through its own
 *      points: the k around it, or the k+1 nearest to the end of the axis
 *      in the k/2-1 rows next to that end. The value at each end is copied
 *   2. In 1-D, 2-D and 3-D a polynomial of degree k-1 in each variable is
 *      interpolated to roundoff, with a different number of cells along
 *      each axis, on two grids whose axes rank the opposite way by their
 *      cells: that checks the layout of the fields too. And on a grid with
 *      as many cells along every axis
 *   3. A smooth field is interpolated with an error of order k: so are the
 *      cell centers of a stretched grid, from its edges
 *   4. In 1-D they are the building blocks of the curvilinear operators,
 *      which are computed and not tabulated
 *   5. They are the ones of the MATLAB library
 */

#include "mole.h"
#include <iostream>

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

// The larger of the two, and NaN if b is one
static Real worse(Real a, Real b) { return b > a || b != b ? b : a; }

// The m+1 nodes of m cells of step d from a, and the m+2 centers: the cell
// centers and the two boundary points
static vec nodes(Real a, Real d, u32 m) { return a + d * regspace(0, m); }

static vec centers(Real a, Real d, u32 m) {
  vec c(m + 2);
  c(0) = a;
  c(m + 1) = a + d * m;
  for (u32 i = 1; i <= m; ++i)
    c(i) = a + d * (i - 0.5);
  return c;
}

// A vector without its two ends, and with its two ends set to zero
static vec inner(const vec &v) { return v.subvec(1, v.n_elem - 2); }

static vec noEnds(vec v) {
  v(0) = v(v.n_elem - 1) = 0;
  return v;
}

// A polynomial of degree d at the points x. Every coefficient is different
// from zero, and they depend on s
static vec poly(const vec &x, int d, Real s) {
  vec v(x.n_elem, fill::zeros);
  for (int p = d; p >= 0; --p)
    v = v % x + (1 + s * p) / (p + 1.0);
  return v;
}

// The stretching of test16.m
static vec stretch(const vec &s) { return s + 0.1 * sin(2 * datum::pi * s); }

// Weights at t of the polynomial through the points x: those of Lagrange
static rowvec lagrange(const vec &x, Real t) {
  rowvec w(x.n_elem);
  for (u32 j = 0; j < x.n_elem; ++j) {
    long double p = 1;
    for (u32 l = 0; l < x.n_elem; ++l)
      if (l != j)
        p *= ((long double)t - x(l)) / ((long double)x(j) - x(l));
    w(j) = (Real)p;
  }
  return w;
}

// How far the rows of the 1-D interpolator I, from the points xs to the
// points xt, are from what they should hold
static Real rowsError(u16 k, const sp_mat &I, const vec &xs, const vec &xt) {
  const u32 rows = I.n_rows, cols = I.n_cols, p = k / 2 - 1;
  if (rows != xt.n_elem || cols != xs.n_elem ||
      I.n_nonzero != 2 + 2 * p * (k + 1) + (rows - 2 - 2 * p) * k)
    return datum::nan;

  const mat M(I);
  Real worst = 0;
  for (u32 r = 0; r < rows; ++r) {
    // The points that the row takes
    u32 first, len;
    if (r == 0 || r == rows - 1) {
      first = r == 0 ? 0 : cols - 1;
      len = 1;
    } else if (r <= p || r + p >= rows - 1) {
      first = r <= p ? 0 : cols - k - 1;
      len = k + 1;
    } else {
      // As many on each side
      const uvec below = find(xs < xt(r));
      first = below.n_elem - k / 2;
      len = k;
    }
    rowvec want(cols, fill::zeros);
    want.subvec(first, first + len - 1) =
        lagrange(xs.subvec(first, first + len - 1), xt(r));
    worst = worse(worst, maxabs(M.row(r) - want));
  }
  return worst;
}

// Every matrix as one number, the one that MATLAB gives for
// sqrt(1:rows)*A*sqrt(1:cols)'
static Real reduced(const sp_mat &A) {
  const vec x = A * sqrt(regspace(1, A.n_cols));
  return dot(sqrt(regspace(1, A.n_rows)), x);
}

int main() {
  const Real tol = 1e-12;

  for (u16 k : {2, 4, 6, 8, 10}) {
    // The interpolators from the centers are tabulated up to k = 8
    const bool both = k <= 8;

    // ---- 1. The rows, in 1-D, on the smallest grid and on larger ones ----
    for (u32 m : {(u32)k, (u32)k + 1, 2u * k + 1, 50u}) {
      const vec xn = nodes(0, 1, m), xc = centers(0, 1, m);
      if (both &&
          !(rowsError(k, Utils::interpolCentersToFacesD(k, m), xc, xn) <= tol))
        fail("rows, centers to faces", k);
      if (!(rowsError(k, Utils::interpolFacesToCentersG(k, m), xn, xc) <= tol))
        fail("rows, faces to centers", k);
    }

    // ---- 2. Polynomials of degree k-1 in each variable ----
    // On three grids. The first has the k cells that the interpolators take
    // at least along x, one more along z and two more along y. The second
    // is larger and has the fewest cells along y, one more along z and two
    // more along x: of any two axes, each has more cells than the other
    // once. The third has k+3 cells along every axis
    const int d = k - 1;
    for (int s = 0; s < 3; ++s) {
      const u32 grids[3][3] = {{k, k + 2u, k + 1u},
                               {2u * k + 3, 2u * k + 1, 2u * k + 2},
                               {k + 3u, k + 3u, k + 3u}};
      const u32 m = grids[s][0], n = grids[s][1], o = grids[s][2];
      const Real dx = 1.0 / m, dy = 0.8 / n, dz = 1.2 / o;
      const vec xn = nodes(0.1, dx, m), xc = centers(0.1, dx, m);
      const vec yn = nodes(-0.3, dy, n), yc = centers(-0.3, dy, n);
      const vec zn = nodes(0.2, dz, o), zc = centers(0.2, dz, o);

      // One polynomial per axis and per component of a vector field
      const Real c[3][3] = {{0.3, 0.7, 1.3}, {1.1, 0.2, 0.9}, {0.5, 1.7, 0.4}};
      auto px = [&](const vec &x, int q) { return poly(x, d, c[q][0]); };
      auto py = [&](const vec &y, int q) { return poly(y, d, c[q][1]); };
      auto pz = [&](const vec &z, int q) { return poly(z, d, c[q][2]); };

      vec e(12, fill::zeros);

      // 1-D
      if (both) {
        const sp_mat I = Utils::interpolCentersToFacesD(k, m);
        const sp_mat N = Utils::interpolCentersToNodes(k, m);
        e(0) = maxabs(I * px(xc, 0) - px(xn, 0));
        e(1) = maxabs(N * px(xc, 0) - px(xn, 0));
      }
      {
        const sp_mat I = Utils::interpolFacesToCentersG(k, m);
        const sp_mat N = Utils::interpolNodesToCenters(k, m);
        e(2) = maxabs(I * px(xn, 0) - px(xc, 0));
        e(3) = maxabs(N * px(xn, 0) - px(xc, 0));
      }

      // 2-D. A vector field has its x-component at the faces normal to x,
      // which are nodes along x and cell centers along y, and its
      // y-component at those normal to y; x runs fastest
      {
        const vec Uc = kron(py(yc, 0), px(xc, 0));
        const vec Vc = kron(py(yc, 1), px(xc, 1));
        const vec Uf = kron(py(inner(yc), 0), px(xn, 0));
        const vec Vf = kron(py(yn, 1), px(inner(xc), 1));
        if (both) {
          const sp_mat I = Utils::interpolCentersToFacesD(k, m, n);
          if (I.n_rows != 2 * m * n + m + n ||
              I.n_cols != 2 * (m + 2) * (n + 2))
            fail("size, centers to faces, 2-D", k);
          e(4) = maxabs(I * join_cols(Uc, Vc) - join_cols(Uf, Vf));
        }
        // Back at the centers a component is left at zero on the boundaries
        // along the other axis, where it has no faces
        const sp_mat I = Utils::interpolFacesToCentersG(k, m, n);
        if (I.n_rows != 2 * (m + 2) * (n + 2) || I.n_cols != 2 * m * n + m + n)
          fail("size, faces to centers, 2-D", k);
        e(5) = maxabs(I * join_cols(Uf, Vf) -
                      join_cols(kron(noEnds(py(yc, 0)), px(xc, 0)),
                                kron(py(yc, 1), noEnds(px(xc, 1)))));

        // A scalar field, between the centers and the nodes
        const vec Fn = kron(py(yn, 2), px(xn, 2));
        const vec Fc = kron(py(yc, 2), px(xc, 2));
        if (both) {
          const sp_mat N = Utils::interpolCentersToNodes(k, m, n);
          if (N.n_rows != (m + 1) * (n + 1) || N.n_cols != (m + 2) * (n + 2))
            fail("size, centers to nodes, 2-D", k);
          e(6) = maxabs(N * Fc - Fn);
        }
        const sp_mat N = Utils::interpolNodesToCenters(k, m, n);
        if (N.n_rows != (m + 2) * (n + 2) || N.n_cols != (m + 1) * (n + 1))
          fail("size, nodes to centers, 2-D", k);
        e(7) = maxabs(N * Fn - Fc);
      }

      // 3-D
      {
        const u32 cells = (m + 2) * (n + 2) * (o + 2);
        const u32 faces = 3 * m * n * o + m * n + m * o + n * o;
        auto field = [&](const vec &x, const vec &y, const vec &z, int q) {
          return vec(kron(pz(z, q), kron(py(y, q), px(x, q))));
        };
        const vec Uf = field(xn, inner(yc), inner(zc), 0);
        const vec Vf = field(inner(xc), yn, inner(zc), 1);
        const vec Wf = field(inner(xc), inner(yc), zn, 2);
        const vec at = join_cols(Uf, Vf, Wf);
        if (both) {
          const sp_mat I = Utils::interpolCentersToFacesD(k, m, n, o);
          if (I.n_rows != faces || I.n_cols != 3 * cells)
            fail("size, centers to faces, 3-D", k);
          e(8) =
              maxabs(I * join_cols(field(xc, yc, zc, 0), field(xc, yc, zc, 1),
                                   field(xc, yc, zc, 2)) -
                     at);
        }
        const sp_mat I = Utils::interpolFacesToCentersG(k, m, n, o);
        if (I.n_rows != 3 * cells || I.n_cols != faces)
          fail("size, faces to centers, 3-D", k);
        const vec U =
            kron(noEnds(pz(zc, 0)), kron(noEnds(py(yc, 0)), px(xc, 0)));
        const vec V =
            kron(noEnds(pz(zc, 1)), kron(py(yc, 1), noEnds(px(xc, 1))));
        const vec W =
            kron(pz(zc, 2), kron(noEnds(py(yc, 2)), noEnds(px(xc, 2))));
        e(9) = maxabs(I * at - join_cols(U, V, W));

        const vec Fn = field(xn, yn, zn, 1);
        const vec Fc = field(xc, yc, zc, 1);
        if (both) {
          const sp_mat N = Utils::interpolCentersToNodes(k, m, n, o);
          if (N.n_rows != (m + 1) * (n + 1) * (o + 1) || N.n_cols != cells)
            fail("size, centers to nodes, 3-D", k);
          e(10) = maxabs(N * Fc - Fn);
        }
        const sp_mat N = Utils::interpolNodesToCenters(k, m, n, o);
        if (N.n_rows != cells || N.n_cols != (m + 1) * (n + 1) * (o + 1))
          fail("size, nodes to centers, 3-D", k);
        e(11) = maxabs(N * Fn - Fc);
      }

      // In 3-D the roundoff of three one-sided rows multiplies: their
      // weights add up to 25 in magnitude for k = 10
      if (!(maxabs(e.head(8)) <= tol) || !(maxabs(e.tail(4)) <= 1e3 * tol))
        fail("polynomials", k);
    }

    // ---- 3. Order of accuracy, with the stretching of a grid as the smooth
    //      field: from the faces to the centers, that is the cell centers of
    //      a stretched grid from its edges. For k = 10 the rate between two
    //      grids has not settled by the time the error meets roundoff (8.3
    //      from 20 to 40 cells, 10.2 from 30 to 60): there the polynomials
    //      above are the check ----
    if (both) {
      Real err[2][2];
      const u32 ms[2] = {20, 40};
      for (int r = 0; r < 2; ++r) {
        const u32 m = ms[r];
        const vec xn = nodes(0, 1.0 / m, m), xc = centers(0, 1.0 / m, m);
        err[0][r] = maxabs(Utils::interpolFacesToCentersG(k, m) * stretch(xn) -
                           stretch(xc));
        err[1][r] = maxabs(Utils::interpolCentersToFacesD(k, m) * stretch(xc) -
                           stretch(xn));
      }
      for (int q = 0; q < 2; ++q)
        if (!(std::log2(err[q][0] / err[q][1]) >= k - 0.5))
          fail("order of accuracy", k);
    }

    // ---- 4. The building blocks of the curvilinear operators ----
    {
      const u32 m = 2 * k + 1;
      const sp_mat G = Utils::interpolFacesToCentersG(k, m);
      if (!(maxabs(mat(G - Curvilinear::nodesToCenters(k, m))) <= tol))
        fail("curvilinear building block, nodes to centers", k);
      if (both) {
        const sp_mat D = Utils::interpolCentersToFacesD(k, m);
        if (!(maxabs(mat(D - Curvilinear::centersToNodes(k, m))) <= tol))
          fail("curvilinear building block, centers to nodes", k);
      }
    }
  }

  // ---- 5. They are the ones of the MATLAB library. With k, k+2 and k+1
  //      cells along x, y and z: from the centers to the faces, from the
  //      faces to the centers, from the centers to the nodes and from the
  //      nodes to the centers, each in 1-D, 2-D and 3-D ----
  const Real nan = datum::nan;
  const Real ref[5][12] = {
      {6.6888464865293438, 360.21184488686379, 9118.6596947170892,
       8.8959532677158908, 446.48777638481948, 11352.022636356254,
       6.6888464865293438, 149.58543214879882, 2568.2704272570581,
       8.8959532677158908, 238.70338564131353, 5110.0908072850343},
      {16.212670284158449, 2172.2767823057557, 142953.9487595465,
       19.434852541408013, 2515.7062208879925, 166224.86505358416,
       16.212670284158449, 735.38417311033459, 28024.528222877769,
       19.434852541408013, 1007.3642620625167, 44757.692580651674},
      {29.694600204919453, 7312.1469690228441, 908858.41306493222,
       33.92828589260705, 8184.5874365567724, 1020154.3802124449,
       29.694600204919453, 2267.5567078691183, 152029.20288345742,
       33.92828589260705, 2878.2347938431776, 217049.17955271009},
      {47.192022176666072, 18419.716450891974, 3698373.8313856935,
       52.424667992074717, 20188.991104154127, 4061712.3251716364,
       47.192022176666072, 5444.2264024682618, 566281.865276739,
       52.424667992074717, 6596.9186610573552, 754707.92399269016},
      {nan, nan, nan, 74.920864617215159, 42032.670880735117, 12429621.21642844,
       nan, nan, nan, 74.920864617215159, 13098.9890020987, 2114142.731263021},
  };
  for (int i = 0; i < 5; ++i) {
    const u16 k = 2 * (i + 1);
    const u32 m = k, n = k + 2, o = k + 1;
    sp_mat I[12];
    if (k <= 8) {
      I[0] = Utils::interpolCentersToFacesD(k, m);
      I[1] = Utils::interpolCentersToFacesD(k, m, n);
      I[2] = Utils::interpolCentersToFacesD(k, m, n, o);
      I[6] = Utils::interpolCentersToNodes(k, m);
      I[7] = Utils::interpolCentersToNodes(k, m, n);
      I[8] = Utils::interpolCentersToNodes(k, m, n, o);
    }
    I[3] = Utils::interpolFacesToCentersG(k, m);
    I[4] = Utils::interpolFacesToCentersG(k, m, n);
    I[5] = Utils::interpolFacesToCentersG(k, m, n, o);
    I[9] = Utils::interpolNodesToCenters(k, m);
    I[10] = Utils::interpolNodesToCenters(k, m, n);
    I[11] = Utils::interpolNodesToCenters(k, m, n, o);
    for (int c = 0; c < 12; ++c)
      if (ref[i][c] == ref[i][c] &&
          !(std::abs(reduced(I[c]) / ref[i][c] - 1) <= tol))
        fail("interpolators of the MATLAB library", k);
  }

  cout << "\033[1;32mTest PASSED!\033[0m\n";

  return 0;
}
