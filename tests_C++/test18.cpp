/**
 * Tests of the boundary operators of the non-uniform grids
 * (NonUniform::robinBC and NonUniform::mixedBC), the counterpart of
 * test20.m:
 *
 *   1. On uniform ticks they are RobinBC and MixedBC
 *   2. On any ticks they are exact for linear fields: every side gets its
 *      own condition, along its own outward normal, whichever way the ticks
 *      run, down to the fewest cells that they take. With the opposite
 *      coefficients they are the opposite operators
 *   3. Poisson's equation in 1-D with a*u + b*du/dn given at both ends, on
 *      increasing ticks and on decreasing ones, and in 2-D with a different
 *      condition on each side: the errors are those of a separate
 *      implementation
 *   4. They are the ones of the MATLAB library
 *   5. On a tensor-product grid they are the curvilinear boundary operators
 *   6. mixedBC refuses the types and the coefficients that MixedBC refuses
 */

#include "mole.h"
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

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

// The same for the entries of a sparse matrix
static Real maxabsSparse(const sp_mat &A) {
  Real worst = 0;
  for (sp_mat::const_iterator it = A.begin(); it != A.end(); ++it) {
    const Real v = std::abs(*it);
    if (v > worst || v != v)
      worst = v;
    if (v != v)
      break;
  }
  return worst;
}

// Whether A is B: as large, and equal to a part in 1e12 of its largest entry
static bool same(const sp_mat &A, const sp_mat &B) {
  return A.n_rows == B.n_rows && A.n_cols == B.n_cols &&
         maxabsSparse(A - B) <= 1e-12 * maxabsSparse(B);
}

// The stretching of test16.m
static vec stretch(const vec &s) { return s + 0.1 * sin(2 * datum::pi * s); }

// Nodes and centers of m cells of step d from a
static vec nodes(Real a, Real d, u32 m) { return a + d * regspace(0, m); }

static vec centers(Real a, Real d, u32 m) {
  vec c(m + 2);
  c(0) = a;
  c(m + 1) = a + d * m;
  for (u32 i = 1; i <= m; ++i)
    c(i) = a + d * (i - 0.5);
  return c;
}

// The cell centers that the operators need, with the two boundaries, from
// the edges of a stretched grid
static vec centersOf(u16 k, const vec &edges) {
  return Utils::interpolFacesToCentersG(k, edges.n_elem - 1) * edges;
}

// Uneven edges of m cells from a, with steps between d and d + w, and the
// midpoints of the cells, with the two boundaries
static vec uneven(Real a, Real d, Real w, Real f, u32 m) {
  vec e(m + 1);
  e(0) = a;
  for (u32 i = 1; i <= m; ++i)
    e(i) = e(i - 1) + d + w * std::abs(std::sin(f * i));
  return e;
}

static vec midpoints(const vec &e) {
  const u32 m = e.n_elem - 1;
  vec c(m + 2);
  c(0) = e(0);
  c(m + 1) = e(m);
  for (u32 i = 1; i <= m; ++i)
    c(i) = (e(i - 1) + e(i)) / 2;
  return c;
}

// The way that some ticks run: 1 if they increase and -1 if they decrease
static Real direction(const vec &t) { return t(t.n_elem - 1) > t(0) ? 1 : -1; }

// The coefficients of a condition with the opposite sign: they give the
// opposite operator
static std::vector<Real> opposite(std::vector<Real> c) {
  for (Real &v : c)
    v = -v;
  return c;
}

// The larger of the two, and NaN if either is one
static Real worse(Real a, Real b) { return b > a || b != b ? b : a; }

static vec solve(const sp_mat &A, const vec &b) {
#ifdef EIGEN
  // Use Eigen only if SuperLU (faster) is not available
  return Utils::spsolve_eigen(A, b);
#else
  return spsolve(A, b); // Will use SuperLU
#endif
}

// A matrix as one number, the one that MATLAB gives for
// sqrt(1:rows)*A*sqrt(1:cols)'
static Real reduced(const sp_mat &A) {
  const vec x = A * sqrt(regspace(1, A.n_cols));
  return dot(sqrt(regspace(1, A.n_rows)), x);
}

int main() {
  const Real tol = 1e-10;

  // A condition of each type, with different coefficients on the six sides
  const std::string left = "Dirichlet", right = "Neumann", bottom = "Robin",
                    top = "Neumann", front = "Neumann", back = "Robin";
  const std::vector<Real> cl = {2}, cr = {3}, cb = {2, 3}, ct = {1}, cf = {2},
                          ck = {1, 4};

  // ---- 1. Uniform ticks ----
  for (u16 k : {2, 4, 6, 8}) {
    const u32 m = 2 * k + 1, n = 2 * k + 2, o = 2 * k + 3;
    const Real dx = 0.37, dy = 0.21, dz = 0.5;
    const vec xc = centers(0, dx, m), yc = centers(0, dy, n),
              zc = centers(0, dz, o);

    const sp_mat R1 = RobinBC(k, m, dx, 2, 3);
    const sp_mat R2 = RobinBC(k, m, dx, n, dy, 2, 3);
    const sp_mat R3 = RobinBC(k, m, dx, n, dy, o, dz, 2, 3);
    const sp_mat M1 = MixedBC(k, m, dx, left, cl, right, cr);
    const sp_mat M2 =
        MixedBC(k, m, dx, n, dy, left, cl, right, cr, bottom, cb, top, ct);
    const sp_mat M3 = MixedBC(k, m, dx, n, dy, o, dz, left, cl, right, cr,
                              bottom, cb, top, ct, front, cf, back, ck);
    // The same conditions with the two sides of each axis exchanged: every
    // type is then met at the first tick and at the last one
    const sp_mat N1 = MixedBC(k, m, dx, right, cr, left, cl);
    const sp_mat N2 =
        MixedBC(k, m, dx, n, dy, right, cr, left, cl, top, ct, bottom, cb);
    const sp_mat N3 = MixedBC(k, m, dx, n, dy, o, dz, right, cr, left, cl, top,
                              ct, bottom, cb, back, ck, front, cf);
    if (!same(NonUniform::robinBC(k, xc, 2, 3), R1) ||
        !same(NonUniform::robinBC(k, xc, yc, 2, 3), R2) ||
        !same(NonUniform::robinBC(k, xc, yc, zc, 2, 3), R3) ||
        !same(NonUniform::mixedBC(k, xc, left, cl, right, cr), M1) ||
        !same(NonUniform::mixedBC(k, xc, yc, left, cl, right, cr, bottom, cb,
                                  top, ct),
              M2) ||
        !same(NonUniform::mixedBC(k, xc, yc, zc, left, cl, right, cr, bottom,
                                  cb, top, ct, front, cf, back, ck),
              M3) ||
        !same(NonUniform::mixedBC(k, xc, right, cr, left, cl), N1) ||
        !same(NonUniform::mixedBC(k, xc, yc, right, cr, left, cl, top, ct,
                                  bottom, cb),
              N2) ||
        !same(NonUniform::mixedBC(k, xc, yc, zc, right, cr, left, cl, top, ct,
                                  bottom, cb, back, ck, front, cf),
              N3))
      fail("uniform ticks", k);

    // Dirichlet conditions do not depend on the ticks: two entries, and
    // nothing of the gradient
    const sp_mat D1 = NonUniform::robinBC(k, stretch(xc / xc(m + 1)), 1, 0);
    const sp_mat Du = RobinBC(k, m, 1, 1, 0);
    if (D1.n_nonzero != 2 || !(maxabsSparse(D1 - Du) <= 0))
      fail("Dirichlet conditions", k);
  }

  // ---- 2. Linear fields on uneven ticks ----
  // The cell centers are the midpoints of the edges. On each side
  // a*u + b*du/dn is exact, n being the outward normal, and the other rows
  // are empty. The corners belong to the sides of y; in 3-D the edges and
  // the corners belong to the sides of z first, and to those of y next.
  // Four times. In the first three the 2k cells that the operators take at
  // least are along x, then along y, then along z, with one more and two
  // more along the axes that follow; and the ticks of y, then of z, then of
  // x decrease. In the fourth every axis has the fewest cells, and its ticks
  // decrease. The first tick of an axis whose ticks decrease, which takes
  // its "left", "bottom" or "front" condition, is its largest coordinate
  for (u16 k : {2, 4, 6, 8}) {
    for (int trial = 0; trial < 4; ++trial) {
      const u32 more[4][3] = {{0, 1, 2}, {2, 0, 1}, {1, 2, 0}, {0, 0, 0}};
      const u32 m = 2 * k + more[trial][0], n = 2 * k + more[trial][1],
                o = 2 * k + more[trial][2];
      const Real ux = 2, uy = -3, uz = 0.5;
      vec xc = midpoints(uneven(0, 0.3, 0.2, 7.3, m));
      vec yc = midpoints(uneven(-1, 0.2, 0.1, 3.1, n));
      vec zc = midpoints(uneven(0.5, 0.1, 0.3, 5.7, o));
      if (trial == 2 || trial == 3)
        xc = reverse(xc);
      if (trial == 0 || trial == 3)
        yc = reverse(yc);
      if (trial == 1 || trial == 3)
        zc = reverse(zc);
      // The way the ticks of each axis run: the outward normal points along
      // the axis at its last tick if they increase, and at its first one if
      // they decrease
      const Real sx = direction(xc), sy = direction(yc), sz = direction(zc);

      // 1-D, along each axis: each type at the first tick and at the last
      // one, with these coefficients and with the opposite ones (sg = -1),
      // which give the opposite values. dn is du/dn at the last tick, and
      // -dn at the first one
      {
        const vec ticks[3] = {xc, yc, zc};
        const Real slope[3] = {ux, uy, uz};
        Real e = 0;
        for (int a = 0; a < 3; ++a) {
          const vec &t = ticks[a];
          const u32 last = t.n_elem - 1;
          const vec U = 1 + slope[a] * t;
          const Real dn = slope[a] * direction(t);
          for (Real sg : {1.0, -1.0}) {
            const std::vector<Real> cR = {2 * sg, 3 * sg}, cN = {0.7 * sg},
                                    cD = {5 * sg};
            vec E(t.n_elem, fill::zeros);
            E(0) = 2 * U(0) - 3 * dn;
            E(last) = 0.7 * dn;
            sp_mat B = NonUniform::mixedBC(k, t, "Robin", cR, "Neumann", cN);
            e = worse(e, maxabs(B * U - sg * E));
            E(last) = 2 * U(last) + 3 * dn;
            B = NonUniform::robinBC(k, t, cR[0], cR[1]);
            e = worse(e, maxabs(B * U - sg * E));
            E(0) = -0.7 * dn;
            E(last) = 5 * U(last);
            B = NonUniform::mixedBC(k, t, "Neumann", cN, "Dirichlet", cD);
            e = worse(e, maxabs(B * U - sg * E));
            E(0) = 5 * U(0);
            E(last) = 2 * U(last) + 3 * dn;
            B = NonUniform::mixedBC(k, t, "Dirichlet", cD, "Robin", cR);
            e = worse(e, maxabs(B * U - sg * E));
          }
        }
        if (!(e <= tol))
          fail("linear fields, 1-D", k);
      }

      // 2-D. With the opposite coefficients, the opposite values
      {
        vec U((m + 2) * (n + 2)), E(U.n_elem), R(U.n_elem);
        for (u32 j = 0, p = 0; j < n + 2; ++j)
          for (u32 i = 0; i < m + 2; ++i, ++p) {
            const Real u = 1 + ux * xc(i) + uy * yc(j);
            U(p) = u;
            if (j == 0) { // Robin [2 3], at the first tick of y
              E(p) = 2 * u - 3 * sy * uy;
              R(p) = 2 * u - 3 * sy * uy;
            } else if (j == n + 1) { // Neumann 1, at the last one
              E(p) = sy * uy;
              R(p) = 2 * u + 3 * sy * uy;
            } else if (i == 0) { // Dirichlet 2
              E(p) = 2 * u;
              R(p) = 2 * u - 3 * sx * ux;
            } else if (i == m + 1) { // Neumann 3
              E(p) = 3 * sx * ux;
              R(p) = 2 * u + 3 * sx * ux;
            } else {
              E(p) = 0;
              R(p) = 0;
            }
          }
        vec e(4);
        e(0) = maxabs(NonUniform::mixedBC(k, xc, yc, left, cl, right, cr,
                                          bottom, cb, top, ct) *
                          U -
                      E);
        e(1) = maxabs(NonUniform::robinBC(k, xc, yc, 2, 3) * U - R);
        e(2) = maxabs(NonUniform::mixedBC(k, xc, yc, left, opposite(cl), right,
                                          opposite(cr), bottom, opposite(cb),
                                          top, opposite(ct)) *
                          U +
                      E);
        e(3) = maxabs(NonUniform::robinBC(k, xc, yc, -2, -3) * U + R);
        if (!(maxabs(e) <= tol))
          fail("linear fields, 2-D", k);
      }

      // 3-D
      {
        vec U((m + 2) * (n + 2) * (o + 2)), E(U.n_elem), R(U.n_elem);
        for (u32 l = 0, p = 0; l < o + 2; ++l)
          for (u32 j = 0; j < n + 2; ++j)
            for (u32 i = 0; i < m + 2; ++i, ++p) {
              const Real u = 1 + ux * xc(i) + uy * yc(j) + uz * zc(l);
              U(p) = u;
              if (l == 0) { // Neumann 2
                E(p) = -2 * sz * uz;
                R(p) = 2 * u - 3 * sz * uz;
              } else if (l == o + 1) { // Robin [1 4]
                E(p) = u + 4 * sz * uz;
                R(p) = 2 * u + 3 * sz * uz;
              } else if (j == 0) {
                E(p) = 2 * u - 3 * sy * uy;
                R(p) = 2 * u - 3 * sy * uy;
              } else if (j == n + 1) {
                E(p) = sy * uy;
                R(p) = 2 * u + 3 * sy * uy;
              } else if (i == 0) {
                E(p) = 2 * u;
                R(p) = 2 * u - 3 * sx * ux;
              } else if (i == m + 1) {
                E(p) = 3 * sx * ux;
                R(p) = 2 * u + 3 * sx * ux;
              } else {
                E(p) = 0;
                R(p) = 0;
              }
            }
        vec e(4);
        e(0) = maxabs(NonUniform::mixedBC(k, xc, yc, zc, left, cl, right, cr,
                                          bottom, cb, top, ct, front, cf, back,
                                          ck) *
                          U -
                      E);
        e(1) = maxabs(NonUniform::robinBC(k, xc, yc, zc, 2, 3) * U - R);
        e(2) = maxabs(NonUniform::mixedBC(
                          k, xc, yc, zc, left, opposite(cl), right,
                          opposite(cr), bottom, opposite(cb), top, opposite(ct),
                          front, opposite(cf), back, opposite(ck)) *
                          U +
                      E);
        e(3) = maxabs(NonUniform::robinBC(k, xc, yc, zc, -2, -3) * U + R);
        if (!(maxabs(e) <= tol))
          fail("linear fields, 3-D", k);
      }
    }
  }

  // ---- 3. Poisson's equation ----
  // In 1-D: u = sin(3x+1) on stretched ticks, with 2u + 3du/dn given at both
  // ends. The largest errors for 20 and 40 cells, the two boundaries
  // included, are those of a separate implementation. So they are on the
  // same ticks taken from x = 1 to x = 0
  const Real ref1[4][2] = {
      {7.1604e-3, 1.8548e-3},
      {6.8715e-4, 1.3878e-5},
      {2.4906e-4, 2.4765e-6},
      {7.2260e-5, 4.3041e-7},
  };
  for (int i = 0; i < 4; ++i) {
    const u16 k = 2 * (i + 1);
    for (int r = 0; r < 2; ++r) {
      const u32 m = 20 * (r + 1);
      for (int way = 0; way < 2; ++way) {
        vec xf = stretch(nodes(0, 1.0 / m, m));
        // du/dn is -u' at x = 0 and u' at x = 1
        vec g = {2 * std::sin(1.0) - 9 * std::cos(1.0),
                 2 * std::sin(4.0) + 9 * std::cos(4.0)};
        if (way == 1) {
          xf = reverse(xf);
          g = reverse(g);
        }
        const vec xc = centersOf(k, xf);
        const sp_mat L =
            NonUniform::divergence(k, xf) * NonUniform::gradient(k, xc) +
            NonUniform::robinBC(k, xc, 2, 3);
        const vec u = sin(3 * xc + 1);
        vec rhs = -9 * u;
        rhs(0) = g(0);
        rhs(m + 1) = g(1);
        if (!(std::abs(maxabs(solve(L, rhs) - u) / ref1[i][r] - 1) <= 0.01))
          fail("Poisson's equation, 1-D", k);
      }
    }
  }

  // In 2-D: u = sin(2x+1)*exp(y), whose Laplacian is -3u, with the first
  // four of the conditions above on the four sides. The largest errors for
  // 16 by 18 and for 32 by 36 cells, corners included; at k = 8 the
  // divergence needs 17 cells
  const Real ref2[4][2] = {
      {1.4939e-2, 3.8456e-3},
      {1.9511e-3, 5.7871e-5},
      {4.4527e-4, 7.4538e-6},
      {datum::nan, 1.1197e-6},
  };
  for (int i = 0; i < 4; ++i) {
    const u16 k = 2 * (i + 1);
    for (int r = 0; r < 2; ++r) {
      const u32 m = 16 * (r + 1), n = 18 * (r + 1);
      if (m < 2u * k + 1)
        continue;
      const vec xf = stretch(nodes(0, 1.0 / m, m));
      const vec yf = 1.5 * stretch(nodes(0, 1.0 / n, n));
      const vec xc = centersOf(k, xf), yc = centersOf(k, yf);
      const sp_mat L =
          NonUniform::divergence(k, xf, yf) * NonUniform::gradient(k, xc, yc) +
          NonUniform::mixedBC(k, xc, yc, left, cl, right, cr, bottom, cb, top,
                              ct);
      vec u((m + 2) * (n + 2)), rhs(u.n_elem);
      for (u32 j = 0, p = 0; j < n + 2; ++j)
        for (u32 q = 0; q < m + 2; ++q, ++p) {
          u(p) = std::sin(2 * xc(q) + 1) * std::exp(yc(j));
          const Real ux = 2 * std::cos(2 * xc(q) + 1) * std::exp(yc(j));
          if (j == 0) // Bottom: Robin [2 3]; du/dy = u
            rhs(p) = 2 * u(p) - 3 * u(p);
          else if (j == n + 1) // Top: Neumann 1
            rhs(p) = u(p);
          else if (q == 0) // Left: Dirichlet 2
            rhs(p) = 2 * u(p);
          else if (q == m + 1) // Right: Neumann 3
            rhs(p) = 3 * ux;
          else
            rhs(p) = -3 * u(p);
        }
      if (!(std::abs(maxabs(solve(L, rhs) - u) / ref2[i][r] - 1) <= 0.01))
        fail("Poisson's equation, 2-D", k);
    }
  }

  // ---- 4. They are the ones of the MATLAB library. On stretched ticks
  //      with 2k+1, 2k+3 and 2k+2 cells along x, y and z: robinBC in 1-D,
  //      2-D and 3-D with a = 2 and b = 3, then mixedBC in 1-D, 2-D and 3-D
  //      with the conditions above. A separate implementation gave the same
  //      twelve digits ----
  const Real ref[4][6] = {
      {17.101357271530784, 2014.77012630947, 156493.28336703539,
       8.6603964558291437, 168.0235320414414, 89648.837318780134},
      {25.961800013423883, 7289.8590457179271, 1319442.4035767675,
       15.313997449035497, 231.23419234434277, 794270.74733805773},
      {34.877132833029862, 17930.668706406541, 5846813.1891104393,
       22.50513413467263, 47.342559356684433, 3618559.1631709803},
      {43.831539579692389, 35865.277577350251, 18383120.875808582,
       30.084589093292948, -628.22025620757267, 11595391.760460466},
  };
  for (int i = 0; i < 4; ++i) {
    const u16 k = 2 * (i + 1);
    const u32 m = 2 * k + 1, n = 2 * k + 3, o = 2 * k + 2;
    const vec xc = centersOf(k, 0.3 + 1.7 * stretch(nodes(0, 1.0 / m, m)));
    const vec yc = centersOf(k, -1 + 0.9 * stretch(nodes(0, 1.0 / n, n)));
    const vec zc = centersOf(k, 2 * stretch(nodes(0, 1.0 / o, o)));
    const Real val[6] = {
        reduced(NonUniform::robinBC(k, xc, 2, 3)),
        reduced(NonUniform::robinBC(k, xc, yc, 2, 3)),
        reduced(NonUniform::robinBC(k, xc, yc, zc, 2, 3)),
        reduced(NonUniform::mixedBC(k, xc, left, cl, right, cr)),
        reduced(NonUniform::mixedBC(k, xc, yc, left, cl, right, cr, bottom, cb,
                                    top, ct)),
        reduced(NonUniform::mixedBC(k, xc, yc, zc, left, cl, right, cr, bottom,
                                    cb, top, ct, front, cf, back, ck))};
    for (int c = 0; c < 6; ++c)
      if (!(std::abs(val[c] / ref[i][c] - 1) <= tol))
        fail("operators of the MATLAB library", k);
  }

  // ---- 5. On a tensor-product grid they are the curvilinear boundary
  //      operators, with as many entries. The cell centers are those of
  //      Curvilinear::grid ----
  for (u16 k : {2, 4, 6, 8}) {
    const u32 m = 2 * k + 1, n = 2 * k + 3;
    const vec xf = 0.3 + 1.7 * stretch(nodes(0, 1.0 / m, m));
    const vec yf = -1 + 0.9 * stretch(nodes(0, 1.0 / n, n));
    mat X(m + 1, n + 1), Y(m + 1, n + 1), Xc, Yc;
    for (u32 j = 0; j <= n; ++j) {
      X.col(j) = xf;
      Y.col(j).fill(yf(j));
    }
    Curvilinear::grid(k, X, Y, Xc, Yc);
    const vec xc = Xc.col(1), yc = Yc.row(1).t();

    const sp_mat B = NonUniform::robinBC(k, xc, yc, 2, 3);
    const sp_mat Bc = RobinBC(k, X, Y, 2, 3);
    if (B.n_nonzero != Bc.n_nonzero ||
        !(maxabsSparse(B - Bc) <= tol * maxabsSparse(B)))
      fail("curvilinear operators, 2-D", k);

    if (k <= 4) {
      const u32 o = 2 * k + 2;
      const vec zf = 2 * stretch(nodes(0, 1.0 / o, o));
      cube Xt(m + 1, n + 1, o + 1), Yt(m + 1, n + 1, o + 1),
          Zt(m + 1, n + 1, o + 1), Xs, Ys, Zs;
      for (u32 l = 0; l <= o; ++l)
        for (u32 j = 0; j <= n; ++j)
          for (u32 i = 0; i <= m; ++i) {
            Xt(i, j, l) = xf(i);
            Yt(i, j, l) = yf(j);
            Zt(i, j, l) = zf(l);
          }
      Curvilinear::grid(k, Xt, Yt, Zt, Xs, Ys, Zs);
      vec zc(o + 2);
      for (u32 l = 0; l < o + 2; ++l)
        zc(l) = Zs(1, 1, l);

      const sp_mat B3 = NonUniform::robinBC(k, xc, yc, zc, 2, 3);
      const sp_mat Bc3 = RobinBC(k, Xt, Yt, Zt, 2, 3);
      if (B3.n_nonzero != Bc3.n_nonzero ||
          !(maxabsSparse(B3 - Bc3) <= tol * maxabsSparse(B3)))
        fail("curvilinear operators, 3-D", k);
    }
  }

  // ---- 6. mixedBC refuses the types and the coefficients that MixedBC
  //      refuses, in 1-D, 2-D and 3-D ----
  {
    const u16 k = 2;
    const vec xc = centers(0, 0.37, 2 * k + 1);
    const std::vector<Real> none;
    int refused = 0;
    try {
      NonUniform::mixedBC(k, xc, "dirichlet", cl, right, cr);
    } catch (const std::invalid_argument &) {
      ++refused;
    }
    try {
      NonUniform::mixedBC(k, xc, left, cl, "Robin", cr);
    } catch (const std::invalid_argument &) {
      ++refused;
    }
    try {
      NonUniform::mixedBC(k, xc, left, none, right, cr);
    } catch (const std::invalid_argument &) {
      ++refused;
    }
    try {
      NonUniform::mixedBC(k, xc, xc, left, cl, right, cr, bottom, cb, "Wall",
                          ct);
    } catch (const std::invalid_argument &) {
      ++refused;
    }
    try {
      NonUniform::mixedBC(k, xc, xc, xc, left, cl, right, cr, bottom, cb, top,
                          ct, front, cf, back, ct);
    } catch (const std::invalid_argument &) {
      ++refused;
    }
    // As MixedBC does
    try {
      MixedBC(k, 2 * k + 1, 0.37, left, cl, "Robin", cr);
    } catch (const std::invalid_argument &) {
      ++refused;
    }
    if (refused != 6)
      fail("types and coefficients", k);
  }

  cout << "\033[1;32mTest PASSED!\033[0m\n";

  return 0;
}
