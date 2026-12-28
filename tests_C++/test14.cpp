/**
 * Tests of the quadrature weights (Divergence::getQ, Gradient::getP and
 * Curvilinear::weightsQ):
 *
 *   1. Exactness: a monomial of degree up to k-1 in each variable is
 *      integrated to roundoff, on the smallest grid and on one with an axis
 *      of more than 60 cells
 *   2. Conservation: with the weights Q, the divergence of any field adds up
 *      to its flux through the boundary, to roundoff, in 1-D, 2-D and 3-D,
 *      with the periodic operators and on a stretched grid; and the
 *      curvilinear Laplacian of any field adds up to its normal derivative
 *      on the boundary (the discrete Gauss theorem), also on a rough grid,
 *      where some cells have a negative weight
 *   3. On a stretched grid and on a curved one the integral converges with
 *      order k
 *   4. The weights are those of the MATLAB library (test18.m)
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

// A field of N values with no pattern, the same on every run
static vec rough(u32 N) {
  vec v(N);
  for (u32 i = 0; i < N; ++i)
    v(i) = std::sin(12.9 * (i + 1.0) * (i + 1.0) + 0.7);
  return v;
}

// The stretching of test16.m
static Real stretch(Real s) { return s + 0.1 * std::sin(2 * datum::pi * s); }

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

// Integral of t^p between the two ends of an axis
static Real integral(const vec &t, int p) {
  return (std::pow(t(t.n_elem - 1), p + 1) - std::pow(t(0), p + 1)) / (p + 1);
}

// A vector without its two ends
static vec inner(const vec &v) { return v.subvec(1, v.n_elem - 2); }

// The weights of the cells of m cells of step d
static vec cells(u16 k, u32 m, Real d, bool periodic = false) {
  return inner(Divergence(k, m, d, periodic).getQ());
}

// Size of what v is from the nodes x of a line to the next, as the mimetic
// divergence measures it: the size of the cells of a stretched axis, and the
// length of the faces on a side of a curved grid
static vec extent(u16 k, const vec &x, const vec &y) {
  Divergence D(k, x.n_elem - 1, 1.0);
  return sqrt(square(D * x) + square(D * y));
}

// The curved grid of test7.m, with m by n cells, and exp(x+y) times the
// Jacobian of its mapping
static void curved(u32 m, u32 n, mat &X, mat &Y) {
  X.set_size(m + 1, n + 1);
  Y.set_size(m + 1, n + 1);
  for (u32 i = 0; i <= m; ++i)
    for (u32 j = 0; j <= n; ++j) {
      Real s = (Real)i / m, t = (Real)j / n;
      X(i, j) =
          (1 + s) * std::cos(0.5 * datum::pi * t) + 0.05 * std::sin(3 * t);
      Y(i, j) =
          (1 + s) * std::sin(0.5 * datum::pi * t) + 0.05 * std::cos(2 * s);
    }
}

// The unit square with m by n cells, and the nodes inside it moved by up to
// 30 % of a cell, as in test18.m, whose arrays are the transposes
static void roughSquare(u32 m, u32 n, mat &X, mat &Y) {
  u32 N = (m - 1) * (n - 1);
  vec r = rough(2 * N);
  X.set_size(m + 1, n + 1);
  Y.set_size(m + 1, n + 1);
  for (u32 i = 0; i <= m; ++i)
    for (u32 j = 0; j <= n; ++j) {
      bool moves = i > 0 && i < m && j > 0 && j < n;
      u32 p = moves ? (j - 1) + (n - 1) * (i - 1) : 0;
      X(i, j) = (Real)i / m + (moves ? 0.3 / m * r(p) : 0);
      Y(i, j) = (Real)j / n + (moves ? 0.3 / n * r(N + p) : 0);
    }
}

// The unit cube with m by n by o cells, and its nodes moved by up to 30 % of
// a cell, as in test18.m: all of them, or only those inside it
static void roughCube(u32 m, u32 n, u32 o, bool all, cube &X, cube &Y,
                      cube &Z) {
  u32 a = all ? 0 : 1; // The first node that moves along an axis
  u32 M = m + 1 - 2 * a, N = n + 1 - 2 * a, O = o + 1 - 2 * a;
  vec r = rough(3 * M * N * O);
  X.set_size(m + 1, n + 1, o + 1);
  Y.set_size(m + 1, n + 1, o + 1);
  Z.set_size(m + 1, n + 1, o + 1);
  for (u32 i = 0; i <= m; ++i)
    for (u32 j = 0; j <= n; ++j)
      for (u32 l = 0; l <= o; ++l) {
        bool moves =
            all || (i > 0 && i < m && j > 0 && j < n && l > 0 && l < o);
        // In MATLAB's arrays y runs fastest
        u32 p = moves ? (j - a) + N * ((i - a) + M * (l - a)) : 0;
        X(i, j, l) = (Real)i / m + (moves ? 0.3 / m * r(p) : 0);
        Y(i, j, l) = (Real)j / n + (moves ? 0.3 / n * r(M * N * O + p) : 0);
        Z(i, j, l) = (Real)l / o + (moves ? 0.3 / o * r(2 * M * N * O + p) : 0);
      }
}

static Real integrand(Real s, Real t) {
  const Real h = 0.5 * datum::pi;
  Real x = (1 + s) * std::cos(h * t) + 0.05 * std::sin(3 * t);
  Real y = (1 + s) * std::sin(h * t) + 0.05 * std::cos(2 * s);
  Real xs = std::cos(h * t), ys = std::sin(h * t) - 0.1 * std::sin(2 * s);
  Real xt = -h * (1 + s) * std::sin(h * t) + 0.15 * std::cos(3 * t);
  Real yt = h * (1 + s) * std::cos(h * t);
  return std::exp(x + y) * std::abs(xs * yt - xt * ys);
}

int main() {
  const Real tol = 1e-11;

  // ---- 1. Exactness ----
  for (u16 k : {2, 4, 6, 8}) {
    for (int grid = 0; grid < 2; ++grid) {
      u32 m = grid ? 2 * k + 2 : 2 * k + 1;
      u32 n = grid ? 67 : 2 * k + 2;
      u32 o = grid ? 2 * k + 1 : 2 * k + 3;
      Real dx = 0.37, dy = 0.21, dz = 0.5;
      vec xf = nodes(0.3, dx, m), xc = centers(0.3, dx, m), xi = inner(xc);
      vec yf = nodes(0.5, dy, n), yc = centers(0.5, dy, n), yi = inner(yc);
      vec zf = nodes(0.2, dz, o), zc = centers(0.2, dz, o), zi = inner(zc);

      vec Q1 = Divergence(k, n, dy).getQ();
      vec P1 = Gradient(k, n, dy).getP();
      vec Q2 = Divergence(k, m, n, dx, dy).getQ();
      vec P2 = Gradient(k, m, n, dx, dy).getP();
      vec Q3 = Divergence(k, m, n, o, dx, dy, dz).getQ();
      vec P3 = Gradient(k, m, n, o, dx, dy, dz).getP();
      if (Q1.n_elem != n + 2 || P1.n_elem != n + 1 ||
          Q2.n_elem != (m + 2) * (n + 2) || P2.n_elem != 2 * m * n + m + n ||
          Q3.n_elem != (m + 2) * (n + 2) * (o + 2) ||
          P3.n_elem != 3 * m * n * o + m * n + m * o + n * o || Q1(0) != 0 ||
          Q1(n + 1) != 0)
        fail("size of the weights", k);

      // A vector field with (1, 2) or (1, 2, 4) times the monomial as
      // components is multiplied by one whose components are all 1
      vec v2 =
          join_cols(vec((m + 1) * n, fill::ones), vec(m * (n + 1)).fill(2));
      vec v3 =
          join_cols(vec((m + 1) * n * o, fill::ones),
                    vec(m * (n + 1) * o).fill(2), vec(m * n * (o + 1)).fill(4));
      // The worst error in 1-D, 2-D and 3-D, kept with maxabs: with std::max,
      // a NaN among the weights would be skipped here and the test would pass
      vec e(3, fill::zeros);
      for (int i = 0; i < k; ++i) {
        e(0) = maxabs({e(0), dot(Q1, pow(yc, i)) / integral(yf, i) - 1,
                       dot(P1, pow(yf, i)) / integral(yf, i) - 1});
        for (int j = 0; j < k; ++j) {
          // x^i*y^j at the centers and at the faces. x runs fastest
          vec f = kron(pow(yc, j), pow(xc, i));
          vec u = join_cols(kron(pow(yi, j), pow(xf, i)),
                            kron(pow(yf, j), pow(xi, i)));
          Real exact = integral(xf, i) * integral(yf, j);
          e(1) = maxabs({e(1), dot(Q2, f) / exact - 1,
                         dot(P2, u % v2) / (3 * exact) - 1});
          for (int l = 0; l < k; ++l) {
            vec g = kron(pow(zc, l), f);
            vec w =
                join_cols(kron(pow(zi, l), vec(kron(pow(yi, j), pow(xf, i)))),
                          kron(pow(zi, l), vec(kron(pow(yf, j), pow(xi, i)))),
                          kron(pow(zf, l), vec(kron(pow(yi, j), pow(xi, i)))));
            Real exact3 = exact * integral(zf, l);
            e(2) = maxabs({e(2), dot(Q3, g) / exact3 - 1,
                           dot(P3, w % v3) / (7 * exact3) - 1});
          }
        }
      }
      if (!(maxabs(e) <= tol))
        fail("exactness", k);
    }
  }

  // ---- 2. Conservation ----
  for (u16 k : {2, 4, 6, 8}) {
    u32 m = 2 * k + 1, n = 2 * k + 3, o = 2 * k + 2;
    Real dx = 0.37, dy = 0.21, dz = 0.5;
    vec qm = cells(k, m, dx), qn = cells(k, n, dy), qo = cells(k, o, dz);

    // 1-D, and the gradient with the weights P
    {
      Divergence D(k, m, dx);
      Gradient G(k, m, dx);
      vec v = rough(m + 1), f = rough(m + 2);
      vec e = {dot(D.getQ(), D * v) - (v(m) - v(0)),
               dot(G.getP(), G * f) - (f(m + 1) - f(0))};
      if (!(maxabs(e) <= tol))
        fail("conservation, 1-D", k);
    }

    // 2-D
    {
      Divergence D(k, m, n, dx, dy);
      vec v = rough(2 * m * n + m + n);
      mat U = reshape(v.head((m + 1) * n), m + 1, n);
      mat V = reshape(v.tail(m * (n + 1)), m, n + 1);
      Real flux = dot(U.row(m) - U.row(0), qn) + dot(qm, V.col(n) - V.col(0));
      if (!(std::abs(dot(D.getQ(), D * v) - flux) <= tol))
        fail("conservation, 2-D", k);

      // Periodic: every cell weighs dx*dy, the two ends of a line are the
      // same face, and nothing leaves through them
      U.row(m) = U.row(0);
      V.col(n) = V.col(0);
      Divergence Dp(k, m, n, dx, dy, true);
      Gradient Gp(k, m, n, dx, dy, true), G1(k, m, dx, true);
      vec Q = Dp.getQ(), P = G1.getP();
      vec e = {dot(Q, Dp * vec(join_cols(vectorise(U), vectorise(V)))),
               accu(Q) - m * dx * n * dy, dot(P, G1 * rough(m + 2)),
               accu(P) - m * dx, accu(Gp.getP()) - 2 * m * dx * n * dy};
      if (!(maxabs(e) <= tol))
        fail("periodic weights", k);
    }

    // 3-D
    {
      Divergence D(k, m, n, o, dx, dy, dz);
      vec v = rough(3 * m * n * o + m * n + m * o + n * o);
      u32 nu = (m + 1) * n * o, nv = m * (n + 1) * o;
      cube U(v.memptr(), m + 1, n, o), V(v.memptr() + nu, m, n + 1, o),
          W(v.memptr() + nu + nv, m, n, o + 1);
      Real flux = 0;
      for (u32 l = 0; l < o; ++l)
        for (u32 j = 0; j < n; ++j)
          flux += qo(l) * qn(j) * (U(m, j, l) - U(0, j, l));
      for (u32 l = 0; l < o; ++l)
        for (u32 i = 0; i < m; ++i)
          flux += qo(l) * qm(i) * (V(i, n, l) - V(i, 0, l));
      for (u32 j = 0; j < n; ++j)
        for (u32 i = 0; i < m; ++i)
          flux += qn(j) * qm(i) * (W(i, j, o) - W(i, j, 0));
      if (!(std::abs(dot(D.getQ(), D * v) - flux) <= tol))
        fail("conservation, 3-D", k);
    }

    // A stretched grid. The curvilinear weights are the Cartesian ones on a
    // Cartesian grid, and on a tensor-product grid the curvilinear
    // divergence conserves as the Cartesian one does
    {
      mat X(m + 1, n + 1), Y(m + 1, n + 1);
      for (u32 i = 0; i <= m; ++i)
        for (u32 j = 0; j <= n; ++j) {
          X(i, j) = 1.3 + dx * i;
          Y(i, j) = -0.4 + dy * j;
        }
      vec e(3);
      e(0) = maxabs(Curvilinear::weightsQ(k, X, Y) -
                    Divergence(k, m, n, dx, dy).getQ()) /
             (dx * dy);

      for (u32 i = 0; i <= m; ++i)
        for (u32 j = 0; j <= n; ++j) {
          X(i, j) = 0.3 + 1.7 * stretch((Real)i / m);
          Y(i, j) = -1 + 0.9 * stretch((Real)j / n);
        }
      vec sm = cells(k, m, 1.0) % inner(extent(k, X.col(0), Y.col(0)));
      vec sn = cells(k, n, 1.0) % inner(extent(k, X.row(0).t(), Y.row(0).t()));
      Divergence D(k, X, Y);
      vec Q = Curvilinear::weightsQ(k, X, Y);
      vec v = rough(2 * m * n + m + n);
      mat U = reshape(v.head((m + 1) * n), m + 1, n);
      mat V = reshape(v.tail(m * (n + 1)), m, n + 1);
      Real flux = dot(U.row(m) - U.row(0), sn) + dot(sm, V.col(n) - V.col(0));
      e(1) = dot(Q, D * v) - flux;
      // The area of the grid
      e(2) = accu(Q) / (1.7 * 0.9) - 1;
      if (Q.n_elem != (m + 2) * (n + 2) || !(maxabs(e) <= tol))
        fail("conservation, stretched grid", k);
    }

    // The discrete Gauss theorem: the Laplacian of any field, added over the
    // cells with the weights Q, is its normal derivative added over the
    // boundary, where each face weighs its length as the operators measure
    // it. The curvilinear Divergence does not conserve like this: only to
    // order k.
    //
    // On a curved grid, and on a rough one: the unit square, with the nodes
    // inside it moved by up to 30 % of a cell. For k >= 6 some cells of the
    // rough grid have a negative area as the operators measure it, and a
    // negative weight with it. The weights still add up to the area of the
    // square
    for (int g = 0; g < 2; ++g) {
      mat X, Y, Xc, Yc;
      if (g == 0)
        curved(m, n, X, Y);
      else
        roughSquare(m, n, X, Y);
      Curvilinear::grid(k, X, Y, Xc, Yc);
      vec f = vectorise(exp(0.5 * Xc) % sin(1.2 * Yc + 0.3));
      vec Q = Curvilinear::weightsQ(k, X, Y);
      vec Lf = Laplacian(k, X, Y) * f;
      Real inside = dot(Q, Lf);
      // To roundoff for the size of what is added up: the smallest cells of
      // the rough grid have the largest Laplacians
      Real scale = dot(abs(Q), abs(Lf));
      sp_mat R = RobinBC(k, X, Y, 0, 1);
      mat d = reshape(R * f, m + 2, n + 2);
      vec qa = Divergence(k, m, 1.0).getQ(), qb = Divergence(k, n, 1.0).getQ();
      Real around =
          dot(qb % extent(k, X.row(0).t(), Y.row(0).t()), d.row(0)) +
          dot(qb % extent(k, X.row(m).t(), Y.row(m).t()), d.row(m + 1)) +
          dot(qa % extent(k, X.col(0), Y.col(0)), d.col(0)) +
          dot(qa % extent(k, X.col(n), Y.col(n)), d.col(n + 1));
      // A left-handed grid has the same weights
      mat Ql =
          reshape(Curvilinear::weightsQ(k, flipud(X), flipud(Y)), m + 2, n + 2);
      if (!(std::abs(inside - around) <= tol * scale) ||
          !(maxabs(flipud(Ql) - reshape(Q, m + 2, n + 2)) <= tol * maxabs(Q)) ||
          (g == 1 && !(std::abs(accu(Q) - 1) <= tol)))
        fail(g == 0 ? "Gauss theorem on a curved grid"
                    : "Gauss theorem on a rough grid",
             k);

      // The curvilinear operators themselves carry no weights
      if (Divergence(k, X, Y).getQ().n_elem != 0 ||
          Gradient(k, X, Y).getP().n_elem != 0)
        fail("weights of a curvilinear operator", k);
    }
  }

  // In 3-D the curvilinear weights are the Cartesian ones on a Cartesian
  // grid; on a stretched grid the weight of a cell is the product of its
  // sizes along the three axes, and on a sheared grid every cell has the
  // same volume: the one here is left-handed, and the weights are still
  // positive. On a rough grid, the unit cube with the nodes inside it moved
  // by up to 30 % of a cell, the weights add up to the volume of the cube:
  // at k = 4 some of its cells have a negative volume as the operators
  // measure it
  for (u16 k : {2, 4}) {
    u32 m = 2 * k + 1, n = 2 * k + 2, o = 2 * k + 3;
    Real dx = 0.37, dy = 0.21, dz = 0.5;
    mat A = {{2, 0.6, -0.3}, {0.3, 1.5, 0.4}, {-0.2, 0.5, -1.8}};
    vec xt(m + 1), yt(n + 1), zt(o + 1);
    cube X(m + 1, n + 1, o + 1), Y(m + 1, n + 1, o + 1), Z(m + 1, n + 1, o + 1);
    cube Xt = X, Yt = X, Zt = X, Xs = X, Ys = X, Zs = X;
    for (u32 i = 0; i <= m; ++i)
      for (u32 j = 0; j <= n; ++j)
        for (u32 l = 0; l <= o; ++l) {
          X(i, j, l) = dx * i;
          Y(i, j, l) = dy * j;
          Z(i, j, l) = dz * l;
          Xt(i, j, l) = xt(i) = 0.3 + 1.7 * stretch((Real)i / m);
          Yt(i, j, l) = yt(j) = -1 + 0.9 * stretch((Real)j / n);
          Zt(i, j, l) = zt(l) = 2 * stretch((Real)l / o);
          vec r = A * vec({(Real)i / m, (Real)j / n, (Real)l / o});
          Xs(i, j, l) = r(0);
          Ys(i, j, l) = r(1);
          Zs(i, j, l) = r(2);
        }
    vec Q = Curvilinear::weightsQ(k, X, Y, Z);
    vec e(3);
    e(0) =
        maxabs(Q - Divergence(k, m, n, o, dx, dy, dz).getQ()) / (dx * dy * dz);
    vec Qm = Divergence(k, m, 1.0).getQ() % extent(k, xt, 0 * xt);
    vec Qn = Divergence(k, n, 1.0).getQ() % extent(k, yt, 0 * yt);
    vec Qo = Divergence(k, o, 1.0).getQ() % extent(k, zt, 0 * zt);
    vec Qt = kron(Qo, vec(kron(Qn, Qm)));
    e(1) = maxabs(Curvilinear::weightsQ(k, Xt, Yt, Zt) - Qt) / maxabs(Qt);
    e(2) = maxabs(Curvilinear::weightsQ(k, Xs, Ys, Zs) / std::abs(det(A)) -
                  Divergence(k, m, n, o, 1.0 / m, 1.0 / n, 1.0 / o).getQ()) *
           m * n * o;
    if (Q.n_elem != (m + 2) * (n + 2) * (o + 2) || !(maxabs(e) <= tol))
      fail("curvilinear weights, 3-D", k);

    roughCube(m, n, o, false, X, Y, Z);
    if (!(std::abs(accu(Curvilinear::weightsQ(k, X, Y, Z)) - 1) <= tol))
      fail("rough grid, 3-D", k);
  }

  // The sign of the weights is that of their sum, which is the volume of the
  // grid, and not that of the sum of the volumes of its cells. With every
  // node of the unit cube moved by up to 30 % of a cell, the boundary too,
  // the latter is negative on this grid at k = 8. The grid is still
  // right-handed, and its weights add up to a positive number
  {
    cube X, Y, Z;
    roughCube(18, 17, 17, true, X, Y, Z);
    if (!(accu(Curvilinear::weightsQ(8, X, Y, Z)) > 0))
      fail("handedness of a rough grid, 3-D", 8);
  }

  // ---- 3. Order of accuracy. Not on a uniform grid: the error of an
  //      integral is one number, which may cross zero between two grids
  //      (exp(x) shows a rate of 0.7 there at k = 4). On a stretched grid
  //      and on a curved one the rate from 40 to 80 cells is k ----

  // The integral of exp(x+y) over the curved grid, by Gauss-Legendre
  // quadrature in the logical square: 5 points in each of 20 intervals per
  // axis
  const Real g[5] = {-0.9061798459386640, -0.5384693101056831, 0,
                     0.5384693101056831, 0.9061798459386640};
  const Real w[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889,
                     0.4786286704993665, 0.2369268850561891};
  Real exact = 0;
  for (int a = 0; a < 20; ++a)
    for (int p = 0; p < 5; ++p)
      for (int b = 0; b < 20; ++b)
        for (int q = 0; q < 5; ++q)
          exact +=
              w[p] * w[q] / 1600 *
              integrand((a + (g[p] + 1) / 2) / 20, (b + (g[q] + 1) / 2) / 20);

  for (u16 k : {2, 4, 6}) {
    Real err[2][2];
    u32 N[2] = {40, 80};
    for (int r = 0; r < 2; ++r) {
      // exp(x) on a grid stretched along x, with a few cells along y
      u32 m = N[r], n = 2 * k + 1;
      mat X(m + 1, n + 1), Y(m + 1, n + 1), Xc, Yc;
      for (u32 i = 0; i <= m; ++i)
        for (u32 j = 0; j <= n; ++j) {
          X(i, j) = stretch((Real)i / m);
          Y(i, j) = 0.5 * j / n;
        }
      Curvilinear::grid(k, X, Y, Xc, Yc);
      err[0][r] =
          std::abs(dot(Curvilinear::weightsQ(k, X, Y), vectorise(exp(Xc))) -
                   0.5 * (std::exp(1.0) - 1));

      // exp(x+y) on the curved grid
      curved(m, m + 2, X, Y);
      Curvilinear::grid(k, X, Y, Xc, Yc);
      err[1][r] = std::abs(
          dot(Curvilinear::weightsQ(k, X, Y), vectorise(exp(Xc + Yc))) - exact);
    }
    for (int q = 0; q < 2; ++q)
      if (!(std::log2(err[q][0] / err[q][1]) >= k - 0.5))
        fail("order of accuracy", k);
  }

  // ---- 4. The weights are the ones of the MATLAB library, whose test18
  //      has these same numbers: the weights of the cells and of the faces
  //      of 2k+1 and of 75 cells of step 0.4, and those of a curved grid,
  //      each added up with the square roots of 1, 2, 3, ... as
  //      coefficients ----
  const Real ref[4][5] = {
      {3.9327288360899777, 3.652870477387828, 177.94302072591978,
       176.41729463415993, 12.497997580871679},
      {8.583457438389571, 8.1653927711627325, 177.93753810160837,
       176.41335666415506, 18.625261910872393},
      {14.234077615069495, 13.701930503436504, 177.93737735719117,
       176.41378021870446, 24.708230199847847},
      {20.729251002112139, 20.097858085718961, 177.93730998136709,
       176.41388663553909, 30.779442479698133},
  };
  for (int i = 0; i < 4; ++i) {
    u16 k = 2 * (i + 1);
    mat X, Y;
    curved(2 * k + 1, 2 * k + 3, X, Y);
    vec W[5] = {Divergence(k, 2 * k + 1, 0.4).getQ(),
                Gradient(k, 2 * k + 1, 0.4).getP(),
                Divergence(k, 75, 0.4).getQ(), Gradient(k, 75, 0.4).getP(),
                Curvilinear::weightsQ(k, X, Y)};
    for (int c = 0; c < 5; ++c) {
      Real val = dot(sqrt(regspace(1, W[c].n_elem)), W[c]);
      if (!(std::abs(val / ref[i][c] - 1) <= tol))
        fail("weights of the MATLAB library", k);
    }
  }

  cout << "\033[1;32mTest PASSED!\033[0m\n";

  return 0;
}
