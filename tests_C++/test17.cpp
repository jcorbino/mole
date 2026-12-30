/**
 * Tests of the non-uniform operators and of their quadrature weights
 * (NonUniform::divergence, gradient, weightsQ and weightsP), the
 * counterparts of test16.m and of the stretched grids of test18.m:
 *
 *   1. On uniform ticks they are the uniform operators and weights
 *   2. On any ticks the operators are exact for fields that are linear
 *      along each axis, whichever way the ticks run and whichever axis has
 *      more cells, down to the fewest cells that they take
 *   3. On smoothly stretched ticks they converge with order k: with the cell
 *      centers of the stretching and with those interpolated from the
 *      edges, and so does the Poisson problem built on them, in 1-D and in
 *      2-D
 *   4. Conservation: with the weights Q the divergence of any field adds up
 *      to its flux through the boundary, and with the weights P the gradient
 *      of any field to its values on the boundary, to roundoff, in 1-D, 2-D
 *      and 3-D. Also on rough ticks, where some weights are negative; and
 *      the ticks may run either way. In 2-D and 3-D the weights are the
 *      products of those along the axes
 *   5. The integral of a smooth field converges with order k
 *   6. On a tensor-product grid they are the curvilinear operators and
 *      weights
 *   7. They are the ones of the MATLAB library
 *   8. The Laplacian made of them takes a boundary operator as a Laplacian
 *      does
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

// A field of N values with no pattern, the same on every run
static vec rough(u32 N) {
  vec v(N);
  for (u32 i = 0; i < N; ++i)
    v(i) = std::sin(12.9 * (i + 1.0) * (i + 1.0) + 0.7);
  return v;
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

// A vector without its two ends, and with its two ends set to zero
static vec inner(const vec &v) { return v.subvec(1, v.n_elem - 2); }

static vec noEnds(vec v) {
  v(0) = v(v.n_elem - 1) = 0;
  return v;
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

// The edges of the three axes for one of four trials. In the first three
// the fewest cells, least, are along x, then along y, then along z, with one
// more and two more along the axes that follow; and the ticks of y, then of
// z, then of x decrease. In the fourth every axis has the fewest cells, and
// its ticks decrease
static void threeAxes(int trial, u32 least, vec &xf, vec &yf, vec &zf) {
  const u32 more[4][3] = {{0, 1, 2}, {2, 0, 1}, {1, 2, 0}, {0, 0, 0}};
  xf = uneven(0, 0.3, 0.2, 7.3, least + more[trial][0]);
  yf = uneven(-1, 0.2, 0.1, 3.1, least + more[trial][1]);
  zf = uneven(0.5, 0.1, 0.3, 5.7, least + more[trial][2]);
  if (trial == 2 || trial == 3)
    xf = reverse(xf);
  if (trial == 0 || trial == 3)
    yf = reverse(yf);
  if (trial == 1 || trial == 3)
    zf = reverse(zf);
}

// The products a(i)*b(j) and a(i)*b(j)*c(l), with i running fastest
static vec outer(const vec &a, const vec &b) { return vectorise(a * b.t()); }

static vec outer(const vec &a, const vec &b, const vec &c) {
  return outer(outer(a, b), c);
}

static vec solve(const sp_mat &A, const vec &b) {
#ifdef EIGEN
  // Use Eigen only if SuperLU (faster) is not available
  return Utils::spsolve_eigen(A, b);
#else
  return spsolve(A, b); // Will use SuperLU
#endif
}

// A matrix and a vector as one number each, the ones that MATLAB gives for
// sqrt(1:rows)*A*sqrt(1:cols)' and for sqrt(1:n)*w
static Real reduced(const sp_mat &A) {
  const vec x = A * sqrt(regspace(1, A.n_cols));
  return dot(sqrt(regspace(1, A.n_rows)), x);
}

static Real reduced(const vec &w) {
  return dot(sqrt(regspace(1, w.n_elem)), w);
}

int main() {
  const Real tol = 1e-11;

  for (u16 k : {2, 4, 6, 8}) {
    // ---- 1. Uniform ticks ----
    {
      const u32 m = 2 * k + 1, n = 2 * k + 2, o = 2 * k + 3;
      const Real dx = 0.37, dy = 0.21, dz = 0.5;
      const vec xf = nodes(0, dx, m), xc = centers(0, dx, m);
      const vec yf = nodes(0, dy, n), yc = centers(0, dy, n);
      const vec zf = nodes(0, dz, o), zc = centers(0, dz, o);

      {
        const sp_mat D = NonUniform::divergence(k, xf),
                     Dc = Divergence(k, m, dx);
        const sp_mat G = NonUniform::gradient(k, xc), Gc = Gradient(k, m, dx);
        if (D.n_rows != m + 2 || D.n_cols != m + 1 || G.n_rows != m + 1 ||
            G.n_cols != m + 2 ||
            !(maxabsSparse(D - Dc) <= tol * maxabsSparse(Dc)) ||
            !(maxabsSparse(G - Gc) <= tol * maxabsSparse(Gc)) ||
            !(maxabs(NonUniform::weightsQ(k, xf) -
                     Divergence(k, m, dx).getQ()) <= tol) ||
            !(maxabs(NonUniform::weightsP(k, xc) - Gradient(k, m, dx).getP()) <=
              tol))
          fail("uniform ticks, 1-D", k);
      }
      {
        const sp_mat D = NonUniform::divergence(k, xf, yf);
        const sp_mat G = NonUniform::gradient(k, xc, yc);
        const Divergence Dc(k, m, n, dx, dy);
        const Gradient Gc(k, m, n, dx, dy);
        if (D.n_rows != Dc.n_rows || D.n_cols != Dc.n_cols ||
            G.n_rows != Gc.n_rows || G.n_cols != Gc.n_cols ||
            !(maxabsSparse(D - (sp_mat)Dc) <= tol * maxabsSparse(Dc)) ||
            !(maxabsSparse(G - (sp_mat)Gc) <= tol * maxabsSparse(Gc)) ||
            !(maxabs(NonUniform::weightsQ(k, xf, yf) - Dc.getQ()) <= tol) ||
            !(maxabs(NonUniform::weightsP(k, xc, yc, xf, yf) - Gc.getP()) <=
              tol))
          fail("uniform ticks, 2-D", k);
      }
      if (k <= 4) {
        const sp_mat D = NonUniform::divergence(k, xf, yf, zf);
        const sp_mat G = NonUniform::gradient(k, xc, yc, zc);
        const Divergence Dc(k, m, n, o, dx, dy, dz);
        const Gradient Gc(k, m, n, o, dx, dy, dz);
        if (D.n_rows != Dc.n_rows || D.n_cols != Dc.n_cols ||
            G.n_rows != Gc.n_rows || G.n_cols != Gc.n_cols ||
            !(maxabsSparse(D - (sp_mat)Dc) <= tol * maxabsSparse(Dc)) ||
            !(maxabsSparse(G - (sp_mat)Gc) <= tol * maxabsSparse(Gc)) ||
            !(maxabs(NonUniform::weightsQ(k, xf, yf, zf) - Dc.getQ()) <= tol) ||
            !(maxabs(NonUniform::weightsP(k, xc, yc, zc, xf, yf, zf) -
                     Gc.getP()) <= tol))
          fail("uniform ticks, 3-D", k);
      }
    }

    // ---- 2. Fields that are linear along each axis, on uneven ticks, with
    //      the midpoints of the edges as cell centers ----
    // Four times: the 2k+1 cells that the divergence takes at least are
    // along each axis in turn, and so are the decreasing ticks; then every
    // axis has the fewest cells and decreasing ticks. The gradient takes one
    // cell fewer, 2k: it gets the cells of the same edges but the last
    for (int trial = 0; trial < 4; ++trial) {
      vec xf, yf, zf;
      threeAxes(trial, 2 * k + 1, xf, yf, zf);
      const u32 m = xf.n_elem - 1, n = yf.n_elem - 1, o = zf.n_elem - 1;
      // The centers of the divergence, and those of the gradient
      const vec xa = midpoints(xf), ya = midpoints(yf), za = midpoints(zf);
      const vec xc = midpoints(xf.head(m)), yc = midpoints(yf.head(n)),
                zc = midpoints(zf.head(o));

      // 1-D, along each axis. The rows of the divergence at the two
      // boundaries are empty
      const vec *edges[3] = {&xf, &yf, &zf};
      vec e(6);
      bool empty = true;
      for (int a = 0; a < 3; ++a) {
        const vec &t = *edges[a];
        const vec c = midpoints(t.head(t.n_elem - 1));
        const vec d = NonUniform::divergence(k, t) * (2 + 3 * t);
        e(2 * a) = maxabs(inner(d) - 3);
        e(2 * a + 1) = maxabs(NonUniform::gradient(k, c) * (2 + 3 * c) - 3);
        empty = empty && d(0) == 0 && d(d.n_elem - 1) == 0;
      }
      if (!empty || !(maxabs(e) <= tol))
        fail("linear fields, 1-D", k);

      // 2-D: the field (1+2x)(3-y), and for the divergence a vector field
      // with it in both components. The derivative along x is 2(3-y) and the
      // one along y is -(1+2x): each changes along the other axis, so that
      // the order of the entries shows. The factors: at the edges, at the
      // centers of the divergence and at those of the gradient
      const vec pf = 1 + 2 * xf, pa = 1 + 2 * xa, pc = 1 + 2 * xc;
      const vec qf = 3 - yf, qa = 3 - ya, qc = 3 - yc;
      // The rows of the divergence on the boundary are empty: ones at the
      // cells of each axis, and zeros at its two boundaries
      const vec cm = noEnds(vec(m + 2, fill::ones)),
                cn = noEnds(vec(n + 2, fill::ones)),
                co = noEnds(vec(o + 2, fill::ones));
      {
        const vec g = NonUniform::gradient(k, xc, yc) * kron(qc, pc);
        const vec gw = join_cols(kron(inner(qc), 2 * vec(m, fill::ones)),
                                 kron(-vec(n, fill::ones), inner(pc)));
        const vec d = NonUniform::divergence(k, xf, yf) *
                      join_cols(kron(inner(qa), pf), kron(qf, inner(pa)));
        const vec dw = kron(noEnds(qa), 2 * cm) - kron(cn, noEnds(pa));
        if (!(maxabs(g - gw) <= tol * maxabs(gw)) ||
            !(maxabs(d - dw) <= tol * maxabs(dw)))
          fail("linear fields, 2-D", k);
      }

      // 3-D: the field (1+2x)(3-y)(2+z/2)
      {
        const vec rf = 2 + zf / 2, ra = 2 + za / 2, rc = 2 + zc / 2;
        const vec g =
            NonUniform::gradient(k, xc, yc, zc) * kron(rc, vec(kron(qc, pc)));
        const vec gw = join_cols(
            kron(inner(rc), vec(kron(inner(qc), 2 * vec(m, fill::ones)))),
            kron(inner(rc), vec(kron(-vec(n, fill::ones), inner(pc)))),
            kron(vec(o, fill::ones) / 2, vec(kron(inner(qc), inner(pc)))));
        const vec d = NonUniform::divergence(k, xf, yf, zf) *
                      join_cols(kron(inner(ra), vec(kron(inner(qa), pf))),
                                kron(inner(ra), vec(kron(qf, inner(pa)))),
                                kron(rf, vec(kron(inner(qa), inner(pa)))));
        const vec dw = kron(noEnds(ra), vec(kron(noEnds(qa), 2 * cm))) -
                       kron(noEnds(ra), vec(kron(cn, noEnds(pa)))) +
                       kron(co / 2, vec(kron(noEnds(qa), noEnds(pa))));
        if (!(maxabs(g - gw) <= tol * maxabs(gw)) ||
            !(maxabs(d - dw) <= tol * maxabs(dw)))
          fail("linear fields, 3-D", k);
      }
    }
  }

  // ---- 3. Order of accuracy on smoothly stretched ticks ----
  for (u16 k : {2, 4, 6}) {
    // With the images of the cell centers of the uniform grid, and with the
    // cell centers interpolated from the edges, as the header says. In both
    // the divergence and the gradient converge with order k, and with the
    // second ones so does the Poisson problem u'' = u with Dirichlet
    // conditions, whose solution is exp(x)
    Real err[5][2];
    const u32 ms[2] = {40, 80};
    for (int r = 0; r < 2; ++r) {
      const u32 m = ms[r];
      const vec xf = stretch(nodes(0, 1.0 / m, m));
      for (int c = 0; c < 2; ++c) {
        const vec xc =
            c == 0 ? stretch(centers(0, 1.0 / m, m)) : centersOf(k, xf);
        const sp_mat D = NonUniform::divergence(k, xf);
        const sp_mat G = NonUniform::gradient(k, xc);
        err[2 * c][r] = maxabs(inner(D * exp(xf)) - exp(inner(xc)));
        err[2 * c + 1][r] = maxabs(G * exp(xc) - exp(xf));
        if (c == 1) {
          // The right-hand side is exp at the cell centers and, for the
          // boundary conditions, at the two boundaries alike
          const sp_mat L = D * G + RobinBC(k, m, 1.0, 1.0, 0.0);
          err[4][r] = maxabs(solve(L, exp(xc)) - exp(xc));
        }
      }
    }
    for (int q = 0; q < 5; ++q)
      if (!(std::log2(err[q][0] / err[q][1]) >= k - 0.5))
        fail("order of accuracy, 1-D", k);

    // The same for the Poisson problem in 2-D
    Real e2[2];
    const u32 ns[2] = {20, 40};
    for (int r = 0; r < 2; ++r) {
      const u32 m = ns[r], n = m + 2;
      const vec xf = stretch(nodes(0, 1.0 / m, m));
      const vec yf = stretch(nodes(0, 1.0 / n, n));
      const vec xc = centersOf(k, xf), yc = centersOf(k, yf);
      const RobinBC BC(k, m, 1.0, n, 1.0, 1.0, 0.0);
      const sp_mat L =
          NonUniform::divergence(k, xf, yf) * NonUniform::gradient(k, xc, yc) +
          BC;
      // sin(2x)*exp(y), whose Laplacian is -3 times itself
      const vec exact = kron(exp(yc), sin(2 * xc));
      vec rhs = -3 * exact;
      for (sp_mat::const_iterator it = BC.begin(); it != BC.end(); ++it)
        rhs(it.row()) = exact(it.row());
      e2[r] = maxabs(solve(L, rhs) - exact);
    }
    if (!(std::log2(e2[0] / e2[1]) >= k - 0.5))
      fail("order of accuracy, 2-D", k);
  }

  // ---- 4. Conservation ----
  for (u16 k : {2, 4, 6, 8}) {
    const u32 m = 2 * k + 1, n = 2 * k + 3;
    {
      // A stretched grid, 1-D and 2-D
      const vec xf = 0.3 + 1.7 * stretch(nodes(0, 1.0 / m, m));
      const vec yf = -1 + 0.9 * stretch(nodes(0, 1.0 / n, n));
      const vec xc = centersOf(k, xf), yc = centersOf(k, yf);
      const vec Q1 = NonUniform::weightsQ(k, xf);
      const vec P1 = NonUniform::weightsP(k, xc);
      const vec qm = inner(Q1), qn = inner(NonUniform::weightsQ(k, yf));

      vec e(8);
      vec v = rough(m + 1), f = rough(m + 2);
      e(0) = dot(Q1, NonUniform::divergence(k, xf) * v) - (v(m) - v(0));
      e(1) = dot(P1, NonUniform::gradient(k, xc) * f) - (f(m + 1) - f(0));

      v = rough(2 * m * n + m + n);
      const mat U = reshape(v.head((m + 1) * n), m + 1, n);
      const mat V = reshape(v.tail(m * (n + 1)), m, n + 1);
      const Real flux =
          dot(U.row(m) - U.row(0), qn) + dot(qm, V.col(n) - V.col(0));
      const vec Q = NonUniform::weightsQ(k, xf, yf);
      const vec P = NonUniform::weightsP(k, xc, yc, xf, yf);
      e(2) = dot(Q, NonUniform::divergence(k, xf, yf) * v) - flux;

      // With the weights P, the gradient of any field adds up to its values
      // on the boundary, each side with the weights of its cells
      f = rough((m + 2) * (n + 2));
      const mat F = reshape(f, m + 2, n + 2);
      e(3) = dot(P, NonUniform::gradient(k, xc, yc) * f) -
             dot(F(span(m + 1), span(1, n)) - F(span(0), span(1, n)), qn) -
             dot(qm, F(span(1, m), span(n + 1)) - F(span(1, m), span(0)));

      // The area of the grid, once with Q and once per component with P
      const Real area = (xf(m) - xf(0)) * (yf(n) - yf(0));
      vec w((m + 1) * n + m * (n + 1), fill::ones);
      w.tail(m * (n + 1)).fill(3);
      e(4) = accu(Q) / area - 1;
      e(5) = dot(P, w) / (4 * area) - 1;

      // The ticks may run either way
      e(6) = maxabs(reverse(NonUniform::weightsQ(k, reverse(xf))) - Q1);
      e(7) = maxabs(reverse(NonUniform::weightsP(k, reverse(xc))) - P1);

      if (Q1.n_elem != m + 2 || P1.n_elem != m + 1 ||
          Q.n_elem != (m + 2) * (n + 2) || P.n_elem != 2 * m * n + m + n ||
          Q1(0) != 0 || Q1(m + 1) != 0 || !(maxabs(e) <= tol))
        fail("conservation, stretched grid", k);
    }
    {
      // A rough grid: the edges are moved by up to 30 % of a cell. At k = 8
      // the operators then measure a negative size for one of the cells, and
      // for k >= 6 a negative spacing between some of the centers, whose
      // weights are negative with them. The sums still telescope, and the
      // weights add up to the length of the grid: they would not with every
      // weight made positive
      vec xf = nodes(0, 1, m);
      xf.subvec(1, m - 1) += 0.3 * rough(m - 1);
      xf = 0.3 + 1.7 * xf / m;
      const vec xc = centersOf(k, xf);
      const vec Q = NonUniform::weightsQ(k, xf);
      const vec P = NonUniform::weightsP(k, xc);
      const vec v = rough(m + 1), f = rough(m + 2);

      vec e(6);
      e(0) = dot(Q, NonUniform::divergence(k, xf) * v) - (v(m) - v(0));
      e(1) = dot(P, NonUniform::gradient(k, xc) * f) - (f(m + 1) - f(0));
      e(2) = accu(Q) - 1.7;
      e(3) = accu(P) - 1.7;
      e(4) = maxabs(reverse(NonUniform::weightsQ(k, reverse(xf))) - Q);
      e(5) = maxabs(reverse(NonUniform::weightsP(k, reverse(xc))) - P);
      if (!(maxabs(e) <= tol))
        fail("conservation, rough grid", k);
    }
  }

  // In 3-D, on a stretched grid
  for (u16 k : {2, 4}) {
    const u32 m = 2 * k + 1, n = 2 * k + 2, o = 2 * k + 3;
    const vec xf = 0.3 + 1.7 * stretch(nodes(0, 1.0 / m, m));
    const vec yf = -1 + 0.9 * stretch(nodes(0, 1.0 / n, n));
    const vec zf = 2 * stretch(nodes(0, 1.0 / o, o));
    const vec xc = centersOf(k, xf), yc = centersOf(k, yf),
              zc = centersOf(k, zf);
    const vec qm = inner(NonUniform::weightsQ(k, xf));
    const vec qn = inner(NonUniform::weightsQ(k, yf));
    const vec qo = inner(NonUniform::weightsQ(k, zf));
    const vec Q = NonUniform::weightsQ(k, xf, yf, zf);
    const vec P = NonUniform::weightsP(k, xc, yc, zc, xf, yf, zf);

    const u32 nu = (m + 1) * n * o, nv = m * (n + 1) * o;
    const u32 nw = m * n * (o + 1);
    const vec v = rough(nu + nv + nw);
    const cube U(v.memptr(), m + 1, n, o);
    const cube V(v.memptr() + nu, m, n + 1, o);
    const cube W(v.memptr() + nu + nv, m, n, o + 1);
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

    vec e(2);
    e(0) = dot(Q, NonUniform::divergence(k, xf, yf, zf) * v) - flux;

    // The gradient, with the weights P: the values on the six sides
    const vec f = rough((m + 2) * (n + 2) * (o + 2));
    const cube F(f.memptr(), m + 2, n + 2, o + 2);
    Real sides = 0;
    for (u32 l = 1; l <= o; ++l)
      for (u32 j = 1; j <= n; ++j)
        sides += qo(l - 1) * qn(j - 1) * (F(m + 1, j, l) - F(0, j, l));
    for (u32 l = 1; l <= o; ++l)
      for (u32 i = 1; i <= m; ++i)
        sides += qo(l - 1) * qm(i - 1) * (F(i, n + 1, l) - F(i, 0, l));
    for (u32 j = 1; j <= n; ++j)
      for (u32 i = 1; i <= m; ++i)
        sides += qn(j - 1) * qm(i - 1) * (F(i, j, o + 1) - F(i, j, 0));
    e(1) = dot(P, NonUniform::gradient(k, xc, yc, zc) * f) - sides;

    if (Q.n_elem != (m + 2) * (n + 2) * (o + 2) || P.n_elem != nu + nv + nw ||
        !(maxabs(e) <= tol))
      fail("conservation, 3-D", k);
  }

  // On uneven ticks, with the midpoints of the edges as cell centers. Four
  // times: the 2k+1 cells that the weights Q take at least are along each
  // axis in turn, and so are the decreasing ticks; then every axis has the
  // fewest cells and decreasing ticks
  for (u16 k : {2, 4, 6, 8}) {
    for (int trial = 0; trial < 4; ++trial) {
      vec xf, yf, zf;
      threeAxes(trial, 2 * k + 1, xf, yf, zf);
      const u32 m = xf.n_elem - 1, n = yf.n_elem - 1, o = zf.n_elem - 1;
      const vec xc = midpoints(xf), yc = midpoints(yf), zc = midpoints(zf);

      // 1-D, along each axis. The weights add up to the length of the grid,
      // whichever way the ticks run, and the sums telescope: to the last
      // value less the first one, and to the opposite if the ticks decrease.
      // The weights P take one cell fewer, 2k: so they do with the cells of
      // the same edges but the last
      const vec *edges[3] = {&xf, &yf, &zf};
      vec Q1[3], P1[3];
      vec e(18);
      for (int a = 0; a < 3; ++a) {
        const vec &t = *edges[a];
        const u32 c = t.n_elem - 1;
        const vec tc = midpoints(t), ts = midpoints(t.head(c));
        const Real s = t(c) > t(0) ? 1 : -1;
        const vec v = rough(c + 1), f = rough(c + 2);
        Q1[a] = NonUniform::weightsQ(k, t);
        P1[a] = NonUniform::weightsP(k, tc);
        const vec Ps = NonUniform::weightsP(k, ts);
        e(6 * a) = accu(Q1[a]) - std::abs(t(c) - t(0));
        e(6 * a + 1) = accu(P1[a]) - std::abs(t(c) - t(0));
        e(6 * a + 2) = accu(Ps) - std::abs(ts(c) - ts(0));
        e(6 * a + 3) =
            dot(Q1[a], NonUniform::divergence(k, t) * v) - s * (v(c) - v(0));
        e(6 * a + 4) =
            dot(P1[a], NonUniform::gradient(k, tc) * f) - s * (f(c + 1) - f(0));
        e(6 * a + 5) =
            dot(Ps, NonUniform::gradient(k, ts) * v) - s * (v(c) - v(0));
      }
      if (!(maxabs(e) <= tol))
        fail("uneven ticks, 1-D", k);

      // 2-D and 3-D. The weight of a cell is the product of its weights
      // along the axes, and that of a face is its weight P along its normal
      // times its weights Q along the other axes. They add up to the area of
      // the grid and to its volume, the faces once per component
      const vec &qm = Q1[0], &qn = Q1[1], &qo = Q1[2];
      const vec &pm = P1[0], &pn = P1[1], &po = P1[2];
      const Real area = std::abs((xf(m) - xf(0)) * (yf(n) - yf(0)));
      const Real volume = area * std::abs(zf(o) - zf(0));
      {
        const vec Q = NonUniform::weightsQ(k, xf, yf);
        const vec P = NonUniform::weightsP(k, xc, yc, xf, yf);
        const u32 nu = (m + 1) * n, nv = m * (n + 1);
        if (Q.n_elem != (m + 2) * (n + 2) || P.n_elem != nu + nv)
          fail("uneven ticks, size in 2-D", k);
        vec e2(6);
        e2(0) = maxabs(Q - outer(qm, qn));
        e2(1) = maxabs(P.head(nu) - outer(pm, inner(qn)));
        e2(2) = maxabs(P.tail(nv) - outer(inner(qm), pn));
        e2(3) = accu(Q) / area - 1;
        e2(4) = accu(P.head(nu)) / area - 1;
        e2(5) = accu(P.tail(nv)) / area - 1;
        if (!(maxabs(e2) <= tol))
          fail("uneven ticks, 2-D", k);
      }
      {
        const vec Q = NonUniform::weightsQ(k, xf, yf, zf);
        const vec P = NonUniform::weightsP(k, xc, yc, zc, xf, yf, zf);
        const u32 nu = (m + 1) * n * o, nv = m * (n + 1) * o;
        const u32 nw = m * n * (o + 1);
        if (Q.n_elem != (m + 2) * (n + 2) * (o + 2) || P.n_elem != nu + nv + nw)
          fail("uneven ticks, size in 3-D", k);
        vec e3(8);
        e3(0) = maxabs(Q - outer(qm, qn, qo));
        e3(1) = maxabs(P.head(nu) - outer(pm, inner(qn), inner(qo)));
        e3(2) =
            maxabs(P.subvec(nu, nu + nv - 1) - outer(inner(qm), pn, inner(qo)));
        e3(3) = maxabs(P.tail(nw) - outer(inner(qm), inner(qn), po));
        e3(4) = accu(Q) / volume - 1;
        e3(5) = accu(P.head(nu)) / volume - 1;
        e3(6) = accu(P.subvec(nu, nu + nv - 1)) / volume - 1;
        e3(7) = accu(P.tail(nw)) / volume - 1;
        if (!(maxabs(e3) <= tol))
          fail("uneven ticks, 3-D", k);
      }
    }
  }

  // ---- 5. The integral of exp(x) over a stretched grid converges with
  //      order k ----
  for (u16 k : {2, 4, 6}) {
    Real err[2][2];
    const u32 ms[2] = {40, 80};
    for (int r = 0; r < 2; ++r) {
      const u32 m = ms[r];
      const vec xf = stretch(nodes(0, 1.0 / m, m));
      const vec xc = centersOf(k, xf);
      const Real exact = std::exp(1.0) - 1;
      err[0][r] = std::abs(dot(NonUniform::weightsQ(k, xf), exp(xc)) - exact);
      err[1][r] = std::abs(dot(NonUniform::weightsP(k, xc), exp(xf)) - exact);
    }
    for (int q = 0; q < 2; ++q)
      if (!(std::log2(err[q][0] / err[q][1]) >= k - 0.5))
        fail("order of the integral", k);
  }

  // ---- 6. On a tensor-product grid they are the curvilinear operators and
  //      weights, with as many entries. The curvilinear gradient takes the
  //      cell centers from Curvilinear::grid ----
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

    const sp_mat D = NonUniform::divergence(k, xf, yf);
    const sp_mat G = NonUniform::gradient(k, xc, yc);
    const sp_mat Dc = Divergence(k, X, Y), Gc = Gradient(k, X, Y);
    const vec Q = NonUniform::weightsQ(k, xf, yf);
    if (D.n_nonzero != Dc.n_nonzero || G.n_nonzero != Gc.n_nonzero ||
        !(maxabsSparse(D - Dc) <= tol * maxabsSparse(D)) ||
        !(maxabsSparse(G - Gc) <= tol * maxabsSparse(G)) ||
        !(maxabs(Q - Curvilinear::weightsQ(k, X, Y)) <= tol * maxabs(Q)))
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

      const sp_mat D3 = NonUniform::divergence(k, xf, yf, zf);
      const sp_mat G3 = NonUniform::gradient(k, xc, yc, zc);
      const sp_mat Dc3 = Divergence(k, Xt, Yt, Zt);
      const sp_mat Gc3 = Gradient(k, Xt, Yt, Zt);
      const vec Q3 = NonUniform::weightsQ(k, xf, yf, zf);
      if (D3.n_nonzero != Dc3.n_nonzero || G3.n_nonzero != Gc3.n_nonzero ||
          !(maxabsSparse(D3 - Dc3) <= tol * maxabsSparse(D3)) ||
          !(maxabsSparse(G3 - Gc3) <= tol * maxabsSparse(G3)) ||
          !(maxabs(Q3 - Curvilinear::weightsQ(k, Xt, Yt, Zt)) <=
            tol * maxabs(Q3)))
        fail("curvilinear operators, 3-D", k);
    }
  }

  // ---- 7. They are the ones of the MATLAB library. On the stretched grid
  //      above, with 2k+1, 2k+3 and 2k+2 cells along x, y and z: the
  //      divergence, the gradient, the weights Q and the weights P, each in
  //      1-D, 2-D and 3-D ----
  const Real ref[4][12] = {
      {9.909009576480857, 684.36193035764563, 13327.462328431791,
       10.760238407516903, 2340.2538555334941, 66883.36068591915,
       3.3227519744856018, 8.3260270137136274, 46.880764448813864,
       3.0792663779040073, 18.619580958640078, 166.12258937662688},
      {32.248484487003907, 4911.6974042694746, 225029.41362153896,
       35.192209403584684, 17903.21484377711, 1298974.1433443211,
       4.0084403405988143, 12.336896986413155, 85.282430053402322,
       3.8040960672717876, 29.999318281205099, 348.2745373122317},
      {66.549214895687385, 17909.702080807885, 1490703.6916492903,
       71.403286219118996, 66861.302612610234, 9056259.9834641553,
       4.5912597935887414, 16.347559311534468, 130.6254408799316,
       4.4079657767345646, 41.414758752914736, 570.27114924847695},
      {112.98710435386982, 47366.103512911388, 6244650.0895968042,
       119.71361334074402, 179014.65617763271, 38908019.740737677,
       5.1040236321251111, 20.347885706176982, 181.86293397896793,
       4.9365252514806883, 52.832020251414491, 825.75990636599624},
  };
  for (int i = 0; i < 4; ++i) {
    const u16 k = 2 * (i + 1);
    const u32 m = 2 * k + 1, n = 2 * k + 3, o = 2 * k + 2;
    const vec xf = 0.3 + 1.7 * stretch(nodes(0, 1.0 / m, m));
    const vec yf = -1 + 0.9 * stretch(nodes(0, 1.0 / n, n));
    const vec zf = 2 * stretch(nodes(0, 1.0 / o, o));
    const vec xc = centersOf(k, xf), yc = centersOf(k, yf),
              zc = centersOf(k, zf);
    const Real val[12] = {
        reduced(NonUniform::divergence(k, xf)),
        reduced(NonUniform::divergence(k, xf, yf)),
        reduced(NonUniform::divergence(k, xf, yf, zf)),
        reduced(NonUniform::gradient(k, xc)),
        reduced(NonUniform::gradient(k, xc, yc)),
        reduced(NonUniform::gradient(k, xc, yc, zc)),
        reduced(NonUniform::weightsQ(k, xf)),
        reduced(NonUniform::weightsQ(k, xf, yf)),
        reduced(NonUniform::weightsQ(k, xf, yf, zf)),
        reduced(NonUniform::weightsP(k, xc)),
        reduced(NonUniform::weightsP(k, xc, yc, xf, yf)),
        reduced(NonUniform::weightsP(k, xc, yc, zc, xf, yf, zf))};
    for (int c = 0; c < 12; ++c)
      if (!(std::abs(val[c] / ref[i][c] - 1) <= tol))
        fail("operators and weights of the MATLAB library", k);
  }

  // ---- 8. A non-uniform Laplacian is a sparse matrix, and it takes its
  //      boundary operator as a Laplacian does ----
  {
    const u16 k = 4;
    const u32 m = 2 * k + 1;
    const Real dx = 0.37;
    const Laplacian L(k, m, dx);
    const sp_mat S = L;
    const RobinBC R(k, m, dx, 2.0, 3.0);
    const MixedBC M(k, m, dx, "Dirichlet", {2.0}, "Robin", {1.0, 3.0});
    const sp_mat SR = S + R, LR = L + R, SM = S + M, LM = L + M;
    if (SR.n_nonzero != S.n_nonzero + R.n_nonzero ||
        SM.n_nonzero != S.n_nonzero + M.n_nonzero ||
        !(maxabsSparse(SR - LR) <= 0) || !(maxabsSparse(SM - LM) <= 0))
      fail("boundary operators", k);
  }

  cout << "\033[1;32mTest PASSED!\033[0m\n";

  return 0;
}
