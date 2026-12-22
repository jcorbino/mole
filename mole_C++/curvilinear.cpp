#include "curvilinear.h"
#include "divergence.h"
#include "gradient.h"
#include "laplacian.h"
#include "robinbc.h"
#include <cmath>
#include <limits>

// ---------------------------------------------------------------------------
// Local helpers
// ---------------------------------------------------------------------------

namespace {

sp_mat spkron(const sp_mat &A, const sp_mat &B) { return Utils::spkron(A, B); }

sp_mat spkron(const sp_mat &A, const sp_mat &B, const sp_mat &C) {
  return Utils::spkron(A, Utils::spkron(B, C));
}

sp_mat identity(u32 n) { return speye<sp_mat>(n, n); }

// Weights w such that sum(w % f(x)) approximates the nu-th derivative of f at
// 0 with the highest order the nodes x allow (nu = 0: interpolation).
// Fornberg, "Generation of finite difference formulas on arbitrarily spaced
// grids", Math. Comp. 51 (1988).
rowvec weights(const rowvec &x, u32 nu) {
  u32 n = x.n_elem;
  mat C(nu + 1, n, fill::zeros); // Row s holds the weights of the s-th derivative
  C(0, 0) = 1;
  Real c1 = 1;
  Real c4 = x(0);

  for (u32 i = 1; i < n; ++i) {
    u32 mn = std::min(i + 1, nu + 1);
    Real c2 = 1;
    Real c5 = c4;
    c4 = x(i);
    for (u32 j = 0; j < i; ++j) {
      Real c3 = x(i) - x(j);
      c2 *= c3;
      if (j == i - 1) {
        for (u32 s = 1; s < mn; ++s)
          C(s, i) = c1 * (s * C(s - 1, i - 1) - c5 * C(s, i - 1)) / c2;
        C(0, i) = -c1 * c5 * C(0, i - 1) / c2;
      }
      for (u32 s = mn - 1; s >= 1; --s)
        C(s, j) = (c4 * C(s, j) - s * C(s - 1, j)) / c3;
      C(0, j) = c4 * C(0, j) / c3;
    }
    c1 = c2;
  }

  return C.row(nu);
}

// Weights w of the interpolation to the origin from the points x that mirrors
// the derivative there with weights g on those same points:
// w*p'(x) = g*p(x) for every polynomial p of degree up to numel(x). So w
// applied to a function is g applied to the integral of its interpolating
// polynomial, which a six-point Gauss rule integrates exactly.
rowvec mirror(const rowvec &x, const rowvec &g) {
  u32 q = x.n_elem;
  assert(q <= 12);

  const Real t0[3] = {0.2386191860831969, 0.6612093864662645,
                      0.9324695142031521};
  const Real c0[3] = {0.4679139345726910, 0.3607615730481386,
                      0.1713244923791704};
  Real t[6], c[6];
  for (u32 r = 0; r < 3; ++r) {
    t[r] = (1 - t0[2 - r]) / 2;
    t[3 + r] = (1 + t0[r]) / 2;
    c[r] = c0[2 - r] / 2;
    c[3 + r] = c0[r] / 2;
  }

  rowvec w(q, fill::zeros);
  for (u32 j = 0; j < q; ++j) {
    for (u32 i = 0; i < q; ++i) {
      // Integral from 0 to x(i) of the j-th Lagrange polynomial
      Real sum = 0;
      for (u32 p = 0; p < 6; ++p) {
        Real l = 1;
        for (u32 r = 0; r < q; ++r)
          if (r != j)
            l = l * (x(i) * t[p] - x(r)) / (x(j) - x(r));
        sum += c[p] * l;
      }
      w(j) += g(i) * x(i) * sum;
    }
  }

  return w;
}

// diag(w)*F, without the rows where w vanishes
sp_mat scaleRows(const vec &w, const sp_mat &F) {
  u32 nz = 0;
  for (sp_mat::const_iterator it = F.begin(); it != F.end(); ++it)
    if (w(it.row()) != 0 && (*it) != 0)
      ++nz;

  umat locations(2, nz);
  vec values(nz);
  u32 j = 0;
  for (sp_mat::const_iterator it = F.begin(); it != F.end(); ++it) {
    if (w(it.row()) != 0 && (*it) != 0) {
      locations(0, j) = it.row();
      locations(1, j) = it.col();
      values(j) = w(it.row()) * (*it);
      ++j;
    }
  }

  return sp_mat(locations, values, F.n_rows, F.n_cols, true);
}

// A grid moved to its centroid: the metrics are differences of the
// coordinates, and this keeps their roundoff relative to the size of the grid
// rather than to how far from the origin it happens to be
mat centered(const mat &X) { return X - accu(X) / X.n_elem; }

cube centered(const cube &X) { return X - accu(X) / X.n_elem; }

// F*x. Armadillo's own product of a sparse matrix and a dense one calls
// BLAS, which the library does not otherwise need; this one keeps it that way
vec times(const sp_mat &F, const vec &x) {
  vec v(F.n_rows, fill::zeros);
  for (sp_mat::const_iterator it = F.begin(); it != F.end(); ++it)
    v(it.row()) += (*it) * x(it.col());
  return v;
}

// P*A
mat times(const sp_mat &P, const mat &A) {
  mat B(P.n_rows, A.n_cols, fill::zeros);
  for (sp_mat::const_iterator it = P.begin(); it != P.end(); ++it)
    for (u32 c = 0; c < A.n_cols; ++c)
      B(it.row(), c) += (*it) * A(it.col(), c);
  return B;
}

// A*P'
mat timesTranspose(const mat &A, const sp_mat &P) {
  mat At = A.t();
  mat B = times(P, At);
  return B.t();
}

// Applies the matrix P to every line of the cube A that runs along its
// dimension dim
cube along(const cube &A, const sp_mat &P, u32 dim) {
  if (dim == 0) {
    cube B(P.n_rows, A.n_cols, A.n_slices);
    for (u32 l = 0; l < A.n_slices; ++l)
      B.slice(l) = times(P, A.slice(l));
    return B;
  }
  if (dim == 1) {
    cube B(A.n_rows, P.n_rows, A.n_slices);
    for (u32 l = 0; l < A.n_slices; ++l)
      B.slice(l) = timesTranspose(A.slice(l), P);
    return B;
  }
  cube B(A.n_rows, A.n_cols, P.n_rows, fill::zeros);
  for (sp_mat::const_iterator it = P.begin(); it != P.end(); ++it)
    B.slice(it.row()) += (*it) * A.slice(it.col());
  return B;
}

// Rows of the cell centers among the centers
uvec cellRows(u32 m, u32 n) {
  // m and n are the numbers of centers along xi and eta
  uvec rows(m * n, fill::zeros);
  for (u32 j = 1; j + 1 < n; ++j)
    for (u32 i = 1; i + 1 < m; ++i)
      rows(i + m * j) = 1;
  return rows;
}

uvec cellRows(u32 m, u32 n, u32 o) {
  uvec rows(m * n * o, fill::zeros);
  for (u32 l = 1; l + 1 < o; ++l)
    for (u32 j = 1; j + 1 < n; ++j)
      for (u32 i = 1; i + 1 < m; ++i)
        rows(i + m * (j + n * l)) = 1;
  return rows;
}

uvec allRows(u32 M) { return uvec(M, fill::ones); }

// a on the diagonal of the rows marked, zero elsewhere
sp_mat maskedDiagonal(const uvec &rows, Real a) {
  uvec idx = find(rows);
  if (a == 0 || idx.n_elem == 0)
    return sp_mat(rows.n_elem, rows.n_elem);
  umat locations(2, idx.n_elem);
  locations.row(0) = idx.t();
  locations.row(1) = idx.t();
  vec values(idx.n_elem);
  values.fill(a);
  return sp_mat(locations, values, rows.n_elem, rows.n_elem, true);
}

void checkGrid(u16 k, u32 nodes) {
  (void)k;
  (void)nodes;
  assert(k == 2 || k == 4 || k == 6 || k == 8);
  // At least 2k+1 cells (2k+2 nodes) along each axis
  assert(nodes >= (u32)(2 * k + 2));
}

// Derivative along a line of centers, at the centers themselves: the boundary
// rows of the mimetic gradient at its two ends, and in between a derivative
// that does not read them
sp_mat lineDerivative(const Curvilinear::Operators1D &a) {
  sp_mat first(a.G.row(0));
  sp_mat last(a.G.row(a.G.n_rows - 1));
  return Utils::spjoin_cols(Utils::spjoin_cols(first, a.Tb), last);
}

} // namespace

// ---------------------------------------------------------------------------
// One-dimensional building blocks
// ---------------------------------------------------------------------------

sp_mat Curvilinear::nodal(u16 k, u32 m) {
  u32 len = k + 1;
  u32 p = k / 2;
  assert(len <= m);

  mat N(m, m, fill::zeros);

  // Centered stencil for the interior rows. A centered first derivative is
  // odd; impose that exactly, so the middle weight is a true zero
  rowvec coeffs = weights(linspace<rowvec>(-(Real)p, (Real)p, len), 1);
  coeffs = (coeffs - fliplr(coeffs)) / 2;
  for (u32 r = p; r + p < m; ++r)
    N(r, span(r - p, r + p)) = coeffs;

  // One-sided stencils for the first rows, mirrored for the last ones
  for (u32 r = 0; r < p; ++r) {
    rowvec w = weights(linspace<rowvec>(-(Real)r, (Real)len - 1 - r, len), 1);
    for (u32 c = 0; c < len; ++c) {
      N(r, c) = w(c);
      N(m - 1 - r, m - 1 - c) = -w(c);
    }
  }

  return sp_mat(N);
}

sp_mat Curvilinear::nodesToCenters(u16 k, u32 m) {
  assert(m >= (u32)k);
  u32 nb = k / 2 - 1; // One-sided rows at each end
  mat I(m + 2, m + 1, fill::zeros);
  I(0, 0) = 1;
  I(m + 1, m) = 1;

  for (u32 r = 1; r <= m; ++r) {
    Real xc = r - 0.5;
    u32 first, len;
    if (r <= nb) {
      first = 0;
      len = k + 1;
    } else if (r + nb > m) {
      first = m - k;
      len = k + 1;
    } else {
      first = r - k / 2;
      len = k;
    }
    rowvec x(len);
    for (u32 c = 0; c < len; ++c)
      x(c) = (Real)(first + c) - xc;
    I(r, span(first, first + len - 1)) = weights(x, 0);
  }

  return sp_mat(I);
}

sp_mat Curvilinear::centersToNodes(u16 k, u32 m) {
  assert(m >= (u32)k);
  u32 nb = k / 2 - 1; // One-sided rows at each end
  mat I(m + 1, m + 2, fill::zeros);
  I(0, 0) = 1;
  I(m, m + 1) = 1;

  // Logical coordinates of the centers
  vec centers(m + 2);
  centers(0) = 0;
  centers(m + 1) = m;
  for (u32 c = 1; c <= m; ++c)
    centers(c) = c - 0.5;

  for (u32 r = 1; r < m; ++r) {
    u32 first, len;
    if (r <= nb) {
      first = 0;
      len = k + 1;
    } else if (r + nb >= m) {
      first = m + 1 - k;
      len = k + 1;
    } else {
      first = r - k / 2 + 1;
      len = k;
    }
    rowvec x(len);
    for (u32 c = 0; c < len; ++c)
      x(c) = centers(first + c) - (Real)r;
    I(r, span(first, first + len - 1)) = weights(x, 0);
  }

  return sp_mat(I);
}

Curvilinear::Operators1D Curvilinear::operators1D(u16 k, u32 m) {
  Operators1D s;

  // Cell centers out of the centers
  s.S = sp_mat(m, m + 2);
  for (u32 i = 0; i < m; ++i)
    s.S(i, i + 1) = 1;

  Divergence div(k, m, 1.0);
  Gradient grad(k, m, 1.0);
  s.D = div;
  s.G = grad;

  // Collocated derivative on the m cell centers
  sp_mat N = nodal(k, m);
  // Interpolation from the nodes to the centers
  sp_mat I = nodesToCenters(k, m);

  sp_mat St = s.S.t();
  s.Td = St * N;
  s.Id = St * s.S * I;

  s.Tg = s.S * I * s.G;
  s.Tb = nodal(k + 2, m) * s.S;

  // Interpolation from the centers to the nodes, mirroring G wherever G is
  // one-sided
  mat I2(centersToNodes(k, m));
  mat G(s.G);
  vec centers(m + 2);
  centers(0) = 0;
  centers(m + 1) = m;
  for (u32 c = 1; c <= m; ++c)
    centers(c) = c - 0.5;

  for (u32 i = 0; i <= m; ++i) {
    uvec j = find(G.row(i) != 0);
    if (j.n_elem > k) {
      rowvec x(j.n_elem), g(j.n_elem);
      for (u32 c = 0; c < j.n_elem; ++c) {
        x(c) = centers(j(c)) - (Real)i;
        g(c) = G(i, j(c));
      }
      rowvec w = mirror(x, g);
      I2.row(i).zeros();
      for (u32 c = 0; c < j.n_elem; ++c)
        I2(i, j(c)) = w(c);
    }
  }

  mat Ib(m + 1, m + 2, fill::zeros);
  Ib.col(0) = I2.col(0);
  Ib.col(m + 1) = I2.col(m + 1);
  s.Ib = sp_mat(Ib);
  s.Ig = sp_mat(mat(I2 - Ib));

  return s;
}

// ---------------------------------------------------------------------------
// Metrics and chain rule
// ---------------------------------------------------------------------------

vec Curvilinear::metric(const sp_mat &F, const vec &x) {
  // A value below the roundoff of its own computation is noise standing for
  // a zero, and is returned as one. This is what keeps a Cartesian or
  // otherwise axis-aligned grid free of cross terms, hence as sparse as the
  // Cartesian operators, and what lets a collapsed edge show as a vanishing
  // Jacobian.
  const Real tol = 1024 * std::numeric_limits<Real>::epsilon();

  vec v = times(F, x);
  vec rowsum(F.n_rows, fill::zeros);
  for (sp_mat::const_iterator it = F.begin(); it != F.end(); ++it)
    rowsum(it.row()) += std::abs(*it);
  Real scale = tol * max(abs(x));
  for (u32 i = 0; i < v.n_elem; ++i)
    if (std::abs(v(i)) <= scale * rowsum(i))
      v(i) = 0;

  return v;
}

sp_mat Curvilinear::chainRule(const std::vector<sp_mat> &F,
                              const std::vector<vec> &x,
                              const std::vector<vec> &a, const uvec &rows) {
  u32 d = F.size();
  u32 M = F[0].n_rows;
  assert(d == 2 || d == 3);

  // Metrics dx_i/dxi_j
  std::vector<std::vector<vec>> met(d, std::vector<vec>(d));
  for (u32 j = 0; j < d; ++j)
    for (u32 i = 0; i < d; ++i)
      met[i][j] = metric(F[j], x[i]);

  std::vector<vec> w(d, vec(M, fill::zeros));

  for (u32 c = 0; c < d; ++c) {
    if (!any(a[c] != 0))
      continue;

    // Cofactors of the c-th row
    std::vector<vec> cof(d);
    if (d == 2) {
      u32 i = 1 - c;
      cof[c] = met[i][i];
      cof[i] = -met[i][c];
    } else {
      u32 i1 = (c + 1) % 3;
      u32 i2 = (c + 2) % 3;
      for (u32 j = 0; j < 3; ++j) {
        u32 j1 = (j + 1) % 3;
        u32 j2 = (j + 2) % 3;
        cof[j] = met[i1][j1] % met[i2][j2] - met[i1][j2] % met[i2][j1];
      }
    }

    // Determinant, expanded along that same row. Using the same metrics in
    // the numerator and the denominator is what makes d(x_c)/d(x_c) = 1.
    vec J(M, fill::zeros);
    for (u32 j = 0; j < d; ++j)
      J += met[c][j] % cof[j];

    for (u32 r = 0; r < M; ++r) {
      if (!rows(r))
        continue;
      // The grid is degenerate if its Jacobian vanishes at some point
      assert(std::isfinite(J(r)) && J(r) != 0);
      for (u32 j = 0; j < d; ++j)
        w[j](r) += a[c](r) * (cof[j](r) / J(r));
    }
  }

  sp_mat A(M, F[0].n_cols);
  for (u32 j = 0; j < d; ++j)
    if (any(w[j] != 0))
      A += scaleRows(w[j], F[j]);

  return A;
}

sp_mat Curvilinear::chainRuleAxis(const std::vector<sp_mat> &F,
                                  const std::vector<vec> &x, u32 c,
                                  const uvec &rows) {
  u32 M = F[0].n_rows;
  std::vector<vec> a(F.size(), vec(M, fill::zeros));
  a[c].ones();
  return chainRule(F, x, a, rows);
}

// ---------------------------------------------------------------------------
// Staggered grids
// ---------------------------------------------------------------------------

void Curvilinear::grid(u16 k, const mat &X, const mat &Y, mat &Xc, mat &Yc) {
  assert(X.n_rows == Y.n_rows && X.n_cols == Y.n_cols);
  u32 m = X.n_rows; // Nodes along xi
  u32 n = X.n_cols; // Nodes along eta
  checkGrid(k, std::min(m, n));

  // Nodes to centers along xi and along eta
  sp_mat Pm = nodesToCenters(k + 2, m - 1);
  sp_mat Pn = nodesToCenters(k + 2, n - 1);

  Xc = timesTranspose(times(Pm, X), Pn);
  Yc = timesTranspose(times(Pm, Y), Pn);
}

void Curvilinear::grid(u16 k, const mat &X, const mat &Y, mat &Xc, mat &Yc,
                       mat &Xu, mat &Yu, mat &Xv, mat &Yv) {
  assert(X.n_rows == Y.n_rows && X.n_cols == Y.n_cols);
  u32 m = X.n_rows;
  u32 n = X.n_cols;
  checkGrid(k, std::min(m, n));

  sp_mat Pm = nodesToCenters(k + 2, m - 1);
  sp_mat Pn = nodesToCenters(k + 2, n - 1);

  Xc = timesTranspose(times(Pm, X), Pn);
  Yc = timesTranspose(times(Pm, Y), Pn);

  // The faces are nodes along one axis and cell centers along the other
  sp_mat Qm = Pm.rows(1, m - 1);
  sp_mat Qn = Pn.rows(1, n - 1);

  Xu = timesTranspose(X, Qn);
  Yu = timesTranspose(Y, Qn);
  Xv = times(Qm, X);
  Yv = times(Qm, Y);
}

void Curvilinear::grid(u16 k, const cube &X, const cube &Y, const cube &Z,
                       cube &Xc, cube &Yc, cube &Zc) {
  assert(X.n_rows == Y.n_rows && X.n_cols == Y.n_cols &&
         X.n_slices == Y.n_slices);
  assert(X.n_rows == Z.n_rows && X.n_cols == Z.n_cols &&
         X.n_slices == Z.n_slices);
  u32 m = X.n_rows;
  u32 n = X.n_cols;
  u32 o = X.n_slices;
  checkGrid(k, std::min(m, std::min(n, o)));

  sp_mat Pm = nodesToCenters(k + 2, m - 1);
  sp_mat Pn = nodesToCenters(k + 2, n - 1);
  sp_mat Po = nodesToCenters(k + 2, o - 1);

  Xc = along(along(along(X, Pm, 0), Pn, 1), Po, 2);
  Yc = along(along(along(Y, Pm, 0), Pn, 1), Po, 2);
  Zc = along(along(along(Z, Pm, 0), Pn, 1), Po, 2);
}

void Curvilinear::grid(u16 k, const cube &X, const cube &Y, const cube &Z,
                       cube &Xc, cube &Yc, cube &Zc, cube &Xu, cube &Yu,
                       cube &Zu, cube &Xv, cube &Yv, cube &Zv, cube &Xw,
                       cube &Yw, cube &Zw) {
  grid(k, X, Y, Z, Xc, Yc, Zc);

  u32 m = X.n_rows;
  u32 n = X.n_cols;
  u32 o = X.n_slices;

  // The faces are nodes along one axis and cell centers along the other two
  sp_mat Pm = nodesToCenters(k + 2, m - 1).rows(1, m - 1);
  sp_mat Pn = nodesToCenters(k + 2, n - 1).rows(1, n - 1);
  sp_mat Po = nodesToCenters(k + 2, o - 1).rows(1, o - 1);

  Xu = along(along(X, Pn, 1), Po, 2);
  Yu = along(along(Y, Pn, 1), Po, 2);
  Zu = along(along(Z, Pn, 1), Po, 2);

  Xv = along(along(X, Pm, 0), Po, 2);
  Yv = along(along(Y, Pm, 0), Po, 2);
  Zv = along(along(Z, Pm, 0), Po, 2);

  Xw = along(along(X, Pm, 0), Pn, 1);
  Yw = along(along(Y, Pm, 0), Pn, 1);
  Zw = along(along(Z, Pm, 0), Pn, 1);
}

// ---------------------------------------------------------------------------
// Curvilinear gradient
// ---------------------------------------------------------------------------

// 2-D Curvilinear Constructor
Gradient::Gradient(u16 k, const mat &X, const mat &Y) {
  u32 m = X.n_rows; // Nodes along xi
  u32 n = X.n_cols; // Nodes along eta

  // Where the scalar field lives
  mat Xc, Yc;
  Curvilinear::grid(k, centered(X), centered(Y), Xc, Yc);
  std::vector<vec> x = {vectorise(Xc), vectorise(Yc)};

  // One-dimensional operators along xi and along eta
  Curvilinear::Operators1D a = Curvilinear::operators1D(k, m - 1);
  Curvilinear::Operators1D b = Curvilinear::operators1D(k, n - 1);

  // d/dxi and d/deta at the u-faces
  sp_mat Ue = spkron(b.S, a.G);
  sp_mat Un = spkron(b.Tg, a.Ig) + spkron(b.Tb, a.Ib);
  // d/dxi and d/deta at the v-faces
  sp_mat Ve = spkron(b.Ig, a.Tg) + spkron(b.Ib, a.Tb);
  sp_mat Vn = spkron(b.G, a.S);

  // Apply transformation
  sp_mat Gx = Curvilinear::chainRuleAxis({Ue, Un}, x, 0, allRows(Ue.n_rows));
  sp_mat Gy = Curvilinear::chainRuleAxis({Ve, Vn}, x, 1, allRows(Ve.n_rows));

  *this = Utils::spjoin_cols(Gx, Gy);
}

// 3-D Curvilinear Constructor
Gradient::Gradient(u16 k, const cube &X, const cube &Y, const cube &Z) {
  u32 m = X.n_rows;
  u32 n = X.n_cols;
  u32 o = X.n_slices;

  cube Xc, Yc, Zc;
  Curvilinear::grid(k, centered(X), centered(Y), centered(Z), Xc, Yc, Zc);
  std::vector<vec> x = {vectorise(Xc), vectorise(Yc), vectorise(Zc)};

  Curvilinear::Operators1D a = Curvilinear::operators1D(k, m - 1);
  Curvilinear::Operators1D b = Curvilinear::operators1D(k, n - 1);
  Curvilinear::Operators1D c = Curvilinear::operators1D(k, o - 1);

  // d/dxi, d/deta and d/dzeta at the u-faces
  sp_mat Ue = spkron(c.S, b.S, a.G);
  sp_mat Un = spkron(c.S, spkron(b.Tg, a.Ig) + spkron(b.Tb, a.Ib));
  sp_mat Uc = spkron(c.Tg, b.S, a.Ig) + spkron(c.Tb, b.S, a.Ib);
  sp_mat Gx = Curvilinear::chainRuleAxis({Ue, Un, Uc}, x, 0, allRows(Ue.n_rows));

  // d/dxi, d/deta and d/dzeta at the v-faces
  sp_mat Ve = spkron(c.S, spkron(b.Ig, a.Tg) + spkron(b.Ib, a.Tb));
  sp_mat Vn = spkron(c.S, b.G, a.S);
  sp_mat Vc = spkron(c.Tg, b.Ig, a.S) + spkron(c.Tb, b.Ib, a.S);
  sp_mat Gy = Curvilinear::chainRuleAxis({Ve, Vn, Vc}, x, 1, allRows(Ve.n_rows));

  // d/dxi, d/deta and d/dzeta at the w-faces
  sp_mat We = spkron(c.Ig, b.S, a.Tg) + spkron(c.Ib, b.S, a.Tb);
  sp_mat Wn = spkron(c.Ig, b.Tg, a.S) + spkron(c.Ib, b.Tb, a.S);
  sp_mat Wc = spkron(c.G, b.S, a.S);
  sp_mat Gz = Curvilinear::chainRuleAxis({We, Wn, Wc}, x, 2, allRows(We.n_rows));

  *this = Utils::spjoin_cols(Utils::spjoin_cols(Gx, Gy), Gz);
}

// ---------------------------------------------------------------------------
// Curvilinear divergence
// ---------------------------------------------------------------------------

// 2-D Curvilinear Constructor
Divergence::Divergence(u16 k, const mat &X, const mat &Y) {
  u32 m = X.n_rows;
  u32 n = X.n_cols;

  // Where U and V live
  mat Xc, Yc, Xu, Yu, Xv, Yv;
  Curvilinear::grid(k, centered(X), centered(Y), Xc, Yc, Xu, Yu, Xv, Yv);
  std::vector<vec> u = {vectorise(Xu), vectorise(Yu)};
  std::vector<vec> v = {vectorise(Xv), vectorise(Yv)};

  Curvilinear::Operators1D a = Curvilinear::operators1D(k, m - 1);
  Curvilinear::Operators1D b = Curvilinear::operators1D(k, n - 1);

  uvec cells = cellRows(m + 1, n + 1);

  // d/dxi and d/deta of U
  sp_mat Ue = spkron(sp_mat(b.S.t()), a.D);
  sp_mat Un = spkron(b.Td, a.Id);
  // d/dxi and d/deta of V
  sp_mat Ve = spkron(b.Id, a.Td);
  sp_mat Vn = spkron(b.D, sp_mat(a.S.t()));

  // Apply transformation
  sp_mat Dx = Curvilinear::chainRuleAxis({Ue, Un}, u, 0, cells);
  sp_mat Dy = Curvilinear::chainRuleAxis({Ve, Vn}, v, 1, cells);

  *this = Utils::spjoin_rows(Dx, Dy);
}

// 3-D Curvilinear Constructor
Divergence::Divergence(u16 k, const cube &X, const cube &Y, const cube &Z) {
  u32 m = X.n_rows;
  u32 n = X.n_cols;
  u32 o = X.n_slices;

  cube Xc, Yc, Zc, Xu, Yu, Zu, Xv, Yv, Zv, Xw, Yw, Zw;
  Curvilinear::grid(k, centered(X), centered(Y), centered(Z), Xc, Yc, Zc, Xu,
                    Yu, Zu, Xv, Yv, Zv, Xw, Yw, Zw);
  std::vector<vec> u = {vectorise(Xu), vectorise(Yu), vectorise(Zu)};
  std::vector<vec> v = {vectorise(Xv), vectorise(Yv), vectorise(Zv)};
  std::vector<vec> w = {vectorise(Xw), vectorise(Yw), vectorise(Zw)};

  Curvilinear::Operators1D a = Curvilinear::operators1D(k, m - 1);
  Curvilinear::Operators1D b = Curvilinear::operators1D(k, n - 1);
  Curvilinear::Operators1D c = Curvilinear::operators1D(k, o - 1);
  sp_mat aSt = a.S.t(), bSt = b.S.t(), cSt = c.S.t();

  uvec cells = cellRows(m + 1, n + 1, o + 1);

  // d/dxi, d/deta and d/dzeta of U
  sp_mat Ue = spkron(cSt, bSt, a.D);
  sp_mat Un = spkron(cSt, b.Td, a.Id);
  sp_mat Uc = spkron(c.Td, bSt, a.Id);
  sp_mat Dx = Curvilinear::chainRuleAxis({Ue, Un, Uc}, u, 0, cells);

  // d/dxi, d/deta and d/dzeta of V
  sp_mat Ve = spkron(cSt, b.Id, a.Td);
  sp_mat Vn = spkron(cSt, b.D, aSt);
  sp_mat Vc = spkron(c.Td, b.Id, aSt);
  sp_mat Dy = Curvilinear::chainRuleAxis({Ve, Vn, Vc}, v, 1, cells);

  // d/dxi, d/deta and d/dzeta of W
  sp_mat We = spkron(c.Id, bSt, a.Td);
  sp_mat Wn = spkron(c.Id, b.Td, aSt);
  sp_mat Wc = spkron(c.D, bSt, aSt);
  sp_mat Dz = Curvilinear::chainRuleAxis({We, Wn, Wc}, w, 2, cells);

  *this = Utils::spjoin_rows(Utils::spjoin_rows(Dx, Dy), Dz);
}

// ---------------------------------------------------------------------------
// Curvilinear Laplacian, in flux form
// ---------------------------------------------------------------------------

// 2-D Curvilinear Constructor
Laplacian::Laplacian(u16 k, const mat &X0, const mat &Y0) {
  u32 m = X0.n_rows;
  u32 n = X0.n_cols;

  mat X = centered(X0), Y = centered(Y0);
  mat Xc, Yc, Xu, Yu, Xv, Yv;
  Curvilinear::grid(k, X, Y, Xc, Yc, Xu, Yu, Xv, Yv);

  // Coordinates of the nodes, of the centers and of the faces
  std::vector<vec> x = {vectorise(X), vectorise(Y)};
  std::vector<vec> xc = {vectorise(Xc), vectorise(Yc)};
  std::vector<vec> xu = {vectorise(Xu), vectorise(Yu)};
  std::vector<vec> xv = {vectorise(Xv), vectorise(Yv)};

  Curvilinear::Operators1D a = Curvilinear::operators1D(k, m - 1);
  Curvilinear::Operators1D b = Curvilinear::operators1D(k, n - 1);

  // d/dxi and d/deta of the field at the u-faces and at the v-faces
  sp_mat Ue = spkron(b.S, a.G);
  sp_mat Un = spkron(b.Tg, a.Ig) + spkron(b.Tb, a.Ib);
  sp_mat Ve = spkron(b.Ig, a.Tg) + spkron(b.Ib, a.Tb);
  sp_mat Vn = spkron(b.G, a.S);

  // Area vectors of the faces: the edge between the two nodes of a face,
  // turned by 90 degrees
  sp_mat Tu = spkron(sp_mat(b.S * b.D), identity(m));
  sp_mat Tv = spkron(identity(n), sp_mat(a.S * a.D));
  std::vector<vec> au = {Curvilinear::metric(Tu, x[1]),
                         -Curvilinear::metric(Tu, x[0])};
  std::vector<vec> av = {-Curvilinear::metric(Tv, x[1]),
                         Curvilinear::metric(Tv, x[0])};

  // Flux of the gradient across the faces
  sp_mat Fu = Curvilinear::chainRule({Ue, Un}, xc, au, allRows(Ue.n_rows));
  sp_mat Fv = Curvilinear::chainRule({Ve, Vn}, xc, av, allRows(Ve.n_rows));

  // Mimetic divergence along xi and along eta
  sp_mat De = spkron(sp_mat(b.S.t()), a.D);
  sp_mat Dn = spkron(b.D, sp_mat(a.S.t()));

  uvec cells = cellRows(m + 1, n + 1);

  // Area of the cells, from the divergence of the position vector
  vec J = (times(De, vec(au[0] % xu[0] + au[1] % xu[1])) +
           times(Dn, vec(av[0] % xv[0] + av[1] % xv[1]))) / 2;

  vec w(J.n_elem, fill::zeros);
  for (u32 r = 0; r < J.n_elem; ++r) {
    if (cells(r)) {
      assert(std::isfinite(J(r)) && J(r) != 0);
      w(r) = 1 / J(r);
    }
  }

  *this = scaleRows(w, sp_mat(De * Fu + Dn * Fv));
}

// 3-D Curvilinear Constructor
Laplacian::Laplacian(u16 k, const cube &X0, const cube &Y0, const cube &Z0) {
  u32 m = X0.n_rows;
  u32 n = X0.n_cols;
  u32 o = X0.n_slices;

  cube X = centered(X0), Y = centered(Y0), Z = centered(Z0);
  cube Xc, Yc, Zc, Xu, Yu, Zu, Xv, Yv, Zv, Xw, Yw, Zw;
  Curvilinear::grid(k, X, Y, Z, Xc, Yc, Zc, Xu, Yu, Zu, Xv, Yv, Zv, Xw, Yw,
                    Zw);

  std::vector<vec> x = {vectorise(X), vectorise(Y), vectorise(Z)};
  std::vector<vec> xc = {vectorise(Xc), vectorise(Yc), vectorise(Zc)};
  std::vector<vec> xu = {vectorise(Xu), vectorise(Yu), vectorise(Zu)};
  std::vector<vec> xv = {vectorise(Xv), vectorise(Yv), vectorise(Zv)};
  std::vector<vec> xw = {vectorise(Xw), vectorise(Yw), vectorise(Zw)};

  Curvilinear::Operators1D a = Curvilinear::operators1D(k, m - 1);
  Curvilinear::Operators1D b = Curvilinear::operators1D(k, n - 1);
  Curvilinear::Operators1D c = Curvilinear::operators1D(k, o - 1);
  sp_mat aSt = a.S.t(), bSt = b.S.t(), cSt = c.S.t();

  // d/dxi, d/deta and d/dzeta of the field at the u-, v- and w-faces
  sp_mat Ue = spkron(c.S, b.S, a.G);
  sp_mat Un = spkron(c.S, spkron(b.Tg, a.Ig) + spkron(b.Tb, a.Ib));
  sp_mat Uc = spkron(c.Tg, b.S, a.Ig) + spkron(c.Tb, b.S, a.Ib);

  sp_mat Ve = spkron(c.S, spkron(b.Ig, a.Tg) + spkron(b.Ib, a.Tb));
  sp_mat Vn = spkron(c.S, b.G, a.S);
  sp_mat Vc = spkron(c.Tg, b.Ig, a.S) + spkron(c.Tb, b.Ib, a.S);

  sp_mat We = spkron(c.Ig, b.S, a.Tg) + spkron(c.Ib, b.S, a.Tb);
  sp_mat Wn = spkron(c.Ig, b.Tg, a.S) + spkron(c.Ib, b.Tb, a.S);
  sp_mat Wc = spkron(c.G, b.S, a.S);

  // From the nodes of a line to its cell centers: derivative and
  // interpolation, the latter as in the staggered grid
  sp_mat da = a.S * a.D;
  sp_mat db = b.S * b.D;
  sp_mat dc = c.S * c.D;
  sp_mat pa = a.S * Curvilinear::nodesToCenters(k + 2, m - 1);
  sp_mat pb = b.S * Curvilinear::nodesToCenters(k + 2, n - 1);
  sp_mat pc = c.S * Curvilinear::nodesToCenters(k + 2, o - 1);

  // Identities on the nodes and on the cell centers of each axis
  sp_mat na = identity(m), nb = identity(n), nc = identity(o);
  sp_mat ca = identity(m - 1), cb = identity(n - 1), cc = identity(o - 1);

  // Operators on the edges that run along xi, eta and zeta
  sp_mat Pe = spkron(nc, nb, pa), Te = spkron(nc, nb, da);
  sp_mat Pn = spkron(nc, pb, na), Tn = spkron(nc, db, na);
  sp_mat Pc = spkron(pc, nb, na), Tc = spkron(dc, nb, na);
  // Derivatives from the edges to the faces
  sp_mat UcE = spkron(cc, db, na), UnE = spkron(dc, cb, na);
  sp_mat VeE = spkron(dc, nb, ca), VcE = spkron(cc, nb, da);
  sp_mat WnE = spkron(nc, cb, da), WeE = spkron(nc, db, ca);

  // Area vectors of the faces, one Cartesian component at a time, in curl
  // form so that the discrete surface of every cell is closed
  std::vector<vec> au(3), av(3), aw(3);
  for (u32 i = 0; i < 3; ++i) {
    const vec &ri = x[(i + 1) % 3];
    const vec &rj = x[(i + 2) % 3];

    // r_i times the derivative of r_j along the edge
    vec Ee = times(Pe, ri) % Curvilinear::metric(Te, rj);
    vec En = times(Pn, ri) % Curvilinear::metric(Tn, rj);
    vec Ec = times(Pc, ri) % Curvilinear::metric(Tc, rj);

    au[i] = Curvilinear::metric(UcE, Ec) - Curvilinear::metric(UnE, En);
    av[i] = Curvilinear::metric(VeE, Ee) - Curvilinear::metric(VcE, Ec);
    aw[i] = Curvilinear::metric(WnE, En) - Curvilinear::metric(WeE, Ee);
  }

  // Flux of the gradient across the faces
  sp_mat Fu =
      Curvilinear::chainRule({Ue, Un, Uc}, xc, au, allRows(Ue.n_rows));
  sp_mat Fv =
      Curvilinear::chainRule({Ve, Vn, Vc}, xc, av, allRows(Ve.n_rows));
  sp_mat Fw =
      Curvilinear::chainRule({We, Wn, Wc}, xc, aw, allRows(We.n_rows));

  // Mimetic divergence along xi, eta and zeta
  sp_mat De = spkron(cSt, bSt, a.D);
  sp_mat Dn = spkron(cSt, b.D, aSt);
  sp_mat Dc = spkron(c.D, bSt, aSt);

  uvec cells = cellRows(m + 1, n + 1, o + 1);

  // Volume of the cells, from the divergence of the position vector
  vec J = (times(De, vec(au[0] % xu[0] + au[1] % xu[1] + au[2] % xu[2])) +
           times(Dn, vec(av[0] % xv[0] + av[1] % xv[1] + av[2] % xv[2])) +
           times(Dc, vec(aw[0] % xw[0] + aw[1] % xw[1] + aw[2] % xw[2]))) / 3;

  vec w(J.n_elem, fill::zeros);
  for (u32 r = 0; r < J.n_elem; ++r) {
    if (cells(r)) {
      assert(std::isfinite(J(r)) && J(r) != 0);
      w(r) = 1 / J(r);
    }
  }

  *this = scaleRows(w, sp_mat(De * Fu + Dn * Fv + Dc * Fw));
}

// ---------------------------------------------------------------------------
// Curvilinear boundary operator of Robin's type
// ---------------------------------------------------------------------------

// 2-D Curvilinear Constructor
RobinBC::RobinBC(u16 k, const mat &X, const mat &Y, Real a, Real b) {
  u32 m = X.n_rows;
  u32 n = X.n_cols;

  mat Xc, Yc;
  Curvilinear::grid(k, centered(X), centered(Y), Xc, Yc);
  std::vector<vec> x = {vectorise(Xc), vectorise(Yc)};

  Curvilinear::Operators1D s = Curvilinear::operators1D(k, m - 1);
  Curvilinear::Operators1D t = Curvilinear::operators1D(k, n - 1);

  // d/dxi and d/deta at the centers
  sp_mat Fe = spkron(identity(n + 1), lineDerivative(s));
  sp_mat Fn = spkron(lineDerivative(t), identity(m + 1));

  // Boundary points: -1 where the outward normal runs against the axis, 1
  // where it runs along it. The corners belong to the eta-boundaries.
  u32 M = (m + 1) * (n + 1);
  vec se(M, fill::zeros), sx(M, fill::zeros);
  uvec rows(M, fill::zeros);
  for (u32 j = 0; j <= n; ++j) {
    for (u32 i = 0; i <= m; ++i) {
      u32 r = i + (m + 1) * j;
      se(r) = (j == n) - (j == 0);
      if (se(r) == 0)
        sx(r) = (i == m) - (i == 0);
      rows(r) = (se(r) != 0) || (sx(r) != 0);
    }
  }

  // Metrics
  vec xe = Curvilinear::metric(Fe, x[0]);
  vec xn = Curvilinear::metric(Fn, x[0]);
  vec ye = Curvilinear::metric(Fe, x[1]);
  vec yn = Curvilinear::metric(Fn, x[1]);
  // Handedness of the grid, a property of the whole of it
  Real sgn = accu(xe % yn - xn % ye);
  sgn = (sgn > 0) - (sgn < 0);
  assert(sgn != 0);

  // Outward normal: J*grad(xi) = (y_eta, -x_eta) and
  // J*grad(eta) = (-y_xi, x_xi), normalized
  vec nx = sgn * (sx % yn - se % ye);
  vec ny = sgn * (se % xe - sx % xn);
  for (u32 r = 0; r < M; ++r) {
    if (rows(r)) {
      Real len = std::hypot(nx(r), ny(r));
      assert(len > 0);
      nx(r) /= len;
      ny(r) /= len;
    }
  }

  // a on the boundary points, plus b times the derivative along the normal
  sp_mat A = maskedDiagonal(rows, a);

  if (b != 0)
    *this = A + b * Curvilinear::chainRule({Fe, Fn}, x, {nx, ny}, rows);
  else
    *this = A;
}

// 3-D Curvilinear Constructor
RobinBC::RobinBC(u16 k, const cube &X, const cube &Y, const cube &Z, Real a,
                 Real b) {
  u32 m = X.n_rows;
  u32 n = X.n_cols;
  u32 o = X.n_slices;

  cube Xc, Yc, Zc;
  Curvilinear::grid(k, centered(X), centered(Y), centered(Z), Xc, Yc, Zc);
  std::vector<vec> x = {vectorise(Xc), vectorise(Yc), vectorise(Zc)};

  Curvilinear::Operators1D s = Curvilinear::operators1D(k, m - 1);
  Curvilinear::Operators1D t = Curvilinear::operators1D(k, n - 1);
  Curvilinear::Operators1D u = Curvilinear::operators1D(k, o - 1);

  // d/dxi, d/deta and d/dzeta at the centers
  std::vector<sp_mat> F = {spkron(identity(o + 1), identity(n + 1), lineDerivative(s)),
                           spkron(identity(o + 1), lineDerivative(t), identity(m + 1)),
                           spkron(lineDerivative(u), identity(n + 1), identity(m + 1))};

  // Boundary points: -1 where the outward normal runs against the axis, 1
  // where it runs along it. The edges and the corners belong to the
  // zeta-boundaries first and to the eta-boundaries next.
  u32 M = (m + 1) * (n + 1) * (o + 1);
  vec se(M, fill::zeros), sn(M, fill::zeros), sc(M, fill::zeros);
  uvec rows(M, fill::zeros);
  for (u32 l = 0; l <= o; ++l) {
    for (u32 j = 0; j <= n; ++j) {
      for (u32 i = 0; i <= m; ++i) {
        u32 r = i + (m + 1) * (j + (n + 1) * l);
        sc(r) = (l == o) - (l == 0);
        if (sc(r) == 0)
          sn(r) = (j == n) - (j == 0);
        if (sc(r) == 0 && sn(r) == 0)
          se(r) = (i == m) - (i == 0);
        rows(r) = (se(r) != 0) || (sn(r) != 0) || (sc(r) != 0);
      }
    }
  }

  // Tangent vectors r_xi, r_eta and r_zeta
  std::vector<std::vector<vec>> r(3, std::vector<vec>(3));
  for (u32 j = 0; j < 3; ++j)
    for (u32 i = 0; i < 3; ++i)
      r[i][j] = Curvilinear::metric(F[j], x[i]);

  // Outward normal: J*grad(xi) = r_eta x r_zeta, J*grad(eta) = r_zeta x r_xi
  // and J*grad(zeta) = r_xi x r_eta, normalized
  std::vector<vec> nrm(3);
  vec det(M, fill::zeros);
  for (u32 i = 0; i < 3; ++i) {
    u32 i1 = (i + 1) % 3;
    u32 i2 = (i + 2) % 3;
    vec ge = r[i1][1] % r[i2][2] - r[i2][1] % r[i1][2];
    vec gn = r[i1][2] % r[i2][0] - r[i2][2] % r[i1][0];
    vec gc = r[i1][0] % r[i2][1] - r[i2][0] % r[i1][1];
    nrm[i] = se % ge + sn % gn + sc % gc;
    det += r[i][0] % ge;
  }
  // Handedness of the grid, a property of the whole of it
  Real sgn = accu(det);
  sgn = (sgn > 0) - (sgn < 0);
  assert(sgn != 0);

  for (u32 p = 0; p < M; ++p) {
    if (rows(p)) {
      Real len = std::sqrt(nrm[0](p) * nrm[0](p) + nrm[1](p) * nrm[1](p) +
                           nrm[2](p) * nrm[2](p));
      assert(len > 0);
      for (u32 i = 0; i < 3; ++i)
        nrm[i](p) = sgn * nrm[i](p) / len;
    } else {
      for (u32 i = 0; i < 3; ++i)
        nrm[i](p) = 0;
    }
  }

  sp_mat A = maskedDiagonal(rows, a);

  if (b != 0)
    *this = A + b * Curvilinear::chainRule(F, x, nrm, rows);
  else
    *this = A;
}
