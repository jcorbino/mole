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
  // Row s holds the weights of the s-th derivative
  mat C(nu + 1, n, fill::zeros);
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

// Weights of the derivative at the origin from the q+1 points 1/2, 3/2, ...,
// q+1/2: the derivatives there of their Lagrange polynomials
rowvec endWeights(u16 q) {
  u32 len = q + 1;
  rowvec x(len);
  for (u32 j = 0; j < len; ++j)
    x(j) = (Real)(j + 1) - 0.5;

  rowvec w(len, fill::zeros);
  for (u32 j = 0; j < len; ++j) {
    for (u32 l = 0; l < len; ++l) {
      if (l == j)
        continue;
      Real t = 1 / (x(j) - x(l));
      for (u32 r = 0; r < len; ++r)
        if (r != j && r != l)
          t = t * (-x(r)) / (x(j) - x(r));
      w(j) += t;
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

Real sign(Real v) { return (Real)((v > 0) - (v < 0)); }

// The first and the last row of F, as a matrix of two rows
sp_mat endRows(const sp_mat &F) {
  sp_mat first(F.row(0));
  sp_mat last(F.row(F.n_rows - 1));
  return Utils::spjoin_cols(first, last);
}

// The square matrix whose first and last rows are the two rows of F, and
// whose other rows are empty
sp_mat atEnds(const sp_mat &F) {
  u32 n = F.n_cols;
  umat locations(2, F.n_nonzero);
  vec values(F.n_nonzero);
  u32 j = 0;
  for (sp_mat::const_iterator it = F.begin(); it != F.end(); ++it, ++j) {
    locations(0, j) = it.row() == 0 ? 0 : n - 1;
    locations(1, j) = it.col();
    values(j) = (*it);
  }
  return sp_mat(locations, values, n, n, true);
}

// Derivative along a line of centers, at the centers themselves, that never
// reads the values at the two ends of the line: Tb between the two ends, and
// Tc at them
sp_mat lineDerivative(const Curvilinear::Operators1D &a) {
  sp_mat first(a.Tc.row(0));
  sp_mat last(a.Tc.row(1));
  return Utils::spjoin_cols(first, a.Tb, last);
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

  // Derivative at the two ends from the k+1 cell centers next to them
  rowvec e = endWeights(k);
  s.Tc = sp_mat(2, m + 2);
  for (u32 j = 0; j <= k; ++j) {
    s.Tc(0, 1 + j) = e(j);
    s.Tc(1, m - j) = -e(j);
  }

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
  sp_mat Gx =
      Curvilinear::chainRuleAxis({Ue, Un, Uc}, x, 0, allRows(Ue.n_rows));

  // d/dxi, d/deta and d/dzeta at the v-faces
  sp_mat Ve = spkron(c.S, spkron(b.Ig, a.Tg) + spkron(b.Ib, a.Tb));
  sp_mat Vn = spkron(c.S, b.G, a.S);
  sp_mat Vc = spkron(c.Tg, b.Ig, a.S) + spkron(c.Tb, b.Ib, a.S);
  sp_mat Gy =
      Curvilinear::chainRuleAxis({Ve, Vn, Vc}, x, 1, allRows(Ve.n_rows));

  // d/dxi, d/deta and d/dzeta at the w-faces
  sp_mat We = spkron(c.Ig, b.S, a.Tg) + spkron(c.Ib, b.S, a.Tb);
  sp_mat Wn = spkron(c.Ig, b.Tg, a.S) + spkron(c.Ib, b.Tb, a.S);
  sp_mat Wc = spkron(c.G, b.S, a.S);
  sp_mat Gz =
      Curvilinear::chainRuleAxis({We, Wn, Wc}, x, 2, allRows(We.n_rows));

  *this = Utils::spjoin_cols(Gx, Gy, Gz);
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

  *this = Utils::spjoin_rows(Dx, Dy, Dz);
}

// ---------------------------------------------------------------------------
// Flux of the gradient across the faces: what the curvilinear Laplacian and
// the curvilinear boundary operator are made of
// ---------------------------------------------------------------------------

namespace {

// What curvFlux2D.m returns
struct Flux2D {
  u32 m, n;                      // Nodes along xi and along eta
  Real s;                        // Handedness of the grid, 1 or -1
  Curvilinear::Operators1D a, b; // One-dimensional operators
  std::vector<vec> xc;           // Coordinates of the centers
  std::vector<vec> au, av;       // Area vectors of the u- and v-faces
  sp_mat Fu, Fv; // a_xi . grad at the u-faces, a_eta . grad at the v-faces
  sp_mat De, Dn; // Mimetic divergence along xi and along eta
  vec J;         // Area of the cells, at the centers
  uvec cells;    // Mask of the cell centers among the centers
};

// The fluxes Fu and Fv take most of the time, and the areas need neither:
// without them, the two are left empty
Flux2D flux2D(u16 k, const mat &X0, const mat &Y0, bool fluxes = true) {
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

  // Area vectors of the faces: the edge between the two nodes of a face,
  // turned by 90 degrees
  sp_mat Tu = spkron(sp_mat(b.S * b.D), identity(m));
  sp_mat Tv = spkron(identity(n), sp_mat(a.S * a.D));
  std::vector<vec> au = {Curvilinear::metric(Tu, x[1]),
                         -Curvilinear::metric(Tu, x[0])};
  std::vector<vec> av = {-Curvilinear::metric(Tv, x[1]),
                         Curvilinear::metric(Tv, x[0])};

  sp_mat Fu, Fv;
  if (fluxes) {
    // d/dxi and d/deta of the field at the u-faces and at the v-faces
    sp_mat Ue = spkron(b.S, a.G);
    sp_mat Un = spkron(b.Tg, a.Ig) + spkron(b.Tb, a.Ib);
    sp_mat Ve = spkron(b.Ig, a.Tg) + spkron(b.Ib, a.Tb);
    sp_mat Vn = spkron(b.G, a.S);

    // Flux of the gradient across the faces
    Fu = Curvilinear::chainRule({Ue, Un}, xc, au, allRows(Ue.n_rows));
    Fv = Curvilinear::chainRule({Ve, Vn}, xc, av, allRows(Ve.n_rows));
  }

  // Mimetic divergence along xi and along eta
  sp_mat De = spkron(sp_mat(b.S.t()), a.D);
  sp_mat Dn = spkron(b.D, sp_mat(a.S.t()));

  uvec cells = cellRows(m + 1, n + 1);

  // Area of the cells, from the divergence of the position vector
  vec J = (times(De, vec(au[0] % xu[0] + au[1] % xu[1])) +
           times(Dn, vec(av[0] % xv[0] + av[1] % xv[1]))) /
          2;

  Real sum = 0;
  for (u32 r = 0; r < J.n_elem; ++r) {
    if (cells(r)) {
      // The grid is degenerate if its Jacobian vanishes at some point
      assert(std::isfinite(J(r)) && J(r) != 0);
      sum += J(r);
    }
  }

  Flux2D f;
  f.m = m;
  f.n = n;
  f.s = sign(sum);
  f.a = a;
  f.b = b;
  f.xc = xc;
  f.au = au;
  f.av = av;
  f.Fu = Fu;
  f.Fv = Fv;
  f.De = De;
  f.Dn = Dn;
  f.J = J;
  f.cells = cells;
  return f;
}

// What curvFlux3D.m returns
struct Flux3D {
  u32 m, n, o;                      // Nodes along xi, eta and zeta
  Real s;                           // Handedness of the grid, 1 or -1
  Curvilinear::Operators1D a, b, c; // One-dimensional operators
  std::vector<vec> xc;              // Coordinates of the centers
  std::vector<vec> au, av, aw;      // Area vectors of the faces
  sp_mat Fu, Fv, Fw;                // a . grad at the u-, v- and w-faces
  sp_mat De, Dn, Dc;                // Mimetic divergence along each axis
  vec J;                            // Volume of the cells, at the centers
  uvec cells; // Mask of the cell centers among the centers
};

// As in flux2D, without the fluxes Fu, Fv and Fw are left empty
Flux3D flux3D(u16 k, const cube &X0, const cube &Y0, const cube &Z0,
              bool fluxes = true) {
  u32 m = X0.n_rows;
  u32 n = X0.n_cols;
  u32 o = X0.n_slices;

  cube X = centered(X0), Y = centered(Y0), Z = centered(Z0);
  cube Xc, Yc, Zc, Xu, Yu, Zu, Xv, Yv, Zv, Xw, Yw, Zw;
  Curvilinear::grid(k, X, Y, Z, Xc, Yc, Zc, Xu, Yu, Zu, Xv, Yv, Zv, Xw, Yw, Zw);

  std::vector<vec> x = {vectorise(X), vectorise(Y), vectorise(Z)};
  std::vector<vec> xc = {vectorise(Xc), vectorise(Yc), vectorise(Zc)};
  std::vector<vec> xu = {vectorise(Xu), vectorise(Yu), vectorise(Zu)};
  std::vector<vec> xv = {vectorise(Xv), vectorise(Yv), vectorise(Zv)};
  std::vector<vec> xw = {vectorise(Xw), vectorise(Yw), vectorise(Zw)};

  Curvilinear::Operators1D a = Curvilinear::operators1D(k, m - 1);
  Curvilinear::Operators1D b = Curvilinear::operators1D(k, n - 1);
  Curvilinear::Operators1D c = Curvilinear::operators1D(k, o - 1);
  sp_mat aSt = a.S.t(), bSt = b.S.t(), cSt = c.S.t();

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

  sp_mat Fu, Fv, Fw;
  if (fluxes) {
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

    // Flux of the gradient across the faces
    Fu = Curvilinear::chainRule({Ue, Un, Uc}, xc, au, allRows(Ue.n_rows));
    Fv = Curvilinear::chainRule({Ve, Vn, Vc}, xc, av, allRows(Ve.n_rows));
    Fw = Curvilinear::chainRule({We, Wn, Wc}, xc, aw, allRows(We.n_rows));
  }

  // Mimetic divergence along xi, eta and zeta
  sp_mat De = spkron(cSt, bSt, a.D);
  sp_mat Dn = spkron(cSt, b.D, aSt);
  sp_mat Dc = spkron(c.D, bSt, aSt);

  uvec cells = cellRows(m + 1, n + 1, o + 1);

  // Volume of the cells, from the divergence of the position vector
  vec J = (times(De, vec(au[0] % xu[0] + au[1] % xu[1] + au[2] % xu[2])) +
           times(Dn, vec(av[0] % xv[0] + av[1] % xv[1] + av[2] % xv[2])) +
           times(Dc, vec(aw[0] % xw[0] + aw[1] % xw[1] + aw[2] % xw[2]))) /
          3;

  Real sum = 0;
  for (u32 r = 0; r < J.n_elem; ++r) {
    if (cells(r)) {
      // The grid is degenerate if its Jacobian vanishes at some point
      assert(std::isfinite(J(r)) && J(r) != 0);
      sum += J(r);
    }
  }

  Flux3D f;
  f.m = m;
  f.n = n;
  f.o = o;
  f.s = sign(sum);
  f.a = a;
  f.b = b;
  f.c = c;
  f.xc = xc;
  f.au = au;
  f.av = av;
  f.aw = aw;
  f.Fu = Fu;
  f.Fv = Fv;
  f.Fw = Fw;
  f.De = De;
  f.Dn = Dn;
  f.Dc = Dc;
  f.J = J;
  f.cells = cells;
  return f;
}

// The matrix of M rows whose row to(j) is w(j) times the row from(j) of F,
// the others being empty: E*F with E(to(j), from(j)) = w(j), without the
// product. For every entry of F, Armadillo's sparse product walks the empty
// columns of E that follow its row, and here nearly all of them are empty
sp_mat scaledRows(const sp_mat &F, const uvec &to, const uvec &from,
                  const vec &w, u32 M) {
  // Where each row of F goes, and times what: M for nowhere
  uvec target(F.n_rows);
  target.fill(M);
  vec scale(F.n_rows, fill::zeros);
  for (u32 j = 0; j < to.n_elem; ++j) {
    target(from(j)) = to(j);
    scale(from(j)) = w(j);
  }

  u32 nz = 0;
  for (sp_mat::const_iterator it = F.begin(); it != F.end(); ++it)
    if (target(it.row()) != M)
      ++nz;

  umat locations(2, nz);
  vec values(nz);
  u32 p = 0;
  for (sp_mat::const_iterator it = F.begin(); it != F.end(); ++it) {
    if (target(it.row()) != M) {
      locations(0, p) = target(it.row());
      locations(1, p) = it.col();
      values(p) = scale(it.row()) * (*it);
      ++p;
    }
  }

  return sp_mat(locations, values, M, F.n_cols, true);
}

// Outward flux per unit area at the centers of the boundary faces of one
// logical axis, given the operator F of the fluxes across the faces staggered
// along that axis: first and last are the indices of those centers on the
// two boundaries of the axis, low and high those of their faces, and area
// the size of the area vector of every face. The area vectors point along
// the axis on a right-handed grid (s = 1), against it on a left-handed one
// (s = -1)
sp_mat outwardFlux(const sp_mat &F, const uvec &first, const uvec &last,
                   const uvec &low, const uvec &high, const vec &area, Real s,
                   u32 M) {
  u32 nb = first.n_elem;
  uvec to(2 * nb), from(2 * nb);
  vec w(2 * nb);
  for (u32 j = 0; j < nb; ++j) {
    to(j) = first(j);
    from(j) = low(j);
    w(j) = s * (-1 / area(low(j)));
    to(nb + j) = last(j);
    from(nb + j) = high(j);
    w(nb + j) = s * (1 / area(high(j)));
  }
  return scaledRows(F, to, from, w, M);
}

// Lengths of the vectors whose Cartesian components are a[0], a[1] and, in
// three dimensions, a[2]
vec lengthOf(const std::vector<vec> &a) {
  if (a.size() == 2) {
    vec len(a[0].n_elem);
    for (uword i = 0; i < len.n_elem; ++i)
      len(i) = std::hypot(a[0](i), a[1](i));
    return len;
  }
  return sqrt(a[0] % a[0] + a[1] % a[1] + a[2] % a[2]);
}

// One coordinate of an edge of the face of the grid next to the center
// c = (i, j, l) of a boundary across the logical axis `across`: the edge along
// `axis`, which is the difference of its two nodes, taken at their mean along
// the third axis. X is that coordinate of the nodes. A center between two
// nodes lies on the edge between them, and the first and the last one are
// the nodes at the two ends of the axis
Real edgeNextTo(const cube &X, const u32 c[3], u32 axis, u32 across) {
  const u32 nodes[3] = {(u32)X.n_rows, (u32)X.n_cols, (u32)X.n_slices};
  u32 lo[3];
  for (u32 a = 0; a < 3; ++a) {
    lo[a] = std::max(c[a], (u32)1) - 1;
    if (a != across)
      lo[a] = std::min(lo[a], nodes[a] - 2);
  }
  u32 other = 3 - axis - across;
  Real edge = 0;
  for (u32 q = 0; q < 2; ++q) {
    u32 from[3] = {lo[0], lo[1], lo[2]};
    from[other] += q;
    u32 to[3] = {from[0], from[1], from[2]};
    to[axis] += 1;
    edge += 0.5 * (X(to[0], to[1], to[2]) - X(from[0], from[1], from[2]));
  }
  return edge;
}

// Derivative along the normal of the boundaries of a logical axis at the
// given rows, by the chain rule on the derivatives F along the three logical
// axes. sgn makes the normal the outward one, and X, Y and Z are the nodes
sp_mat normalDerivative(const std::vector<sp_mat> &F, const std::vector<vec> &x,
                        u32 axis, const vec &sgn, const uvec &rows,
                        const cube &X, const cube &Y, const cube &Z) {
  std::vector<std::vector<vec>> r(3, std::vector<vec>(3));
  for (u32 j = 0; j < 3; ++j)
    for (u32 i = 0; i < 3; ++i)
      r[i][j] = Curvilinear::metric(F[j], x[i]);

  // J*grad of the axis: the cross product of the derivatives of the position
  // along the other two
  u32 j1 = (axis + 1) % 3;
  u32 j2 = (axis + 2) % 3;
  std::vector<vec> nrm(3);
  for (u32 i = 0; i < 3; ++i) {
    u32 i1 = (i + 1) % 3;
    u32 i2 = (i + 2) % 3;
    nrm[i] = r[i1][j1] % r[i2][j2] - r[i2][j1] % r[i1][j2];
  }

  // Those derivatives are tangents of the boundary, and at the ends of a
  // line they are extrapolations (Tc): where the nodes are uneven they can
  // come out reversed, which would turn the normal inward. It takes its
  // sense from the face of the grid next to the point, whose area vector is
  // the same product of its edges
  vec s = sgn;
  u32 m1 = X.n_rows + 1, n1 = X.n_cols + 1;
  const cube *nodes[3] = {&X, &Y, &Z};
  for (u32 p = 0; p < rows.n_elem; ++p) {
    if (rows(p)) {
      const u32 c[3] = {p % m1, (p / m1) % n1, p / (m1 * n1)};
      Real t[3][2];
      for (u32 i = 0; i < 3; ++i) {
        t[i][0] = edgeNextTo(*nodes[i], c, j1, axis);
        t[i][1] = edgeNextTo(*nodes[i], c, j2, axis);
      }
      Real along = 0;
      for (u32 i = 0; i < 3; ++i) {
        u32 i1 = (i + 1) % 3;
        u32 i2 = (i + 2) % 3;
        along += nrm[i](p) * (t[i1][0] * t[i2][1] - t[i2][0] * t[i1][1]);
      }
      if (along < 0)
        s(p) = -s(p);
    }
  }
  for (u32 i = 0; i < 3; ++i)
    nrm[i] = s % nrm[i];

  for (u32 p = 0; p < rows.n_elem; ++p) {
    if (rows(p)) {
      Real len = std::sqrt(nrm[0](p) * nrm[0](p) + nrm[1](p) * nrm[1](p) +
                           nrm[2](p) * nrm[2](p));
      // The grid is degenerate if its Jacobian vanishes at some point
      assert(len > 0);
      for (u32 i = 0; i < 3; ++i)
        nrm[i](p) = nrm[i](p) / len;
    }
  }

  return Curvilinear::chainRule(F, x, nrm, rows);
}

} // namespace

// ---------------------------------------------------------------------------
// Curvilinear Laplacian, in flux form
// ---------------------------------------------------------------------------

// 2-D Curvilinear Constructor
Laplacian::Laplacian(u16 k, const mat &X, const mat &Y) {
  Flux2D f = flux2D(k, X, Y);

  vec w(f.J.n_elem, fill::zeros);
  for (u32 r = 0; r < f.J.n_elem; ++r)
    if (f.cells(r))
      w(r) = 1 / f.J(r);

  *this = scaleRows(w, sp_mat(f.De * f.Fu + f.Dn * f.Fv));
}

// 3-D Curvilinear Constructor
Laplacian::Laplacian(u16 k, const cube &X, const cube &Y, const cube &Z) {
  Flux3D f = flux3D(k, X, Y, Z);

  vec w(f.J.n_elem, fill::zeros);
  for (u32 r = 0; r < f.J.n_elem; ++r)
    if (f.cells(r))
      w(r) = 1 / f.J(r);

  *this = scaleRows(w, sp_mat(f.De * f.Fu + f.Dn * f.Fv + f.Dc * f.Fw));
}

// ---------------------------------------------------------------------------
// Weights of the quadrature: those of the Cartesian one at unit step along
// each logical axis, times the area (the volume) of the cell that the
// Laplacian divides by. That is negative on a left-handed grid. The sign is
// that of the whole grid, whose area the weights add up to, and not of each
// cell, so that the weight of a cell and the area that the Laplacian divides
// by go together: on a rough grid that area may come out negative for a cell
// when k is high
// ---------------------------------------------------------------------------

vec Curvilinear::weightsQ(u16 k, const mat &X, const mat &Y) {
  Flux2D f = flux2D(k, X, Y, false);

  vec Qm = Divergence(k, f.m - 1, 1.0).getQ();
  vec Qn = Divergence(k, f.n - 1, 1.0).getQ();

  vec Q = kron(Qn, Qm) % f.J;
  if (accu(Q) < 0)
    Q.elem(find(f.cells)) *= -1;

  return Q;
}

vec Curvilinear::weightsQ(u16 k, const cube &X, const cube &Y, const cube &Z) {
  Flux3D f = flux3D(k, X, Y, Z, false);

  vec Qm = Divergence(k, f.m - 1, 1.0).getQ();
  vec Qn = Divergence(k, f.n - 1, 1.0).getQ();
  vec Qo = Divergence(k, f.o - 1, 1.0).getQ();

  vec Q = kron(Qo, kron(Qn, Qm)) % f.J;
  if (accu(Q) < 0)
    Q.elem(find(f.cells)) *= -1;

  return Q;
}

// ---------------------------------------------------------------------------
// Curvilinear boundary operator of Robin's type
// ---------------------------------------------------------------------------

// 2-D Curvilinear Constructor
RobinBC::RobinBC(u16 k, const mat &X, const mat &Y, Real a, Real b) {
  u32 m = X.n_rows;
  u32 n = X.n_cols;
  u32 M = (m + 1) * (n + 1);

  checkGrid(k, std::min(m, n));

  // a on the boundary points
  uvec rows(M, fill::zeros);
  for (u32 j = 0; j <= n; ++j)
    for (u32 i = 0; i <= m; ++i)
      rows(i + (m + 1) * j) = (i == 0 || i == m || j == 0 || j == n);
  sp_mat A = maskedDiagonal(rows, a);

  if (b == 0) {
    *this = A;
    return;
  }

  Flux2D f = flux2D(k, X, Y);

  // Outward flux across the boundary faces, over their length: the area
  // vectors point along xi and along eta on a right-handed grid, against
  // them on a left-handed one. The centers are numbered i + (m+1)*j, the
  // u-faces i + m*j and the v-faces i + (m-1)*j
  uvec first(n - 1), last(n - 1), low(n - 1), high(n - 1);
  for (u32 j = 0; j + 1 < n; ++j) {
    first(j) = (m + 1) * (j + 1);
    last(j) = m + (m + 1) * (j + 1);
    low(j) = m * j;
    high(j) = (m - 1) + m * j;
  }
  sp_mat N = outwardFlux(f.Fu, first, last, low, high, lengthOf(f.au), f.s, M);

  first.set_size(m - 1);
  last.set_size(m - 1);
  low.set_size(m - 1);
  high.set_size(m - 1);
  for (u32 i = 0; i + 1 < m; ++i) {
    first(i) = i + 1;
    last(i) = (i + 1) + (m + 1) * n;
    low(i) = i;
    high(i) = i + (m - 1) * (n - 1);
  }
  N = N + outwardFlux(f.Fv, first, last, low, high, lengthOf(f.av), f.s, M);

  // Corners: d/dxi along the eta-boundary, from the values next to the
  // corner, and d/deta across it
  sp_mat Fe = spkron(identity(n + 1), atEnds(f.a.Tc));
  sp_mat Fn = spkron(atEnds(endRows(f.b.G)), identity(m + 1));

  // -1 at the corners of eta = 0, 1 at those of eta = 1
  vec se(M, fill::zeros);
  uvec corners(M, fill::zeros);
  for (u32 i = 0; i <= m; i += m) {
    se(i) = -1;
    se(i + (m + 1) * n) = 1;
    corners(i) = 1;
    corners(i + (m + 1) * n) = 1;
  }

  // Tangent of the eta-boundary at the corners
  vec xe = Curvilinear::metric(Fe, f.xc[0]);
  vec ye = Curvilinear::metric(Fe, f.xc[1]);

  // Tc extrapolates, and where the nodes are uneven the tangent it gives can
  // come out reversed, which would turn the normal inward: its sense is that
  // of the edge of the grid that ends at the corner
  for (u32 j = 0; j < n; j += n - 1) {
    for (u32 i = 0; i < m; i += m - 1) {
      u32 lo = i == 0 ? 0 : m - 2; // The first node of that edge
      u32 r = (i == 0 ? 0 : m) + (m + 1) * (j == 0 ? 0 : n);
      Real along =
          xe(r) * (X(lo + 1, j) - X(lo, j)) + ye(r) * (Y(lo + 1, j) - Y(lo, j));
      if (along < 0)
        se(r) = -se(r);
    }
  }

  // Outward normal of the eta-boundary: J*grad(eta) = (-y_xi, x_xi)
  vec nx = -f.s * se % ye;
  vec ny = f.s * se % xe;
  for (u32 r = 0; r < M; ++r) {
    if (corners(r)) {
      Real len = std::hypot(nx(r), ny(r));
      // The grid is degenerate if its Jacobian vanishes at some point
      assert(len > 0);
      nx(r) = nx(r) / len;
      ny(r) = ny(r) / len;
    }
  }

  N = N + Curvilinear::chainRule({Fe, Fn}, f.xc, {nx, ny}, corners);

  // a on the boundary points, plus b times the derivative along the normal
  *this = A + b * N;
}

// 3-D Curvilinear Constructor
RobinBC::RobinBC(u16 k, const cube &X, const cube &Y, const cube &Z, Real a,
                 Real b) {
  u32 m = X.n_rows;
  u32 n = X.n_cols;
  u32 o = X.n_slices;
  u32 M = (m + 1) * (n + 1) * (o + 1);

  checkGrid(k, std::min(m, std::min(n, o)));

  // Boundary points: -1 where the outward normal of the boundary that a
  // point belongs to runs against the axis, 1 where it runs along it. The
  // edges and the corners belong to the zeta-boundaries first and to the
  // eta-boundaries next
  vec sn(M, fill::zeros), sc(M, fill::zeros);
  uvec rows(M, fill::zeros), onZeta(M, fill::zeros), onEta(M, fill::zeros);
  for (u32 l = 0; l <= o; ++l) {
    for (u32 j = 0; j <= n; ++j) {
      for (u32 i = 0; i <= m; ++i) {
        u32 r = i + (m + 1) * (j + (n + 1) * l);
        bool ends = i == 0 || i == m;
        sc(r) = (l == o) - (l == 0);
        if (sc(r) == 0)
          sn(r) = (j == n) - (j == 0);
        rows(r) = sc(r) != 0 || sn(r) != 0 || ends;
        // On the zeta-boundaries, the points with xi or eta at one of its
        // ends; on the eta-boundaries, those with xi at one of its ends
        onZeta(r) = sc(r) != 0 && (ends || j == 0 || j == n);
        onEta(r) = sn(r) != 0 && ends;
      }
    }
  }

  // a on the boundary points
  sp_mat A = maskedDiagonal(rows, a);

  if (b == 0) {
    *this = A;
    return;
  }

  Flux3D f = flux3D(k, X, Y, Z);

  // Outward flux across the boundary faces, over their area: the area
  // vectors point along xi, eta and zeta on a right-handed grid, against
  // them on a left-handed one. The centers are numbered
  // i + (m+1)*(j + (n+1)*l), the u-faces i + m*(j + (n-1)*l), the v-faces
  // i + (m-1)*(j + n*l) and the w-faces i + (m-1)*(j + (n-1)*l)
  uvec first((n - 1) * (o - 1)), last((n - 1) * (o - 1));
  uvec low((n - 1) * (o - 1)), high((n - 1) * (o - 1));
  u32 count = 0;
  for (u32 l = 0; l + 1 < o; ++l)
    for (u32 j = 0; j + 1 < n; ++j) {
      first(count) = (m + 1) * ((j + 1) + (n + 1) * (l + 1));
      last(count) = m + (m + 1) * ((j + 1) + (n + 1) * (l + 1));
      low(count) = m * (j + (n - 1) * l);
      high(count) = (m - 1) + m * (j + (n - 1) * l);
      ++count;
    }
  sp_mat N = outwardFlux(f.Fu, first, last, low, high, lengthOf(f.au), f.s, M);

  first.set_size((m - 1) * (o - 1));
  last.set_size((m - 1) * (o - 1));
  low.set_size((m - 1) * (o - 1));
  high.set_size((m - 1) * (o - 1));
  count = 0;
  for (u32 l = 0; l + 1 < o; ++l)
    for (u32 i = 0; i + 1 < m; ++i) {
      first(count) = (i + 1) + (m + 1) * (n + 1) * (l + 1);
      last(count) = (i + 1) + (m + 1) * (n + (n + 1) * (l + 1));
      low(count) = i + (m - 1) * n * l;
      high(count) = i + (m - 1) * ((n - 1) + n * l);
      ++count;
    }
  N = N + outwardFlux(f.Fv, first, last, low, high, lengthOf(f.av), f.s, M);

  first.set_size((m - 1) * (n - 1));
  last.set_size((m - 1) * (n - 1));
  low.set_size((m - 1) * (n - 1));
  high.set_size((m - 1) * (n - 1));
  count = 0;
  for (u32 j = 0; j + 1 < n; ++j)
    for (u32 i = 0; i + 1 < m; ++i) {
      first(count) = (i + 1) + (m + 1) * (j + 1);
      last(count) = (i + 1) + (m + 1) * ((j + 1) + (n + 1) * o);
      low(count) = i + (m - 1) * j;
      high(count) = i + (m - 1) * (j + (n - 1) * (o - 1));
      ++count;
    }
  N = N + outwardFlux(f.Fw, first, last, low, high, lengthOf(f.aw), f.s, M);

  // Edges and corners. Along a line of centers the derivative is Tb between
  // the two ends of the line and Tc at them; across a boundary it is the
  // one-sided row of the mimetic gradient
  sp_mat Te = lineDerivative(f.a);
  sp_mat Tn = lineDerivative(f.b);
  sp_mat Tc = lineDerivative(f.c);
  sp_mat Gn = atEnds(endRows(f.b.G));
  sp_mat Gc = atEnds(endRows(f.c.G));
  sp_mat Ia = identity(m + 1), Ib = identity(n + 1), Ic = identity(o + 1);

  // On the zeta-boundaries
  std::vector<sp_mat> F = {spkron(Ic, Ib, Te), spkron(Ic, Tn, Ia),
                           spkron(Gc, Ib, Ia)};
  N = N + normalDerivative(F, f.xc, 2, vec(f.s * sc), onZeta, X, Y, Z);

  // On the eta-boundaries
  F = {spkron(Ic, Ib, Te), spkron(Ic, Gn, Ia), spkron(Tc, Ib, Ia)};
  N = N + normalDerivative(F, f.xc, 1, vec(f.s * sn), onEta, X, Y, Z);

  // a on the boundary points, plus b times the derivative along the normal
  *this = A + b * N;
}
