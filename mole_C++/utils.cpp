#include "utils.h"
#include "divergence.h"

#ifdef EIGEN
#include <eigen3/Eigen/SparseLU>
vec Utils::spsolve_eigen(const sp_mat &A, const vec &b) {
  Eigen::SparseMatrix<Real> eigen_A(A.n_rows, A.n_cols);
  std::vector<Eigen::Triplet<Real>> triplets;
  Eigen::SparseLU<Eigen::SparseMatrix<Real>, Eigen::COLAMDOrdering<int>> solver;

  Eigen::VectorXd eigen_x(A.n_rows);
  triplets.reserve(5 * A.n_rows);

  auto it = A.begin();
  while (it != A.end()) {
    triplets.push_back(Eigen::Triplet<Real>(it.row(), it.col(), *it));
    ++it;
  }

  eigen_A.setFromTriplets(triplets.begin(), triplets.end());
  triplets.clear();

  auto b_ = conv_to<std::vector<Real>>::from(b);
  Eigen::Map<Eigen::VectorXd> eigen_b(b_.data(), b_.size());

  solver.analyzePattern(eigen_A);
  solver.factorize(eigen_A);
  eigen_x = solver.solve(eigen_b);

  return vec(eigen_x.data(), eigen_x.size());
}
#endif

// Basic implementation of Kronecker product
/*
sp_mat Utils::spkron(const sp_mat &A, const sp_mat &B)
{
    sp_mat result;

    for (u32 i = 0; i < A.n_rows; i++) {
        sp_mat BLOCK;
        for (u32 j = 0; j < A.n_cols; j++) {
            BLOCK = join_rows(BLOCK, A(i, j)*B);
        }
        result = join_cols(result, BLOCK);
    }

    return result;
}
*/

// The helpers are Armadillo's kron(), join_rows() and join_cols(). These write
// the result in order, so they take a fraction of the time and less than half
// the memory of MOLE's own versions, which are kept further down
sp_mat Utils::spkron(const sp_mat &A, const sp_mat &B) { return kron(A, B); }

sp_mat Utils::spjoin_rows(const sp_mat &A, const sp_mat &B) {
  return join_rows(A, B);
}

sp_mat Utils::spjoin_cols(const sp_mat &A, const sp_mat &B) {
  return join_cols(A, B);
}

// Three blocks in one call. One above the other, that is faster than joining
// them two at a time
sp_mat Utils::spjoin_rows(const sp_mat &A, const sp_mat &B, const sp_mat &C) {
  return join_rows(A, B, C);
}

sp_mat Utils::spjoin_cols(const sp_mat &A, const sp_mat &B, const sp_mat &C) {
  return join_cols(A, B, C);
}

// MOLE's own Kronecker product and joins, from when Armadillo had no kron()
// for sparse matrices (before version 8.4) and slower joins of them (before
// 9.6). They list every entry of the result and leave the sorting to the
// constructor of the sparse matrix
sp_mat Utils::spkron_mole(const sp_mat &A, const sp_mat &B) {
  sp_mat::const_iterator itA = A.begin();
  sp_mat::const_iterator endA = A.end();
  sp_mat::const_iterator itB = B.begin();
  sp_mat::const_iterator endB = B.end();
  u32 j = 0;

  vec a = nonzeros(A);
  vec b = nonzeros(B);

  umat locations(2, a.n_elem * b.n_elem);
  vec values(a.n_elem * b.n_elem);

  while (itA != endA) {
    while (itB != endB) {
      locations(0, j) = itA.row() * B.n_rows + itB.row();
      locations(1, j) = itA.col() * B.n_cols + itB.col();
      values(j) = (*itA) * (*itB);
      ++j;
      ++itB;
    }

    ++itA;
    itB = B.begin();
  }

  sp_mat result(locations, values, A.n_rows * B.n_rows, A.n_cols * B.n_cols,
                true);

  return result;
}

sp_mat Utils::spjoin_rows_mole(const sp_mat &A, const sp_mat &B) {
  sp_mat::const_iterator itA = A.begin();
  sp_mat::const_iterator endA = A.end();
  sp_mat::const_iterator itB = B.begin();
  sp_mat::const_iterator endB = B.end();
  u32 j = 0;

  vec a = nonzeros(A);
  vec b = nonzeros(B);

  umat locations(2, a.n_elem + b.n_elem);
  vec values(a.n_elem + b.n_elem);

  while (itA != endA) {
    locations(0, j) = itA.row();
    locations(1, j) = itA.col();
    values(j) = (*itA);
    ++itA;
    ++j;
  }

  while (itB != endB) {
    locations(0, j) = itB.row();
    locations(1, j) = itB.col() + A.n_cols;
    values(j) = (*itB);
    ++itB;
    ++j;
  }

  sp_mat result(locations, values, A.n_rows, A.n_cols + B.n_cols, true);

  return result;
}

sp_mat Utils::spjoin_cols_mole(const sp_mat &A, const sp_mat &B) {
  sp_mat::const_iterator itA = A.begin();
  sp_mat::const_iterator endA = A.end();
  sp_mat::const_iterator itB = B.begin();
  sp_mat::const_iterator endB = B.end();
  u32 j = 0;

  vec a = nonzeros(A);
  vec b = nonzeros(B);

  umat locations(2, a.n_elem + b.n_elem);
  vec values(a.n_elem + b.n_elem);

  while (itA != endA) {
    locations(0, j) = itA.row();
    locations(1, j) = itA.col();
    values(j) = (*itA);
    ++itA;
    ++j;
  }

  while (itB != endB) {
    locations(0, j) = itB.row() + A.n_rows;
    locations(1, j) = itB.col();
    values(j) = (*itB);
    ++itB;
    ++j;
  }

  sp_mat result(locations, values, A.n_rows + B.n_rows, A.n_cols, true);

  return result;
}

// For every node in nodes, the w that solves A'*w = e, where e is -1 at the
// first node, 1 at that node and 0 elsewhere: one column each. A has n rows
// and n+1 columns, and its rows add up to zero, so the last equation follows
// from the others: it is left out, and the rest are solved by Gaussian
// elimination with partial pivoting
static mat runningIntegral(const sp_mat &A, const uvec &nodes) {
  const u32 n = A.n_rows, p = nodes.n_elem;

  // The equations but the last, with the right-hand sides as p more columns
  mat M(n, n + p, fill::zeros);
  for (sp_mat::const_iterator it = A.begin(); it != A.end(); ++it)
    if (it.col() < n)
      M(it.col(), it.row()) = *it;
  for (u32 j = 0; j < p; ++j) {
    M(0, n + j) = -1;
    if (nodes(j) < n)
      M(nodes(j), n + j) += 1;
  }

  for (u32 c = 0; c < n; ++c) {
    // Pivot
    u32 q = c;
    for (u32 r = c + 1; r < n; ++r)
      if (std::abs(M(r, c)) > std::abs(M(q, c)))
        q = r;
    if (q != c)
      for (u32 j = c; j < n + p; ++j)
        std::swap(M(q, j), M(c, j));
    // Elimination: A is banded, so most of the rows are done already
    for (u32 r = c + 1; r < n; ++r)
      if (M(r, c) != 0) {
        const Real f = M(r, c) / M(c, c);
        for (u32 j = c; j < n + p; ++j)
          M(r, j) -= f * M(c, j);
      }
  }

  // Back substitution, as far along every row as its last entry
  uvec last(n);
  for (u32 r = 0; r < n; ++r) {
    last(r) = n - 1;
    while (last(r) > r && M(r, last(r)) == 0)
      --last(r);
  }
  mat W(n, p);
  for (u32 c = 0; c < p; ++c)
    for (u32 r = n; r-- > 0;) {
      Real s = M(r, n + c);
      for (u32 j = r + 1; j <= last(r); ++j)
        s -= M(r, j) * W(j, c);
      W(r, c) = s / M(r, r);
    }

  return W;
}

vec Utils::weights(const sp_mat &A) {
  // Up to the last node
  uvec nodes(1);
  nodes(0) = A.n_rows;

  return runningIntegral(A, nodes);
}

sp_mat Utils::interpolCoarseToFine(u16 k, u32 m, u32 r) {
  // Assertions (those of Divergence, plus the ratio):
  assert(!(k % 2));
  assert(k > 1 && k < 9);
  assert(m > 2 * k);
  assert(r > 0);

  const u32 q = k + 2; // Points per fine value

  umat locations(2, r * m * q);
  vec values(r * m * q);

  for (u32 i = 0; i < r * m; ++i) {
    // The fine center, in the units in which the coarse ones are 1, ..., m
    const Real x = (i + 0.5) / r + 0.5;
    // The first of the q coarse centers around x, shifted inward at the
    // two ends
    const int s =
        std::min(std::max((int)std::ceil(x - 0.5 * q), 1), (int)m - (int)q + 1);
    // Lagrange weights
    for (u32 j = 0; j < q; ++j) {
      Real w = 1;
      for (u32 l = 0; l < q; ++l)
        if (l != j)
          w *= (x - (s + (Real)l)) / ((Real)j - (Real)l);
      locations(0, i * q + j) = i;
      locations(1, i * q + j) = s - 1 + j;
      values(i * q + j) = w;
    }
  }

  return sp_mat(locations, values, r * m, m);
}

sp_mat Utils::interpolFineToCoarse(u16 k, u32 m, u32 r) {
  // Assertions (those of Divergence, plus the ratio):
  assert(!(k % 2));
  assert(k > 1 && k < 9);
  assert(m > 2 * k);
  assert(r > 0);

  const u32 n = r * m;

  // Cell rows of the divergence of the two grids
  const sp_mat C = Divergence(k, m, 1.0).rows(1, m);
  const sp_mat F = Divergence(k, n, 1.0 / r).rows(1, n);

  // Running integral of the fine values at the coarse nodes: n by m+1
  const mat X = runningIntegral(F, regspace<uvec>(0, r, n));

  // Its coarse divergence, C*X', with loops: no BLAS in this library
  mat R(m, n, fill::zeros);
  for (sp_mat::const_iterator it = C.begin(); it != C.end(); ++it)
    for (u32 i = 0; i < n; ++i)
      R(it.row(), i) += (*it) * X(i, it.col());

  return sp_mat(R);
}

// A one-dimensional interpolator of order k between the centers and the faces
// of a grid, rows by cols. The value at each end is copied. The k/2-1 rows
// next to each end take the k+1 points nearest to that end, with the weights
// in the rows of A (the far end takes them mirrored). Every other row takes
// the k points around its own, the first of them in the column of its own
// index minus k/2, plus shift; their weights are w
static sp_mat staggeredInterpolator(u16 k, u32 rows, u32 cols, u32 shift,
                                    const mat &A, const Real *w) {
  const u32 p = k / 2 - 1; // Rows next to each end with weights of their own
  const u32 len = k + 1;   // Points that each of those rows takes

  // The transpose in compressed columns: the entries of a row of the
  // interpolator come in the order of its columns, so nothing is sorted
  uvec ptr(rows + 1);
  uvec ind(2 + 2 * p * len + (rows - 2 - 2 * p) * k);
  vec val(ind.n_elem);
  uword e = 0;

  for (u32 r = 0; r < rows; ++r) {
    ptr(r) = e;
    if (r == 0) {
      ind(e) = 0;
      val(e++) = 1;
    } else if (r == rows - 1) {
      ind(e) = cols - 1;
      val(e++) = 1;
    } else if (r <= p) {
      for (u32 c = 0; c < len; ++c) {
        ind(e) = c;
        val(e++) = A(r - 1, c);
      }
    } else if (r + p >= rows - 1) {
      // As far from the last row as its mirror image is from the first one
      const u32 q = rows - 1 - r;
      for (u32 c = 0; c < len; ++c) {
        ind(e) = cols - len + c;
        val(e++) = A(q - 1, len - 1 - c);
      }
    } else {
      for (u32 c = 0; c < k; ++c) {
        ind(e) = r - k / 2 + shift + c;
        val(e++) = w[c];
      }
    }
  }
  ptr(rows) = e;

  return sp_mat(ind, ptr, val, cols, rows).t();
}

// Weights of the k points around a point halfway between two of them: those
// of the rows of both interpolators away from the two ends
static const Real *centeredWeights(u16 k) {
  static const Real w2[] = {1.0 / 2.0, 1.0 / 2.0};
  static const Real w4[] = {-1.0 / 16.0, 9.0 / 16.0, 9.0 / 16.0, -1.0 / 16.0};
  static const Real w6[] = {3.0 / 256.0,   -25.0 / 256.0, 150.0 / 256.0,
                            150.0 / 256.0, -25.0 / 256.0, 3.0 / 256.0};
  static const Real w8[] = {-5.0 / 2048.0,   49.0 / 2048.0,   -245.0 / 2048.0,
                            1225.0 / 2048.0, 1225.0 / 2048.0, -245.0 / 2048.0,
                            49.0 / 2048.0,   -5.0 / 2048.0};
  static const Real w10[] = {35.0 / 65536.0,    -405.0 / 65536.0,
                             2268.0 / 65536.0,  -8820.0 / 65536.0,
                             39690.0 / 65536.0, 39690.0 / 65536.0,
                             -8820.0 / 65536.0, 2268.0 / 65536.0,
                             -405.0 / 65536.0,  35.0 / 65536.0};

  switch (k) {
  case 2:
    return w2;
  case 4:
    return w4;
  case 6:
    return w6;
  case 8:
    return w8;
  default:
    return w10;
  }
}

// 1-D interpolator from the centers to the faces
sp_mat Utils::interpolCentersToFacesD(u16 k, u32 m) {
  assert((k == 2 || k == 4 || k == 6 || k == 8) && "k = 2, 4, 6 or 8");
  assert(m >= k && "At least k cells");

  // One row per face next to the first one: the weights of the centers 0,
  // 1/2, 3/2, ...
  mat A;
  switch (k) {
  case 4:
    A = {
        {-16.0 / 112.0, 70.0 / 112.0, 70.0 / 112.0, -14.0 / 112.0, 2.0 / 112.0},
    };
    break;
  case 6:
    A = {
        {-768.0 / 8448.0, 4158.0 / 8448.0, 6930.0 / 8448.0, -2772.0 / 8448.0,
         1188.0 / 8448.0, -330.0 / 8448.0, 42.0 / 8448.0},
        {256.0 / 8448.0, -924.0 / 8448.0, 4620.0 / 8448.0, 5544.0 / 8448.0,
         -1320.0 / 8448.0, 308.0 / 8448.0, -36.0 / 8448.0},
    };
    break;
  case 8:
    A = {
        {-1.0 / 15.0, 429.0 / 1024.0, 1001.0 / 1024.0, -3003.0 / 5120.0,
         429.0 / 1024.0, -715.0 / 3072.0, 91.0 / 1024.0, -21.0 / 1024.0,
         11.0 / 5120.0},
        {1.0 / 65.0, -33.0 / 512.0, 231.0 / 512.0, 2079.0 / 2560.0,
         -165.0 / 512.0, 77.0 / 512.0, -27.0 / 512.0, 77.0 / 6656.0,
         -3.0 / 2560.0},
        {-1.0 / 143.0, 27.0 / 1024.0, -105.0 / 1024.0, 567.0 / 1024.0,
         675.0 / 1024.0, -175.0 / 1024.0, 567.0 / 11264.0, -135.0 / 13312.0,
         1.0 / 1024.0},
    };
    break;
  }

  return staggeredInterpolator(k, m + 1, m + 2, 1, A, centeredWeights(k));
}

// 1-D interpolator from the faces to the centers
sp_mat Utils::interpolFacesToCentersG(u16 k, u32 m) {
  assert((k == 2 || k == 4 || k == 6 || k == 8 || k == 10) &&
         "k = 2, 4, 6, 8 or 10");
  assert(m >= k && "At least k cells");

  // One row per cell center next to the first boundary: the weights of the
  // faces 0, 1, 2, ...
  mat A;
  switch (k) {
  case 4:
    A = {
        {35.0 / 128.0, 140.0 / 128.0, -70.0 / 128.0, 28.0 / 128.0,
         -5.0 / 128.0},
    };
    break;
  case 6:
    A = {
        {231.0 / 1024.0, 1386.0 / 1024.0, -1155.0 / 1024.0, 924.0 / 1024.0,
         -495.0 / 1024.0, 154.0 / 1024.0, -21.0 / 1024.0},
        {-21.0 / 1024.0, 378.0 / 1024.0, 945.0 / 1024.0, -420.0 / 1024.0,
         189.0 / 1024.0, -54.0 / 1024.0, 7.0 / 1024.0},
    };
    break;
  case 8:
    A = {
        {6435.0 / 32768.0, 6435.0 / 4096.0, -15015.0 / 8192.0, 9009.0 / 4096.0,
         -32175.0 / 16384.0, 5005.0 / 4096.0, -4095.0 / 8192.0, 495.0 / 4096.0,
         -429.0 / 32768.0},
        {-429.0 / 32768.0, 1287.0 / 4096.0, 9009.0 / 8192.0, -3003.0 / 4096.0,
         9009.0 / 16384.0, -1287.0 / 4096.0, 1001.0 / 8192.0, -117.0 / 4096.0,
         99.0 / 32768.0},
        {99.0 / 32768.0, -165.0 / 4096.0, 3465.0 / 8192.0, 3465.0 / 4096.0,
         -5775.0 / 16384.0, 693.0 / 4096.0, -495.0 / 8192.0, 55.0 / 4096.0,
         -45.0 / 32768.0},
    };
    break;
  case 10:
    A = {
        {46189.0 / 262144.0, 461890.0 / 262144.0, -692835.0 / 262144.0,
         1108536.0 / 262144.0, -1385670.0 / 262144.0, 1293292.0 / 262144.0,
         -881790.0 / 262144.0, 426360.0 / 262144.0, -138567.0 / 262144.0,
         27170.0 / 262144.0, -2431.0 / 262144.0},
        {-2431.0 / 262144.0, 72930.0 / 262144.0, 328185.0 / 262144.0,
         -291720.0 / 262144.0, 306306.0 / 262144.0, -262548.0 / 262144.0,
         170170.0 / 262144.0, -79560.0 / 262144.0, 25245.0 / 262144.0,
         -4862.0 / 262144.0, 429.0 / 262144.0},
        {429.0 / 262144.0, -7150.0 / 262144.0, 96525.0 / 262144.0,
         257400.0 / 262144.0, -150150.0 / 262144.0, 108108.0 / 262144.0,
         -64350.0 / 262144.0, 28600.0 / 262144.0, -8775.0 / 262144.0,
         1650.0 / 262144.0, -143.0 / 262144.0},
        {-143.0 / 262144.0, 2002.0 / 262144.0, -15015.0 / 262144.0,
         120120.0 / 262144.0, 210210.0 / 262144.0, -84084.0 / 262144.0,
         42042.0 / 262144.0, -17160.0 / 262144.0, 5005.0 / 262144.0,
         -910.0 / 262144.0, 77.0 / 262144.0},
    };
    break;
  }

  return staggeredInterpolator(k, m + 2, m + 1, 0, A, centeredWeights(k));
}

// The n cells of an axis out of its n+2 centers: n by n+2
static sp_mat cellsOfCenters(u32 n) {
  sp_mat S = speye(n + 2, n + 2);
  S.shed_row(0);
  S.shed_row(n);
  return S;
}

namespace {

// A matrix with blocks on its diagonal and nothing else. Each block goes
// into the compressed columns of the matrix as it is added: joining them
// with empty blocks would copy every one of them several times
class BlockDiagonal {
public:
  // The size of the whole matrix, and the number of its entries
  BlockDiagonal(uword rows, uword cols, uword entries)
      : ptr(cols + 1), ind(entries), val(entries), n_rows(rows), row0(0),
        col0(0), e(0) {}

  // Adds a block below and to the right of the ones added before
  void add(const sp_mat &B) {
    uword col = 0;
    // The entries of B come column by column
    for (sp_mat::const_iterator it = B.begin(); it != B.end(); ++it) {
      for (; col <= it.col(); ++col)
        ptr(col0 + col) = e;
      ind(e) = row0 + it.row();
      val(e++) = *it;
    }
    // Its last columns, if they are empty, and the end of the last one
    for (; col <= B.n_cols; ++col)
      ptr(col0 + col) = e;
    row0 += B.n_rows;
    col0 += B.n_cols;
  }

  sp_mat matrix() const {
    assert(e == ind.n_elem && row0 == n_rows && col0 + 1 == ptr.n_elem &&
           "The blocks fill the matrix");
    return sp_mat(ind, ptr, val, n_rows, col0);
  }

private:
  uvec ptr, ind;
  vec val;
  uword n_rows, row0, col0, e;
};

} // namespace

// 2-D interpolator from the centers to the faces
sp_mat Utils::interpolCentersToFacesD(u16 k, u32 m, u32 n) {
  const sp_mat Ix = interpolCentersToFacesD(k, m);
  const sp_mat Iy = interpolCentersToFacesD(k, n);

  const sp_mat Im = cellsOfCenters(m);
  const sp_mat In = cellsOfCenters(n);

  // Dimensions = 2*m*n+m+n, 2*(m+2)*(n+2)
  const uword M = m, N = n;
  BlockDiagonal S(2 * M * N + M + N, 2 * (M + 2) * (N + 2),
                  N * Ix.n_nonzero + M * Iy.n_nonzero);
  S.add(spkron(In, Ix));
  S.add(spkron(Iy, Im));

  return S.matrix();
}

// 3-D interpolator from the centers to the faces
sp_mat Utils::interpolCentersToFacesD(u16 k, u32 m, u32 n, u32 o) {
  const sp_mat Ix = interpolCentersToFacesD(k, m);
  const sp_mat Iy = interpolCentersToFacesD(k, n);
  const sp_mat Iz = interpolCentersToFacesD(k, o);

  const sp_mat Im = cellsOfCenters(m);
  const sp_mat In = cellsOfCenters(n);
  const sp_mat Io = cellsOfCenters(o);

  // Dimensions = 3*m*n*o+m*n+m*o+n*o, 3*(m+2)*(n+2)*(o+2)
  const uword M = m, N = n, O = o;
  BlockDiagonal S(
      3 * M * N * O + M * N + M * O + N * O, 3 * (M + 2) * (N + 2) * (O + 2),
      N * O * Ix.n_nonzero + M * O * Iy.n_nonzero + M * N * Iz.n_nonzero);
  S.add(spkron(spkron(Io, In), Ix));
  S.add(spkron(spkron(Io, Iy), Im));
  S.add(spkron(spkron(Iz, In), Im));

  return S.matrix();
}

// 2-D interpolator from the faces to the centers
sp_mat Utils::interpolFacesToCentersG(u16 k, u32 m, u32 n) {
  const sp_mat Ix = interpolFacesToCentersG(k, m);
  const sp_mat Iy = interpolFacesToCentersG(k, n);

  const sp_mat Im = cellsOfCenters(m).t();
  const sp_mat In = cellsOfCenters(n).t();

  // Dimensions = 2*(m+2)*(n+2), 2*m*n+m+n
  const uword M = m, N = n;
  BlockDiagonal S(2 * (M + 2) * (N + 2), 2 * M * N + M + N,
                  N * Ix.n_nonzero + M * Iy.n_nonzero);
  S.add(spkron(In, Ix));
  S.add(spkron(Iy, Im));

  return S.matrix();
}

// 3-D interpolator from the faces to the centers
sp_mat Utils::interpolFacesToCentersG(u16 k, u32 m, u32 n, u32 o) {
  const sp_mat Ix = interpolFacesToCentersG(k, m);
  const sp_mat Iy = interpolFacesToCentersG(k, n);
  const sp_mat Iz = interpolFacesToCentersG(k, o);

  const sp_mat Im = cellsOfCenters(m).t();
  const sp_mat In = cellsOfCenters(n).t();
  const sp_mat Io = cellsOfCenters(o).t();

  // Dimensions = 3*(m+2)*(n+2)*(o+2), 3*m*n*o+m*n+m*o+n*o
  const uword M = m, N = n, O = o;
  BlockDiagonal S(
      3 * (M + 2) * (N + 2) * (O + 2), 3 * M * N * O + M * N + M * O + N * O,
      N * O * Ix.n_nonzero + M * O * Iy.n_nonzero + M * N * Iz.n_nonzero);
  S.add(spkron(spkron(Io, In), Ix));
  S.add(spkron(spkron(Io, Iy), Im));
  S.add(spkron(spkron(Iz, In), Im));

  return S.matrix();
}

// Interpolators from the centers to the nodes
sp_mat Utils::interpolCentersToNodes(u16 k, u32 m) {
  return interpolCentersToFacesD(k, m);
}

sp_mat Utils::interpolCentersToNodes(u16 k, u32 m, u32 n) {
  return spkron(interpolCentersToFacesD(k, n), interpolCentersToFacesD(k, m));
}

sp_mat Utils::interpolCentersToNodes(u16 k, u32 m, u32 n, u32 o) {
  return spkron(
      interpolCentersToFacesD(k, o),
      spkron(interpolCentersToFacesD(k, n), interpolCentersToFacesD(k, m)));
}

// Interpolators from the nodes to the centers
sp_mat Utils::interpolNodesToCenters(u16 k, u32 m) {
  return interpolFacesToCentersG(k, m);
}

sp_mat Utils::interpolNodesToCenters(u16 k, u32 m, u32 n) {
  return spkron(interpolFacesToCentersG(k, n), interpolFacesToCentersG(k, m));
}

sp_mat Utils::interpolNodesToCenters(u16 k, u32 m, u32 n, u32 o) {
  return spkron(
      interpolFacesToCentersG(k, o),
      spkron(interpolFacesToCentersG(k, n), interpolFacesToCentersG(k, m)));
}
