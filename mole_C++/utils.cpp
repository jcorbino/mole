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
