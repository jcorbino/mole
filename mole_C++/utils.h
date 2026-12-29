/**
 * @file utils.h
 * @author Johnny Corbino (johnnycorbino@gmail.com)
 * @brief Sparse-matrix utility helpers
 * @version 3.2
 * @date 2024-05-26
 *
 * @copyright Copyright (c) 2024
 *
 */

#ifndef UTILS_H
#define UTILS_H

#include <armadillo>

using Real = double;
using namespace arma;

class Utils {
public:
  // Kronecker product of two sparse matrices, and two or three of them joined
  // side by side (rows) or one above the other (cols): Armadillo's kron(),
  // join_rows() and join_cols()
  static sp_mat spkron(const sp_mat &A, const sp_mat &B);
  static sp_mat spjoin_rows(const sp_mat &A, const sp_mat &B);
  static sp_mat spjoin_cols(const sp_mat &A, const sp_mat &B);
  static sp_mat spjoin_rows(const sp_mat &A, const sp_mat &B, const sp_mat &C);
  static sp_mat spjoin_cols(const sp_mat &A, const sp_mat &B, const sp_mat &C);

  // MOLE's own versions of the first three. They give the same matrices, but
  // take several times longer and more than twice the memory
  static sp_mat spkron_mole(const sp_mat &A, const sp_mat &B);
  static sp_mat spjoin_rows_mole(const sp_mat &A, const sp_mat &B);
  static sp_mat spjoin_cols_mole(const sp_mat &A, const sp_mat &B);

  static vec spsolve_eigen(const sp_mat &A, const vec &b);

  // Weights of the mimetic quadrature of a one-dimensional operator A of unit
  // step: the w that solves A'*w = (-1, 0, ..., 0, 1)', where A holds the cell
  // rows of the divergence, or the gradient. The rows of A add up to zero, so
  // the last equation follows from the others: it is left out, and the rest
  // are solved by Gaussian elimination with partial pivoting
  static vec weights(const sp_mat &A);

  // Interpolators between the cell centers of a grid of m cells and those of
  // the grid that splits every cell into r, the boundary points left out:
  // MATLAB's interpolCoarseToFine1D (r*m by m) and interpolFineToCoarse1D
  // (m by r*m), for a refined grid coupled to a coarse one. The first one
  // takes every fine value from the k+2 nearest coarse ones. The second one
  // keeps the integral: with the weights of the cells of the two grids,
  // Qc'*R = Qf'. It is the coarse divergence of the running integral of the
  // fine values, and a full matrix for k >= 4
  static sp_mat interpolCoarseToFine(u16 k, u32 m, u32 r);
  static sp_mat interpolFineToCoarse(u16 k, u32 m, u32 r);
};

#endif // UTILS_H
