/**
 * @file utils.h
 * @author Johnny Corbino (johnnycorbino@gmail.com)
 * @brief Sparse-matrix utility helpers
 * @version 3.0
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
};

#endif // UTILS_H
