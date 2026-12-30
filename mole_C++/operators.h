/**
 * @file operators.h
 * @author Johnny Corbino (johnnycorbino@gmail.com)
 * @brief Header file for operators overloading
 * @version 3.2
 * @date 2024-05-25
 *
 * @copyright Copyright (c) 2024
 *
 */

#ifndef OPERATORS_H
#define OPERATORS_H

#include "curl.h"
#include "interpol.h"
#include "laplacian.h"
#include "mixedbc.h"
#include "robinbc.h"

// The operators are cast to a reference to their base class: a cast to sp_mat
// itself, (sp_mat)op, would copy the whole operator on every product

inline sp_mat operator*(const Divergence &div, const Gradient &grad) {
  return static_cast<const sp_mat &>(div) * static_cast<const sp_mat &>(grad);
}

inline sp_mat operator+(const Laplacian &lap, const RobinBC &bc) {
  return static_cast<const sp_mat &>(lap) + static_cast<const sp_mat &>(bc);
}

inline sp_mat operator+(const Laplacian &lap, const MixedBC &bc) {
  return static_cast<const sp_mat &>(lap) + static_cast<const sp_mat &>(bc);
}

// The same for any other sparse matrix: the product of NonUniform::divergence
// and NonUniform::gradient, a non-uniform Laplacian, is one

inline sp_mat operator+(const sp_mat &lap, const RobinBC &bc) {
  return lap + static_cast<const sp_mat &>(bc);
}

inline sp_mat operator+(const sp_mat &lap, const MixedBC &bc) {
  return lap + static_cast<const sp_mat &>(bc);
}

inline vec operator*(const Divergence &div, const vec &v) {
  return static_cast<const sp_mat &>(div) * v;
}

inline vec operator*(const Gradient &grad, const vec &v) {
  return static_cast<const sp_mat &>(grad) * v;
}

inline vec operator*(const Laplacian &lap, const vec &v) {
  return static_cast<const sp_mat &>(lap) * v;
}

inline vec operator*(const Curl &C, const vec &v) {
  return static_cast<const sp_mat &>(C) * v;
}

inline vec operator*(const Interpol &I, const vec &v) {
  return static_cast<const sp_mat &>(I) * v;
}

#endif // OPERATORS_H
