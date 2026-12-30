/**
 * @file utils.h
 * @author Johnny Corbino (johnnycorbino@gmail.com)
 * @brief Sparse-matrix utility helpers
 * @version 3.3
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

  // Interpolators of order k between the staggered points of a grid of m
  // cells: MATLAB's functions of the same names, which end in 1D, 2D or 3D.
  // Here the number of cells tells them apart: m, or m and n, or m, n and o.
  //
  // Along an axis of m cells the centers are the m+2 points 0, 1/2, 3/2, ...,
  // m-1/2, m in units of the step (the cell centers and the two boundary
  // points), and the faces, which are also the nodes, the m+1 points 0, 1,
  // ..., m. A value at one end is copied. Elsewhere a value comes from the k
  // points around it, or from the k+1 nearest to the end of the axis where
  // those do not fit. The fields are laid out with x running fastest.
  //
  // From the centers to the faces, where the divergence takes a vector
  // field: m+1 by m+2. In 2-D and 3-D it takes the components of the field
  // one after the other, each at all the centers, and returns the
  // x-component at the faces normal to x, followed by the y-component at
  // those normal to y (and the z-component at those normal to z). At least k
  // cells along each axis; k = 2, 4, 6 or 8
  static sp_mat interpolCentersToFacesD(u16 k, u32 m);
  static sp_mat interpolCentersToFacesD(u16 k, u32 m, u32 n);
  static sp_mat interpolCentersToFacesD(u16 k, u32 m, u32 n, u32 o);

  // From the faces to the centers, where the gradient takes a scalar field:
  // m+2 by m+1. In 2-D and 3-D it takes the components at their faces, as
  // the gradient returns them, and returns them one after the other, each at
  // all the centers. A face of the x-component has a cell center along y and
  // z, so that component is left at zero at the centers on the boundaries
  // along y and z, and likewise for the others. Applied to the edges of a
  // stretched grid, the 1-D one gives the cell centers that the non-uniform
  // operators need (see nonuniform.h). At least k cells along each axis;
  // k = 2, 4, 6, 8 or 10
  static sp_mat interpolFacesToCentersG(u16 k, u32 m);
  static sp_mat interpolFacesToCentersG(u16 k, u32 m, u32 n);
  static sp_mat interpolFacesToCentersG(u16 k, u32 m, u32 n, u32 o);

  // A scalar field from the centers to the nodes: in 1-D the same matrix as
  // interpolCentersToFacesD, (m+1)(n+1) by (m+2)(n+2) in 2-D, and
  // (m+1)(n+1)(o+1) by (m+2)(n+2)(o+2) in 3-D. At least k cells along each
  // axis; k = 2, 4, 6 or 8
  static sp_mat interpolCentersToNodes(u16 k, u32 m);
  static sp_mat interpolCentersToNodes(u16 k, u32 m, u32 n);
  static sp_mat interpolCentersToNodes(u16 k, u32 m, u32 n, u32 o);

  // A scalar field from the nodes to the centers: in 1-D the same matrix as
  // interpolFacesToCentersG, and the transposed sizes of
  // interpolCentersToNodes in 2-D and 3-D. At least k cells along each axis;
  // k = 2, 4, 6, 8 or 10
  static sp_mat interpolNodesToCenters(u16 k, u32 m);
  static sp_mat interpolNodesToCenters(u16 k, u32 m, u32 n);
  static sp_mat interpolNodesToCenters(u16 k, u32 m, u32 n, u32 o);
};

#endif // UTILS_H
