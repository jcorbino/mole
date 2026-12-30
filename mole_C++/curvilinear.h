/**
 * @file curvilinear.h
 * @author Johnny Corbino (johnnycorbino@gmail.com)
 * @brief Staggered grids and building blocks of the curvilinear mimetic
 *        operators
 * @version 3.3
 * @date 2026-12-21
 *
 * @copyright Copyright (c) 2026
 *
 */

#ifndef CURVILINEAR_H
#define CURVILINEAR_H

#include "utils.h"
#include <cassert>
#include <vector>

/**
 * @brief Staggered grids and building blocks of the curvilinear mimetic
 *        operators
 *
 * The curvilinear operators are the curvilinear constructors of Divergence,
 * Gradient, Laplacian and RobinBC. They take the NODES of the grid: a matrix
 * per coordinate in 2-D, X(i, j) being the x-coordinate of the node i along
 * xi and j along eta, and a cube per coordinate in 3-D. That is the layout
 * Armadillo flattens with xi running fastest, so vectorise() of a field turns
 * it into what the operators take and return. (The MATLAB/Octave operators
 * take meshgrid arrays instead, which are the transposes of these.)
 *
 * A grid with m by n cells has (m+1) by (n+1) nodes. It needs at least 2k+1
 * cells along each axis, and k = 2, 4, 6 or 8.
 */
class Curvilinear {

public:
  /**
   * @brief Staggered grid of the 2-D curvilinear operators: the centers
   *
   * @param k Order of accuracy of the operators
   * @param X x-coordinates of the nodes, (m+1) by (n+1)
   * @param Y y-coordinates of the nodes, (m+1) by (n+1)
   * @param Xc x-coordinates of the centers, (m+2) by (n+2): the cell centers,
   *        plus the midpoints of the boundary edges, plus the four corners.
   *        Scalar fields live here
   * @param Yc y-coordinates of the centers
   *
   * "Midpoint" is meant in the logical space. In the physical one the points
   * are found by interpolating the nodes with order k+2. The operators
   * compute their metrics from these very points, so sampling the fields
   * here is what makes them exact for linear fields on any grid.
   */
  static void grid(u16 k, const mat &X, const mat &Y, mat &Xc, mat &Yc);

  /**
   * @brief Staggered grid of the 2-D curvilinear operators: the centers and
   *        the faces
   *
   * @param k Order of accuracy of the operators
   * @param X x-coordinates of the nodes, (m+1) by (n+1)
   * @param Y y-coordinates of the nodes, (m+1) by (n+1)
   * @param Xc x-coordinates of the centers, (m+2) by (n+2)
   * @param Yc y-coordinates of the centers
   * @param Xu x-coordinates of the u-faces, (m+1) by n: the midpoints of the
   *        edges that join two nodes along eta. The x-component of a vector
   *        field lives here
   * @param Yu y-coordinates of the u-faces
   * @param Xv x-coordinates of the v-faces, m by (n+1): the midpoints of the
   *        edges that join two nodes along xi. The y-component of a vector
   *        field lives here
   * @param Yv y-coordinates of the v-faces
   */
  static void grid(u16 k, const mat &X, const mat &Y, mat &Xc, mat &Yc, mat &Xu,
                   mat &Yu, mat &Xv, mat &Yv);

  /**
   * @brief Staggered grid of the 3-D curvilinear operators: the centers
   *
   * @param k Order of accuracy of the operators
   * @param X x-coordinates of the nodes, (m+1) by (n+1) by (o+1)
   * @param Y y-coordinates of the nodes
   * @param Z z-coordinates of the nodes
   * @param Xc x-coordinates of the centers, (m+2) by (n+2) by (o+2)
   * @param Yc y-coordinates of the centers
   * @param Zc z-coordinates of the centers
   */
  static void grid(u16 k, const cube &X, const cube &Y, const cube &Z, cube &Xc,
                   cube &Yc, cube &Zc);

  /**
   * @brief Staggered grid of the 3-D curvilinear operators: the centers and
   *        the faces
   *
   * @param k Order of accuracy of the operators
   * @param X x-coordinates of the nodes, (m+1) by (n+1) by (o+1)
   * @param Y y-coordinates of the nodes
   * @param Z z-coordinates of the nodes
   * @param Xc x-coordinates of the centers, (m+2) by (n+2) by (o+2)
   * @param Yc y-coordinates of the centers
   * @param Zc z-coordinates of the centers
   * @param Xu x-coordinates of the u-faces, (m+1) by n by o. The x-component
   *        of a vector field lives here
   * @param Yu y-coordinates of the u-faces
   * @param Zu z-coordinates of the u-faces
   * @param Xv x-coordinates of the v-faces, m by (n+1) by o. The y-component
   *        of a vector field lives here
   * @param Yv y-coordinates of the v-faces
   * @param Zv z-coordinates of the v-faces
   * @param Xw x-coordinates of the w-faces, m by n by (o+1). The z-component
   *        of a vector field lives here
   * @param Yw y-coordinates of the w-faces
   * @param Zw z-coordinates of the w-faces
   */
  static void grid(u16 k, const cube &X, const cube &Y, const cube &Z, cube &Xc,
                   cube &Yc, cube &Zc, cube &Xu, cube &Yu, cube &Zu, cube &Xv,
                   cube &Yv, cube &Zv, cube &Xw, cube &Yw, cube &Zw);

  /**
   * @brief Weights of the mimetic quadrature Q on a 2-D curvilinear grid
   *
   * @param k Order of accuracy
   * @param X x-coordinates of the nodes, (m+1) by (n+1)
   * @param Y y-coordinates of the nodes
   * @return vec The weights of the (m+2)(n+2) centers, xi running fastest
   *
   * dot(Q, f) is the integral of a scalar field f given at the centers, as
   * the curvilinear Laplacian takes it. grid gives the coordinates of those
   * points; the field should be sampled there.
   *
   * The weights are those of Divergence::getQ at unit step along each
   * logical axis, times the area of the cell. That area is the one the
   * curvilinear Laplacian divides by, so the sum of L*f with these weights
   * is the flux of the gradient through the boundary, to roundoff: the
   * discrete Gauss theorem. With the curvilinear Divergence it holds to
   * order k only. The quadrature is of order k, and the boundary points have
   * no weight. On a Cartesian grid these are the weights of
   * Divergence::getQ. They are MATLAB's weightsQ2DCurv.
   *
   * The weights add up to the area of the grid, whichever its handedness. On
   * a rough grid the area of a cell may come out negative when k is high.
   * The weight of that cell is then negative too: made positive, the Gauss
   * theorem would not hold.
   */
  static vec weightsQ(u16 k, const mat &X, const mat &Y);

  /**
   * @brief Weights of the mimetic quadrature Q on a 3-D curvilinear grid
   *
   * @param k Order of accuracy
   * @param X x-coordinates of the nodes, (m+1) by (n+1) by (o+1)
   * @param Y y-coordinates of the nodes
   * @param Z z-coordinates of the nodes
   * @return vec The weights of the (m+2)(n+2)(o+2) centers, xi running
   *         fastest and zeta slowest
   *
   * See the 2-D ones: here the weights along each logical axis multiply the
   * volume of the cell. They are MATLAB's weightsQ3DCurv.
   */
  static vec weightsQ(u16 k, const cube &X, const cube &Y, const cube &Z);

  // ------------------------------------------------------------------------
  // What follows is internal to the curvilinear constructors of Divergence,
  // Gradient, Laplacian and RobinBC
  // ------------------------------------------------------------------------

  /**
   * @brief One-dimensional operators that the curvilinear operators are
   *        assembled from, for one logical axis with m cells and unit step
   *
   * S keeps the m cell centers out of the m+2 centers. D and G are the
   * mimetic divergence and gradient. Td and Id are the derivative at, and the
   * interpolation to, the cell centers of an operand that has no boundary
   * values (for the divergence). Tg and Tb are derivatives at the cell
   * centers of an operand known at the m+2 centers, with and without its two
   * boundary values, and Ig + Ib is the interpolation from the centers to
   * the nodes, split into the columns of the cell centers and those of the
   * boundary values (for the gradient). Where the rows of G are one-sided,
   * Ig + Ib mirrors G: G*f = (Ig + Ib)*f' on the stencil of the row. Tc is
   * the derivative at the two ends of the axis from the cell centers next to
   * them, without the boundary values either (for the boundary operator at
   * the corners).
   */
  struct Operators1D {
    sp_mat S, D, G, Td, Id, Tg, Tb, Ig, Ib, Tc;
  };

  static Operators1D operators1D(u16 k, u32 m);

  /**
   * @brief F*x, a derivative of the coordinates x taken with the operator F,
   *        free of roundoff where it vanishes
   */
  static vec metric(const sp_mat &F, const vec &x);

  /**
   * @brief Operator that differentiates a field along a direction, given the
   *        operators that differentiate it along the logical axes
   *
   * @param F Operators d/dxi, d/deta (and d/dzeta). All of them take a field
   *        given at the same points and return its derivative at the same
   *        points
   * @param x Physical coordinates of the points the field is given at
   * @param a Components of a vector given at the points the derivatives are
   *        returned at: the operator is a_x*d/dx + a_y*d/dy (+ a_z*d/dz)
   * @param rows Mask of the rows to build (nonzero = build); the rest are
   *        left empty
   *
   * The entries of the Jacobian are F applied to x, i.e. the very operators
   * that differentiate the field, applied to the coordinates of the very
   * points the field is given at. The operator returned is therefore exact
   * for linear fields on any grid.
   */
  static sp_mat chainRule(const std::vector<sp_mat> &F,
                          const std::vector<vec> &x, const std::vector<vec> &a,
                          const uvec &rows);

  /**
   * @brief The same, along the Cartesian axis c (0 = x, 1 = y, 2 = z)
   */
  static sp_mat chainRuleAxis(const std::vector<sp_mat> &F,
                              const std::vector<vec> &x, u32 c,
                              const uvec &rows);

  /**
   * @brief First derivative of order k on m uniform nodes with unit step
   */
  static sp_mat nodal(u16 k, u32 m);

  /**
   * @brief Interpolation of order k from the m+1 nodes to the m+2 centers
   */
  static sp_mat nodesToCenters(u16 k, u32 m);

  /**
   * @brief Interpolation of order k from the m+2 centers to the m+1 nodes
   */
  static sp_mat centersToNodes(u16 k, u32 m);
};

#endif // CURVILINEAR_H
