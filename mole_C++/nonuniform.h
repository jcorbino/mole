/**
 * @file nonuniform.h
 * @author Johnny Corbino (johnnycorbino@gmail.com)
 * @brief Mimetic operators and quadrature weights on non-uniform grids
 * @version 3.3
 * @date 2026-12-29
 *
 * @copyright Copyright (c) 2026
 *
 */

#ifndef NONUNIFORM_H
#define NONUNIFORM_H

#include "utils.h"
#include <cassert>
#include <string>
#include <vector>

/**
 * @brief Mimetic operators and quadrature weights on non-uniform grids
 *
 * The grid is given by its ticks along each axis: the edges of the cells for
 * the divergence, and the cell centers with the two boundaries for the
 * gradient. In 2-D and 3-D it is the tensor product of those of the axes.
 * Each operator is the uniform one of unit step with every row divided by
 * the size that the same operator measures for the ticks. They are MATLAB's
 * divNonUniform, gradNonUniform, robinBCNonUniform, mixedBCNonUniform,
 * weightsQNonUniform and weightsPNonUniform, and their 2D and 3D versions:
 * here the number of vectors of ticks tells them apart.
 *
 * The order k is reached when the edges are the images x(xi) of a uniform
 * grid under a smooth stretching x, and the cell centers the images of the
 * cell centers of that uniform grid. Those are NOT the midpoints of the
 * edges: with the midpoints the operators are of order 2 for every k. For m
 * cells,
 *
 *   vec centers = Utils::interpolFacesToCentersG(k, m) * edges;
 *
 * gives them to order k, the two boundaries included. The fields are laid
 * out as those of Divergence and Gradient, with x running fastest.
 *
 * The slope of the stretching must not be zero at a wall. With cosine
 * clustering, edges = (1 - cos(pi * s)) / 2 for s from 0 to 1, it is: at
 * k = 4 and 8 the size measured at the wall is then negative, and with a
 * Dirichlet condition there a time-dependent solution blows up. Mix in
 * 10 % of the uniform grid,
 *
 *   vec s = linspace(0, 1, m + 1);
 *   vec edges = 0.9 * (1 - cos(datum::pi * s)) / 2 + 0.1 * s;
 *
 * To check any grid with increasing ticks: Gradient(k, m, 1.0) * centers
 * and the inner entries of Divergence(k, m, 1.0) * edges must all be
 * positive, and the first and the last of the former not far smaller than
 * their neighbors.
 *
 * The Laplacian is the product of the two, and its boundary operator comes
 * from robinBC or mixedBC, which take the cell centers as the gradient
 * does. For a*f + b*df/dn on the whole boundary, n being the outward
 * normal,
 *
 *   sp_mat L =
 *       NonUniform::divergence(k, edges) * NonUniform::gradient(k, centers) +
 *       NonUniform::robinBC(k, centers, a, b);
 *
 * RobinBC and MixedBC take the gradient of a uniform grid: on these grids
 * they are right for Dirichlet conditions only (with any step, since those
 * do not depend on it), and with a derivative they impose a wrong one.
 *
 * These are functions that return a sp_mat, and not more constructors of
 * Divergence and Gradient, as the curvilinear operators are: a constructor
 * that took two vectors of ticks could not be told from the curvilinear one,
 * which takes two matrices of nodes, in a call such as
 * Divergence(k, X.t(), Y.t()).
 */
class NonUniform {

public:
  /**
   * @brief 1-D non-uniform mimetic divergence, m+2 by m+1
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Edges of the m cells: m+1 ticks, and at least 2k+2
   * @return sp_mat The operator. It takes a field given at the edges and
   *         returns its derivative at the cell centers; the rows of the two
   *         boundary points are empty, as in Divergence
   */
  static sp_mat divergence(u16 k, const vec &xticks);

  /**
   * @brief 2-D non-uniform mimetic divergence, (m+2)(n+2) by 2mn+m+n
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Edges along x: m+1 ticks, and at least 2k+2
   * @param yticks Edges along y: n+1 ticks, and at least 2k+2
   * @return sp_mat The operator, laid out as Divergence(k, m, n, dx, dy)
   */
  static sp_mat divergence(u16 k, const vec &xticks, const vec &yticks);

  /**
   * @brief 3-D non-uniform mimetic divergence
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Edges along x: m+1 ticks, and at least 2k+2
   * @param yticks Edges along y: n+1 ticks, and at least 2k+2
   * @param zticks Edges along z: o+1 ticks, and at least 2k+2
   * @return sp_mat The operator, laid out as
   *         Divergence(k, m, n, o, dx, dy, dz)
   */
  static sp_mat divergence(u16 k, const vec &xticks, const vec &yticks,
                           const vec &zticks);

  /**
   * @brief 1-D non-uniform mimetic gradient, m+1 by m+2
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Cell centers, WITH the two boundaries: m+2 ticks, and at
   *        least 2k+2
   * @return sp_mat The operator. It takes a field given at those points and
   *         returns its derivative at the edges
   */
  static sp_mat gradient(u16 k, const vec &xticks);

  /**
   * @brief 2-D non-uniform mimetic gradient, 2mn+m+n by (m+2)(n+2)
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Cell centers along x, with the two boundaries: m+2 ticks,
   *        and at least 2k+2
   * @param yticks Cell centers along y, with the two boundaries: n+2 ticks,
   *        and at least 2k+2
   * @return sp_mat The operator, laid out as Gradient(k, m, n, dx, dy)
   */
  static sp_mat gradient(u16 k, const vec &xticks, const vec &yticks);

  /**
   * @brief 3-D non-uniform mimetic gradient
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Cell centers along x, with the two boundaries: m+2 ticks,
   *        and at least 2k+2
   * @param yticks Cell centers along y, with the two boundaries: n+2 ticks,
   *        and at least 2k+2
   * @param zticks Cell centers along z, with the two boundaries: o+2 ticks,
   *        and at least 2k+2
   * @return sp_mat The operator, laid out as Gradient(k, m, n, o, dx, dy, dz)
   */
  static sp_mat gradient(u16 k, const vec &xticks, const vec &yticks,
                         const vec &zticks);

  /**
   * @brief 1-D mimetic Robin BC operator on a non-uniform grid, m+2 by m+2
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Cell centers, WITH the two boundaries, as the gradient
   *        takes them: m+2 ticks, and at least 2k+2
   * @param a Dirichlet coefficient
   * @param b Neumann coefficient
   * @return sp_mat The operator. It takes a field f given at those points
   *         and returns a*f + b*df/dn at the two boundaries, n being the
   *         outward normal; the other rows are empty. Add it to the product
   *         of the divergence and the gradient
   *
   * It is RobinBC(k, m, dx, a, b) on uniform ticks. The ticks may also
   * decrease: the first one is then the right end of the axis, and the
   * condition is the same one.
   */
  static sp_mat robinBC(u16 k, const vec &xticks, Real a, Real b);

  /**
   * @brief 2-D mimetic Robin BC operator on a non-uniform grid
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Cell centers along x, with the two boundaries: m+2 ticks,
   *        and at least 2k+2
   * @param yticks Cell centers along y, with the two boundaries: n+2 ticks,
   *        and at least 2k+2
   * @param a Dirichlet coefficient
   * @param b Neumann coefficient
   * @return sp_mat The operator, laid out as RobinBC(k, m, dx, n, dy, a, b):
   *         the four corners belong to the sides of y
   */
  static sp_mat robinBC(u16 k, const vec &xticks, const vec &yticks, Real a,
                        Real b);

  /**
   * @brief 3-D mimetic Robin BC operator on a non-uniform grid
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Cell centers along x, with the two boundaries: m+2 ticks,
   *        and at least 2k+2
   * @param yticks Cell centers along y, with the two boundaries: n+2 ticks,
   *        and at least 2k+2
   * @param zticks Cell centers along z, with the two boundaries: o+2 ticks,
   *        and at least 2k+2
   * @param a Dirichlet coefficient
   * @param b Neumann coefficient
   * @return sp_mat The operator, laid out as
   *         RobinBC(k, m, dx, n, dy, o, dz, a, b): the edges and the corners
   *         belong to the sides of z first, and to those of y next
   */
  static sp_mat robinBC(u16 k, const vec &xticks, const vec &yticks,
                        const vec &zticks, Real a, Real b);

  /**
   * @brief 1-D mimetic mixed BC operator on a non-uniform grid, m+2 by m+2
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Cell centers, WITH the two boundaries, as the gradient
   *        takes them: m+2 ticks, and at least 2k+2
   * @param left Type of boundary condition at the first tick ('Dirichlet',
   *        'Neumann', 'Robin')
   * @param coeffs_left Coefficients for that boundary condition: a and b
   *        for Robin, one coefficient for the others
   * @param right Type of boundary condition at the last tick ('Dirichlet',
   *        'Neumann', 'Robin')
   * @param coeffs_right Coefficients for that boundary condition
   * @return sp_mat The operator: a*f, b*df/dn or a*f + b*df/dn at each of
   *         the two boundaries, n being the outward normal; the other rows
   *         are empty
   *
   * It is MixedBC(k, m, dx, left, coeffs_left, right, coeffs_right) on
   * uniform ticks, and it throws std::invalid_argument for the types and
   * the coefficients that MixedBC refuses. The ticks may also decrease: the
   * first one, which takes the "left" condition, is then the right end of
   * the axis.
   */
  static sp_mat mixedBC(u16 k, const vec &xticks, const std::string &left,
                        const std::vector<Real> &coeffs_left,
                        const std::string &right,
                        const std::vector<Real> &coeffs_right);

  /**
   * @brief 2-D mimetic mixed BC operator on a non-uniform grid
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Cell centers along x, with the two boundaries: m+2 ticks,
   *        and at least 2k+2
   * @param yticks Cell centers along y, with the two boundaries: n+2 ticks,
   *        and at least 2k+2
   * @param left Type of boundary condition at the first tick of x
   *        ('Dirichlet', 'Neumann', 'Robin')
   * @param coeffs_left Coefficients for that boundary condition
   * @param right Type of boundary condition at the last tick of x
   * @param coeffs_right Coefficients for that boundary condition
   * @param bottom Type of boundary condition at the first tick of y
   * @param coeffs_bottom Coefficients for that boundary condition
   * @param top Type of boundary condition at the last tick of y
   * @param coeffs_top Coefficients for that boundary condition
   * @return sp_mat The operator, laid out as the 2-D MixedBC: the four
   *         corners belong to the sides of y
   */
  static sp_mat
  mixedBC(u16 k, const vec &xticks, const vec &yticks, const std::string &left,
          const std::vector<Real> &coeffs_left, const std::string &right,
          const std::vector<Real> &coeffs_right, const std::string &bottom,
          const std::vector<Real> &coeffs_bottom, const std::string &top,
          const std::vector<Real> &coeffs_top);

  /**
   * @brief 3-D mimetic mixed BC operator on a non-uniform grid
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Cell centers along x, with the two boundaries: m+2 ticks,
   *        and at least 2k+2
   * @param yticks Cell centers along y, with the two boundaries: n+2 ticks,
   *        and at least 2k+2
   * @param zticks Cell centers along z, with the two boundaries: o+2 ticks,
   *        and at least 2k+2
   * @param left Type of boundary condition at the first tick of x
   *        ('Dirichlet', 'Neumann', 'Robin')
   * @param coeffs_left Coefficients for that boundary condition
   * @param right Type of boundary condition at the last tick of x
   * @param coeffs_right Coefficients for that boundary condition
   * @param bottom Type of boundary condition at the first tick of y
   * @param coeffs_bottom Coefficients for that boundary condition
   * @param top Type of boundary condition at the last tick of y
   * @param coeffs_top Coefficients for that boundary condition
   * @param front Type of boundary condition at the first tick of z
   * @param coeffs_front Coefficients for that boundary condition
   * @param back Type of boundary condition at the last tick of z
   * @param coeffs_back Coefficients for that boundary condition
   * @return sp_mat The operator, laid out as the 3-D MixedBC: the edges and
   *         the corners belong to the sides of z first, and to those of y
   *         next
   */
  static sp_mat
  mixedBC(u16 k, const vec &xticks, const vec &yticks, const vec &zticks,
          const std::string &left, const std::vector<Real> &coeffs_left,
          const std::string &right, const std::vector<Real> &coeffs_right,
          const std::string &bottom, const std::vector<Real> &coeffs_bottom,
          const std::string &top, const std::vector<Real> &coeffs_top,
          const std::string &front, const std::vector<Real> &coeffs_front,
          const std::string &back, const std::vector<Real> &coeffs_back);

  /**
   * @brief Weights of the mimetic quadrature Q on a 1-D non-uniform grid
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Edges of the m cells: m+1 ticks, and at least 2k+2
   * @return vec The weights of the m+2 centers: dot(Q, f) is the integral of
   *         a scalar field f given there
   *
   * The weights are those of Divergence::getQ at unit step, times the size
   * of each cell as the non-uniform divergence measures it. So the sum of
   * that divergence telescopes: for any field v given at the edges,
   * dot(Q, divergence(k, xticks) * v) is v(m) - v(0), to roundoff, for
   * increasing ticks. The two boundary points have no weight.
   *
   * The ticks may also decrease: the weights are the same, and they add up
   * to the length of the grid. On rough ticks the divergence may measure a
   * negative size for a cell when k is high. The weight of that cell is then
   * negative too: made positive, the sum above would not telescope.
   *
   * The order k is reached with f given at the images of the cell centers
   * of the uniform grid, as said above: at the midpoints of the edges the
   * quadrature is of order 2 for every k.
   */
  static vec weightsQ(u16 k, const vec &xticks);

  /**
   * @brief Weights of the mimetic quadrature Q on a 2-D non-uniform grid
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Edges along x: m+1 ticks, and at least 2k+2
   * @param yticks Edges along y: n+1 ticks, and at least 2k+2
   * @return vec The weights of the (m+2)(n+2) centers, x running fastest
   *
   * They are the products of those along each axis: for any field v given
   * at the faces, dot(Q, divergence(k, xticks, yticks) * v) is the flux of v
   * through the boundary, to roundoff.
   */
  static vec weightsQ(u16 k, const vec &xticks, const vec &yticks);

  /**
   * @brief Weights of the mimetic quadrature Q on a 3-D non-uniform grid
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Edges along x: m+1 ticks, and at least 2k+2
   * @param yticks Edges along y: n+1 ticks, and at least 2k+2
   * @param zticks Edges along z: o+1 ticks, and at least 2k+2
   * @return vec The weights of the (m+2)(n+2)(o+2) centers, x running
   *         fastest and z slowest
   */
  static vec weightsQ(u16 k, const vec &xticks, const vec &yticks,
                      const vec &zticks);

  /**
   * @brief Weights of the mimetic quadrature P on a 1-D non-uniform grid
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Cell centers, with the two boundaries: m+2 ticks, and at
   *        least 2k+2
   * @return vec The weights of the m+1 edges: dot(P, u) is the integral of a
   *         field u given there, and dot(P, u % v) that of the product of
   *         two
   *
   * The weights are those of Gradient::getP at unit step, times the spacing
   * of the centers as the non-uniform gradient measures it. So the sum of
   * that gradient telescopes: for any field f given at the centers,
   * dot(P, gradient(k, xticks) * f) is f(m+1) - f(0), to roundoff, for
   * increasing ticks.
   *
   * The ticks may also decrease, and an edge where the gradient measures a
   * negative spacing has a negative weight: see weightsQ.
   */
  static vec weightsP(u16 k, const vec &xticks);

  /**
   * @brief Weights of the mimetic quadrature P on a 2-D non-uniform grid
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Cell centers along x, with the two boundaries: m+2 ticks
   * @param yticks Cell centers along y, with the two boundaries: n+2 ticks
   * @param xedges Edges along x: m+1 ticks, and at least 2k+2
   * @param yedges Edges along y: n+1 ticks, and at least 2k+2
   * @return vec The weights of the 2mn+m+n faces, laid out as the fields
   *         that the gradient returns: dot(P, u % v) is the integral of the
   *         dot product of two vector fields u and v given there
   *
   * A face is an edge along the axis it is normal to and a cell center along
   * the other one, so its weight is the product of that of P along the
   * first, which takes the cell centers, and that of Q along the second,
   * which takes the edges. Both sets of ticks are needed for that reason:
   * those that the gradient takes, and those that the divergence takes.
   */
  static vec weightsP(u16 k, const vec &xticks, const vec &yticks,
                      const vec &xedges, const vec &yedges);

  /**
   * @brief Weights of the mimetic quadrature P on a 3-D non-uniform grid
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param xticks Cell centers along x, with the two boundaries: m+2 ticks
   * @param yticks Cell centers along y, with the two boundaries: n+2 ticks
   * @param zticks Cell centers along z, with the two boundaries: o+2 ticks
   * @param xedges Edges along x: m+1 ticks, and at least 2k+2
   * @param yedges Edges along y: n+1 ticks, and at least 2k+2
   * @param zedges Edges along z: o+1 ticks, and at least 2k+2
   * @return vec The weights of the 3mno+mn+mo+no faces, laid out as the
   *         fields that the gradient returns
   *
   * See the 2-D ones: a face is an edge along the axis it is normal to and a
   * cell center along the other two.
   */
  static vec weightsP(u16 k, const vec &xticks, const vec &yticks,
                      const vec &zticks, const vec &xedges, const vec &yedges,
                      const vec &zedges);
};

#endif // NONUNIFORM_H
