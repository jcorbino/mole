/**
 * @file divergence.h
 * @author Johnny Corbino (johnnycorbino@gmail.com)
 * @brief Header file for the Divergence operator
 * @version 3.1
 * @date 2024-05-25
 *
 * @copyright Copyright (c) 2024
 *
 */

#ifndef DIVERGENCE_H
#define DIVERGENCE_H

#include "utils.h"
#include <cassert>
#include <type_traits>
#include <vector>

/**
 * @brief Mimetic Divergence operator
 *
 */
class Divergence : public sp_mat {

public:
  using sp_mat::operator=;

  /**
   * @brief 1-D Constructor
   *
   * @param k Order of accuracy
   * @param m Number of cells
   * @param dx Spacing between cells
   * @param periodic Pass true to build the PERIODIC operator, in which every
   *        cell row uses the interior (staggered) stencil wrapped around the
   *        domain, and the two boundary node rows use the order-k nodal
   *        centered difference wrapped around the seam. Defaults to false,
   *        giving the standard operator with one-sided boundary closures.
   *        Pair it with Interpol(m, c, true).
   */
  Divergence(u16 k, u32 m, Real dx, bool periodic = false);

  /**
   * @brief 2-D Constructor
   *
   * @param k Order of accuracy
   * @param m Number of cells along x-axis
   * @param n Number of cells along y-axis
   * @param dx Spacing between cells along x-axis
   * @param dy Spacing between cells along y-axis
   * @param periodic Pass true to build the PERIODIC operator, wrapping the
   *        interior staggered stencil around the domain on every axis instead
   *        of using one-sided boundary closures. The two boundary nodes of an
   *        axis are the same physical point, so the transverse component
   *        reaching them is taken as the order-k staggered midpoint
   *        interpolation of the cells straddling the seam rather than being
   *        left at zero -- that makes every row an actual divergence, boundary
   *        rows and corners included, which a periodic problem needs since no
   *        BC operator follows to overwrite them. Defaults to false.
   *        Pair it with Gradient(k, m, n, dx, dy, true) and
   *        Interpol(m, n, c1, c2, true).
   */
  Divergence(u16 k, u32 m, u32 n, Real dx, Real dy, bool periodic = false);

  /**
   * @brief 3-D Constructor
   *
   * @param k Order of accuracy
   * @param m Number of cells along x-axis
   * @param n Number of cells along y-axis
   * @param o Number of cells along z-axis
   * @param dx Spacing between cells along x-axis
   * @param dy Spacing between cells along y-axis
   * @param dz Spacing between cells along z-axis
   * @param periodic Pass true to build the PERIODIC operator. See the 2-D
   *        constructor for what it does; the 3-D case is the same argument
   *        applied to all three axes. Defaults to false.
   */
  Divergence(u16 k, u32 m, u32 n, u32 o, Real dx, Real dy, Real dz,
             bool periodic = false);

  /**
   * @brief Not available: a string or a floating-point number as the last
   * argument
   *
   * It would be taken for the periodic flag without a word, and anything but
   * zero is true: Divergence(k, m, dx, "none") would be the periodic
   * operator, and so would Divergence(k, m, n, dx), a 2-D call with dy left
   * out, with n as its step.
   */
  template <typename T, typename = typename std::enable_if<
                            std::is_floating_point<T>::value ||
                            std::is_pointer<T>::value>::type>
  Divergence(u16 k, u32 m, Real dx, T periodic) = delete;

  /**
   * @brief Not available: a string or a floating-point number as the last
   * argument
   *
   * See the 1-D one: Divergence(k, m, n, o, dx, dy), a 3-D call with dz left
   * out, would be a periodic 2-D operator.
   */
  template <typename T, typename = typename std::enable_if<
                            std::is_floating_point<T>::value ||
                            std::is_pointer<T>::value>::type>
  Divergence(u16 k, u32 m, u32 n, Real dx, Real dy, T periodic) = delete;

  /**
   * @brief Not available: a string or a floating-point number as the last
   * argument
   *
   * See the 1-D one.
   */
  template <typename T, typename = typename std::enable_if<
                            std::is_floating_point<T>::value ||
                            std::is_pointer<T>::value>::type>
  Divergence(u16 k, u32 m, u32 n, u32 o, Real dx, Real dy, Real dz,
             T periodic) = delete;

  /**
   * @brief 2-D Curvilinear Constructor
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param X x-coordinates of the nodes, (m+1) by (n+1): X(i, j) is the node
   *        i along xi and j along eta
   * @param Y y-coordinates of the nodes
   *
   * D takes the x-component of a vector field at the (m+1)n u-faces,
   * followed by its y-component at the m(n+1) v-faces, and returns their
   * divergence at the (m+2)(n+2) centers. Curvilinear::grid gives the
   * coordinates of all those points; the fields should be sampled there. As
   * with the Cartesian operator, the rows of the boundary points are left
   * empty. The grid needs at least 2k+1 cells along each axis. D is of order
   * k and reduces to the Cartesian Divergence on a Cartesian grid.
   */
  Divergence(u16 k, const mat &X, const mat &Y);

  /**
   * @brief 3-D Curvilinear Constructor
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param X x-coordinates of the nodes, (m+1) by (n+1) by (o+1)
   * @param Y y-coordinates of the nodes
   * @param Z z-coordinates of the nodes
   *
   * D takes the x-, y- and z-components at the u-, v- and w-faces. See the
   * 2-D curvilinear constructor.
   */
  Divergence(u16 k, const cube &X, const cube &Y, const cube &Z);

  /**
   * @brief Weights of the mimetic quadrature Q, for the grid the operator was
   *        built on
   *
   * dot(Q, f) is the integral of a scalar field f given at the centers, laid
   * out as the fields that the operator returns: m+2 entries in 1-D,
   * (m+2)(n+2) in 2-D and (m+2)(n+2)(o+2) in 3-D, with x running fastest. The
   * boundary points hold no cell, and their weight is zero.
   *
   * The weights of the cells are the ones that make the sum of the divergence
   * telescope: for any field v given at the faces, dot(Q, D*v) is the flux of
   * v through the boundary, to roundoff. The quadrature is exact for the
   * polynomials of degree k-1 in each variable, and its error is of order k.
   * In 2-D and 3-D the weights are the products of those along each axis.
   *
   * Away from the boundary the weights are the size of the cell. At k = 8
   * one of them near each end of an axis is negative (-1.05 times that), so
   * Q integrates, but it is not a norm for k = 8. With the periodic operator
   * every cell has the weight dx.
   *
   * They are MATLAB's weightsQ, weightsQ2D and weightsQ3D, and are computed
   * when asked for: the operator stores none. With the curvilinear
   * constructors they are empty: see Curvilinear::weightsQ.
   *
   * @return vec Weights of the centers
   */
  vec getQ() const;

private:
  friend class Gradient; // The weights of its faces need those of the cells

  // Weights of the m+2 centers of a one-dimensional grid
  static vec weights(u16 k, u32 m, Real dx, bool periodic);

  // The grid the operator was built on, for getQ: order, whether it is
  // periodic, and the number of cells and the step along each axis (none on
  // a curvilinear grid)
  u16 order = 0;
  bool wraps = false;
  std::vector<u32> cells;
  std::vector<Real> steps;
};

#endif // DIVERGENCE_H
