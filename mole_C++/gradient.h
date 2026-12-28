/**
 * @file gradient.h
 * @author Johnny Corbino (johnnycorbino@gmail.com)
 * @brief Header file for the Gradient operator
 * @version 3.1
 * @date 2024-05-25
 *
 * @copyright Copyright (c) 2024
 *
 */

#ifndef GRADIENT_H
#define GRADIENT_H

#include "utils.h"
#include <cassert>
#include <type_traits>
#include <vector>

/**
 * @brief Mimetic Gradient operator
 *
 */
class Gradient : public sp_mat {

public:
  using sp_mat::operator=;

  /**
   * @brief 1-D Constructor
   *
   * @param k Order of accuracy
   * @param m Number of cells
   * @param dx Spacing between cells
   * @param periodic Pass true to build the PERIODIC operator, in which every
   *        face row uses the interior (staggered) stencil wrapped around the
   *        domain, replacing the one-sided boundary closures. Defaults to
   *        false, giving the standard operator. In the periodic operator the
   *        first and last face rows come out identical -- west and east are
   *        the same physical point -- and columns 0 and m+1 are left empty,
   *        since a periodic problem carries no independent boundary unknowns.
   */
  Gradient(u16 k, u32 m, Real dx, bool periodic = false);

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
   *        of using one-sided boundary closures. G then ignores the boundary
   *        entries of the scalar field -- those columns come out empty --
   *        since a periodic problem carries no independent boundary unknowns.
   *        Defaults to false. Pair it with Divergence(k, m, n, dx, dy, true).
   */
  Gradient(u16 k, u32 m, u32 n, Real dx, Real dy, bool periodic = false);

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
   * @param periodic Pass true to build the PERIODIC operator; see the 2-D
   *        constructor. Defaults to false.
   */
  Gradient(u16 k, u32 m, u32 n, u32 o, Real dx, Real dy, Real dz,
           bool periodic = false);

  /**
   * @brief Not available: a string or a floating-point number as the last
   * argument
   *
   * It would be taken for the periodic flag without a word, and anything but
   * zero is true: Gradient(k, m, dx, "none") would be the periodic
   * operator, and so would Gradient(k, m, n, dx), a 2-D call with dy left
   * out, with n as its step.
   */
  template <typename T, typename = typename std::enable_if<
                            std::is_floating_point<T>::value ||
                            std::is_pointer<T>::value>::type>
  Gradient(u16 k, u32 m, Real dx, T periodic) = delete;

  /**
   * @brief Not available: a string or a floating-point number as the last
   * argument
   *
   * See the 1-D one: Gradient(k, m, n, o, dx, dy), a 3-D call with dz left
   * out, would be a periodic 2-D operator.
   */
  template <typename T, typename = typename std::enable_if<
                            std::is_floating_point<T>::value ||
                            std::is_pointer<T>::value>::type>
  Gradient(u16 k, u32 m, u32 n, Real dx, Real dy, T periodic) = delete;

  /**
   * @brief Not available: a string or a floating-point number as the last
   * argument
   *
   * See the 1-D one.
   */
  template <typename T, typename = typename std::enable_if<
                            std::is_floating_point<T>::value ||
                            std::is_pointer<T>::value>::type>
  Gradient(u16 k, u32 m, u32 n, u32 o, Real dx, Real dy, Real dz,
           T periodic) = delete;

  /**
   * @brief 2-D Curvilinear Constructor
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param X x-coordinates of the nodes, (m+1) by (n+1): X(i, j) is the node
   *        i along xi and j along eta
   * @param Y y-coordinates of the nodes
   *
   * G takes a scalar field given at the (m+2)(n+2) centers and returns its
   * x-derivative at the (m+1)n u-faces, followed by its y-derivative at the
   * m(n+1) v-faces. Curvilinear::grid gives the coordinates of all those
   * points; the field should be sampled there. The grid needs at least 2k+1
   * cells along each axis. G is of order k, reduces to the Cartesian
   * Gradient on a Cartesian grid, and never reads the four corner values.
   */
  Gradient(u16 k, const mat &X, const mat &Y);

  /**
   * @brief 3-D Curvilinear Constructor
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param X x-coordinates of the nodes, (m+1) by (n+1) by (o+1)
   * @param Y y-coordinates of the nodes
   * @param Z z-coordinates of the nodes
   *
   * G returns the x-derivative at the u-faces, followed by the y-derivative
   * at the v-faces and the z-derivative at the w-faces. See the 2-D
   * curvilinear constructor.
   */
  Gradient(u16 k, const cube &X, const cube &Y, const cube &Z);

  /**
   * @brief Weights of the mimetic quadrature P, for the grid the operator was
   *        built on
   *
   * dot(P, u % v) is the integral of the dot product of two vector fields u
   * and v given at the faces, laid out as the fields that the operator
   * returns: m+1 entries in 1-D; the x-component at the (m+1)n faces normal
   * to x followed by the y-component at the m(n+1) faces normal to y in 2-D;
   * three such blocks in 3-D. x runs fastest in all of them.
   *
   * The weights are the ones that make the sum of the gradient telescope: in
   * 1-D, for any field f given at the centers, dot(P, G*f) is
   * f(m+1) - f(0), to roundoff. The quadrature is exact for the polynomials
   * of degree k-1 in each variable, and its error is of order k. Away from
   * the boundary the weights are the size of the cell; all of them are
   * positive in 1-D.
   *
   * In 2-D and 3-D a face is a node along the axis it is normal to and a cell
   * center along the others, and its weight is the product of that of P
   * along the first and those of Divergence::getQ along the rest. Those need
   * 2k+1 cells along every axis, one more than the gradient does: this is
   * asserted, and with the assertions off the weights of a smaller grid are
   * empty. At k = 8 one of them near each end of an axis is negative, and
   * with it the weights of some of the faces: in 2-D and 3-D P integrates,
   * but it is not a norm for k = 8.
   *
   * With the periodic operator every face has the weight dx, but the first
   * and the last along an axis, which are the same point and have dx/2 each.
   *
   * They are MATLAB's weightsP, weightsP2D and weightsP3D, and are computed
   * when asked for: the operator stores none. With the curvilinear
   * constructors they are empty.
   *
   * @return vec Weights of the faces
   */
  vec getP() const;

private:
  // Weights of the m+1 faces of a one-dimensional grid
  static vec weights(u16 k, u32 m, Real dx, bool periodic);

  // The grid the operator was built on, for getP: order, whether it is
  // periodic, and the number of cells and the step along each axis (none on
  // a curvilinear grid)
  u16 order = 0;
  bool wraps = false;
  std::vector<u32> cells;
  std::vector<Real> steps;
};

#endif // GRADIENT_H
