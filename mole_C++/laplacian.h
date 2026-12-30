/**
 * @file laplacian.h
 * @author Johnny Corbino (johnnycorbino@gmail.com)
 * @brief Header file for the Laplacian operator
 * @version 3.3
 * @date 2024-05-25
 *
 * @copyright Copyright (c) 2024
 *
 */

#ifndef LAPLACIAN_H
#define LAPLACIAN_H

#include "divergence.h"
#include "gradient.h"
#include <type_traits>

/**
 * @brief Mimetic Laplacian operator
 *
 */
class Laplacian : public sp_mat {

public:
  using sp_mat::operator=;

  /**
   * @brief 1-D Constructor
   *
   * @param k Order of accuracy
   * @param m Number of cells
   * @param dx Spacing between cells
   * @param periodic Pass true to build the PERIODIC Laplacian, forwarded to
   *        Divergence and Gradient: the interior staggered stencils wrap around
   *        the domain instead of using one-sided boundary closures. The default
   *        operator's boundary rows are placeholders meant to be overwritten by
   *        a BC operator such as RobinBC; a periodic problem has no such
   *        operator, so every row of the periodic Laplacian is a real
   *        Laplacian. Defaults to false.
   */
  Laplacian(u16 k, u32 m, Real dx, bool periodic = false);

  /**
   * @brief 2-D Constructor
   *
   * @param k Order of accuracy
   * @param m Number of cells along x-axis
   * @param n Number of cells along y-axis
   * @param dx Spacing between cells along x-axis
   * @param dy Spacing between cells along y-axis
   * @param periodic Pass true to build the PERIODIC Laplacian; see the 1-D
   *        constructor. Defaults to false.
   */
  Laplacian(u16 k, u32 m, u32 n, Real dx, Real dy, bool periodic = false);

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
   * @param periodic Pass true to build the PERIODIC Laplacian; see the 1-D
   *        constructor. Defaults to false.
   */
  Laplacian(u16 k, u32 m, u32 n, u32 o, Real dx, Real dy, Real dz,
            bool periodic = false);

  /**
   * @brief Not available: a string or a floating-point number as the last
   * argument
   *
   * It would be taken for the periodic flag without a word, and anything but
   * zero is true: Laplacian(k, m, dx, "none") would be the periodic
   * operator, and so would Laplacian(k, m, n, dx), a 2-D call with dy left
   * out, with n as its step.
   */
  template <typename T, typename = typename std::enable_if<
                            std::is_floating_point<T>::value ||
                            std::is_pointer<T>::value>::type>
  Laplacian(u16 k, u32 m, Real dx, T periodic) = delete;

  /**
   * @brief Not available: a string or a floating-point number as the last
   * argument
   *
   * See the 1-D one: Laplacian(k, m, n, o, dx, dy), a 3-D call with dz left
   * out, would be a periodic 2-D operator.
   */
  template <typename T, typename = typename std::enable_if<
                            std::is_floating_point<T>::value ||
                            std::is_pointer<T>::value>::type>
  Laplacian(u16 k, u32 m, u32 n, Real dx, Real dy, T periodic) = delete;

  /**
   * @brief Not available: a string or a floating-point number as the last
   * argument
   *
   * See the 1-D one.
   */
  template <typename T, typename = typename std::enable_if<
                            std::is_floating_point<T>::value ||
                            std::is_pointer<T>::value>::type>
  Laplacian(u16 k, u32 m, u32 n, u32 o, Real dx, Real dy, Real dz,
            T periodic) = delete;

  /**
   * @brief 2-D Curvilinear Constructor
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param X x-coordinates of the nodes, (m+1) by (n+1): X(i, j) is the node
   *        i along xi and j along eta
   * @param Y y-coordinates of the nodes
   *
   * L takes a scalar field given at the (m+2)(n+2) centers (see
   * Curvilinear::grid) and returns its Laplacian at the cell centers; the
   * rows of the boundary points are left empty, for a boundary operator such
   * as RobinBC to fill. It is the divergence of the gradient in flux form:
   * each face carries the flux across itself. Use it rather than the product
   * of the curvilinear Divergence and Gradient, which exchange Cartesian
   * components and are nearly singular where the grid is turned by 90
   * degrees. L vanishes on linear fields on any grid and reduces to the
   * Cartesian Laplacian on a Cartesian grid.
   *
   * As with the non-uniform operators, the slope of the stretching of the
   * grid must not be zero at a wall, as it is with cosine clustering: see
   * NonUniform. The centers to check are those that Curvilinear::grid gives.
   */
  Laplacian(u16 k, const mat &X, const mat &Y);

  /**
   * @brief 3-D Curvilinear Constructor
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param X x-coordinates of the nodes, (m+1) by (n+1) by (o+1)
   * @param Y y-coordinates of the nodes
   * @param Z z-coordinates of the nodes
   *
   * See the 2-D curvilinear constructor.
   */
  Laplacian(u16 k, const cube &X, const cube &Y, const cube &Z);
};

#endif // LAPLACIAN_H
