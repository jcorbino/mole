/**
 * @file gradient.h
 * @author Johnny Corbino (johnnycorbino@gmail.com)
 * @brief Header file for the Gradient operator
 * @version 3.0
 * @date 2024-05-25
 *
 * @copyright Copyright (c) 2024
 *
 */

#ifndef GRADIENT_H
#define GRADIENT_H

#include "utils.h"
#include <cassert>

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
   * @brief P Vector for the weighted inner product
   *
   * Set by the 1-D constructor only, and not for the grid the operator was
   * built on: these are the weights of the faces of the smallest grid, 2k
   * cells of unit spacing, stored to about six digits (all ones for the
   * periodic operator). The 2-D, 3-D and curvilinear constructors leave it
   * empty. MATLAB's weightsP(k, m, dx) gives the weights for any m.
   *
   * @return vec Weights depend on the order of accuracy
   */
  vec getP();

private:
  vec P;
};

#endif // GRADIENT_H
