/**
 * @file divergence.h
 * @author Johnny Corbino (johnnycorbino@gmail.com)
 * @brief Header file for the Divergence operator
 * @version 3.0
 * @date 2024-05-25
 *
 * @copyright Copyright (c) 2024
 *
 */

#ifndef DIVERGENCE_H
#define DIVERGENCE_H

#include "utils.h"
#include <cassert>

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
   * @brief Q Vector for the weighted inner product
   *
   * Set by the 1-D constructor only, and not for the grid the operator was
   * built on: these are the weights of the cells of the smallest grid, 2k+1
   * cells of unit spacing, stored to about six digits (all ones for the
   * periodic operator). The 2-D, 3-D and curvilinear constructors leave it
   * empty. MATLAB's weightsQ(k, m, dx) gives the weights for any m.
   *
   * @return vec Weights depend on the order of accuracy
   */
  vec getQ();

private:
  vec Q;
};

#endif // DIVERGENCE_H
