/**
 * @file robinbc.h
 * @author Johnny Corbino (johnnycorbino@gmail.com)
 * @brief Header file for the Boundary operator
 * @version 3.2
 * @date 2024-05-25
 *
 * @copyright Copyright (c) 2024
 *
 */

#ifndef ROBINBC_H
#define ROBINBC_H

#include "gradient.h"

/**
 * @brief Mimetic Robin BC operator
 *
 * On a non-uniform grid, a condition with a derivative (b != 0) needs
 * NonUniform::robinBC: the first three constructors take the gradient of a
 * uniform grid.
 */
class RobinBC : public sp_mat {

public:
  using sp_mat::operator=;

  /**
   * @brief 1-D Constructor
   *
   * @param k Order of accuracy
   * @param m Number of cells
   * @param dx Spacing between cells
   * @param a Dirichlet coefficient
   * @param b Neumann coefficient
   */
  RobinBC(u16 k, u32 m, Real dx, Real a, Real b);

  /**
   * @brief 2-D Constructor
   *
   * @param k Order of accuracy
   * @param m Number of cells along x-axis
   * @param dx Spacing between cells along x-axis
   * @param n Number of cells along y-axis
   * @param dy Spacing between cells along y-axis
   * @param a Dirichlet coefficient
   * @param b Neumann coefficient
   */
  RobinBC(u16 k, u32 m, Real dx, u32 n, Real dy, Real a, Real b);

  /**
   * @brief 3-D Constructor
   *
   * @param k Order of accuracy
   * @param m Number of cells along x-axis
   * @param dx Spacing between cells along x-axis
   * @param n Number of cells along y-axis
   * @param dy Spacing between cells along y-axis
   * @param o Number of cells along z-axis
   * @param dz Spacing between cells along z-axis
   * @param a Dirichlet coefficient
   * @param b Neumann coefficient
   */
  RobinBC(u16 k, u32 m, Real dx, u32 n, Real dy, u32 o, Real dz, Real a,
          Real b);

  /**
   * @brief 2-D Curvilinear Constructor
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param X x-coordinates of the nodes, (m+1) by (n+1): X(i, j) is the node
   *        i along xi and j along eta
   * @param Y y-coordinates of the nodes
   * @param a Dirichlet coefficient
   * @param b Neumann coefficient
   *
   * Imposes a*f + b*df/dn at the boundary points of the (m+2)(n+2) centers
   * (see Curvilinear::grid), n being the outward normal of the boundary
   * itself, whichever way it is turned. As in the Cartesian operator, the
   * four corners belong to the eta-boundaries. It is exact for linear fields
   * on any grid, and on a Cartesian grid it reduces to
   * RobinBC(k, m, dx, n, dy, a, b). Add it to the curvilinear Laplacian.
   *
   * At the center of a boundary face the normal derivative is the flux of
   * the gradient across that face, the very one the curvilinear Laplacian
   * takes there, over the length of the face. At the corners it is the chain
   * rule on the one-sided derivatives across the eta-boundary and along it.
   * The one along it is an extrapolation, and on uneven nodes the tangent it
   * gives can come out reversed: the normal takes its sense from the edge of
   * the grid that ends at the corner.
   */
  RobinBC(u16 k, const mat &X, const mat &Y, Real a, Real b);

  /**
   * @brief 3-D Curvilinear Constructor
   *
   * @param k Order of accuracy (2, 4, 6 or 8)
   * @param X x-coordinates of the nodes, (m+1) by (n+1) by (o+1)
   * @param Y y-coordinates of the nodes
   * @param Z z-coordinates of the nodes
   * @param a Dirichlet coefficient
   * @param b Neumann coefficient
   *
   * See the 2-D curvilinear constructor. The edges and the corners belong
   * to the zeta-boundaries first and to the eta-boundaries next, and their
   * normal takes its sense from the face of the grid next to the point.
   */
  RobinBC(u16 k, const cube &X, const cube &Y, const cube &Z, Real a, Real b);
};

#endif // ROBINBC_H
