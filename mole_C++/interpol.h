/**
 * @file interpol.h
 * @author Johnny Corbino (johnnycorbino@gmail.com)
 * @brief Header file for the Interpolation operator
 * @version 3.2
 * @date 2024-05-25
 *
 * @copyright Copyright (c) 2024
 *
 */

#ifndef INTERPOL_H
#define INTERPOL_H

#include "utils.h"
#include <cassert>
#include <type_traits>

/**
 * @brief Interpolation operator
 *
 */
class Interpol : public sp_mat {

public:
  using sp_mat::operator=;

  /**
   * @brief 1-D Constructor
   *
   * @param m Number of cells
   * @param c Interpolation coefficient
   * @param periodic Pass true to build the PERIODIC interpolator, in which the
   *        two boundary nodes -- the same physical point -- both carry the
   *        wrapped average of the last and first cells. Columns 0 and m+1 are
   *        then left empty, since a periodic problem carries no independent
   *        boundary unknowns. Defaults to false, giving the standard
   *        interpolator, which copies the boundary values verbatim.
   *
   *        Use together with Divergence(k, m, dx, true). The default
   *        interpolator reads the two boundary unknowns instead of wrapping,
   *        which leaves eigenvalues of D*I off the imaginary axis;
   *        non-dissipative time integrators such as leapfrog are then weakly
   *        unstable no matter how small the time step is.
   */
  Interpol(u32 m, Real c, bool periodic = false);

  /**
   * @brief 2-D Constructor
   *
   * @param m Number of cells along x-axis
   * @param n Number of cells along y-axis
   * @param c1 Interpolation coefficient along x-axis
   * @param c2 Interpolation coefficient along y-axis
   * @param periodic Pass true to build the PERIODIC interpolator, in which the
   *        boundary faces of each axis take the wrapped average of the last
   *        and the first cell instead of copying the boundary entries of the
   *        scalar field, which a periodic problem does not carry. Defaults to
   *        false. Use together with Divergence(k, m, n, dx, dy, true).
   */
  Interpol(u32 m, u32 n, Real c1, Real c2, bool periodic = false);

  /**
   * @brief 3-D Constructor
   *
   * @param m Number of cells along x-axis
   * @param n Number of cells along y-axis
   * @param o Number of cells along z-axis
   * @param c1 Interpolation coefficient along x-axis
   * @param c2 Interpolation coefficient along y-axis
   * @param c3 Interpolation coefficient along z-axis
   * @param periodic Pass true to build the PERIODIC interpolator; see the 2-D
   *        constructor. Defaults to false.
   */
  Interpol(u32 m, u32 n, u32 o, Real c1, Real c2, Real c3,
           bool periodic = false);

  /**
   * @brief 1-D Constructor for the second type, from the faces to the centers
   *
   * The counterpart of MATLAB's interpolD: m+2 by m+1, where the first type
   * above is m+1 by m+2.
   *
   * @param type Only selects this constructor: its value is not read, so
   *        false gives the second type as well
   * @param m Number of cells
   * @param c Interpolation coefficient
   */
  Interpol(bool type, u32 m, Real c);

  /**
   * @brief 2-D Constructor for the second type, from the faces to the centers
   *
   * The counterpart of MATLAB's interpolD2D.
   *
   * @param type Only selects this constructor: its value is not read
   * @param m Number of cells along x-axis
   * @param n Number of cells along y-axis
   * @param c1 Interpolation coefficient along x-axis
   * @param c2 Interpolation coefficient along y-axis
   */
  Interpol(bool type, u32 m, u32 n, Real c1, Real c2);

  /**
   * @brief 3-D Constructor for the second type, from the faces to the centers
   *
   * The counterpart of MATLAB's interpolD3D.
   *
   * @param type Only selects this constructor: its value is not read
   * @param m Number of cells along x-axis
   * @param n Number of cells along y-axis
   * @param o Number of cells along z-axis
   * @param c1 Interpolation coefficient along x-axis
   * @param c2 Interpolation coefficient along y-axis
   * @param c3 Interpolation coefficient along z-axis
   */
  Interpol(bool type, u32 m, u32 n, u32 o, Real c1, Real c2, Real c3);

  /**
   * @brief Not available: a string as the last argument
   *
   * It would be taken for the periodic flag without a word, and a string is
   * true: Interpol(m, 0.5, "none") would be the periodic interpolator.
   */
  template <typename T,
            typename = typename std::enable_if<std::is_pointer<T>::value>::type>
  Interpol(u32 m, Real c, T periodic) = delete;

  /**
   * @brief Not available: a string as the last argument
   *
   * See the 1-D one.
   */
  template <typename T,
            typename = typename std::enable_if<std::is_pointer<T>::value>::type>
  Interpol(u32 m, u32 n, Real c1, Real c2, T periodic) = delete;

  /**
   * @brief Not available: a string as the last argument
   *
   * See the 1-D one.
   */
  template <typename T,
            typename = typename std::enable_if<std::is_pointer<T>::value>::type>
  Interpol(u32 m, u32 n, u32 o, Real c1, Real c2, Real c3, T periodic) = delete;
};

#endif // INTERPOL_H
