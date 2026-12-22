/**
 * This example uses MOLE to solve the 2D Poisson equation with Robin
 * boundary conditions on a quarter of an annulus, using the curvilinear
 * mimetic Laplacian and the curvilinear mimetic boundary operator. It is the
 * equivalent to examples_MATLAB/elliptic2DCurvRobin.m
 */

#include "mole.h"
#include <iostream>

int main() {
  int k = 4;  // Operators' order of accuracy
  int m = 40; // Number of cells along the xi-axis, the radius (at least 2k+1)
  int n = 40; // Number of cells along the eta-axis, the angle (at least 2k+1)
  Real a = 1; // Dirichlet coefficient
  Real b = 1; // Neumann coefficient
  const Real pi = datum::pi;

  // Quarter of an annulus: the nodes, one more than cells per axis
  mat X(m + 1, n + 1), Y(m + 1, n + 1);
  for (int j = 0; j <= n; ++j) {
    for (int i = 0; i <= m; ++i) {
      Real r = 1 + (Real)i / m, t = 0.5 * pi * j / n;
      X(i, j) = r * cos(t);
      Y(i, j) = r * sin(t);
    }
  }

  // Centers of the staggered grid: where the solution lives
  mat Xc, Yc;
  Curvilinear::grid(k, X, Y, Xc, Yc);

  // Exact solution, its gradient and its Laplacian
  mat exact = sin(pi * Xc) % sin(pi * Yc);
  mat Fx = pi * cos(pi * Xc) % sin(pi * Yc);
  mat Fy = pi * sin(pi * Xc) % cos(pi * Yc);
  mat rhs = -2 * pi * pi * exact;

  // Curvilinear mimetic Laplacian with the boundary condition
  // a*u + b*du/dn = g, n being the outward normal of the boundary
  sp_mat L = Laplacian(k, X, Y);
  sp_mat BC = RobinBC(k, X, Y, a, b);
  sp_mat A = L + BC;

  // Right-hand side: g on the boundary. The outward normal is radial on the
  // two arcs, and across the two straight sides; the corners go with the
  // straight sides.
  for (int j = 0; j <= n + 1; ++j) {
    for (int i = 0; i <= m + 1; ++i) {
      Real nx, ny;
      if (j == 0) { // Side along the x-axis
        nx = 0;
        ny = -1;
      } else if (j == n + 1) { // Side along the y-axis
        nx = -1;
        ny = 0;
      } else if (i == 0 || i == m + 1) { // Inner and outer arcs
        Real r = hypot(Xc(i, j), Yc(i, j));
        Real sign = (i == 0 ? -1 : 1);
        nx = sign * Xc(i, j) / r;
        ny = sign * Yc(i, j) / r;
      } else {
        continue;
      }
      rhs(i, j) = a * exact(i, j) + b * (nx * Fx(i, j) + ny * Fy(i, j));
    }
  }

  // Solve the system of linear equations
#ifdef EIGEN
  // Use Eigen only if SuperLU (faster) is not available
  vec sol = Utils::spsolve_eigen(A, vectorise(rhs));
#else
  vec sol = spsolve(A, vectorise(rhs)); // Will use SuperLU
#endif

  cout << "Maximum error: " << abs(sol - vectorise(exact)).max() << endl;

  return 0;
}
