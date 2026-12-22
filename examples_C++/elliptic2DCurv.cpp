/**
 * This example uses MOLE to solve the 2D Poisson equation with Dirichlet
 * boundary conditions on a wavy grid, using the curvilinear mimetic
 * Laplacian. It is the equivalent to examples_MATLAB/elliptic2DCurv.m
 */

#include "mole.h"
#include <iostream>

int main() {
  int k = 4;  // Operators' order of accuracy
  int m = 40; // Number of cells along the xi-axis (at least 2k+1)
  int n = 40; // Number of cells along the eta-axis (at least 2k+1)
  const Real pi = datum::pi;

  // Wavy grid on the unit square: the nodes, one more than cells per axis.
  // X(i, j) is the node i along xi and j along eta.
  mat X(m + 1, n + 1), Y(m + 1, n + 1);
  for (int j = 0; j <= n; ++j) {
    for (int i = 0; i <= m; ++i) {
      Real s = (Real)i / m, t = (Real)j / n;
      Real w = 0.06 * sin(2 * pi * s) * sin(2 * pi * t);
      X(i, j) = s + w;
      Y(i, j) = t + w;
    }
  }

  // Centers of the staggered grid: where the solution lives
  mat Xc, Yc;
  Curvilinear::grid(k, X, Y, Xc, Yc);

  // Exact solution and its Laplacian
  mat exact = sin(pi * Xc) % sin(pi * Yc);
  mat rhs = -2 * pi * pi * exact;

  // Curvilinear mimetic Laplacian with Dirichlet boundary conditions
  sp_mat L = Laplacian(k, X, Y);
  sp_mat BC = RobinBC(k, X, Y, 1, 0);
  sp_mat A = L + BC;

  // Right-hand side: the solution on the boundary
  rhs.row(0) = exact.row(0);
  rhs.row(m + 1) = exact.row(m + 1);
  rhs.col(0) = exact.col(0);
  rhs.col(n + 1) = exact.col(n + 1);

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
