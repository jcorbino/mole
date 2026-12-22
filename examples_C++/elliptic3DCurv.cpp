/**
 * This example uses MOLE to solve the 3D Poisson equation with Dirichlet
 * boundary conditions on a wavy grid, using the curvilinear mimetic
 * Laplacian. It is the equivalent to examples_MATLAB/elliptic3DCurv.m
 */

#include "mole.h"
#include <iostream>

int main() {
  int k = 2;  // Operators' order of accuracy
  int m = 16; // Number of cells along the xi-axis (at least 2k+1)
  int n = 16; // Number of cells along the eta-axis (at least 2k+1)
  int o = 16; // Number of cells along the zeta-axis (at least 2k+1)
  const Real pi = datum::pi;

  // Wavy grid on the unit cube: the nodes, one more than cells per axis.
  // X(i, j, l) is the node i along xi, j along eta and l along zeta.
  cube X(m + 1, n + 1, o + 1), Y(m + 1, n + 1, o + 1), Z(m + 1, n + 1, o + 1);
  for (int l = 0; l <= o; ++l) {
    for (int j = 0; j <= n; ++j) {
      for (int i = 0; i <= m; ++i) {
        Real s = (Real)i / m, t = (Real)j / n, v = (Real)l / o;
        Real w = 0.05 * sin(2 * pi * s) * sin(2 * pi * t) * sin(2 * pi * v);
        X(i, j, l) = s + w;
        Y(i, j, l) = t + w;
        Z(i, j, l) = v + w;
      }
    }
  }

  // Centers of the staggered grid: where the solution lives
  cube Xc, Yc, Zc;
  Curvilinear::grid(k, X, Y, Z, Xc, Yc, Zc);

  // Exact solution and its Laplacian
  cube exact = sin(pi * Xc) % sin(pi * Yc) % sin(pi * Zc);
  cube rhs = -3 * pi * pi * exact;

  // Curvilinear mimetic Laplacian with Dirichlet boundary conditions
  sp_mat L = Laplacian(k, X, Y, Z);
  sp_mat BC = RobinBC(k, X, Y, Z, 1, 0);
  sp_mat A = L + BC;

  // Right-hand side: the solution on the boundary
  for (int l = 0; l <= o + 1; ++l)
    for (int j = 0; j <= n + 1; ++j)
      for (int i = 0; i <= m + 1; ++i)
        if (i == 0 || i == m + 1 || j == 0 || j == n + 1 || l == 0 ||
            l == o + 1)
          rhs(i, j, l) = exact(i, j, l);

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
