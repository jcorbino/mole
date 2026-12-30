/**
 * This example uses MOLE to solve the 1D Poisson equation with Dirichlet
 * boundary conditions on a non-uniform grid, with small cells where the
 * solution has a boundary layer. It is the equivalent to
 * examples_MATLAB/elliptic1DNonUniform.m
 */

#include "mole.h"
#include <iostream>

static vec solve(const sp_mat &A, const vec &b) {
#ifdef EIGEN
  // Use Eigen only if SuperLU (faster) is not available
  return Utils::spsolve_eigen(A, b);
#else
  return spsolve(A, b); // Will use SuperLU
#endif
}

int main() {
  int k = 4;         // Operators' order of accuracy
  int m = 40;        // Number of cells (at least 2k+1)
  Real delta = 0.02; // Thickness of the boundary layer at x = 0

  // Exact solution and its second derivative
  auto F = [delta](const vec &x) { return vec(exp(-x / delta)); };
  auto f = [delta](const vec &x) {
    return vec(exp(-x / delta) / (delta * delta));
  };

  // Edges of the cells: a uniform grid on [0, 1] stretched smoothly, so that
  // the last cell is exp(a) times as large as the first one
  Real a = 4;
  vec xf = (exp(a * regspace(0, m) / m) - 1) / (std::exp(a) - 1);

  // Cell centers, with the two boundaries: where the solution lives. They are
  // the images of the cell centers of the uniform grid, and not the midpoints
  // of the edges: with the midpoints the order would be 2 for every k
  vec xc = Utils::interpolFacesToCentersG(k, m) * xf;

  // Non-uniform mimetic Laplacian
  sp_mat L = NonUniform::divergence(k, xf) * NonUniform::gradient(k, xc);

  // Dirichlet boundary conditions: these do not depend on the step size, hence
  // the 1
  RobinBC BC(k, m, 1, 1, 0);
  L = L + BC;

  // Right-hand side: f at the cell centers, the solution on the boundary
  vec rhs = f(xc);
  rhs(0) = F(xc)(0);
  rhs(m + 1) = F(xc)(m + 1);

  // Solve the system of linear equations
  vec sol = solve(L, rhs);

  cout << "Maximum error: " << abs(sol - F(xc)).max() << endl;

  // The same problem on a uniform grid with as many cells
  Real dx = 1.0 / m;
  vec xu(m + 2);
  xu(0) = 0;
  xu(m + 1) = 1;
  for (int i = 1; i <= m; i++)
    xu(i) = (i - 0.5) * dx;
  Laplacian Lu(k, m, dx);
  RobinBC BCu(k, m, dx, 1, 0);
  rhs = f(xu);
  rhs(0) = F(xu)(0);
  rhs(m + 1) = F(xu)(m + 1);
  vec solu = solve(Lu + BCu, rhs);

  cout << "Maximum error on a uniform grid with as many cells: "
       << abs(solu - F(xu)).max() << endl;

  return 0;
}
