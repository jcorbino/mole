/**
 * Solves the 2D wave equation with the position Verlet algorithm.
 * C++ counterpart of examples_MATLAB/wave2D.m
 *
 * The boundary rows of the Laplacian are empty, so the "force" is zero at the
 * boundary and the membrane stays where the initial condition puts it there
 * (Dirichlet BC). Use k = 2 or 4: for k = 6 and 8 this Laplacian has complex
 * eigenvalues and the solution grows without bound.
 *
 * Prints the membrane as a matrix:
 *   gnuplot> set pm3d map
 *   gnuplot> splot 'solution' matrix
 */

#include "mole.h"
#include <algorithm>
#include <cmath>
#include <iostream>

using namespace std;
using namespace arma;

int main() {
  int k = 2;  // Order of accuracy
  int m = 50; // Number of cells along the x-axis
  int n = m;  // Number of cells along the y-axis
  Real a = 0; // West
  Real b = 1; // East
  Real c = 0; // South
  Real d = 1; // North
  Real dx = (b - a) / m;
  Real dy = (d - c) / n;

  // Mimetic operator
  Laplacian L(k, m, n, dx, dy);
  sp_mat Lsp = L;

  Real speed = 1;  // sqrt(T/p), with T/p the tension over the density
  Real TIME = 1;   // Simulation time
  Real dt = std::min(dx, dy) / (2 * speed); // CFL

  // 2D staggered grid
  vec xgrid(m + 2), ygrid(n + 2);
  xgrid(0) = a;
  for (int i = 1; i <= m; ++i)
    xgrid(i) = a + (i - 0.5) * dx;
  xgrid(m + 1) = b;
  ygrid(0) = c;
  for (int j = 1; j <= n; ++j)
    ygrid(j) = c + (j - 0.5) * dy;
  ygrid(n + 1) = d;

  // Initial condition: position sin(pi x) sin(pi y), velocity zero. The
  // velocity lives where the position does
  vec uold((m + 2) * (n + 2));
  for (int j = 0; j < n + 2; ++j)
    for (int i = 0; i < m + 2; ++i)
      uold(j * (m + 2) + i) =
          sin(datum::pi * xgrid(i)) * sin(datum::pi * ygrid(j));

  vec vold((m + 2) * (n + 2), fill::zeros);

  // TIME/dt is an integer but for roundoff, and can come out a hair under
  // it: take that integer, or the run stops one step early. The MATLAB
  // example rounds it.
  Real last = TIME / dt;
  int nsteps = (int)std::floor(last);
  if (last - nsteps > 1.0 - 1e-8)
    nsteps += 1;

  // nsteps steps of size dt reach TIME
  for (int t = 0; t < nsteps; ++t) {
    // Position Verlet, 2nd-order in time
    uold = uold + 0.5 * dt * vold;
    vec vnew = vold + dt * (speed * speed * (Lsp * uold));
    vec unew = uold + 0.5 * dt * vnew;

    uold = unew;
    vold = vnew;
  }

  for (int j = 0; j < n + 2; ++j) {
    for (int i = 0; i < m + 2; ++i)
      cout << uold(j * (m + 2) + i) << (i == m + 1 ? "" : " ");
    cout << "\n";
  }

  return 0;
}
