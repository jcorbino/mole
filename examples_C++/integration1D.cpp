/**
 * This example integrates a function with the mimetic quadrature weights
 *
 * The weights Q, one per cell center, are the ones with which the mimetic
 * divergence adds up to what goes through the two ends,
 *
 *   Q'*(D*v) = v(m) - v(0)   for any v given at the faces,
 *
 * and the weights P, one per face, do the same for the mimetic gradient:
 * P'*(G*f) = f(m+1) - f(0). Both integrate a polynomial of degree k-1
 * exactly, and a smooth function with an error of order k:
 *
 *   Q'*f(cell centers)   and   P'*f(faces)   approximate the integral of f
 *
 * Q is zero at the two boundary points, which are not cells. Every other
 * weight is positive for k = 2, 4, 6. For k = 8 one cell near each end has a
 * negative weight (-1.05*dx): Q still integrates, but it is not a norm. P is
 * positive for every k in 1-D.
 *
 * The 2-D and 3-D operators give the weights of their grids in the same way
 * (at k = 8 some of those of the faces are negative too);
 * NonUniform::weightsQ and NonUniform::weightsP give those of a stretched
 * grid, and Curvilinear::weightsQ those of a curved one.
 */

#include "mole.h"
#include <iomanip>
#include <iostream>
#include <string>

// Function to integrate. It does not vanish at the ends of the domain
static vec fun(const vec &x) { return exp(x) % cos(4 * x); }

// Its antiderivative
static Real antiderivative(Real x) {
  return std::exp(x) * (std::cos(4 * x) + 4 * std::sin(4 * x)) / 17;
}

static void report(const std::string &name, Real F, Real exact) {
  cout << std::left << std::setw(23) << name << std::fixed
       << std::setprecision(15) << F << "    " << std::scientific
       << std::setprecision(1) << std::abs(F - exact) << '\n';
}

int main() {

  Real west = 0;               // Left boundary
  Real east = 1;               // Right boundary
  int m = 40;                  // Number of cells
  Real dx = (east - west) / m; // Step size

  // 1D Staggered grid: the cell centers with the two boundaries, and the
  // faces
  vec xc(m + 2), xf(m + 1);
  xc(0) = west;
  xc(m + 1) = east;
  for (int i = 1; i <= m; i++)
    xc(i) = west + (i - 0.5) * dx;
  for (int i = 0; i <= m; i++)
    xf(i) = west + i * dx;

  Real exact = antiderivative(east) - antiderivative(west);

  cout << "Integral of exp(x)*cos(4*x) from " << west << " to " << east
       << ", with " << m << " cells\n\n";
  cout << "                       integral              error\n";
  cout << std::left << std::setw(23) << "Exact" << std::fixed
       << std::setprecision(15) << exact << '\n';

  // The trapezoidal rule on the same points, for comparison
  report("Trapezoidal rule", as_scalar(trapz(xc, fun(xc))), exact);

  for (int k : {2, 4, 6, 8}) { // Order of the mimetic quadrature
    // With the weights of the cell centers
    vec Q = Divergence(k, m, dx).getQ();
    report("Weights Q, k = " + std::to_string(k), dot(Q, fun(xc)), exact);

    // With the weights of the faces
    vec P = Gradient(k, m, dx).getP();
    report("Weights P, k = " + std::to_string(k), dot(P, fun(xf)), exact);
  }

  return 0;
}
