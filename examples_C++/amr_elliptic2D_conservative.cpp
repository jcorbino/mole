// clang-format off
/**
 * Two-way, conservative coupling of a refined patch for 2D Poisson using MOLE
 *
 * amr_elliptic2D.cpp solves the coarse grid first and the fine patch after
 * it, with boundary values interpolated from the coarse solution: the patch
 * never corrects the coarse grid, and the flux that leaves one is not the
 * flux that enters the other. Here the two grids are solved together:
 *
 *   1. Solve -∇²u = f on the coarse grid and tag cells, as in that example
 *   2. Cut the grid into blocks along the sides of the patch. Every block is
 *      a uniform grid with its own MOLE operators and Dirichlet rows; the
 *      block of the patch has 4 cells per coarse cell
 *   3. The values on a side that two blocks share are unknowns too, one per
 *      coarse face. Their equations say that the flux that leaves a block
 *      through a face is the flux that enters the other one
 *   4. Solve for all the blocks and the edge values at once
 *
 * On the sides of the patch, Utils::interpolCoarseToFine takes the edge
 * values to the fine points, and Utils::interpolFineToCoarse takes the fine
 * fluxes to the coarse faces. The second one keeps the integral, so the
 * scheme is conservative: the source added up over all the cells is the
 * flux through the boundary of the domain, to roundoff. Here the error is
 * within 1 % of that of a uniform grid as fine as the patch, which has more
 * than twice the unknowns.
 *
 * Problem:  -∇²u = f  on [0,1]²,  u = 0 on ∂Ω
 *           f = localized Gaussian source at (0.75, 0.75)
 *
 * Limits:
 *   - Every strip of blocks needs 2k+1 coarse cells, as the operators do. The
 *     patch is widened, or taken to the wall, when a strip would have fewer:
 *     with k = 6 it is the whole grid, unless the grid has more cells
 *   - The cuts run from wall to wall, and the coarse grid has to resolve the
 *     solution along them: keep them a few coarse cells away from the peak
 *   - For problems that diffuse. With a refined block the operator has
 *     complex eigenvalues, so a wave equation would grow without bound
 *
 * Visualize with gnuplot:
 *   set view equal xyz
 *   set pm3d border lc rgb "black" lw 0.5
 *   splot 'amr_conservative_coarse.dat' w pm3d title 'Coarse', 'amr_conservative_fine.dat' w pm3d title 'Fine patch'
 */
// clang-format on

#include "mole.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

using namespace arma;
using namespace std;

// Localized Gaussian source, the one of amr_elliptic2D.cpp
static const double src_x = 0.75, src_y = 0.75, src_sigma = 0.03;
static const double src_amplitude = 200.0;

static double source_term(double x, double y) {
  return src_amplitude *
         exp(-((x - src_x) * (x - src_x) + (y - src_y) * (y - src_y)) /
             (2 * src_sigma * src_sigma));
}

// Exact solution at the points (x(i), y(j)), from its sine series. The
// source is far below roundoff at the walls, so its coefficients are those
// of the Gaussian over the whole plane
static mat exact_solution(const vec &x, const vec &y) {
  const int N = 100; // Terms per axis: the last ones are below roundoff too
  const vec w = datum::pi * regspace(1, N);
  const vec bx = exp(-square(src_sigma * w) / 2) % sin(src_x * w);
  const vec by = exp(-square(src_sigma * w) / 2) % sin(src_y * w);
  mat C(N, N);
  for (int i = 0; i < N; ++i)
    for (int j = 0; j < N; ++j)
      C(i, j) = 8 * datum::pi * src_amplitude * src_sigma * src_sigma * bx(i) *
                by(j) / (w(i) * w(i) + w(j) * w(j));
  return sin(x * w.t()) * C * sin(y * w.t()).t();
}

// Build staggered-grid coordinates: [boundary, cell-centers, boundary]
static vec build_coords(int m, double lo, double hi) {
  double dx = (hi - lo) / m;
  vec x(m + 2);
  x(0) = lo;
  for (int i = 1; i <= m; ++i)
    x(i) = lo + (i - 0.5) * dx;
  x(m + 1) = hi;
  return x;
}

static vec solve_sparse(const sp_mat &A, const vec &b) {
#ifdef EIGEN
  return Utils::spsolve_eigen(A, b);
#else
  return spsolve(A, b); // Will use SuperLU
#endif
}

// Solves the problem on a uniform grid of m by m cells
static mat solve_uniform(u16 k, int m) {
  const double d = 1.0 / m;
  const vec x = build_coords(m, 0.0, 1.0);

  Laplacian L(k, m, m, d, d);
  RobinBC BC(k, m, d, m, d, 1, 0); // Dirichlet
  L = L + BC;

  // The mimetic operator discretizes nabla^2, and the problem is
  // -nabla^2 u = f, so the right-hand side is -f
  mat rhs(m + 2, m + 2, fill::zeros);
  for (int i = 1; i <= m; ++i)
    for (int j = 1; j <= m; ++j)
      rhs(i, j) = -source_term(x(i), x(j));

  return reshape(solve_sparse(L, vectorise(rhs)), m + 2, m + 2);
}

// Largest error of the solution U at the cell centers
static double max_error(const mat &U, const vec &x, const vec &y) {
  const mat E = abs(U - exact_solution(x, y));
  return E.submat(1, 1, x.n_elem - 2, y.n_elem - 2).max();
}

// Cuts the m coarse cells of an axis into strips along the two sides of the
// patch, which covers the cells lo to hi. Every strip needs 2k+1 cells: a
// narrower patch is widened on both sides, and it is taken to the wall when
// fewer cells than that would be left in between. Returns the cells of each
// strip and, in patch, which of them is the patch
static vector<u32> cut_into_strips(u16 k, u32 m, u32 lo, u32 hi, u32 &patch) {
  const u32 least = 2 * k + 1;
  if (hi - lo + 1 < least) {
    const u32 more = (least - (hi - lo + 1)) / 2; // On the side of lo
    lo = lo > more ? lo - more : 1;
    hi = min(m, lo + least - 1);
    lo = hi + 1 - least;
  }
  const u32 before = lo - 1 < least ? 0 : lo - 1;
  const u32 after = m - hi < least ? 0 : m - hi;

  vector<u32> strips;
  if (before > 0)
    strips.push_back(before);
  patch = strips.size();
  strips.push_back(m - before - after);
  if (after > 0)
    strips.push_back(after);
  return strips;
}

// A block: a uniform grid of m by n cells of size d
struct Block {
  u32 m, n;
  double d;
  vec x, y;  // Staggered coordinates
  u32 first; // Its first unknown
  sp_mat G;  // Its gradient
  vec w;     // Weights of its faces on the boundary of the domain, with the
             // sign of the outward normal; zero for the other faces
  mat U;     // The solution
};

// No equation reads the four corners of a block. On the boundary of the
// domain they hold the boundary value; the others are extrapolated here, for
// the plot, along the two sides of the block that meet there. wall_x and
// wall_y tell which of the left and right sides, and of the bottom and top
// ones, are on the boundary of the domain
static void fill_corners(mat &U, const bool wall_x[2], const bool wall_y[2]) {
  const uword M = U.n_rows - 1, N = U.n_cols - 1;
  for (int a = 0; a < 2; ++a)
    for (int c = 0; c < 2; ++c) {
      if (wall_x[a] || wall_y[c])
        continue;
      const uword i0 = a ? M : 0, i1 = a ? M - 1 : 1, i2 = a ? M - 2 : 2;
      const uword j0 = c ? N : 0, j1 = c ? N - 1 : 1, j2 = c ? N - 2 : 2;
      U(i0, j0) = 0.5 * (1.5 * U(i1, j0) - 0.5 * U(i2, j0) + 1.5 * U(i0, j1) -
                         0.5 * U(i0, j2));
    }
}

// Write solution on a structured grid to a gnuplot-compatible file. Two
// blank lines end the grid: what follows is another surface
static void write_solution(ofstream &fout, const mat &U, const vec &x,
                           const vec &y) {
  for (int j = 0; j < static_cast<int>(y.n_elem); ++j) {
    for (int i = 0; i < static_cast<int>(x.n_elem); ++i)
      fout << x(i) << " " << y(j) << " " << U(i, j) << "\n";
    fout << "\n";
  }
  fout << "\n";
}

int main() {
  cout << "====================================================\n"
       << " 2D Poisson on a refined patch using MOLE (mimetic)\n"
       << " Two-way, conservative coupling of the two grids\n"
       << " -nabla^2 u = f,  u = 0 on boundary\n"
       << " f = sharp Gaussian at (0.75, 0.75)\n"
       << "====================================================\n\n";

  const u16 k = 4;   // Mimetic operator order of accuracy
  const int mc = 24; // Coarse cells along each axis
  const int ref = 4; // Fine cells per coarse cell in the patch
  const double h = 1.0 / mc;

  // ==========================================================
  // COARSE GRID ALONE: uniform grid over [0,1]^2
  // ==========================================================
  const vec xc = build_coords(mc, 0.0, 1.0);
  const mat U_c = solve_uniform(k, mc);

  cout << "[Coarse grid alone] " << mc << " x " << mc << " cells ("
       << (mc + 2) * (mc + 2) << " unknowns)\n"
       << "                    Peak value : " << U_c.max() << "\n"
       << "                    Max error  : " << max_error(U_c, xc, xc) << "\n";

  // ==========================================================
  // TAG CELLS: bounding box of the cells whose gradient magnitude exceeds
  // the threshold, plus a buffer of 2 coarse cells
  // ==========================================================
  mat grad_err(mc + 2, mc + 2, fill::zeros);
  for (int i = 1; i <= mc; ++i) {
    for (int j = 1; j <= mc; ++j) {
      double ux =
          (U_c(min(i + 1, mc + 1), j) - U_c(max(i - 1, 0), j)) / (2 * h);
      double uy =
          (U_c(i, min(j + 1, mc + 1)) - U_c(i, max(j - 1, 0))) / (2 * h);
      grad_err(i, j) = sqrt(ux * ux + uy * uy);
    }
  }
  double threshold = 0.25 * grad_err.max();

  int i_lo = mc, i_hi = 1, j_lo = mc, j_hi = 1;
  int tagged = 0;
  for (int i = 1; i <= mc; ++i)
    for (int j = 1; j <= mc; ++j)
      if (grad_err(i, j) > threshold) {
        i_lo = min(i_lo, i);
        i_hi = max(i_hi, i);
        j_lo = min(j_lo, j);
        j_hi = max(j_hi, j);
        ++tagged;
      }

  if (tagged == 0) {
    cout << "\nNo cells flagged — skipping refinement.\n";
    ofstream fout("amr_conservative_coarse.dat");
    write_solution(fout, U_c, xc, xc);
    return 0;
  }

  const int buf = 2;
  i_lo = max(1, i_lo - buf);
  i_hi = min(mc, i_hi + buf);
  j_lo = max(1, j_lo - buf);
  j_hi = min(mc, j_hi + buf);

  // ==========================================================
  // BLOCKS: the grid is cut along the sides of the patch
  // ==========================================================
  u32 patch_i, patch_j; // The block of the patch
  const vector<u32> sx = cut_into_strips(k, mc, i_lo, i_hi, patch_i);
  const vector<u32> sy = cut_into_strips(k, mc, j_lo, j_hi, patch_j);
  const u32 nx = sx.size(), ny = sy.size();

  // Where each strip starts
  vec X0(nx + 1, fill::zeros), Y0(ny + 1, fill::zeros);
  for (u32 i = 0; i < nx; ++i)
    X0(i + 1) = X0(i) + h * sx[i];
  for (u32 j = 0; j < ny; ++j)
    Y0(j + 1) = Y0(j) + h * sy[j];

  cout << "\n[Tagging] " << tagged
       << " cells flagged (threshold = " << threshold << ")\n"
       << "          Patch region: [" << X0(patch_i) << ", " << X0(patch_i + 1)
       << "] x [" << Y0(patch_j) << ", " << Y0(patch_j + 1) << "]\n";

  // The edge values, one per coarse face of the sides that two blocks
  // share: ev(i, j) is the first one of the left side of block (i, j) and
  // eh(i, j) that of its bottom side; -1 on the boundary of the domain
  imat ev(nx + 1, ny), eh(nx, ny + 1);
  ev.fill(-1);
  eh.fill(-1);
  vector<Block> blocks(nx * ny);
  u32 nv = 0, ne = 0;
  for (u32 j = 0, b = 0; j < ny; ++j)
    for (u32 i = 0; i < nx; ++i, ++b) {
      if (i + 1 < nx) {
        ev(i + 1, j) = ne;
        ne += sy[j];
      }
      if (j + 1 < ny) {
        eh(i, j + 1) = ne;
        ne += sx[i];
      }
      Block &B = blocks[b];
      const u32 q = (i == patch_i && j == patch_j) ? ref : 1;
      B.m = q * sx[i];
      B.n = q * sy[j];
      B.d = h / q;
      B.x = build_coords(B.m, X0(i), X0(i + 1));
      B.y = build_coords(B.n, Y0(j), Y0(j + 1));
      B.first = nv;
      nv += (B.m + 2) * (B.n + 2);
    }

  // ==========================================================
  // COUPLED SYSTEM
  //
  //      [ A  -T ] [ v ]   [ g ]
  //      [ B   0 ] [ e ] = [ 0 ]
  //
  // A holds the Laplacian and the Dirichlet rows of every block, T puts the
  // edge values e on the side points of the blocks, and B is the flux of the
  // block on one side of a face minus that of the block on the other
  // ==========================================================
  vector<uword> rows, cols;
  vector<double> vals;
  auto put = [&](uword i, uword j, double a) {
    rows.push_back(i);
    cols.push_back(j);
    vals.push_back(a);
  };

  // The equations of the cells are multiplied by the square of the cell
  // size and the flux balances by h, so that every coefficient is of order
  // one: the solvers do not scale the rows, and digits would be lost
  vec rhs(nv + ne, fill::zeros), scale(nv + ne, fill::ones);
  for (u32 c = nv; c < nv + ne; ++c)
    scale(c) = h;

  double source_integral = 0;
  for (u32 j = 0, b = 0; j < ny; ++j)
    for (u32 i = 0; i < nx; ++i, ++b) {
      Block &B = blocks[b];
      const u32 m = B.m, n = B.n, o = B.first;
      const double d = B.d;

      Laplacian L(k, m, n, d, d);
      RobinBC BC(k, m, d, n, d, 1, 0); // Dirichlet
      const sp_mat A = L + BC;
      B.G = Gradient(k, m, n, d, d);
      const sp_mat Gt = B.G.t(); // Column c of Gt is row c of G
      // Weights of the cells along each axis
      const vec qx = Divergence(k, m, d).getQ();
      const vec qy = Divergence(k, n, d).getQ();

      for (sp_mat::const_iterator it = A.begin(); it != A.end(); ++it)
        put(o + it.row(), o + it.col(), *it);

      for (u32 jj = 1; jj <= n; ++jj)
        for (u32 ii = 1; ii <= m; ++ii) {
          const u32 c = o + ii + jj * (m + 2);
          const double f = source_term(B.x(ii), B.y(jj));
          rhs(c) = -f;
          scale(c) = d * d;
          source_integral += qx(ii) * qy(jj) * f;
        }

      // The left, right, bottom and top sides
      B.w.zeros(B.G.n_rows);
      for (int a = 0; a < 4; ++a) {
        const u32 len = a < 2 ? n : m;
        const sword e = a == 0   ? ev(i, j)
                        : a == 1 ? ev(i + 1, j)
                        : a == 2 ? eh(i, j)
                                 : eh(i, j + 1);
        const double outward = a % 2 ? 1 : -1;
        const vec &weights = a < 2 ? qy : qx;
        // Point and face number l of the side, from 1
        auto point = [&](u32 l) -> u32 {
          return a == 0   ? l * (m + 2)
                 : a == 1 ? m + 1 + l * (m + 2)
                 : a == 2 ? l
                          : l + (n + 1) * (m + 2);
        };
        auto face = [&](u32 l) -> u32 {
          return a == 0   ? (l - 1) * (m + 1)
                 : a == 1 ? m + (l - 1) * (m + 1)
                 : a == 2 ? (m + 1) * n + l - 1
                          : (m + 1) * n + l - 1 + n * m;
        };

        if (e < 0) {
          // On the boundary of the domain: u = 0, which rhs holds already
          for (u32 l = 1; l <= len; ++l)
            B.w(face(l)) = outward * weights(l);
        } else if (m == sx[i]) {
          // A coarse block: the edge values are those of its side points
          for (u32 l = 1; l <= len; ++l) {
            put(o + point(l), nv + e + l - 1, -1);
            for (sp_mat::const_col_iterator g = Gt.begin_col(face(l));
                 g != Gt.end_col(face(l)); ++g)
              put(nv + e + l - 1, o + g.row(), outward * (*g));
          }
        } else {
          // The patch: its side points take the edge values through P, and
          // its fluxes reach the coarse faces through R
          const sp_mat P = Utils::interpolCoarseToFine(k, len / ref, ref);
          const sp_mat R = Utils::interpolFineToCoarse(k, len / ref, ref);
          for (sp_mat::const_iterator it = P.begin(); it != P.end(); ++it)
            put(o + point(it.row() + 1), nv + e + it.col(), -(*it));
          for (sp_mat::const_iterator it = R.begin(); it != R.end(); ++it)
            for (sp_mat::const_col_iterator g =
                     Gt.begin_col(face(it.col() + 1));
                 g != Gt.end_col(face(it.col() + 1)); ++g)
              put(nv + e + it.row(), o + g.row(), outward * (*it) * (*g));
        }
      }
    }

  umat locations(2, rows.size());
  for (uword i = 0; i < rows.size(); ++i) {
    locations(0, i) = rows[i];
    locations(1, i) = cols[i];
    vals[i] *= scale(rows[i]);
  }
  // true: entries at the same place are added up
  const sp_mat M(true, locations, vec(vals), nv + ne, nv + ne);
  const vec z = solve_sparse(M, rhs % scale);

  // ==========================================================
  // RESULTS
  // ==========================================================
  double peak = 0, err = 0, flux_out = 0;
  ofstream coarse_file("amr_conservative_coarse.dat");
  ofstream fine_file("amr_conservative_fine.dat");
  for (u32 j = 0, b = 0; j < ny; ++j)
    for (u32 i = 0; i < nx; ++i, ++b) {
      Block &B = blocks[b];
      const vec v = z.subvec(B.first, B.first + (B.m + 2) * (B.n + 2) - 1);
      B.U = reshape(v, B.m + 2, B.n + 2);

      peak = max(peak, B.U.max());
      err = max(err, max_error(B.U, B.x, B.y));
      // The flux through the faces on the boundary of the domain
      flux_out -= dot(B.w, B.G * v);

      const bool wall_x[2] = {i == 0, i + 1 == nx};
      const bool wall_y[2] = {j == 0, j + 1 == ny};
      fill_corners(B.U, wall_x, wall_y);
      write_solution(i == patch_i && j == patch_j ? fine_file : coarse_file,
                     B.U, B.x, B.y);
    }

  const Block &F = blocks[patch_i + patch_j * nx];
  cout << "\n[Coupled grids] " << nx << " x " << ny << " blocks, patch of "
       << F.m << " x " << F.n << " cells\n"
       << "                Unknowns   : " << nv << " + " << ne
       << " edge values\n"
       << "                Peak value : " << peak << "\n"
       << "                Max error  : " << err << "\n";

  cout << "\n[Conservation] Source over all the cells : " << setprecision(11)
       << source_integral << "\n"
       << "               Flux out of the domain    : " << flux_out << "\n"
       << setprecision(6);

  // ==========================================================
  // SUMMARY: the uniform grid as fine as the patch
  // ==========================================================
  const int mf = mc * ref;
  const vec xf = build_coords(mf, 0.0, 1.0);
  cout << "\n[Uniform fine grid] " << mf << " x " << mf << " cells ("
       << (mf + 2) * (mf + 2) << " unknowns)\n"
       << "                    Max error  : "
       << max_error(solve_uniform(k, mf), xf, xf) << "\n"
       << "\n[Summary] The coupled grids have "
       << 100.0 * (nv + ne) / ((mf + 2) * (mf + 2))
       << "% of the unknowns of the uniform one\n";

  return 0;
}
