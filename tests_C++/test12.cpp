/**
 * Accuracy of the curvilinear operators: the curvilinear constructors of
 * Divergence, Gradient, Laplacian and RobinBC
 *
 *   1. On a Cartesian grid they are the Cartesian operators, with the same
 *      sparsity
 *   2. On any grid, however rough, they are exact for linear fields, and
 *      RobinBC gives the derivative along the outward normal, on
 *      right-handed and left-handed grids alike. The normal derivative on
 *      the boundary is the flux that the Laplacian takes the divergence of
 *      (the discrete Gauss theorem)
 *   3. On a smooth grid D, G and the normal derivative converge with order k
 *      (at k = 8 as far as roundoff lets it show)
 *   4. Poisson's equation with a Robin condition on a quarter annulus, where
 *      the grid turns by 90 degrees, converges with order k
 *   5. Poisson's equation on a parallelogram sheared by 45 degrees, with the
 *      normal derivative given on three of its sides, converges with order k
 *   6. Where the nodes of the boundary are uneven, the normal of RobinBC at
 *      the corners (and at the edges, in 3-D) is still the outward one, and
 *      so it is where the boundary makes a half turn
 *   7. With b = 0, RobinBC holds a at the boundary points and nothing else
 */

#include "mole.h"
#include <iostream>

static void fail(const char *what) {
  cout << "\033[1;31mTest FAILED!\033[0m (" << what << ")\n";
  exit(1);
}

// Largest magnitude in A, and NaN if any of its entries is: max and the
// infinity norm skip a NaN. The comparisons below are written as
// !(... <= tol), so that a NaN fails them
static Real maxabs(const mat &A) {
  return A.has_nan() ? datum::nan : abs(A).max();
}

static Real maxabs(const sp_mat &A) {
  return A.n_nonzero ? maxabs(vec(A.values, A.n_nonzero)) : 0;
}

static Real reldiff(const sp_mat &A, const sp_mat &B) {
  return maxabs(sp_mat(A - B)) / maxabs(B);
}

// Weights q of the mimetic divergence D on m cells with unit step:
// q'*D*v = v(m) - v(0) for every v on the m+1 nodes
static vec weights(u16 k, u32 m) {
  mat D(sp_mat(Divergence(k, m, 1.0)));
  mat A = D.rows(1, m).t();
  vec b(m + 1, fill::zeros);
  b(0) = -1;
  b(m) = 1;
  return solve(A, b);
}

static vec solve(const sp_mat &A, const vec &b) {
#ifdef EIGEN
  // Use Eigen only if SuperLU (faster) is not available
  return Utils::spsolve_eigen(A, b);
#else
  return spsolve(A, b); // Will use SuperLU
#endif
}

int main() {
  Real tol = 1e-9;
  const Real pi = datum::pi;

  for (int k : {2, 4, 6, 8}) {
    // ---- 1. Cartesian grid, 2-D ----
    int m = 2 * k + 4; // Cells along xi
    int n = 2 * k + 6; // Cells along eta
    Real dx = 0.37, dy = 0.21;
    mat X(m + 1, n + 1), Y(m + 1, n + 1);
    for (int j = 0; j <= n; ++j)
      for (int i = 0; i <= m; ++i) {
        X(i, j) = 1.3 + dx * i;
        Y(i, j) = -0.4 + dy * j;
      }
    {
      sp_mat D = Divergence(k, X, Y), Dc = Divergence(k, m, n, dx, dy);
      sp_mat G = Gradient(k, X, Y), Gc = Gradient(k, m, n, dx, dy);
      sp_mat L = Laplacian(k, X, Y), Lc = Laplacian(k, m, n, dx, dy);
      sp_mat R = RobinBC(k, X, Y, 0.3, 1.7);
      sp_mat Rc = RobinBC(k, m, dx, n, dy, 0.3, 1.7);
      if (!(reldiff(D, Dc) <= tol) || !(reldiff(G, Gc) <= tol) ||
          !(reldiff(L, Lc) <= tol) || !(reldiff(R, Rc) <= tol) ||
          D.n_nonzero != Dc.n_nonzero || G.n_nonzero != Gc.n_nonzero ||
          L.n_nonzero != Lc.n_nonzero || R.n_nonzero != Rc.n_nonzero)
        fail("Cartesian grid, 2-D");

      // With b = 0 no normal derivative is built: RobinBC holds a at each
      // of the 2*(m+n+2) boundary points, and nothing else
      sp_mat R0 = RobinBC(k, X, Y, 0.3, 0);
      sp_mat R0c = RobinBC(k, m, dx, n, dy, 0.3, 0);
      if (!(reldiff(R0, R0c) <= tol) || R0.n_nonzero != R0c.n_nonzero ||
          R0.n_nonzero != (uword)(2 * (m + n + 2)))
        fail("RobinBC with b = 0, 2-D");
    }

    // ---- 2. Linear fields on a rough grid whose boundary is a
    //         parallelogram, so that its normals are known. With xi
    //         reversed the grid is left-handed, and the normal is still the
    //         outward one ----
    for (int left = 0; left < 2; ++left) {
      for (int j = 0; j <= n; ++j)
        for (int i = 0; i <= m; ++i) {
          int ii = left ? m - i : i;
          Real s = (Real)ii / m, t = (Real)j / n;
          Real w = 0.5 * s * (1 - s) * t * (1 - t);
          Real xi = s + w * sin(12.9 * ii + 78.2 * j);
          Real et = t + w * cos(39.3 * ii - 11.1 * j);
          X(i, j) = 2 * xi + 0.6 * et;
          Y(i, j) = 0.3 * xi + 1.5 * et;
        }
      mat Xc, Yc, Xu, Yu, Xv, Yv;
      Curvilinear::grid(k, X, Y, Xc, Yc, Xu, Yu, Xv, Yv);
      sp_mat D = Divergence(k, X, Y);
      sp_mat G = Gradient(k, X, Y);
      sp_mat L = Laplacian(k, X, Y);
      sp_mat R = RobinBC(k, X, Y, 0, 1);

      vec f = vectorise(1.5 + 2 * Xc - 3 * Yc);
      vec U = join_cols(vectorise(2 + 3 * Xu - 1.5 * Yu),
                        vectorise(-1 + 0.5 * Xv + 4 * Yv));
      vec d = D * U, g = G * f, l = L * f, r = R * f;
      Real Lsize = maxabs(L);

      // Outward unit normals of the two pairs of sides
      Real n1[2] = {1.5 / hypot(1.5, 0.6), -0.6 / hypot(1.5, 0.6)};
      Real n2[2] = {-0.3 / hypot(0.3, 2.0), 2.0 / hypot(0.3, 2.0)};
      Real dn1 = 2 * n1[0] - 3 * n1[1], dn2 = 2 * n2[0] - 3 * n2[1];
      if (left)
        dn1 = -dn1;

      for (int j = 0; j <= n + 1; ++j)
        for (int i = 0; i <= m + 1; ++i) {
          int p = i + (m + 2) * j;
          bool inner = i > 0 && i <= m && j > 0 && j <= n;
          Real dexact = inner ? 7 : 0;
          Real rexact = 0;
          if (j == 0 || j == n + 1)
            rexact = (j == 0 ? -dn2 : dn2);
          else if (i == 0 || i == m + 1)
            rexact = (i == 0 ? -dn1 : dn1);
          if (!(std::abs(d(p) - dexact) <= tol) ||
              !(std::abs(r(p) - rexact) <= tol) ||
              !(std::abs(l(p)) <= tol * Lsize))
            fail("linear fields, 2-D");
        }
      int nu = (m + 1) * n;
      for (u32 p = 0; p < g.n_elem; ++p)
        if (!(std::abs(g(p) - ((int)p < nu ? 2 : -3)) <= tol))
          fail("gradient of a linear field, 2-D");
    }

    // ---- The discrete Gauss theorem. The normal derivative that RobinBC
    //      gives on a boundary edge is the flux that the Laplacian takes the
    //      divergence of, so the Laplacian of any field, added over the
    //      cells, is its normal derivative added over the boundary: with the
    //      weights of the mimetic divergence, on a sheared grid, where the
    //      area of the cells and the length of their edges are known ----
    {
      for (int j = 0; j <= n; ++j)
        for (int i = 0; i <= m; ++i) {
          Real s = (Real)i / m, t = (Real)j / n;
          X(i, j) = 2 * s + 0.6 * t;
          Y(i, j) = 0.3 * s + 1.5 * t;
        }
      mat Xc, Yc;
      Curvilinear::grid(k, X, Y, Xc, Yc);
      sp_mat L = Laplacian(k, X, Y);
      sp_mat R = RobinBC(k, X, Y, 0, 1);
      vec f = vectorise(exp(0.5 * Xc) % sin(1.2 * Yc + 0.3));
      mat l = reshape(L * f, m + 2, n + 2);
      mat d = reshape(R * f, m + 2, n + 2);
      vec qa = weights(k, m), qb = weights(k, n);

      Real inside = 0, around = 0;
      for (int j = 1; j <= n; ++j)
        for (int i = 1; i <= m; ++i)
          inside += qa(i - 1) * qb(j - 1) * l(i, j);
      inside *= (2 * 1.5 - 0.6 * 0.3) / (m * n);
      for (int j = 1; j <= n; ++j)
        around += hypot(0.6, 1.5) / n * qb(j - 1) * (d(0, j) + d(m + 1, j));
      for (int i = 1; i <= m; ++i)
        around += hypot(2.0, 0.3) / m * qa(i - 1) * (d(i, 0) + d(i, n + 1));
      if (!(std::abs(inside - around) <= tol * std::abs(around)))
        fail("Gauss theorem, 2-D");
    }

    // ---- 3. Order of accuracy on a smooth grid ----
    {
      Real err[3][2];
      int N[2] = {40, 80};
      for (int q = 0; q < 2; ++q) {
        int mm = N[q], nn = N[q] + 2;
        mat Xs(mm + 1, nn + 1), Ys(mm + 1, nn + 1);
        for (int j = 0; j <= nn; ++j)
          for (int i = 0; i <= mm; ++i) {
            Real s = (Real)i / mm, t = (Real)j / nn;
            Xs(i, j) = (1 + s) * cos(0.5 * pi * t) + 0.05 * sin(3 * t);
            Ys(i, j) = (1 + s) * sin(0.5 * pi * t) + 0.05 * cos(2 * s);
          }
        mat Xc, Yc, Xu, Yu, Xv, Yv;
        Curvilinear::grid(k, Xs, Ys, Xc, Yc, Xu, Yu, Xv, Yv);
        sp_mat D = Divergence(k, Xs, Ys);
        sp_mat G = Gradient(k, Xs, Ys);

        vec U = join_cols(vectorise(sin(1.3 * Xu + 0.7 * Yu)),
                          vectorise(cos(0.9 * Xv - 1.1 * Yv)));
        mat d = reshape(D * U, mm + 2, nn + 2);
        mat e = d - (1.3 * cos(1.3 * Xc + 0.7 * Yc) +
                     1.1 * sin(0.9 * Xc - 1.1 * Yc));
        err[0][q] = maxabs(e.submat(1, 1, mm, nn));

        vec g = G * vectorise(exp(0.5 * Xc) % sin(1.2 * Yc + 0.3));
        vec gexact =
            join_cols(vectorise(0.5 * exp(0.5 * Xu) % sin(1.2 * Yu + 0.3)),
                      vectorise(1.2 * exp(0.5 * Xv) % cos(1.2 * Yv + 0.3)));
        err[1][q] = maxabs(g - gexact);

        // The normal derivative at the boundary points. The normal is that
        // of the mapping: across the tangent to the boundary, outwards
        mat F = exp(0.5 * Xc) % sin(1.2 * Yc + 0.3);
        mat Fx = 0.5 * F;
        mat Fy = 1.2 * exp(0.5 * Xc) % cos(1.2 * Yc + 0.3);
        mat r = reshape(sp_mat(RobinBC(k, Xs, Ys, 0, 1)) * vectorise(F), mm + 2,
                        nn + 2);
        err[2][q] = 0;
        for (int j = 0; j <= nn + 1; ++j)
          for (int i = 0; i <= mm + 1; ++i) {
            if (i > 0 && i <= mm && j > 0 && j <= nn)
              continue;
            // Logical coordinates of the center
            Real s = i == 0 ? 0 : (i == mm + 1 ? 1 : (i - 0.5) / mm);
            Real t = j == 0 ? 0 : (j == nn + 1 ? 1 : (j - 0.5) / nn);
            Real xs = cos(0.5 * pi * t),
                 ys = sin(0.5 * pi * t) - 0.1 * sin(2 * s);
            Real xt =
                -0.5 * pi * (1 + s) * sin(0.5 * pi * t) + 0.15 * cos(3 * t);
            Real yt = 0.5 * pi * (1 + s) * cos(0.5 * pi * t);
            Real nx, ny;
            if (j == 0 || j == nn + 1) {
              Real sg = (j == 0 ? -1 : 1);
              nx = -sg * ys;
              ny = sg * xs;
            } else {
              Real sg = (i == 0 ? -1 : 1);
              nx = sg * yt;
              ny = -sg * xt;
            }
            Real len = hypot(nx, ny);
            Real en = std::abs(r(i, j) - (nx * Fx(i, j) + ny * Fy(i, j)) / len);
            // The larger of the two, and a NaN if the error is one: it stays
            if (en > err[2][q] || en != en)
              err[2][q] = en;
          }
      }
      // Written so that a NaN fails too. At k = 8 the finer grid is close to
      // roundoff and the observed rate stops near 7.
      if (!(log2(err[0][0] / err[0][1]) >= 0.85 * k &&
            log2(err[1][0] / err[1][1]) >= 0.85 * k &&
            log2(err[2][0] / err[2][1]) >= 0.85 * k))
        fail("order of accuracy, 2-D");
    }

    // ---- 4. Poisson's equation, Robin condition, quarter annulus ----
    {
      Real err[2];
      int N[2] = {k == 8 ? 24 : 20, k == 8 ? 48 : 40};
      for (int q = 0; q < 2; ++q) {
        int mm = N[q], nn = N[q] + 1;
        mat Xs(mm + 1, nn + 1), Ys(mm + 1, nn + 1);
        for (int j = 0; j <= nn; ++j)
          for (int i = 0; i <= mm; ++i) {
            Real r = 1 + (Real)i / mm, t = 0.5 * pi * j / nn;
            Xs(i, j) = r * cos(t);
            Ys(i, j) = r * sin(t);
          }
        mat Xc, Yc;
        Curvilinear::grid(k, Xs, Ys, Xc, Yc);
        sp_mat L = Laplacian(k, Xs, Ys);
        sp_mat BC = RobinBC(k, Xs, Ys, 1.3, 0.7);
        sp_mat A = L + BC;

        mat F = exp(0.5 * Xc) % sin(1.2 * Yc + 0.3);
        mat Fx = 0.5 * F;
        mat Fy = 1.2 * exp(0.5 * Xc) % cos(1.2 * Yc + 0.3);
        mat rhs = -1.19 * F;
        for (int j = 0; j <= nn + 1; ++j)
          for (int i = 0; i <= mm + 1; ++i) {
            Real nx, ny;
            if (j == 0) { // Side along the x-axis
              nx = 0;
              ny = -1;
            } else if (j == nn + 1) { // Side along the y-axis
              nx = -1;
              ny = 0;
            } else if (i == 0 || i == mm + 1) { // The two arcs
              Real r = hypot(Xc(i, j), Yc(i, j));
              Real sg = (i == 0 ? -1 : 1);
              nx = sg * Xc(i, j) / r;
              ny = sg * Yc(i, j) / r;
            } else
              continue;
            rhs(i, j) = 1.3 * F(i, j) + 0.7 * (nx * Fx(i, j) + ny * Fy(i, j));
          }
        vec sol = solve(A, vectorise(rhs));
        err[q] = maxabs(sol - vectorise(F));
      }
      if (!(log2(err[0] / err[1]) >= k - 0.5))
        fail("Poisson's equation, 2-D");
    }

    // ---- 5. Poisson's equation on a parallelogram sheared by 45 degrees,
    //         as many cells along xi as along eta, so that every node lies
    //         right above the next one of the row below. The values are
    //         given on the side eta = 0 and the normal derivative on the
    //         other three ----
    {
      Real err[2];
      int N[2] = {20, 40};
      for (int q = 0; q < 2; ++q) {
        int mm = N[q];
        mat Xs(mm + 1, mm + 1), Ys(mm + 1, mm + 1);
        for (int j = 0; j <= mm; ++j)
          for (int i = 0; i <= mm; ++i) {
            Xs(i, j) = (Real)(i + j) / mm;
            Ys(i, j) = (Real)j / mm;
          }
        mat Xc, Yc;
        Curvilinear::grid(k, Xs, Ys, Xc, Yc);
        sp_mat L = Laplacian(k, Xs, Ys);
        sp_mat BC = RobinBC(k, Xs, Ys, 0, 1);

        mat F = sin(pi * Xc) % sin(pi * Yc);
        mat Fx = pi * cos(pi * Xc) % sin(pi * Yc);
        mat Fy = pi * sin(pi * Xc) % cos(pi * Yc);
        mat rhs = -2 * pi * pi * F;
        // The values on eta = 0: the identity in place of the rows of BC
        vec keep((mm + 2) * (mm + 2), fill::ones);
        sp_mat given((mm + 2) * (mm + 2), (mm + 2) * (mm + 2));
        for (int i = 0; i <= mm + 1; ++i) {
          keep(i) = 0;
          given(i, i) = 1;
          rhs(i, 0) = F(i, 0);
        }
        // Outward normals: (0, 1) on eta = 1, and (-1, 1)/sqrt(2) on xi = 0
        for (int j = 1; j <= mm + 1; ++j)
          for (int i = 0; i <= mm + 1; ++i) {
            Real nx, ny;
            if (j == mm + 1) {
              nx = 0;
              ny = 1;
            } else if (i == 0 || i == mm + 1) {
              Real sg = (i == 0 ? -1 : 1);
              nx = sg / sqrt(2.0);
              ny = -sg / sqrt(2.0);
            } else
              continue;
            rhs(i, j) = nx * Fx(i, j) + ny * Fy(i, j);
          }
        sp_mat A = L + sp_mat(diagmat(sp_mat(keep))) * BC + given;
        vec sol = solve(A, vectorise(rhs));
        err[q] = maxabs(sol - vectorise(F));
      }
      if (!(log2(err[0] / err[1]) >= k - 0.5))
        fail("Poisson's equation on a sheared grid, 2-D");
    }

    // ---- 6. The corners of RobinBC on uneven boundary nodes. Along the
    //         boundary the derivative at a corner is an extrapolation, and
    //         where the nodes are uneven the tangent it gives can come out
    //         reversed: the normal has to stay the outward one. The
    //         parallelogram of 2., with nodes that double their spacing
    //         after two cells, and with those of a uniform grid rounded to
    //         two decimals; right-handed and, with xi reversed,
    //         left-handed ----
    for (int uneven = 0; uneven < 2; ++uneven) {
      int N = uneven ? 30 : 2 * k + 5; // Cells along each axis
      vec s(N + 1);
      for (int i = 0; i <= N; ++i)
        s(i) = uneven ? std::round(100.0 * i / N) / 100
                      : (i < 2 ? i : 2 * i - 2) / (4.0 * k + 8);
      for (int left = 0; left < 2; ++left) {
        mat Xs(N + 1, N + 1), Ys(N + 1, N + 1);
        for (int j = 0; j <= N; ++j)
          for (int i = 0; i <= N; ++i) {
            Real xi = s(left ? N - i : i), et = s(j);
            Xs(i, j) = 2 * xi + 0.6 * et;
            Ys(i, j) = 0.3 * xi + 1.5 * et;
          }
        mat Xc, Yc;
        Curvilinear::grid(k, Xs, Ys, Xc, Yc);
        sp_mat R = RobinBC(k, Xs, Ys, 0, 1);
        vec f = vectorise(1.5 + 2 * Xc - 3 * Yc);
        mat r = reshape(R * f, N + 2, N + 2);

        // The derivative of f along the outward normals of the sides
        // xi = 1 and eta = 1
        Real dn1 = (2 * 1.5 + 3 * 0.6) / hypot(1.5, 0.6) * (left ? -1 : 1);
        Real dn2 = (-2 * 0.3 - 3 * 2.0) / hypot(0.3, 2.0);
        for (int j = 0; j <= N + 1; ++j)
          for (int i = 0; i <= N + 1; ++i) {
            Real exact = 0;
            if (j == 0 || j == N + 1)
              exact = (j == 0 ? -dn2 : dn2);
            else if (i == 0 || i == N + 1)
              exact = (i == 0 ? -dn1 : dn1);
            if (!(std::abs(r(i, j) - exact) <= tol))
              fail("RobinBC on uneven boundary nodes, 2-D");
          }
      }
    }

    // That sense is the one of the edge that ends at the corner, and not of
    // another edge of the same side: on a half annulus with xi along the
    // angle, the two ends of a side run in opposite directions. R*x and R*y
    // are the components of the normal that R takes the derivative along
    for (int left = 0; left < 2; ++left) {
      int mm = 2 * k + 1, nn = 2 * k + 2; // Cells along the angle and across
      mat Xs(mm + 1, nn + 1), Ys(mm + 1, nn + 1);
      for (int j = 0; j <= nn; ++j)
        for (int i = 0; i <= mm; ++i) {
          Real th = pi * (left ? mm - i : i) / mm, rad = 1 + (Real)j / nn;
          Xs(i, j) = rad * cos(th);
          Ys(i, j) = rad * sin(th);
        }
      mat Xc, Yc;
      Curvilinear::grid(k, Xs, Ys, Xc, Yc);
      sp_mat R = RobinBC(k, Xs, Ys, 0, 1);
      mat nx = reshape(R * vectorise(Xc), mm + 2, nn + 2);
      mat ny = reshape(R * vectorise(Yc), mm + 2, nn + 2);
      for (int j = 0; j <= nn + 1; ++j)
        for (int i = 0; i <= mm + 1; ++i) {
          if (i > 0 && i <= mm && j > 0 && j <= nn)
            continue;
          // Outward unit normal: radial on the two arcs, to which the
          // corners belong, and -y on the two straight sides
          Real ex = 0, ey = -1;
          if (j == 0 || j == nn + 1) {
            Real sg = (j == 0 ? -1 : 1) / hypot(Xc(i, j), Yc(i, j));
            ex = sg * Xc(i, j);
            ey = sg * Yc(i, j);
          }
          if (!(nx(i, j) * ex + ny(i, j) * ey > 0.9))
            fail("RobinBC on a half annulus, 2-D");
        }
    }
  }

  // ---- 3-D ----
  for (int k : {2, 4}) {
    int m = 2 * k + 1, n = 2 * k + 3, o = 2 * k + 2;
    Real dx = 0.37, dy = 0.21, dz = 0.5;
    cube X(m + 1, n + 1, o + 1), Y(m + 1, n + 1, o + 1), Z(m + 1, n + 1, o + 1);
    for (int l = 0; l <= o; ++l)
      for (int j = 0; j <= n; ++j)
        for (int i = 0; i <= m; ++i) {
          X(i, j, l) = 1.3 + dx * i;
          Y(i, j, l) = -0.4 + dy * j;
          Z(i, j, l) = 2 + dz * l;
        }
    {
      sp_mat D = Divergence(k, X, Y, Z),
             Dc = Divergence(k, m, n, o, dx, dy, dz);
      sp_mat G = Gradient(k, X, Y, Z), Gc = Gradient(k, m, n, o, dx, dy, dz);
      sp_mat L = Laplacian(k, X, Y, Z), Lc = Laplacian(k, m, n, o, dx, dy, dz);
      sp_mat R = RobinBC(k, X, Y, Z, 0.3, 1.7);
      sp_mat Rc = RobinBC(k, m, dx, n, dy, o, dz, 0.3, 1.7);
      if (!(reldiff(D, Dc) <= tol) || !(reldiff(G, Gc) <= tol) ||
          !(reldiff(L, Lc) <= tol) || !(reldiff(R, Rc) <= tol) ||
          D.n_nonzero != Dc.n_nonzero || G.n_nonzero != Gc.n_nonzero ||
          L.n_nonzero != Lc.n_nonzero || R.n_nonzero != Rc.n_nonzero)
        fail("Cartesian grid, 3-D");

      // With b = 0 it holds a at each boundary point, and nothing else
      sp_mat R0 = RobinBC(k, X, Y, Z, 0.3, 0);
      sp_mat R0c = RobinBC(k, m, dx, n, dy, o, dz, 0.3, 0);
      if (!(reldiff(R0, R0c) <= tol) || R0.n_nonzero != R0c.n_nonzero ||
          R0.n_nonzero != (uword)((m + 2) * (n + 2) * (o + 2) - m * n * o))
        fail("RobinBC with b = 0, 3-D");
    }

    // Linear fields on a rough grid
    for (int l = 0; l <= o; ++l)
      for (int j = 0; j <= n; ++j)
        for (int i = 0; i <= m; ++i) {
          X(i, j, l) += 0.15 * dx * sin(12.9 * i + 78.2 * j + 3.1 * l);
          Y(i, j, l) += 0.15 * dy * cos(39.3 * i - 11.1 * j + l * l);
          Z(i, j, l) += 0.15 * dz * sin(5.1 * i * l + 2.9 * j * j);
        }
    {
      cube Xc, Yc, Zc, Xu, Yu, Zu, Xv, Yv, Zv, Xw, Yw, Zw;
      Curvilinear::grid(k, X, Y, Z, Xc, Yc, Zc, Xu, Yu, Zu, Xv, Yv, Zv, Xw, Yw,
                        Zw);
      sp_mat D = Divergence(k, X, Y, Z);
      sp_mat G = Gradient(k, X, Y, Z);
      sp_mat L = Laplacian(k, X, Y, Z);

      vec f = vectorise(1.5 + 2 * Xc - 3 * Yc + 0.5 * Zc);
      vec U = join_cols(join_cols(vectorise(2 + 3 * Xu - 1.5 * Yu + 0.7 * Zu),
                                  vectorise(-1 + 0.5 * Xv + 4 * Yv - 2 * Zv)),
                        vectorise(1 - Xw + 2 * Yw - 5 * Zw));
      vec d = D * U, g = G * f, l = L * f;
      Real Lsize = maxabs(L);

      for (int ll = 0; ll <= o + 1; ++ll)
        for (int j = 0; j <= n + 1; ++j)
          for (int i = 0; i <= m + 1; ++i) {
            int p = i + (m + 2) * (j + (n + 2) * ll);
            bool inner =
                i > 0 && i <= m && j > 0 && j <= n && ll > 0 && ll <= o;
            if (!(std::abs(d(p) - (inner ? 2 : 0)) <= tol) ||
                !(std::abs(l(p)) <= tol * Lsize))
              fail("linear fields, 3-D");
          }
      u32 nu = (m + 1) * n * o, nv = m * (n + 1) * o;
      for (u32 p = 0; p < g.n_elem; ++p) {
        Real exact = p < nu ? 2 : (p < nu + nv ? -3 : 0.5);
        if (!(std::abs(g(p) - exact) <= tol))
          fail("gradient of a linear field, 3-D");
      }
    }

    // The boundary operator on a rough grid whose boundary is a
    // parallelepiped: the exact normal derivative of a linear field, on a
    // right-handed grid and, with xi reversed, on a left-handed one. The
    // edges and the corners belong to the zeta-faces first and to the
    // eta-faces next
    // Columns: the edges along xi, eta and zeta
    mat A = {{2, 0.6, 0.2}, {0.3, 1.5, -0.4}, {0.1, 0.5, 1.2}};
    vec grad = {2, -3, 0.5};
    // Outward normals of the faces xi = 1, eta = 1 and zeta = 1
    vec nxi = cross(A.col(1), A.col(2)), net = cross(A.col(2), A.col(0)),
        nze = cross(A.col(0), A.col(1));
    Real axi = norm(nxi), aet = norm(net), aze = norm(nze);
    nxi = nxi / axi * (dot(nxi, A.col(0)) > 0 ? 1 : -1);
    net = net / aet * (dot(net, A.col(1)) > 0 ? 1 : -1);
    nze = nze / aze * (dot(nze, A.col(2)) > 0 ? 1 : -1);
    // Whether r holds the exact normal derivative of that field at every
    // boundary point of a grid of mm by nn by oo cells
    auto exactOnBoundary = [&](const vec &r, int mm, int nn, int oo,
                               bool left) {
      Real dxi = dot(grad, nxi) * (left ? -1 : 1);
      for (int l = 0; l <= oo + 1; ++l)
        for (int j = 0; j <= nn + 1; ++j)
          for (int i = 0; i <= mm + 1; ++i) {
            Real exact = 0;
            if (l == 0 || l == oo + 1)
              exact = dot(grad, nze) * (l == 0 ? -1 : 1);
            else if (j == 0 || j == nn + 1)
              exact = dot(grad, net) * (j == 0 ? -1 : 1);
            else if (i == 0 || i == mm + 1)
              exact = dxi * (i == 0 ? -1 : 1);
            if (!(std::abs(r(i + (mm + 2) * (j + (nn + 2) * l)) - exact) <=
                  tol))
              return false;
          }
      return true;
    };
    for (int left = 0; left < 2; ++left) {
      for (int l = 0; l <= o; ++l)
        for (int j = 0; j <= n; ++j)
          for (int i = 0; i <= m; ++i) {
            int ii = left ? m - i : i;
            Real s = (Real)ii / m, t = (Real)j / n, v = (Real)l / o;
            Real w = 0.5 * s * (1 - s) * t * (1 - t) * v * (1 - v);
            Real xi = s + w * sin(12.9 * ii + 78.2 * j + 3.1 * l);
            Real et = t + w * cos(39.3 * ii - 11.1 * j + l * l);
            Real ze = v + w * sin(5.1 * ii * l + 2.9 * j * j);
            X(i, j, l) = A(0, 0) * xi + A(0, 1) * et + A(0, 2) * ze;
            Y(i, j, l) = A(1, 0) * xi + A(1, 1) * et + A(1, 2) * ze;
            Z(i, j, l) = A(2, 0) * xi + A(2, 1) * et + A(2, 2) * ze;
          }
      cube Xc, Yc, Zc;
      Curvilinear::grid(k, X, Y, Z, Xc, Yc, Zc);
      sp_mat R = RobinBC(k, X, Y, Z, 0, 1);
      vec r = R * vectorise(1.5 + 2 * Xc - 3 * Yc + 0.5 * Zc);
      if (!exactOnBoundary(r, m, n, o, left))
        fail("boundary operator on a rough grid, 3-D");
    }

    // The edges and the corners of RobinBC on uneven boundary nodes (see 6.
    // in 2-D): the same parallelepiped, with nodes that double their spacing
    // after two cells along each axis
    {
      int N = 2 * k + 1; // Cells along each axis
      vec s(N + 1);
      for (int i = 0; i <= N; ++i)
        s(i) = (i < 2 ? i : 2 * i - 2) / (4.0 * k);
      cube Xs(N + 1, N + 1, N + 1), Ys(N + 1, N + 1, N + 1),
          Zs(N + 1, N + 1, N + 1);
      for (int left = 0; left < 2; ++left) {
        for (int l = 0; l <= N; ++l)
          for (int j = 0; j <= N; ++j)
            for (int i = 0; i <= N; ++i) {
              Real xi = s(left ? N - i : i), et = s(j), ze = s(l);
              Xs(i, j, l) = A(0, 0) * xi + A(0, 1) * et + A(0, 2) * ze;
              Ys(i, j, l) = A(1, 0) * xi + A(1, 1) * et + A(1, 2) * ze;
              Zs(i, j, l) = A(2, 0) * xi + A(2, 1) * et + A(2, 2) * ze;
            }
        cube Xc, Yc, Zc;
        Curvilinear::grid(k, Xs, Ys, Zs, Xc, Yc, Zc);
        sp_mat R = RobinBC(k, Xs, Ys, Zs, 0, 1);
        vec r = R * vectorise(1.5 + 2 * Xc - 3 * Yc + 0.5 * Zc);
        if (!exactOnBoundary(r, N, N, N, left))
          fail("RobinBC on uneven boundary nodes, 3-D");
      }
    }

    // In 3-D that sense is the one of the face of the grid next to the
    // point, and not of another face of the same side: a duct that makes a
    // half turn around the z-axis, with xi along the angle and a
    // cross-section whose four sides all face toward the axis or away from
    // it, so that the two ends of a side face opposite ways
    for (int left = 0; left < 2; ++left) {
      int mm = 2 * k + 1, nn = 2 * k + 2, oo = 2 * k + 1; // Cells
      cube Xs(mm + 1, nn + 1, oo + 1), Ys(mm + 1, nn + 1, oo + 1),
          Zs(mm + 1, nn + 1, oo + 1);
      for (int l = 0; l <= oo; ++l)
        for (int j = 0; j <= nn; ++j)
          for (int i = 0; i <= mm; ++i) {
            Real th = pi * (left ? mm - i : i) / mm;
            Real et = (Real)j / nn, ze = (Real)l / oo;
            Real rad = 2 + 0.3 * (et + ze);
            Xs(i, j, l) = rad * cos(th);
            Ys(i, j, l) = rad * sin(th);
            Zs(i, j, l) = 0.6 * (et - ze);
          }
      cube Xc, Yc, Zc;
      Curvilinear::grid(k, Xs, Ys, Zs, Xc, Yc, Zc);
      sp_mat R = RobinBC(k, Xs, Ys, Zs, 0, 1);
      vec nx = R * vectorise(Xc), ny = R * vectorise(Yc),
          nz = R * vectorise(Zc);
      for (int l = 0; l <= oo + 1; ++l)
        for (int j = 0; j <= nn + 1; ++j)
          for (int i = 0; i <= mm + 1; ++i) {
            if (i > 0 && i <= mm && j > 0 && j <= nn && l > 0 && l <= oo)
              continue;
            // Outward unit normal: (2, -1)/sqrt(5) along the radius and z
            // on the side zeta = 1, (2, 1)/sqrt(5) on eta = 1, and -y on
            // the two ends of the duct
            Real rad = hypot(Xc(i, j, l), Yc(i, j, l));
            Real ex = 0, ey = -1, ez = 0;
            if (l == 0 || l == oo + 1 || j == 0 || j == nn + 1) {
              bool zeta = l == 0 || l == oo + 1;
              Real sg = ((zeta ? l : j) == 0 ? -1 : 1) / std::sqrt(5.0);
              ex = sg * 2 * Xc(i, j, l) / rad;
              ey = sg * 2 * Yc(i, j, l) / rad;
              ez = sg * (zeta ? -1 : 1);
            }
            int p = i + (mm + 2) * (j + (nn + 2) * l);
            if (!(nx(p) * ex + ny(p) * ey + nz(p) * ez > 0.9))
              fail("RobinBC on a half turn, 3-D");
          }
    }

    // The discrete Gauss theorem on a sheared grid (see the 2-D one)
    {
      for (int l = 0; l <= o; ++l)
        for (int j = 0; j <= n; ++j)
          for (int i = 0; i <= m; ++i) {
            Real s = (Real)i / m, t = (Real)j / n, v = (Real)l / o;
            X(i, j, l) = A(0, 0) * s + A(0, 1) * t + A(0, 2) * v;
            Y(i, j, l) = A(1, 0) * s + A(1, 1) * t + A(1, 2) * v;
            Z(i, j, l) = A(2, 0) * s + A(2, 1) * t + A(2, 2) * v;
          }
      cube Xc, Yc, Zc;
      Curvilinear::grid(k, X, Y, Z, Xc, Yc, Zc);
      sp_mat L = Laplacian(k, X, Y, Z);
      sp_mat R = RobinBC(k, X, Y, Z, 0, 1);
      vec f = vectorise(exp(0.5 * Xc) % sin(1.2 * Yc + 0.3) % cos(0.8 * Zc));
      vec lf = L * f, df = R * f;
      cube l(lf.memptr(), m + 2, n + 2, o + 2);
      cube d(df.memptr(), m + 2, n + 2, o + 2);
      vec qa = weights(k, m), qb = weights(k, n), qc = weights(k, o);

      Real inside = 0, around = 0;
      for (int ll = 1; ll <= o; ++ll)
        for (int j = 1; j <= n; ++j)
          for (int i = 1; i <= m; ++i)
            inside += qa(i - 1) * qb(j - 1) * qc(ll - 1) * l(i, j, ll);
      inside *= std::abs(det(A)) / (m * n * o);
      for (int ll = 1; ll <= o; ++ll)
        for (int j = 1; j <= n; ++j)
          around += axi / (n * o) * qb(j - 1) * qc(ll - 1) *
                    (d(0, j, ll) + d(m + 1, j, ll));
      for (int ll = 1; ll <= o; ++ll)
        for (int i = 1; i <= m; ++i)
          around += aet / (m * o) * qa(i - 1) * qc(ll - 1) *
                    (d(i, 0, ll) + d(i, n + 1, ll));
      for (int j = 1; j <= n; ++j)
        for (int i = 1; i <= m; ++i)
          around += aze / (m * n) * qa(i - 1) * qb(j - 1) *
                    (d(i, j, 0) + d(i, j, o + 1));
      if (!(std::abs(inside - around) <= tol * std::abs(around)))
        fail("Gauss theorem, 3-D");
    }
  }

  cout << "\033[1;32mTest PASSED!\033[0m\n";
  return 0;
}
