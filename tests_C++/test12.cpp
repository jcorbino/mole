/**
 * Accuracy of the curvilinear operators: the curvilinear constructors of
 * Divergence, Gradient, Laplacian and RobinBC
 *
 *   1. On a Cartesian grid they are the Cartesian operators, with the same
 *      sparsity
 *   2. On any grid, however rough, they are exact for linear fields
 *   3. On a smooth grid D and G converge with order k (at k = 8 as far as
 *      roundoff lets it show)
 *   4. Poisson's equation with a Robin condition on a quarter annulus, where
 *      the grid turns by 90 degrees, converges with order k
 */

#include "mole.h"
#include <iostream>

static void fail(const char *what) {
  cout << "\033[1;31mTest FAILED!\033[0m (" << what << ")\n";
  exit(1);
}

static Real reldiff(const sp_mat &A, const sp_mat &B) {
  return norm(A - B, "inf") / norm(B, "inf");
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
      if (reldiff(D, Dc) > tol || reldiff(G, Gc) > tol ||
          reldiff(L, Lc) > tol || reldiff(R, Rc) > tol ||
          D.n_nonzero != Dc.n_nonzero || G.n_nonzero != Gc.n_nonzero ||
          L.n_nonzero != Lc.n_nonzero || R.n_nonzero != Rc.n_nonzero)
        fail("Cartesian grid, 2-D");
    }

    // ---- 2. Linear fields on a rough grid whose boundary is a
    //         parallelogram, so that its normals are known ----
    for (int j = 0; j <= n; ++j)
      for (int i = 0; i <= m; ++i) {
        Real s = (Real)i / m, t = (Real)j / n;
        Real w = 0.5 * s * (1 - s) * t * (1 - t);
        Real xi = s + w * sin(12.9 * i + 78.2 * j);
        Real et = t + w * cos(39.3 * i - 11.1 * j);
        X(i, j) = 2 * xi + 0.6 * et;
        Y(i, j) = 0.3 * xi + 1.5 * et;
      }
    {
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

      // Outward unit normals of the two pairs of sides
      Real n1[2] = {1.5 / hypot(1.5, 0.6), -0.6 / hypot(1.5, 0.6)};
      Real n2[2] = {-0.3 / hypot(0.3, 2.0), 2.0 / hypot(0.3, 2.0)};
      Real dn1 = 2 * n1[0] - 3 * n1[1], dn2 = 2 * n2[0] - 3 * n2[1];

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
          if (std::abs(d(p) - dexact) > tol || std::abs(r(p) - rexact) > tol ||
              std::abs(l(p)) > tol * norm(L, "inf"))
            fail("linear fields, 2-D");
        }
      int nu = (m + 1) * n;
      for (u32 p = 0; p < g.n_elem; ++p)
        if (std::abs(g(p) - ((int)p < nu ? 2 : -3)) > tol)
          fail("gradient of a linear field, 2-D");
    }

    // ---- 3. Order of accuracy on a smooth grid ----
    {
      Real err[2][2];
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
        err[0][q] = abs(e.submat(1, 1, mm, nn)).max();

        vec g = G * vectorise(exp(0.5 * Xc) % sin(1.2 * Yc + 0.3));
        vec gexact =
            join_cols(vectorise(0.5 * exp(0.5 * Xu) % sin(1.2 * Yu + 0.3)),
                      vectorise(1.2 * exp(0.5 * Xv) % cos(1.2 * Yv + 0.3)));
        err[1][q] = abs(g - gexact).max();
      }
      // Written so that a NaN fails too. At k = 8 the finer grid is close to
      // roundoff and the observed rate stops near 7.
      if (!(log2(err[0][0] / err[0][1]) >= 0.85 * k &&
            log2(err[1][0] / err[1][1]) >= 0.85 * k))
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
        err[q] = abs(sol - vectorise(F)).max();
      }
      if (!(log2(err[0] / err[1]) >= k - 0.5))
        fail("Poisson's equation, 2-D");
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
      sp_mat D = Divergence(k, X, Y, Z), Dc = Divergence(k, m, n, o, dx, dy, dz);
      sp_mat G = Gradient(k, X, Y, Z), Gc = Gradient(k, m, n, o, dx, dy, dz);
      sp_mat L = Laplacian(k, X, Y, Z), Lc = Laplacian(k, m, n, o, dx, dy, dz);
      sp_mat R = RobinBC(k, X, Y, Z, 0.3, 1.7);
      sp_mat Rc = RobinBC(k, m, dx, n, dy, o, dz, 0.3, 1.7);
      if (reldiff(D, Dc) > tol || reldiff(G, Gc) > tol ||
          reldiff(L, Lc) > tol || reldiff(R, Rc) > tol ||
          D.n_nonzero != Dc.n_nonzero || G.n_nonzero != Gc.n_nonzero ||
          L.n_nonzero != Lc.n_nonzero || R.n_nonzero != Rc.n_nonzero)
        fail("Cartesian grid, 3-D");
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
      Curvilinear::grid(k, X, Y, Z, Xc, Yc, Zc, Xu, Yu, Zu, Xv, Yv, Zv, Xw,
                        Yw, Zw);
      sp_mat D = Divergence(k, X, Y, Z);
      sp_mat G = Gradient(k, X, Y, Z);
      sp_mat L = Laplacian(k, X, Y, Z);

      vec f = vectorise(1.5 + 2 * Xc - 3 * Yc + 0.5 * Zc);
      vec U = join_cols(
          join_cols(vectorise(2 + 3 * Xu - 1.5 * Yu + 0.7 * Zu),
                    vectorise(-1 + 0.5 * Xv + 4 * Yv - 2 * Zv)),
          vectorise(1 - Xw + 2 * Yw - 5 * Zw));
      vec d = D * U, g = G * f, l = L * f;

      for (int ll = 0; ll <= o + 1; ++ll)
        for (int j = 0; j <= n + 1; ++j)
          for (int i = 0; i <= m + 1; ++i) {
            int p = i + (m + 2) * (j + (n + 2) * ll);
            bool inner = i > 0 && i <= m && j > 0 && j <= n && ll > 0 && ll <= o;
            if (std::abs(d(p) - (inner ? 2 : 0)) > tol ||
                std::abs(l(p)) > tol * norm(L, "inf"))
              fail("linear fields, 3-D");
          }
      u32 nu = (m + 1) * n * o, nv = m * (n + 1) * o;
      for (u32 p = 0; p < g.n_elem; ++p) {
        Real exact = p < nu ? 2 : (p < nu + nv ? -3 : 0.5);
        if (std::abs(g(p) - exact) > tol)
          fail("gradient of a linear field, 3-D");
      }
    }
  }

  cout << "\033[1;32mTest PASSED!\033[0m\n";
  return 0;
}
