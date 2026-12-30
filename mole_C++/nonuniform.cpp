#include "nonuniform.h"
#include "divergence.h"
#include "gradient.h"
#include "mixedbc.h"

// ---------------------------------------------------------------------------
// Local helpers
// ---------------------------------------------------------------------------

namespace {

// F*x. Armadillo's own product of a sparse matrix and a dense one calls
// BLAS, which the library does not otherwise need; this one keeps it that way
vec times(const sp_mat &F, const vec &x) {
  vec v(F.n_rows, fill::zeros);
  for (sp_mat::const_iterator it = F.begin(); it != F.end(); ++it)
    v(it.row()) += (*it) * x(it.col());
  return v;
}

// The uniform operator F of unit step, with every row divided by the size
// that F itself measures for the ticks: the non-uniform operator
sp_mat perSize(const sp_mat &F, const vec &ticks) {
  const vec J = times(F, ticks);

  umat locations(2, F.n_nonzero);
  vec values(F.n_nonzero);
  uword e = 0;
  for (sp_mat::const_iterator it = F.begin(); it != F.end(); ++it, ++e) {
    locations(0, e) = it.row();
    locations(1, e) = it.col();
    values(e) = (1 / J(it.row())) * (*it);
  }

  // The entries of F come column by column: there is nothing to sort
  return sp_mat(locations, values, F.n_rows, F.n_cols, false);
}

// The n cells of an axis out of its n+2 centers: n by n+2
sp_mat cellsOfCenters(u32 n) {
  sp_mat S = speye(n + 2, n + 2);
  S.shed_row(0);
  S.shed_row(n);
  return S;
}

// The sign of the whole grid: 1 for increasing ticks, -1 for decreasing ones
Real direction(const vec &ticks) {
  const Real d = ticks(ticks.n_elem - 1) - ticks(0);
  return (Real)((d > 0) - (d < 0));
}

// A vector without its two ends
vec inner(const vec &v) { return v.subvec(1, v.n_elem - 2); }

// The boundary operator of an axis: a0*f + b0*df/dn at the first tick and
// a1*f + b1*df/dn at the last one, n being the outward normal
sp_mat ends(u16 k, const vec &ticks, Real a0, Real b0, Real a1, Real b1) {
  const sp_mat G = NonUniform::gradient(k, ticks);
  const uword m = G.n_rows - 1;

  // G is the derivative along the axis. The outward normal points along the
  // axis at the last tick, and against it at the first one; the other way
  // round if the ticks decrease
  const Real s = direction(ticks);
  const Real c0 = -(s * b0), c1 = s * b1;

  sp_mat BC(m + 2, m + 2);
  for (sp_mat::const_iterator it = G.begin(); it != G.end(); ++it) {
    if (it.row() == 0 && c0 != 0)
      BC(0, it.col()) = c0 * (*it);
    else if (it.row() == m && c1 != 0)
      BC(m + 1, it.col()) = c1 * (*it);
  }
  if (a0 != 0)
    BC(0, 0) += a0;
  if (a1 != 0)
    BC(m + 1, m + 1) += a1;

  return BC;
}

// The boundary operator of a 2-D grid out of those of its axes. The four
// corners belong to the sides of y
sp_mat sides(const sp_mat &Bm, const sp_mat &Bn) {
  const sp_mat Im = speye(Bm.n_rows, Bm.n_rows);
  sp_mat In = speye(Bn.n_rows, Bn.n_rows);

  In.at(0, 0) = 0;
  In.at(Bn.n_rows - 1, Bn.n_rows - 1) = 0;

  const sp_mat BC1 = Utils::spkron(In, Bm);
  const sp_mat BC2 = Utils::spkron(Bn, Im);

  return BC1 + BC2;
}

// The same in 3-D. The edges and the corners belong to the sides of z
// first, and to those of y next
sp_mat sides(const sp_mat &Bm, const sp_mat &Bn, const sp_mat &Bo) {
  const sp_mat Im = speye(Bm.n_rows, Bm.n_rows);
  const sp_mat In = speye(Bn.n_rows, Bn.n_rows);
  sp_mat Io = speye(Bo.n_rows, Bo.n_rows);

  Io.at(0, 0) = 0;
  Io.at(Bo.n_rows - 1, Bo.n_rows - 1) = 0;

  sp_mat In2 = In;
  In2.at(0, 0) = 0;
  In2.at(Bn.n_rows - 1, Bn.n_rows - 1) = 0;

  const sp_mat BC1 = Utils::spkron(Utils::spkron(Io, In2), Bm);
  const sp_mat BC2 = Utils::spkron(Utils::spkron(Io, Bn), Im);
  const sp_mat BC3 = Utils::spkron(Utils::spkron(Bo, In), Im);

  return BC1 + BC2 + BC3;
}

// The coefficients a and b of one side of a mixed boundary condition
void coefficients(const std::string &type, const std::vector<Real> &coeffs,
                  Real &a, Real &b) {
  MixedBC::check(type, coeffs);

  a = b = 0;
  if (type == "Dirichlet") {
    a = coeffs[0];
  } else if (type == "Neumann") {
    b = coeffs[0];
  } else {
    a = coeffs[0];
    b = coeffs[1];
  }
}

} // namespace

// ---------------------------------------------------------------------------
// Divergence
// ---------------------------------------------------------------------------

// 1-D non-uniform divergence
sp_mat NonUniform::divergence(u16 k, const vec &xticks) {
  assert(xticks.n_elem >= 2u * k + 2 &&
         "The divergence takes the edges of at least 2k+1 cells");

  // The uniform operator of unit step
  const Divergence D(k, xticks.n_elem - 1, 1.0);

  return perSize(D, xticks);
}

// 2-D non-uniform divergence
sp_mat NonUniform::divergence(u16 k, const vec &xticks, const vec &yticks) {
  const sp_mat Dx = divergence(k, xticks);
  const sp_mat Dy = divergence(k, yticks);

  const sp_mat Im = cellsOfCenters(Dx.n_cols - 1).t();
  const sp_mat In = cellsOfCenters(Dy.n_cols - 1).t();

  // Dimensions = (m+2)*(n+2), 2*m*n+m+n
  return Utils::spjoin_rows(Utils::spkron(In, Dx), Utils::spkron(Dy, Im));
}

// 3-D non-uniform divergence
sp_mat NonUniform::divergence(u16 k, const vec &xticks, const vec &yticks,
                              const vec &zticks) {
  const sp_mat Dx = divergence(k, xticks);
  const sp_mat Dy = divergence(k, yticks);
  const sp_mat Dz = divergence(k, zticks);

  const sp_mat Im = cellsOfCenters(Dx.n_cols - 1).t();
  const sp_mat In = cellsOfCenters(Dy.n_cols - 1).t();
  const sp_mat Io = cellsOfCenters(Dz.n_cols - 1).t();

  // Dimensions = (m+2)*(n+2)*(o+2), 3*m*n*o+m*n+m*o+n*o
  return Utils::spjoin_rows(Utils::spkron(Utils::spkron(Io, In), Dx),
                            Utils::spkron(Utils::spkron(Io, Dy), Im),
                            Utils::spkron(Utils::spkron(Dz, In), Im));
}

// ---------------------------------------------------------------------------
// Gradient
// ---------------------------------------------------------------------------

// 1-D non-uniform gradient
sp_mat NonUniform::gradient(u16 k, const vec &xticks) {
  assert(xticks.n_elem >= 2u * k + 2 &&
         "The gradient takes the centers of at least 2k cells, with the two "
         "boundaries");

  // The uniform operator of unit step
  const Gradient G(k, xticks.n_elem - 2, 1.0);

  return perSize(G, xticks);
}

// 2-D non-uniform gradient
sp_mat NonUniform::gradient(u16 k, const vec &xticks, const vec &yticks) {
  const sp_mat Gx = gradient(k, xticks);
  const sp_mat Gy = gradient(k, yticks);

  const sp_mat Im = cellsOfCenters(Gx.n_rows - 1);
  const sp_mat In = cellsOfCenters(Gy.n_rows - 1);

  // Dimensions = 2*m*n+m+n, (m+2)*(n+2)
  return Utils::spjoin_cols(Utils::spkron(In, Gx), Utils::spkron(Gy, Im));
}

// 3-D non-uniform gradient
sp_mat NonUniform::gradient(u16 k, const vec &xticks, const vec &yticks,
                            const vec &zticks) {
  const sp_mat Gx = gradient(k, xticks);
  const sp_mat Gy = gradient(k, yticks);
  const sp_mat Gz = gradient(k, zticks);

  const sp_mat Im = cellsOfCenters(Gx.n_rows - 1);
  const sp_mat In = cellsOfCenters(Gy.n_rows - 1);
  const sp_mat Io = cellsOfCenters(Gz.n_rows - 1);

  // Dimensions = 3*m*n*o+m*n+m*o+n*o, (m+2)*(n+2)*(o+2)
  return Utils::spjoin_cols(Utils::spkron(Utils::spkron(Io, In), Gx),
                            Utils::spkron(Utils::spkron(Io, Gy), Im),
                            Utils::spkron(Utils::spkron(Gz, In), Im));
}

// ---------------------------------------------------------------------------
// Boundary operators
// ---------------------------------------------------------------------------

// 1-D non-uniform Robin BC operator
sp_mat NonUniform::robinBC(u16 k, const vec &xticks, Real a, Real b) {
  return ends(k, xticks, a, b, a, b);
}

// 2-D non-uniform Robin BC operator
sp_mat NonUniform::robinBC(u16 k, const vec &xticks, const vec &yticks, Real a,
                           Real b) {
  return sides(robinBC(k, xticks, a, b), robinBC(k, yticks, a, b));
}

// 3-D non-uniform Robin BC operator
sp_mat NonUniform::robinBC(u16 k, const vec &xticks, const vec &yticks,
                           const vec &zticks, Real a, Real b) {
  return sides(robinBC(k, xticks, a, b), robinBC(k, yticks, a, b),
               robinBC(k, zticks, a, b));
}

// 1-D non-uniform mixed BC operator
sp_mat NonUniform::mixedBC(u16 k, const vec &xticks, const std::string &left,
                           const std::vector<Real> &coeffs_left,
                           const std::string &right,
                           const std::vector<Real> &coeffs_right) {
  // Both sides are checked before anything is built
  Real a0, b0, a1, b1;
  coefficients(left, coeffs_left, a0, b0);
  coefficients(right, coeffs_right, a1, b1);

  return ends(k, xticks, a0, b0, a1, b1);
}

// 2-D non-uniform mixed BC operator
sp_mat NonUniform::mixedBC(
    u16 k, const vec &xticks, const vec &yticks, const std::string &left,
    const std::vector<Real> &coeffs_left, const std::string &right,
    const std::vector<Real> &coeffs_right, const std::string &bottom,
    const std::vector<Real> &coeffs_bottom, const std::string &top,
    const std::vector<Real> &coeffs_top) {
  return sides(mixedBC(k, xticks, left, coeffs_left, right, coeffs_right),
               mixedBC(k, yticks, bottom, coeffs_bottom, top, coeffs_top));
}

// 3-D non-uniform mixed BC operator
sp_mat NonUniform::mixedBC(
    u16 k, const vec &xticks, const vec &yticks, const vec &zticks,
    const std::string &left, const std::vector<Real> &coeffs_left,
    const std::string &right, const std::vector<Real> &coeffs_right,
    const std::string &bottom, const std::vector<Real> &coeffs_bottom,
    const std::string &top, const std::vector<Real> &coeffs_top,
    const std::string &front, const std::vector<Real> &coeffs_front,
    const std::string &back, const std::vector<Real> &coeffs_back) {
  return sides(mixedBC(k, xticks, left, coeffs_left, right, coeffs_right),
               mixedBC(k, yticks, bottom, coeffs_bottom, top, coeffs_top),
               mixedBC(k, zticks, front, coeffs_front, back, coeffs_back));
}

// ---------------------------------------------------------------------------
// Quadrature weights
// ---------------------------------------------------------------------------

// Weights of the m+2 centers of a 1-D non-uniform grid
vec NonUniform::weightsQ(u16 k, const vec &xticks) {
  assert(xticks.n_elem >= 2u * k + 2 &&
         "The weights Q take the edges of at least 2k+1 cells");

  const Divergence D(k, xticks.n_elem - 1, 1.0);

  // Size of the cells, with the uniform operator and the ticks. Decreasing
  // ticks are taken with the opposite sign: the sign is that of the whole
  // grid and not of each cell, so that the weight of a cell and the size
  // that the divergence divides by go together
  return D.getQ() % (direction(xticks) * times(D, xticks));
}

// Weights of the (m+2)(n+2) centers of a 2-D non-uniform grid
vec NonUniform::weightsQ(u16 k, const vec &xticks, const vec &yticks) {
  const vec Qm = weightsQ(k, xticks);
  const vec Qn = weightsQ(k, yticks);

  return kron(Qn, Qm);
}

// Weights of the (m+2)(n+2)(o+2) centers of a 3-D non-uniform grid
vec NonUniform::weightsQ(u16 k, const vec &xticks, const vec &yticks,
                         const vec &zticks) {
  const vec Qm = weightsQ(k, xticks);
  const vec Qn = weightsQ(k, yticks);
  const vec Qo = weightsQ(k, zticks);

  return kron(Qo, kron(Qn, Qm));
}

// Weights of the m+1 edges of a 1-D non-uniform grid
vec NonUniform::weightsP(u16 k, const vec &xticks) {
  assert(xticks.n_elem >= 2u * k + 2 &&
         "The weights P take the centers of at least 2k cells, with the two "
         "boundaries");

  const Gradient G(k, xticks.n_elem - 2, 1.0);

  // Spacing of the centers, with the uniform operator and the ticks, and the
  // sign of the whole grid: see weightsQ
  return G.getP() % (direction(xticks) * times(G, xticks));
}

// Weights of the faces of a 2-D non-uniform grid
vec NonUniform::weightsP(u16 k, const vec &xticks, const vec &yticks,
                         const vec &xedges, const vec &yedges) {
  assert(xticks.n_elem == xedges.n_elem + 1 &&
         yticks.n_elem == yedges.n_elem + 1 &&
         "m cells along an axis have m+2 cell centers and m+1 edges");

  // Weights of the edges and of the cells along each axis
  const vec pm = weightsP(k, xticks);
  const vec pn = weightsP(k, yticks);
  const vec qm = inner(weightsQ(k, xedges));
  const vec qn = inner(weightsQ(k, yedges));

  return join_cols(kron(qn, pm), kron(pn, qm));
}

// Weights of the faces of a 3-D non-uniform grid
vec NonUniform::weightsP(u16 k, const vec &xticks, const vec &yticks,
                         const vec &zticks, const vec &xedges,
                         const vec &yedges, const vec &zedges) {
  assert(xticks.n_elem == xedges.n_elem + 1 &&
         yticks.n_elem == yedges.n_elem + 1 &&
         zticks.n_elem == zedges.n_elem + 1 &&
         "m cells along an axis have m+2 cell centers and m+1 edges");

  // Weights of the edges and of the cells along each axis
  const vec pm = weightsP(k, xticks);
  const vec pn = weightsP(k, yticks);
  const vec po = weightsP(k, zticks);
  const vec qm = inner(weightsQ(k, xedges));
  const vec qn = inner(weightsQ(k, yedges));
  const vec qo = inner(weightsQ(k, zedges));

  return join_cols(kron(qo, kron(qn, pm)), kron(qo, kron(pn, qm)),
                   kron(po, kron(qn, qm)));
}
