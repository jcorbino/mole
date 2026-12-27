#include "gradient.h"
#include "divergence.h"
#include <vector>

namespace {

// Interior (staggered) mimetic stencil S, with cell offsets offS relative to
// the face (row) index. Face i lies between cells i-1 and i, so offset 0 is
// cell i. These are the same coefficients the standard operator uses on its
// interior rows, just expressed as offsets so they can be wrapped.
void periodicGradStencil(u16 k, std::vector<Real> &S, std::vector<int> &offS) {
  switch (k) {
  case 2:
    S = {-1.0, 1.0};
    offS = {-1, 0};
    break;
  case 4:
    S = {1.0 / 24.0, -9.0 / 8.0, 9.0 / 8.0, -1.0 / 24.0};
    offS = {-2, -1, 0, 1};
    break;
  case 6:
    S = {-3.0 / 640.0, 25.0 / 384.0,  -75.0 / 64.0,
         75.0 / 64.0,  -25.0 / 384.0, 3.0 / 640.0};
    offS = {-3, -2, -1, 0, 1, 2};
    break;
  case 8:
    S = {5.0 / 7168.0,    -49.0 / 5120.0,  245.0 / 3072.0, -1225.0 / 1024.0,
         1225.0 / 1024.0, -245.0 / 3072.0, 49.0 / 5120.0,  -5.0 / 7168.0};
    offS = {-4, -3, -2, -1, 0, 1, 2, 3};
    break;
  }
}

// Wrap a cell index into [0, m-1] with period m.
u32 wrapCell(int p, u32 m) {
  const int mm = static_cast<int>(m);
  while (p < 0)
    p += mm;
  while (p >= mm)
    p -= mm;
  return static_cast<u32>(p);
}

} // namespace

// 1-D Constructor
Gradient::Gradient(u16 k, u32 m, Real dx, bool periodic)
    : sp_mat(m + 1, m + 2), order(k), wraps(periodic), cells{m}, steps{dx} {
  assert(!(k % 2));
  assert(k > 1 && k < 9);
  assert(m >= 2 * k);

  if (periodic) {
    std::vector<Real> S;
    std::vector<int> offS;
    periodicGradStencil(k, S, offS);

    // Every face row uses the interior stencil, wrapped across the seam. The
    // first and last rows come out identical (same physical point), and
    // columns 0 and m+1 are never touched: a periodic problem carries no
    // independent boundary unknowns.
    for (u32 i = 0; i < m + 1; i++)
      for (size_t t = 0; t < S.size(); t++)
        at(i, wrapCell(static_cast<int>(i) + offS[t], m) + 1) += S[t];

    // Scaling
    *this /= dx;
    return;
  }

  switch (k) {
  case 2:
    // A
    at(0, 0) = -8.0 / 3.0;
    at(0, 1) = 3.0;
    at(0, 2) = -1.0 / 3.0;
    // A'
    at(m, m + 1) = 8.0 / 3.0;
    at(m, m) = -3.0;
    at(m, m - 1) = 1.0 / 3.0;
    // Middle
    for (u32 i = 1; i < m; i++) {
      at(i, i) = -1.0;
      at(i, i + 1) = 1.0;
    }
    break;
  case 4:
    // A
    at(0, 0) = -352.0 / 105.0;
    at(0, 1) = 35.0 / 8.0;
    at(0, 2) = -35.0 / 24.0;
    at(0, 3) = 21.0 / 40.0;
    at(0, 4) = -5.0 / 56.0;
    at(1, 0) = 16.0 / 105.0;
    at(1, 1) = -31.0 / 24.0;
    at(1, 2) = 29.0 / 24.0;
    at(1, 3) = -3.0 / 40.0;
    at(1, 4) = 1.0 / 168.0;
    // A'
    at(m, m + 1) = 352.0 / 105.0;
    at(m, m) = -35.0 / 8.0;
    at(m, m - 1) = 35.0 / 24.0;
    at(m, m - 2) = -21.0 / 40.0;
    at(m, m - 3) = 5.0 / 56.0;
    at(m - 1, m + 1) = -16.0 / 105.0;
    at(m - 1, m) = 31.0 / 24.0;
    at(m - 1, m - 1) = -29.0 / 24.0;
    at(m - 1, m - 2) = 3.0 / 40.0;
    at(m - 1, m - 3) = -1.0 / 168.0;
    // Middle
    for (u32 i = 2; i < m - 1; i++) {
      at(i, i - 1) = 1.0 / 24.0;
      at(i, i) = -9.0 / 8.0;
      at(i, i + 1) = 9.0 / 8.0;
      at(i, i + 2) = -1.0 / 24.0;
    }
    break;
  case 6:
    // A
    at(0, 0) = -13016.0 / 3465.0;
    at(0, 1) = 693.0 / 128.0;
    at(0, 2) = -385.0 / 128.0;
    at(0, 3) = 693.0 / 320.0;
    at(0, 4) = -495.0 / 448.0;
    at(0, 5) = 385.0 / 1152.0;
    at(0, 6) = -63.0 / 1408.0;
    at(1, 0) = 496.0 / 3465.0;
    at(1, 1) = -811.0 / 640.0;
    at(1, 2) = 449.0 / 384.0;
    at(1, 3) = -29.0 / 960.0;
    at(1, 4) = -11.0 / 448.0;
    at(1, 5) = 13.0 / 1152.0;
    at(1, 6) = -37.0 / 21120.0;
    at(2, 0) = -8.0 / 385.0;
    at(2, 1) = 179.0 / 1920.0;
    at(2, 2) = -153.0 / 128.0;
    at(2, 3) = 381.0 / 320.0;
    at(2, 4) = -101.0 / 1344.0;
    at(2, 5) = 1.0 / 128.0;
    at(2, 6) = -3.0 / 7040.0;
    // A'
    at(m, m + 1) = 13016.0 / 3465.0;
    at(m, m) = -693.0 / 128.0;
    at(m, m - 1) = 385.0 / 128.0;
    at(m, m - 2) = -693.0 / 320.0;
    at(m, m - 3) = 495.0 / 448.0;
    at(m, m - 4) = -385.0 / 1152.0;
    at(m, m - 5) = 63.0 / 1408.0;
    at(m - 1, m + 1) = -496.0 / 3465.0;
    at(m - 1, m) = 811.0 / 640.0;
    at(m - 1, m - 1) = -449.0 / 384.0;
    at(m - 1, m - 2) = 29.0 / 960.0;
    at(m - 1, m - 3) = 11.0 / 448.0;
    at(m - 1, m - 4) = -13.0 / 1152.0;
    at(m - 1, m - 5) = 37.0 / 21120.0;
    at(m - 2, m + 1) = 8.0 / 385.0;
    at(m - 2, m) = -179.0 / 1920.0;
    at(m - 2, m - 1) = 153.0 / 128.0;
    at(m - 2, m - 2) = -381.0 / 320.0;
    at(m - 2, m - 3) = 101.0 / 1344.0;
    at(m - 2, m - 4) = -1.0 / 128.0;
    at(m - 2, m - 5) = 3.0 / 7040.0;
    // Middle
    for (u32 i = 3; i < m - 2; i++) {
      at(i, i - 2) = -3.0 / 640.0;
      at(i, i - 1) = 25.0 / 384.0;
      at(i, i) = -75.0 / 64.0;
      at(i, i + 1) = 75.0 / 64.0;
      at(i, i + 2) = -25.0 / 384.0;
      at(i, i + 3) = 3.0 / 640.0;
    }
    break;
  case 8:
    // A
    at(0, 0) = -182144.0 / 45045.0;
    at(0, 1) = 6435.0 / 1024.0;
    at(0, 2) = -5005.0 / 1024.0;
    at(0, 3) = 27027.0 / 5120.0;
    at(0, 4) = -32175.0 / 7168.0;
    at(0, 5) = 25025.0 / 9216.0;
    at(0, 6) = -12285.0 / 11264.0;
    at(0, 7) = 3465.0 / 13312.0;
    at(0, 8) = -143.0 / 5120.0;
    at(1, 0) = 86048.0 / 675675.0;
    at(1, 1) = -131093.0 / 107520.0;
    at(1, 2) = 49087.0 / 46080.0;
    at(1, 3) = 10973.0 / 76800.0;
    at(1, 4) = -4597.0 / 21504.0;
    at(1, 5) = 4019.0 / 27648.0;
    at(1, 6) = -10331.0 / 168960.0;
    at(1, 7) = 2983.0 / 199680.0;
    at(1, 8) = -2621.0 / 1612800.0;
    at(2, 0) = -3776.0 / 225225.0;
    at(2, 1) = 8707.0 / 107520.0;
    at(2, 2) = -17947.0 / 15360.0;
    at(2, 3) = 29319.0 / 25600.0;
    at(2, 4) = -533.0 / 21504.0;
    at(2, 5) = -263.0 / 9216.0;
    at(2, 6) = 903.0 / 56320.0;
    at(2, 7) = -283.0 / 66560.0;
    at(2, 8) = 257.0 / 537600.0;
    at(3, 0) = 32.0 / 9009.0;
    at(3, 1) = -543.0 / 35840.0;
    at(3, 2) = 265.0 / 3072.0;
    at(3, 3) = -1233.0 / 1024.0;
    at(3, 4) = 8625.0 / 7168.0;
    at(3, 5) = -775.0 / 9216.0;
    at(3, 6) = 639.0 / 56320.0;
    at(3, 7) = -15.0 / 13312.0;
    at(3, 8) = 1.0 / 21504.0;
    // A'
    at(m, m + 1) = 182144.0 / 45045.0;
    at(m, m) = -6435.0 / 1024.0;
    at(m, m - 1) = 5005.0 / 1024.0;
    at(m, m - 2) = -27027.0 / 5120.0;
    at(m, m - 3) = 32175.0 / 7168.0;
    at(m, m - 4) = -25025.0 / 9216.0;
    at(m, m - 5) = 12285.0 / 11264.0;
    at(m, m - 6) = -3465.0 / 13312.0;
    at(m, m - 7) = 143.0 / 5120.0;
    at(m - 1, m + 1) = -86048.0 / 675675.0;
    at(m - 1, m) = 131093.0 / 107520.0;
    at(m - 1, m - 1) = -49087.0 / 46080.0;
    at(m - 1, m - 2) = -10973.0 / 76800.0;
    at(m - 1, m - 3) = 4597.0 / 21504.0;
    at(m - 1, m - 4) = -4019.0 / 27648.0;
    at(m - 1, m - 5) = 10331.0 / 168960.0;
    at(m - 1, m - 6) = -2983.0 / 199680.0;
    at(m - 1, m - 7) = 2621.0 / 1612800.0;
    at(m - 2, m + 1) = 3776.0 / 225225.0;
    at(m - 2, m) = -8707.0 / 107520.0;
    at(m - 2, m - 1) = 17947.0 / 15360.0;
    at(m - 2, m - 2) = -29319.0 / 25600.0;
    at(m - 2, m - 3) = 533.0 / 21504.0;
    at(m - 2, m - 4) = 263.0 / 9216.0;
    at(m - 2, m - 5) = -903.0 / 56320.0;
    at(m - 2, m - 6) = 283.0 / 66560.0;
    at(m - 2, m - 7) = -257.0 / 537600.0;
    at(m - 3, m + 1) = -32.0 / 9009.0;
    at(m - 3, m) = 543.0 / 35840.0;
    at(m - 3, m - 1) = -265.0 / 3072.0;
    at(m - 3, m - 2) = 1233.0 / 1024.0;
    at(m - 3, m - 3) = -8625.0 / 7168.0;
    at(m - 3, m - 4) = 775.0 / 9216.0;
    at(m - 3, m - 5) = -639.0 / 56320.0;
    at(m - 3, m - 6) = 15.0 / 13312.0;
    at(m - 3, m - 7) = -1.0 / 21504.0;
    // Middle
    for (u32 i = 4; i < m - 3; i++) {
      at(i, i - 3) = 5.0 / 7168.0;
      at(i, i - 2) = -49.0 / 5120.0;
      at(i, i - 1) = 245.0 / 3072.0;
      at(i, i) = -1225.0 / 1024.0;
      at(i, i + 1) = 1225.0 / 1024.0;
      at(i, i + 2) = -245.0 / 3072.0;
      at(i, i + 3) = 49.0 / 5120.0;
      at(i, i + 4) = -5.0 / 7168.0;
    }
    break;
  }

  // Scaling
  *this /= dx;
}

// 2-D Constructor
Gradient::Gradient(u16 k, u32 m, u32 n, Real dx, Real dy, bool periodic) {
  Gradient Gx(k, m, dx, periodic);
  Gradient Gy(k, n, dy, periodic);

  sp_mat Im = speye(m + 2, m + 2);
  sp_mat In = speye(n + 2, n + 2);

  Im.shed_row(0);
  Im.shed_row(m);
  In.shed_row(0);
  In.shed_row(n);

  sp_mat G1 = Utils::spkron(In, Gx);
  sp_mat G2 = Utils::spkron(Gy, Im);

  // Dimensions = 2*m*n+m+n, (m+2)*(n+2)
  *this = Utils::spjoin_cols(G1, G2);

  order = k;
  wraps = periodic;
  cells = {m, n};
  steps = {dx, dy};
}

// 3-D Constructor
Gradient::Gradient(u16 k, u32 m, u32 n, u32 o, Real dx, Real dy, Real dz,
                   bool periodic) {
  Gradient Gx(k, m, dx, periodic);
  Gradient Gy(k, n, dy, periodic);
  Gradient Gz(k, o, dz, periodic);

  sp_mat Im = speye(m + 2, m + 2);
  sp_mat In = speye(n + 2, n + 2);
  sp_mat Io = speye(o + 2, o + 2);

  Im.shed_row(0);
  Im.shed_row(m);
  In.shed_row(0);
  In.shed_row(n);
  Io.shed_row(0);
  Io.shed_row(o);

  sp_mat G1 = Utils::spkron(Utils::spkron(Io, In), Gx);
  sp_mat G2 = Utils::spkron(Utils::spkron(Io, Gy), Im);
  sp_mat G3 = Utils::spkron(Utils::spkron(Gz, In), Im);

  // Dimensions = 3*m*n*o+m*n+m*o+n*o, (m+2)*(n+2)*(o+2)
  *this = Utils::spjoin_cols(G1, G2, G3);

  order = k;
  wraps = periodic;
  cells = {m, n, o};
  steps = {dx, dy, dz};
}

// Weights of the m+1 faces of a one-dimensional grid
vec Gradient::weights(u16 k, u32 m, Real dx, bool periodic) {
  vec p(m + 1);

  if (periodic) {
    // Every face row is the same stencil, wrapped around the domain. The
    // first face and the last are the same point, and share its weight
    p.fill(dx);
    p(0) = p(m) = dx / 2;
  } else if (m <= 60) {
    p = dx * Utils::weights(Gradient(k, m, 1.0));
  } else {
    // Away from the two ends the weights are the step to roundoff whatever m
    // is, so a long grid takes its ends from one of 60 cells
    const vec e = weights(k, 60, dx, false);
    p.fill(dx);
    p.head(30) = e.head(30);
    p.tail(30) = e.tail(30);
  }

  return p;
}

// Returns weights. A face is a node along the axis it is normal to and a cell
// center along the others: its weight is the product of those
vec Gradient::getP() const {
  const size_t d = cells.size();

  if (d == 0)
    return vec();
  if (d == 1)
    return weights(order, cells[0], steps[0], wraps);

  // The weights of the cells are the divergence's, which needs one more cell
  // than the gradient does
  for (size_t a = 0; a < d; ++a) {
    assert(cells[a] > 2u * order &&
           "The weights need 2k+1 cells along each axis");
    if (!(cells[a] > 2u * order))
      return vec();
  }

  std::vector<vec> p(d), q(d);
  for (size_t a = 0; a < d; ++a) {
    p[a] = weights(order, cells[a], steps[a], wraps);
    q[a] = Divergence::weights(order, cells[a], steps[a], wraps)
               .subvec(1, cells[a]);
  }

  if (d == 2)
    return join_cols(kron(q[1], p[0]), kron(p[1], q[0]));
  return join_cols(kron(q[2], kron(q[1], p[0])), kron(q[2], kron(p[1], q[0])),
                   kron(p[2], kron(q[1], q[0])));
}
