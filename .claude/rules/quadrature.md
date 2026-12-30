---
paths:
  - "mole_MATLAB/{weights*,mimeticB}.m"
  - "mole_C++/{divergence,gradient,curvilinear,nonuniform,utils}.*"
  - "examples_MATLAB/integration1D.m"
  - "examples_C++/integration1D.cpp"
  - "tests_MATLAB/test18.m"
  - "tests_C++/test14.cpp"
---

## Quadrature weights

`Q'*f` integrates a scalar given at the centers, and `P'*(u.*v)` the dot
product of two vector fields given at the faces. They are the weights under
which the operators telescope: `Q'*(D*v)` is the flux of `v` through the
boundary and, in 1-D, `P'*(G*f) = f(end)-f(1)`, to roundoff and for any field.
Exact for polynomials of degree k−1 in each variable; order k.

| Grid | MATLAB | C++ |
|---|---|---|
| Cartesian | `weightsQ`, `weightsP` and their `2D`/`3D` versions, with the arguments of `div2D`/`div3D`, the trailing `bc` included | `Divergence::getQ()`, `Gradient::getP()`: those of the grid the operator was built on |
| Stretched | `weightsQNonUniform(k, edges)`, `weightsPNonUniform(k, centers)` and their `2D`/`3D` versions | `NonUniform::weightsQ(k, edges)`, `NonUniform::weightsP(k, centers)`; in 2-D/3-D one vector of ticks per axis, and `weightsP` takes the centers followed by the edges |
| Curved | `weightsQ2DCurv(k, X, Y)`, `weightsQ3DCurv(k, X, Y, Z)` | `Curvilinear::weightsQ(k, X, Y)`, `(k, X, Y, Z)` |

- **`Q` has the m+2 entries of a scalar, and is zero at the two boundary
  points**, which hold no cell. `mimeticB` does not depend on those two
  entries: the boundary rows of `div` are empty.
- **At k = 8 one cell weight near each end is negative** (−1.05·dx, the fourth
  cell): `Q` integrates, but it is not a norm there. `P` is positive for
  every k in 1-D only: in 2-D/3-D its faces take that weight of `Q`, and at
  k = 8 some are negative (72 of the 612 faces of 17×17 cells).
- **In 2-D/3-D a face weighs `P` along its normal times `Q` along the other
  axes**, so `weightsP2D`/`weightsP3D` and `getP()` need the 2k+1 cells of the
  divergence, one more than the gradient does.
- **Integration by parts is not exact.** `<D v, f>_Q + <v, G f>_P` is the
  boundary term to roundoff only when `f` or `v` is constant, and to order k
  otherwise: `mimeticB` is not just its two corner entries.
- **Stretched grids** carry the condition of the `NonUniform` operators: order
  k with the fields sampled at `interpolFacesToCentersG1D(k, m)*edges`, order
  2 at the midpoints. The ticks may run either way.
- **The sign of the weights is that of the whole grid, never `abs()` cell by
  cell.** On a rough grid the operators measure a negative size for some cells
  when k is high (points moved by 30 % of a cell: never at k = 2; at k = 8 in
  a third of the 1-D grids tried and in every 2-D and 3-D one), and the weight
  has to stay negative with it: `Q = q.*J` is what cancels the `1./J` of the
  operator. With `abs()` the sums stop telescoping (off by O(1)) and the
  weights no longer add up to the size of the grid. In 1-D the sign is
  `sign(ticks(end)-ticks(1))`. On curved grids it is that of the weights' own
  sum, which is the area (volume) of the grid, and not `f.s` of `curvFlux*`,
  the sign of the plain sum of the cells: in 3-D at k = 8, with every node
  moved by 30 %, `f.s` came out wrong on 8 of 20 random grids
  (`neumann3DCurv` points inward there; left alone, far outside any useful
  regime). `test18.m`/`test14.cpp` have one such grid.
- **Curved grids** use the areas (volumes) of the cells from `curvFlux2D`/
  `curvFlux3D`, the ones `lap*Curv` divides by, and not `jacobian2D`, which is
  at the nodes. So the sum of `lap2DCurv*f` is the boundary flux to roundoff;
  with `div2DCurv` it is so to order k only. There is no `P` for curved grids.
  A trailing `false` in `curvFlux2D(k, X, Y, false)` leaves out the flux
  matrices, which the areas do not need: the weights then cost between a
  tenth and a third of a Laplacian.
- **Do not measure the order on a uniform grid.** The error of an integral is
  one number, and it can cross zero between two grids: exp(x) at k = 4 shows a
  rate of 0.7 from 20 to 40 cells. `test18.m`/`test14.cpp` measure it on a
  stretched grid and on a curved one.
- **C++ computes the weights when asked**: the operators store only k, the
  cells and the steps. Storing the weights made small 1-D operators up to
  3.8× slower to build. `Utils::weights` solves for them by plain elimination,
  so `libmole` still calls no BLAS or LAPACK. Above 60 cells along an axis the
  ends come from the 60-cell solution and the middle is the step, which is
  what the weights are there to roundoff. MATLAB solves with `\` for every m.
