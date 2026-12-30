---
paths:
  - "mole_MATLAB/*Curv*.m"
  - "mole_MATLAB/curv*.m"
  - "mole_MATLAB/{jacobian2D,jacobian3D,ttm}.m"
  - "mole_C++/{curvilinear,robinbc}.*"
  - "examples_MATLAB/*Curv*.m"
  - "examples_C++/*Curv*.cpp"
  - "tests_MATLAB/test7.m"
  - "tests_C++/test12.cpp"
---

## Curvilinear operators

`div2DCurv`/`grad2DCurv`/`div3DCurv`/`grad3DCurv` take the **nodal** grid as
`meshgrid` arrays (`[n, m] = size(X)`, so m nodes along ξ) and use the chain
rule on **Cartesian components**: `U` (x-component) on the ξ-faces, `V` on the
η-faces. They are order k, reduce to `div2D`/`grad2D` on a Cartesian grid and to
the `NonUniform` operators on a tensor-product one, with the same sparsity. They
need at least 2k+2 **nodes** per axis (2k+1 cells, as `div` does); `grid2DCurv`/
`grid3DCurv` assert it.

- **The Jacobian is operator-consistent.** `curvChainRule` gets every metric by
  applying the operator that differentiates the field to the coordinates of the
  points the field lives on. That is what makes the operators exact for linear
  fields on any grid; do not replace it with metrics computed elsewhere and
  interpolated — that is what capped the old ones at 1st/2nd order.
- **Sample fields on `grid2DCurv`/`grid3DCurv`**, or on the analytic mapping.
  Averaging neighboring nodes gives 2nd order at best, 1st for the gradient at
  boundary faces. The staggered points are interpolated at order k+2 on purpose:
  at order k a field sampled on the analytic mapping loses an order at the boundary.
- A derivative across the grid lines uses the scalar's boundary values on
  interior lines (`Tg`) and skips the corners on boundary lines (`Tb`). Dropping
  the boundary values everywhere makes `D*G` violently unstable.
- **Where `G` is one-sided, the cross-term interpolation mirrors it**
  (`mole_mirror` in `curvOperators1D`: `G*f = I*f'` on the row's stencil), and
  `Tb` is order k+2. With the plain interpolation there, `D*G` on a turned grid
  has an eigenvalue with positive real part for every k; mirrored, it is gone
  for k = 2, 4 (k ≥ 6 still has one). Doing the same to the divergence gains
  nothing, and raising the order of *all* cross terms makes `D*G` worse.
- **Solve with `lap2DCurv`/`lap3DCurv`, not `D*G`.** `D` and `G` exchange
  Cartesian components on logical faces, so where the grid is turned ~90° from
  the axes `D*G` is built from wide stencils only: nearly singular when a row of
  cell centers sits exactly there (half annulus, even number of nodes along θ).
  That is the formulation, not the metrics. The `lap` operators take the flux
  across each face instead (area vectors from the nodes, in curl form in 3-D so
  every cell is closed), are as compact as `lap2D`/`lap3D` at any angle, and
  had no eigenvalue with non-negative real part on any grid tried, k = 2–8.
- **`neumann2DCurv(k, X, Y, b)`/`neumann3DCurv`** give `b` times the derivative
  along the true outward normal at the boundary centers (corners and edges
  follow `robinBC2D`/`robinBC3D`), from the grid and not from `G`: `G` holds one
  Cartesian component per face, which is the normal derivative only on a
  boundary aligned with the axes. For Robin add `robinBC2D(k, m-1, 1, n-1, 1, a, 0)`.
  - **At a boundary face the row is the flux that `lap*Curv` takes the
    divergence of**, over the area of the face: `curvFlux2D`/`curvFlux3D` build
    it once for both. The discrete Gauss theorem then holds to roundoff (the
    Laplacian summed over the cells with the weights `Q` is the normal
    derivative summed over the boundary; `test7.m`/`test12.cpp` check it on a
    sheared grid). A chain rule of its own, as before, misses it by the
    truncation error, and on smooth skewed grids the Poisson error with a
    normal-derivative condition was typically 1.1–6× larger (in a handful of
    cases 3–13 % smaller; equal on orthogonal grids).
  - **A corner (an edge, in 3-D) reads its own value only through the one-sided
    `G` row across the boundary**; along the boundary the derivative leaves it
    out (`Tc` in `curvOperators1D`). With `G` rows both ways the two
    coefficients of the corner cancel on a skewed grid, and nothing else reads
    a corner: on a parallelogram sheared by 45° with as many cells along ξ as
    along η the system was singular as soon as one side had a pure normal
    derivative. `Tc` is an extrapolation, so on a curved skewed boundary the
    normal derivative at the corners themselves is 5–20× less accurate than
    with `G` (same order); `L` and the face rows never read those points, and
    the solution there came out within about 2× either way.
  - **The normal at a corner (an edge, in 3-D) takes its sense from the grid.**
    `Tc` extrapolates, and on uneven boundary nodes the tangent it gives can
    come out reversed, and the normal with it: on a straight side whose
    spacing doubles after two cells, two of the four corners pointed inward
    for k ≥ 4, and with the nodes of 30 uniform cells rounded to two decimals
    all four did for k ≥ 6 (none at k = 2). The chain rule is exact for linear
    fields along whatever unit vector it is given, so only the sense is set:
    that of the edge of the grid that ends at the corner in 2-D, and of the
    area vector of the boundary face next to the point in 3-D. It has to be
    *that* edge or face: where the boundary makes a half turn, the far end of
    the side runs the other way (`test7.m`/`test12.cpp` have such grids). The
    face rows are left alone: they are the flux that `lap*Curv` uses. No
    other row reads the values at the corners (on the edges), so a reversed
    normal spoiled those values and nothing else: with the spacing doubled
    after two cells at k = 4, an error of 1.2e-2 at the corners against
    8.6e-5 everywhere else, the same as with the right normal. With every
    node of a 3-D grid moved, the tangents that `Tc` extrapolates along the
    edges are poor at k ≥ 4, in direction and not only in sense: with the
    nodes moved by 5 % of a cell at k = 4, 76 of 960 edge rows are more than
    60° off (88 before). A few of those still point into the cell next to
    them (1 at 5 %, 68 at 30 %; before, 30 and 348): they lie almost along
    the boundary, where neither sense is right.
  - Still unstable with a normal-derivative condition: a skew of about 63° at
    k ≥ 6 (before: k ≥ 4). The rows cost about half a Laplacian to assemble.
- **A stretching whose slope vanishes at a wall is out** (cosine
  clustering). The Jacobian measured at the boundary faces is zero to the
  order of the operators and negative at k = 4, 8, and `lap2DCurv`/
  `lap3DCurv` with Dirichlet conditions then have a positive eigenvalue,
  1.3e9 at k = 4 on 20 cells. The numbers, the way out (mix in 10 % of the
  uniform grid) and the check are in `non-uniform.md`; here the centers to
  check are those of `grid2DCurv`/`grid3DCurv`.
- **C++ port** (`mole_C++/curvilinear.{h,cpp}`): the operators are extra
  constructors, `Divergence(k, X, Y)`, `Gradient(k, X, Y)`, `Laplacian(k, X, Y)`
  (flux form) and `RobinBC(k, X, Y, a, b)` (true normal), with `cube`s in 3-D;
  `Curvilinear::grid` gives the staggered points. They match the MATLAB ones
  entry by entry to roundoff, for k = 2, 4, 6, 8, with two differences:
  - **Node arrays are `ndgrid`-like**, `X(i, j)` with i along ξ, so `vectorise`
    is the flattening. MATLAB takes `meshgrid` arrays, the transposes.
  - `RobinBC(k, X, Y, a, b)` is MATLAB's
    `robinBC2D(k, m-1, 1, n-1, 1, a, 0) + neumann2DCurv(k, X, Y, b)` in one
    call (m and n nodes, as above).

  `curvilinear.cpp` multiplies sparse by dense with its own loops, so that
  `libmole` calls no BLAS at all: Armadillo's product would. That keeps the
  library the same under both builds (`build.md`): the Makefiles compile it,
  the tests and the examples with `-DARMA_DONT_USE_WRAPPER` and link OpenBLAS
  themselves, CMake uses Armadillo's wrapper library, and a BLAS call is
  compiled for one of the two.
- At k = 2 the new and the old gradient share the boundary stencil of `grad2D`,
  so neither wins on every field: over random fields the new one has the
  smaller max error on most grids, the old one on an affine grid whose two
  shears have the same sign (its 2nd-order boundary extrapolation happens to
  cancel there). For k ≥ 4 the new one is 10–1000× more accurate everywhere.
- Verifying in 3-D: keep direct solves to ~20 nodes per axis; `(D*G)\b` at 41³
  fills in enough to get the process killed, and `lap3DCurv(8, ...)\b` at 50³
  never returns. Solve iteratively instead: ILU(0) + `bicgstab` at 1e-10
  converged on every grid tried (`gmres` stagnates near 1e-8 on some small ones).
  With `neumann3DCurv` rows at k = 8, ILU(0) of the matrix itself blows up
  (pivots ~1e90): precondition with ILU(0) of the k = 2 operator instead.
