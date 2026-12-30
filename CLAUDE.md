# MOLE — Mimetic Operators Library Enhanced

High-order **mimetic finite-difference** operators for solving PDEs, in C++ and
MATLAB/Octave from a single shared design. The operators are sparse matrices —
Divergence, Gradient, Laplacian, Bilaplacian, Curl, and interpolators — acting on
**staggered grids** (uniform, non-uniform, curvilinear) and satisfying local and
global conservation laws by construction. Orders of accuracy k = 2, 4, 6, 8.

Mathematics: Corbino & Castillo (2020), <https://doi.org/10.1016/j.cam.2019.06.042>;
earlier matrix-analysis derivation in Castillo & Grone (2003). GPL.

## Layout

| Path | What |
|---|---|
| `mole_MATLAB/` | The MATLAB/Octave library — one function per file, flat; `grids/` holds the boundary curves of three sample grids |
| `mole_C++/` | The C++ library — operators are classes deriving from `arma::sp_mat` |
| `examples_MATLAB/`, `examples_C++/` | Runnable examples; the C++ ones print their data, most with the gnuplot command to plot it in a comment |
| `tests_MATLAB/`, `tests_C++/` | Nullity, energy and accuracy tests |
| `doc_MATLAB/`, `docs/`, `Doxyfile` | Documentation |
| `CMakeLists.txt` (one per C++ folder), `cmake/` | The CMake build of the C++ version; the `Makefile`s are the older one |

The two languages are ports of each other. **A change to one usually needs the
same change to the other** — and the C++ signature often differs, see below.

## The staggered grid, and the one convention to internalize

For an m×n grid, a **scalar** carries `(m+2)(n+2)` values: the m interior cell
centers per axis, plus one entry at each boundary node. A **vector** field is
split by component — `u` on vertical faces is `(m+1) × n`, `v` on horizontal
faces is `m × (n+1)` — so `div2D` maps `(m+1)n + m(n+1) → (m+2)(n+2)`.

**Fields are flattened with x running fastest.** In MATLAB that is exactly what
`ndgrid` produces, so use `ndgrid` and not `meshgrid`, and transpose only when
handing data to a plotting routine. Coordinates:

```matlab
xc = [a a+dx/2 : dx : b-dx/2 b];   % cell space, m+2 long
xf = a : dx : b;                   % faces/nodes, m+1 long
```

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
  `libmole` calls no BLAS at all: Armadillo's product would. The library is
  compiled with `-DARMA_DONT_USE_WRAPPER`, as the tests and the examples are:
  they link OpenBLAS themselves and not Armadillo's wrapper library, so a BLAS
  call compiled without that flag would not link.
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

## Boundary conditions

Two mutually exclusive styles:

- **Default** — one-sided boundary closures. The boundary rows of `div`/`div2D`/
  `div3D`, and so those of the Laplacians, are deliberately *empty*; you are
  expected to add a BC operator such as `robinBC2D` or `mixedBC2D`, which fills
  them.
- **Periodic** — pass `'periodic'` as the trailing `bc` argument to `div`, `grad`,
  `interpol`, their 2-D/3-D counterparts, and `lap`/`lap2D`/`lap3D`. In C++ the
  same flag is a trailing `bool periodic = false`. The interior staggered stencil
  wraps around the seam, no BC operator follows, and every row is a genuine
  operator. MATLAB additionally accepts a **per-axis** form — `{'periodic','none'}`
  in 2-D, three entries in 3-D — for channel and duct geometries; C++ takes a
  single bool for all axes.

With periodic operators the boundary entries of a scalar are duplicates of the
seam: they are carried along for plotting and are never fed back into the
interior. Discrete mass is conserved to roundoff.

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

## Order-k interpolators and non-uniform operators in C++

`Utils::interpolCentersToFacesD`, `interpolFacesToCentersG`,
`interpolCentersToNodes` and `interpolNodesToCenters` are MATLAB's functions
of those names ending in `1D`/`2D`/`3D`: the number of cell counts tells them
apart, `(k, m)`, `(k, m, n)`, `(k, m, n, o)`. `NonUniform::divergence`,
`gradient`, `weightsQ` and `weightsP` (`nonuniform.h`) are `divNonUniform`,
`gradNonUniform`, `weightsQNonUniform`, `weightsPNonUniform` and their
`2D`/`3D` versions, told apart by the number of vectors of ticks. The
matrices are MATLAB's bit for bit, entries and sparsity (332 of them compared,
k = 2–10); the weights agree to 4e-14. `tests_C++/test16.cpp` and `test17.cpp`
carry numbers computed by MATLAB.

- **The non-uniform operators are functions that return a `sp_mat`, and not
  constructors of `Divergence`/`Gradient`** as the curvilinear ones are. A
  constructor taking two `vec`s next to the one taking two `mat`s makes
  `Divergence(k, X.t(), Y.t())`, which compiles today, ambiguous, and sends
  two `rowvec`s to the curvilinear one without a word.
- **Their Laplacian is a `sp_mat`**, the product of the two, so `operators.h`
  also adds `RobinBC`/`MixedBC` to a `sp_mat`: `L = L + BC` did not compile.
  `RobinBC(k, m, 1, 1, 0)` is right for Dirichlet conditions only. With a
  derivative, `RobinBC`/`MixedBC` take the gradient of a uniform grid and the
  solution is plainly wrong (an error of 24 where exp(x) was expected): use
  the rows of the non-uniform gradient, `-G.row(0)` and `G.row(m)` (the
  signs swap if the ticks decrease), which keep the order. MATLAB's `robinBC`
  is the same.
- **The ticks are `vec`s.** A `rowvec` compiles and stops when run
  ("not compatible with column vector layout"); MATLAB takes either.
- **The interpolators assert at least k cells.** MATLAB's check nothing:
  `interpolCentersToFacesD1D(4, 3)` runs, and its one-sided rows take the far
  boundary for a cell center (2.7e-2 off for a linear field).
- **For k = 10, faces to centers only, the rate between two grids is no
  check**: 8.3 from 20 to 40 cells and 10.2 from 30 to 60 for the stretching
  of the tests, then roundoff. `test16.cpp` checks the rows against the
  weights of Lagrange and with polynomials instead.
- The 2-D/3-D interpolators between centers and faces are block diagonal:
  `BlockDiagonal` in `utils.cpp` writes each block straight into the
  compressed columns of the result. Joined with empty blocks they took
  1.3–2.7× the time and about twice the memory (100³ cells, k = 4: 0.48 s and
  1.0 GB against 0.21 s and 0.43 GB).
- `Curvilinear::nodesToCenters`/`centersToNodes` compute the same 1-D
  matrices (equal to 1e-16, `test16.cpp`) and are **left as they are**:
  swapping them would move the curvilinear operators at roundoff level.

## Refined patches

`interpolCoarseToFine1D(k, m, r)` and `interpolFineToCoarse1D(k, m, r)` (C++:
`Utils::interpolCoarseToFine`, `Utils::interpolFineToCoarse`) couple the m
coarse cells along a side to the r·m fine ones. With them a refined patch is
solved together with the coarse grid, conservatively:
`examples_C++/amr_elliptic2D_conservative.cpp` and
`tests_MATLAB/poissonRefined2D.m`. `amr_elliptic2D.cpp`, which solves the patch
after the coarse grid, is **kept on purpose**: the owner asked for both.

- **The method.** The grid is cut along the sides of the patch into blocks,
  each a plain Dirichlet problem, `lap2D + robinBC2D(..., 1, 0)`. The values on
  a side that two blocks share are unknowns too, one per coarse face, and
  their equations are the flux balances across those faces, from the rows of
  `grad2D`. On the patch the values go through `P` (coarse to fine) and the
  fluxes through `R` (fine to coarse). No operator reads the four corners of a
  block: they stay at zero, so fill them before plotting.
- **`R` is the coarse divergence of the running integral of the fine values**,
  so `Qc'*R = Qf'` to roundoff: that is what makes the source added up over
  the cells equal the flux through the boundary. Exact to degree k−1; the
  plain average at k = 2 only. Do not simplify it. For k ≥ 4 the average is
  2nd order and breaks the balance; the weighted transpose of `P` keeps the
  balance but does not reproduce a constant (1st order); a plain interpolation
  keeps the order but not the balance (off by 1e-7 at k = 4). `R` is stored
  full for k ≥ 4 although its entries decay fast (1 % are above 1e-14 for 1000
  coarse cells): dropping those below 1e-10 already costs the exactness to
  1e-12.
- **`P` takes k+2 coarse values, not k**: two orders above the operators, on
  purpose. With k values a smooth solution on a grid with a refined block was
  up to 4.6× (k = 2), 18× (k = 4) and 67× (k = 6) *less* accurate than on the
  coarse grid alone. With k+2, over eight smooth fields, r = 2–4 and four
  places for the block, the worst was 1.4× (k = 2) and 1.6× (k = 4) on blocks
  of 2k+1 cells, and 1.2× and 1.1× on blocks of twice as many; at k = 6, 8 it
  is the cuts that cost (below). Worse with k+2: the sharp source of the
  example, by up to 26 % at k = 2 and 1.4 % at k = 4 (both ways at the level
  of the uniform fine grid).
- **Every strip of blocks needs 2k+1 coarse cells.** The example widens the
  patch, or takes it to the wall: with 24 cells and k = 6 it is the whole grid.
- **The cuts run from wall to wall, and the coarse grid has to resolve the
  solution along them.** With the source of the example within three coarse
  cells of a cut, the error was up to 10× that of the coarse grid alone
  (k = 4; no loss at k = 2).
- **At k = 6, 8 the cuts alone cost accuracy, with or without a refined
  block.** With r = 1 and blocks of 2k+1 cells, the error of those smooth
  fields was 0.6–1.4× that of the coarse grid alone at k = 2 and 0.3–1.6× at
  k = 4, but 1–10× at k = 6 and 1–36× at k = 8: the most for a bump centered
  where two cuts cross, nothing for 1/(1+x+2y). With a block refined, at
  worst 8.6× and 30×; with twice the cells per block, 7× and 5× at k = 6.
- **For diffusion only.** Every eigenvalue of the coupled Laplacian had a
  negative real part (k = 2–8, r = 1–4), but with r > 1 some are complex at
  every k: `u_tt = c² L u` grows e-fold while a wave crosses 15–172 coarse
  cells at k = 2, and 5–132 at k = 4.
- **In C++ scale the equations**: the cell rows by the square of the cell
  size and the flux balances by h. SuperLU and Eigen do not scale the rows, as
  MATLAB's `\` does: unscaled, an error of 1.5e-10 in `test15.cpp` came out
  30 % off (8 % with Eigen), and a polynomial was solved to 1e-9 and not
  1e-13.
- `Utils::interpolFineToCoarse` shares its elimination with `Utils::weights`
  (`runningIntegral` in `utils.cpp`), so `libmole` still calls no BLAS or
  LAPACK. It takes 0.3 s for 1000 coarse cells with r = 4, where `R` holds
  4 million entries.

## Sharp edges worth knowing before you debug something

- **The interpolators are 2nd-order only at `c = 0.5`.** Any off-center
  coefficient is 1st-order; upwinding (`c = 1`) and downwinding (`c = 0`) are
  1st-order by design, and that truncation term *is* their numerical diffusion.
- **`interpol` has no order argument at all.** So a composite like
  `div * interpol` is 2nd-order however large `k` is. Raising `k` does not
  improve an advection scheme built that way — it only helps the diffusive term.
- **The default (non-periodic) Laplacian is order k−1**, not k, in the max norm.
  The loss is entirely localized at the rows touching the one-sided closures; the
  deep interior is order k. The periodic Laplacian is uniformly order k.
- **At k = 8 the default `Divergence`/`Gradient` reach roundoff on the coarsest
  grid they allow** (2k+1 cells) for a smooth field, so an order-8 rate cannot
  be measured there: check the closures by polynomial exactness instead, as
  `tests_C++/test9.cpp` does.
- **The `NonUniform` operators are order k only with the right cell centers.**
  The edges must be a smooth stretching of a uniform grid, and the cell
  centers the images of the uniform ones: `interpolFacesToCentersG1D(k, m)*edges`
  gives them (C++: `Utils::interpolFacesToCentersG(k, m) * edges`). With the
  midpoints of the edges, the obvious choice, the operators and the Poisson
  solve are 2nd-order for every k; on ticks whose spacing jumps the gradient
  is 1st-order. `elliptic1DNonUniform.m` and `.cpp` show the usage.
- **The default Laplacian has complex eigenvalues at k = 6, 8** (real at
  k = 2, 4 on every grid tried; the periodic one is real at every k). Harmless
  for diffusion, but `u_tt = c² L u` and `i ψ_t = −½ L ψ` then grow without
  bound, before any time integrator comes into it: the wave and Schrödinger
  examples are for k ≤ 4.
- **In a time-dependent problem the empty boundary rows of the Laplacian hold
  the boundary values**: `u_t = L u` never changes them, nor does
  `u_tt = c² L u` started with no velocity there. `robinBC2D(…, 1, 0)` added
  to that right-hand side is not a Dirichlet condition but `u_b'' = c² u_b`,
  which grows.
- **The round trip `interpolD2D*interpol2D` is not an average**: at a cell
  center its row sums to 2 (to 3 in 3-D), one copy of the field through the
  faces of each axis.

## Building and testing

```
cmake -S . -B build       # looks for the compiler and for Armadillo
cmake --build build -j 4  # the library, the tests and the examples
ctest --test-dir build    # C++ tests
make                      # the older way: mole_C++, examples_C++, tests_C++, and runs the tests
make -C tests_C++ run     # C++ tests
```

MATLAB/Octave: `cd tests_MATLAB && run_tests` — Octave runs the library fine, so
`octave-cli` is a valid way to check MATLAB-side changes.

Two ways to build the C++ version, **both kept**: CMake, which is what the
README describes, and the Makefiles of the earlier versions. The workflow runs
the steps of the README on Ubuntu, Debian, Fedora and macOS (the Ubuntu one is
the check called `build`), `make` on Ubuntu, and the MATLAB tests in Octave on
Ubuntu (the check called `octave`).

- **A new source, test or example needs no entry in CMake** (the files are
  globbed) **and one in its Makefile**, which lists every file. A new MATLAB
  test needs its line in the list of `run_tests.m`.
- **`run_tests` ends with status 0 even when a test fails**: it reports by
  printing, which is the owner's choice. The `octave` job therefore looks for
  the line `ALL TESTS PASSED` in what it printed: keep that line. Octave from
  `apt` passes the 19 tests on Ubuntu 24.04 (Octave 8.4) and 26.04 (11.1) in
  under ten seconds.
- **CMake uses Armadillo as it was installed**, its wrapper library included.
  The Makefiles define `ARMA_DONT_USE_WRAPPER` and link OpenBLAS and SuperLU
  themselves. Both work because `libmole` calls no BLAS; the two builds of the
  library hold the same machine code, and the examples print the same.
- **An Armadillo built in the folder of its sources and never installed has
  no wrapper library** in its headers. The README asked for one up to v3.1
  (`ARMA_USE_SUPERLU` defined by hand in `config.hpp`), so earlier users have
  it. CMake's module then links BLAS and LAPACK and leaves out SuperLU:
  `CMakeLists.txt` and the package file add it, ahead of BLAS
  (`MOLE_SUPERLU_LIBRARY`). Without that, 3 tests and 8 examples did not link
  (495 undefined references). No workflow builds this case: check it by hand
  after touching how Armadillo is found.
- **The loader finds a shared `libmole.so` in `/usr/local` after
  `sudo ldconfig` on Ubuntu and Debian only.** On Fedora it goes to
  `/usr/local/lib64`, which the loader does not search: there, and with an
  install folder of one's own anywhere, a program compiled by hand needs
  `LD_LIBRARY_PATH`. One built with CMake carries the folder and runs as it
  is. The workflow installs the static library only.
- **The removal command takes whole lines**
  (`tr '\n' '\0' < build/install_manifest.txt | sudo xargs -0 rm`). Plain
  `xargs rm` splits a path at a space: it removes nothing, and deletes
  whatever file the first half of the path names. Empty folders stay.
- **`mole` is compiled with `-UNDEBUG`.** CMake's optimized build defines
  `NDEBUG`, which would leave out the 45 `assert`s that check the arguments of
  the operators. The Makefiles never defined it.
- **OpenMP goes with the target when the compiler has it**: the library needs
  its runtime (so does the one the Makefiles build), and a program compiled
  without it does not link. Apple's compiler has none, and MOLE is built
  without it there.
- **Where Armadillo was packaged without SuperLU, `spsolve` stops at run time**
  ("use of SuperLU must be enabled"): Debian 13 (Armadillo 14.2.3), Fedora 45
  (12.8.1) and Homebrew (15.8.1; its recipe does not list SuperLU). CMake then
  solves with Eigen, if it is installed, without being asked: `EIGEN` is
  defined for the library and for whatever links `MOLE::mole`. A program
  compiled by hand needs `-DEIGEN` there. Read `armadillo_bits/config.hpp` of
  the package before writing an install line for a new system.
- **A build in the source folders is refused**: it would overwrite the
  Makefiles.
- **`cmake --build build -j` without a number compiles every file at once**
  with `make`, at about 620 MB each: the README says `-j 4`.
- The requested standard is C++14, which the recent versions of Armadillo
  need: no source may use anything newer.
- **The version is stamped in three places**: `project(MOLE VERSION ...)`,
  `PROJECT_NUMBER` in the `Doxyfile` and the `@version` of the headers.
- Checked on clean systems, with the packages of each: Ubuntu 22.04, 24.04 and
  26.04, Debian 13 and Fedora 45 (CMake 3.20 to 4.3, g++ 11 to 16, Armadillo
  10.8 to 15.8), and with clang and libc++ without OpenMP. **macOS is built by
  the workflow only.**

C++ gotchas:

- The Makefile puts `-fopenmp` in `CXXFLAGS`, which **Apple clang rejects**
  without `libomp`. On macOS build with CMake, which leaves OpenMP out when the
  compiler has none, rather than editing the Makefile.
- `Divergence`/`Gradient`/`Interpol`/`Laplacian` derive from `sp_mat`, but
  Armadillo's expression templates **reject the derived types**. Only what
  `operators.h` defines works on them directly: `Divergence*Gradient`,
  `Laplacian+RobinBC`, `Laplacian+MixedBC`, a `sp_mat` plus `RobinBC` or
  `MixedBC` (the boundary operator on the right) and an operator times a
  `vec`. For anything else (`D*I`, `2.0*D`, `D+D`, `-L`) bind to the base first
  (`sp_mat D = Dm;`). That copies the operator, and so does a cast,
  `(sp_mat)D`: inside the library multiply through
  `static_cast<const sp_mat &>(D)` instead, as `laplacian.cpp` does (the 3-D
  `Laplacian` builds 12–19 % faster with 16–24 % less memory at its peak).
- The constructors of `Divergence`, `Gradient`, `Laplacian` and `Curl`
  **group** their arguments where MATLAB interleaves them:
  `Divergence(k, m, n, dx, dy)` vs `div2D(k, m, dx, n, dy)`. Easy to transpose by
  accident; the resulting operator is silently wrong rather than an error.
  `RobinBC` and `MixedBC` interleave as MATLAB does:
  `RobinBC(k, m, dx, n, dy, a, b)`.
- **A string or a floating-point number where the trailing `periodic` flag
  goes does not compile** in `Divergence`, `Gradient` and `Laplacian` (deleted
  constructor templates): `Divergence(k, m, dx, "none")` used to be the
  periodic operator, and `Divergence(k, m, n, dx)`, with `dy` forgotten, a
  periodic one in 1-D. `Interpol` refuses the string only. Whatever else
  converts to `bool` (an integer, an enum) is still the flag: refusing every
  type but `bool` breaks `for (int per = 0; per < 2; ++per)
  Laplacian(k, m, dx, per)`. Two slips still compile: arguments that are all
  integers, `Divergence(2, 10, 10, 1)`, and `Interpol(m, n, 0.5)` with `c2`
  forgotten, which is a 1-D interpolator of the second type and cannot be
  told from `Interpol(1, m, 0.5)`. `tests_C++/test7.cpp` checks which calls
  compile, with `std::is_constructible`.
- `Utils::spkron`, `spjoin_rows` and `spjoin_cols` **are Armadillo's** `kron`,
  `join_rows` and `join_cols`. The joins also take three blocks; one above the
  other, that is faster than two calls. Join the blocks of an operator rather
  than adding Kronecker products padded with a selector matrix: the join is
  faster and needs about a third less memory. MOLE's own versions (a sorted
  list of entries, several times slower) are **kept on purpose** as
  `Utils::spkron_mole`, `spjoin_rows_mole` and `spjoin_cols_mole`: the owner
  asked that they not be deleted. `tests_C++/test13.cpp` checks that both give
  the same matrices.

## Conventions

- Commit subjects are imperative and sentence-case, no trailing period, e.g.
  *"Add periodic BC support to the 2-D/3-D operators"*. Most commits are
  subject-only. MATLAB and C++ changes are usually separate commits.
- New arguments go **last and defaulted**, so existing call sites keep working.
- American spelling in comments, help texts and messages: *cell centers*, not
  *centres*.
- When touching an operator, verify the untouched path is **bit-for-bit**
  unchanged: extract the old file with `git show HEAD:path`, build both, and diff
  the assembled matrices. For C++, dumping sparse triplets at full precision and
  comparing against the MATLAB operator in Octave is what proves a 0-indexed port
  is right.
- A test has to fail on a NaN. Write the checks as `~(e <= tol)`, and keep a
  worst error with a helper that keeps a NaN (`mx` in `test18.m`, `maxabs` in
  `test14.cpp`), never with `max`/`std::max`: those skip one. When checking a
  test by injecting bugs, inject a NaN into each function under test too.
- Don't commit generated media. Images and PDFs already in `images/` and `docs/`
  are ~16 MB of the repo's ~18 MB.
