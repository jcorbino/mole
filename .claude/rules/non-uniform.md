---
paths:
  - "mole_MATLAB/*NonUniform.m"
  - "mole_MATLAB/interpol{Centers,Faces,Nodes}To*.m"
  - "mole_C++/{nonuniform,utils,operators,mixedbc}.*"
  - "examples_MATLAB/*NonUniform.m"
  - "examples_C++/*NonUniform.cpp"
  - "tests_MATLAB/{test16,test18,test20}.m"
  - "tests_C++/{test16,test17,test18}.cpp"
---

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
  Its boundary conditions come from `NonUniform::robinBC`/`mixedBC`, below.
- **The ticks are `vec`s.** A `rowvec` compiles and stops when run
  ("not compatible with column vector layout"); MATLAB takes either.
- **The interpolators assert at least k cells.** MATLAB's check nothing:
  `interpolCentersToFacesD1D(4, 3)` runs, and its one-sided rows take the far
  boundary for a cell center (8.9e-3 off for f = x on cells of size 1).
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

## Boundary operators for stretched grids

`robinBCNonUniform(k, ticks, a, b)`, `mixedBCNonUniform(k, ticks, left,
coeffs_left, right, coeffs_right)` and their `2D`/`3D` versions (C++:
`NonUniform::robinBC` and `NonUniform::mixedBC`, with one, two or three
vectors of ticks) are `robinBC`, `mixedBC` and their `2D`/`3D` versions with
the gradient of the stretched grid. They go with
`divNonUniform(k, edges)*gradNonUniform(k, ticks)` and take the ticks of that
gradient: the cell centers with the two boundaries. `test20.m` and
`test18.cpp` check them; `elliptic1DNonUniform.m` and `.cpp` use them.

- **On a stretched grid `robinBC`/`mixedBC` (C++: `RobinBC`/`MixedBC`) are
  right for Dirichlet conditions only.** With a derivative they take the
  gradient of a uniform grid, and the solution is plainly wrong, without a
  word: for u'' = exp(x) with u' given at one end, an error of 11, 24 and 48
  on 20, 40 and 80 cells with a step of 1, and of 0.4 on all three with the
  average step. Their help texts and headers point to the new ones.
- **The derivative is the one along the outward normal, whichever way the
  ticks run**: its coefficient is multiplied by `sign(ticks(end)-ticks(1))`,
  and "left" ("bottom", "front") is the first tick. Decreasing ticks give
  the same solution. Only a check on decreasing ticks sees a missing sign.
- **Corners and edges are those of `robinBC2D`/`robinBC3D`**: in 2-D the
  corners follow the bottom and top sides; in 3-D the edges and the corners
  follow the front and back sides first, then the bottom and top ones.
- On uniform ticks they are `robinBC`, `mixedBC` and their `2D`/`3D` versions
  to 3e-14 of the largest entry, and a Dirichlet condition is the same two
  entries on any ticks. On a tensor-product grid
  `robinBC2DNonUniform(k, xc, yc, a, b)` is
  `robinBC2D(k, m, 1, n, 1, a, 0) + neumann2DCurv(k, X, Y, b)` (C++:
  `RobinBC(k, X, Y, a, b)`) to 4e-13, with the same entries, corners
  included, and so in 3-D; `xc` and `yc` are the centers of `grid2DCurv`.
- **The order is that of the operators, under their condition.** With the
  centers from `interpolFacesToCentersG1D`, a 1-D Poisson solve with
  2u + 3du/dn given at both ends converged at rates of 1.95, 5.6, 6.7 and 7.4
  from 20 to 40 cells for k = 2, 4, 6, 8. With the midpoints it is of order 2
  for every k, and so it is where the spacing doubles after two cells.
- **Eigenvalues.** With these rows the 1-D Laplacian, its boundary values
  eliminated, has real eigenvalues, none of them positive, at k = 2, 4: 175
  cases for each k (seven smooth stretchings, 16 to 80 cells, five pairs of
  conditions, none with a and b of opposite signs). At k = 6, 8 most are
  complex (150 of 175, 136 of 140), as with Dirichlet conditions (24 of 35,
  24 of 28), none with a positive real part: waves are for k ≤ 4 here too.
  In 2-D the eigenvalues are the sums of those along x and along y.
- **A stretching whose slope vanishes at an end is out** (cosine clustering,
  `(1-cos(pi*s))/2`, with the centers from the interpolator). The step that
  the gradient measures at the boundary face is that slope, zero to order k
  and of either sign, and these rows are that row of the gradient, which is
  divided by it. On the cosine grid it is negative at k = 4 for every number
  of cells from 9 to 200, and at k = 8 up to 118 cells (after that roundoff
  decides). The Laplacian then has a positive eigenvalue with Dirichlet
  conditions too, 7.05e7 at k = 4 and 3.9e11 at k = 8 on 20 cells, and a
  time-dependent solution blows up. At k = 2, 6 it is positive and nothing
  grows, but at k = 6 it is 1e-7 against cells of 6e-3: the largest
  eigenvalue is 7e9 in size, against 9e4 on the mixed grid that follows.
  The help of `gradNonUniform` and `nonuniform.h` say all this.
  - **The way out is to mix in 10 % of the uniform grid**,
    `0.9*(1-cos(pi*s))/2 + 0.1*s`: no positive eigenvalue for k = 2–8 from
    the fewest cells to 160, and a Poisson solve as accurate as on the
    cosine grid or better. With 1 % the same holds, 15× stiffer at k = 4 on
    20 cells; with 0.1 % the size is negative again at k = 4 on 9 and 12
    cells.
  - **The check for any grid with increasing ticks**: `grad(k, m, 1)*centers`
    and the inner entries of `div(k, m, 1)*edges` all positive, and the
    first and the last of the former not far smaller than their neighbors
    (C++: `Gradient(k, m, 1.0) * centers`, `Divergence(k, m, 1.0) * edges`).
    Of 400 grids (tanh, exponential, s² mixed with s; 20–80 cells;
    k = 2–8) none with all of them positive had a positive eigenvalue. The
    second half is needed because a tiny positive size passes the first: the
    cosine grid at k = 6, and pure s², where the size is zero to roundoff
    and its sign random.
  - **Do not trust `eig` on such a matrix.** With an entry of 1e21 it
    returned a largest real part of 1.6e5 where the true one is −9.87. Keep
    the size out of the matrix: with `L = L0 + d1*g1/J1` (`d1` the column of
    the divergence and `g1` the row of the uniform gradient at the wall
    face), the finite eigenvalues of the pencil `[L0 d1; g1 -J1]`,
    `blkdiag(I, 0)` are those of `L`.
  - **The curvilinear Laplacians have the same problem with other
    numbers.** They take their centers from `grid2DCurv`, of order k+2, and
    measure −4.9e-7 where the centers of order k give −9.3e-6 (cosine, 20
    cells, k = 4): 1.3e9 for `lap2DCurv`, `lap3DCurv` and C++'s
    `Laplacian(k, X, Y)`, not 7.05e7, and the 1-D operators on those centers
    give 1.3e9 too. A size below the roundoff of `curvMetric` counts as zero
    and they stop with "The grid is degenerate" (k = 8 with 40 cells, k = 6
    with 80). The mixed grid cures them at every k, with 20 to 80 cells.
- **In C++ they are functions that return a `sp_mat`**, as the operators are
  and for the same reason. `MixedBC::check` is public for
  `NonUniform::mixedBC`, which refuses the types and the numbers of
  coefficients that `MixedBC` refuses (`std::invalid_argument`): do not copy
  it. The matrices are MATLAB's bit for bit (784 compared, k = 2–8, ticks
  running both ways); `test18.cpp` carries numbers computed by MATLAB.
- **Cover every type at both ends when testing, on ticks running each
  way.** A wrong sign on the Dirichlet value at the last tick passed until
  `test20.m` got the same conditions with the two sides of each axis
  exchanged; and `mixedBCNonUniform` has a line of its own for each type at
  each end, so a bug in one of them that only decreasing ticks show passed
  until each of the four pairs of conditions was tried on them.
- **The tests of the non-uniform functions make four trials** (`test16.m`,
  `test18.m`, `test20.m`; `test17.cpp`, `test18.cpp`). In the first three
  the fewest cells a function takes are along x, then y, then z, with one
  and two more along the axes that follow, and the ticks of y, then z, then x
  decrease: each axis is at its smallest once and decreasing once, and of
  any two axes each has more cells than the other once. In the fourth every
  axis is at its smallest and decreasing. With m < n < o everywhere and
  increasing ticks, a bug that needs one of those passed: a gradient wrong on
  exactly 2k cells, a 2-D block negated when its ticks decrease, an
  interpolator wrong with m > n (`test16.cpp` has a second grid ranked the
  other way, and a third with as many cells along every axis). Without the
  fourth trial, so did one that needs the fewest cells and decreasing ticks
  at once, or as many cells along two axes.
- **The boundary tests also pass the opposite coefficients**, which give the
  opposite operator: with positive ones only, a dropped sign (`abs`) of a
  coefficient passed.
