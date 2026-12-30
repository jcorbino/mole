---
paths:
  - "mole_MATLAB/*NonUniform.m"
  - "mole_MATLAB/interpol{Centers,Faces,Nodes}To*.m"
  - "mole_C++/{nonuniform,utils,operators,mixedbc}.*"
  - "examples_MATLAB/*NonUniform.m"
  - "examples_C++/*NonUniform.cpp"
  - "tests_MATLAB/{test16,test20}.m"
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
