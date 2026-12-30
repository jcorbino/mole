---
paths:
  - "mole_MATLAB/interpol{CoarseToFine,FineToCoarse}1D.m"
  - "mole_C++/utils.*"
  - "examples_C++/amr_*.cpp"
  - "tests_MATLAB/{poissonRefined2D,test19}.m"
  - "tests_C++/test15.cpp"
---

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
