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
same change to the other** — and the C++ signature often differs, see
`.claude/rules/cpp.md`.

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

## Notes by topic

The notes on these topics are in `.claude/rules/`. Each file names the paths
it belongs to and is loaded by itself when one of those files is read or
edited, but not when a file is only searched, or changed from the shell
(`sed -i`): **read the file before working on its topic.**

- `curvilinear.md`: the curvilinear operators, their Laplacian and their boundary rows, in both languages.
- `quadrature.md`: the quadrature weights `Q` and `P` on Cartesian, stretched and curved grids.
- `non-uniform.md`: the order-k interpolators and the non-uniform operators in C++, and the boundary operators for stretched grids.
- `refined-patches.md`: a refined patch solved together with the coarse grid.
- `build.md`: CMake, the Makefiles, the workflow and what the README's steps need on each system.
- `cpp.md`: the C++ gotchas, from the operators as Armadillo expressions to the order of the constructors' arguments.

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

On a stretched grid a condition with a derivative needs `robinBCNonUniform`,
`mixedBCNonUniform` or their `2D`/`3D` versions (C++: `NonUniform::robinBC`,
`NonUniform::mixedBC`): `robinBC` and `mixedBC` take the gradient of a uniform
grid, and the solution comes out wrong without a word. On a curved grid it
needs `neumann2DCurv`/`neumann3DCurv` (C++: `RobinBC(k, X, Y, a, b)`).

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

- **A new source, test or example needs no entry in CMake** (the files are
  globbed) **and one in its Makefile**, which lists every file. A new MATLAB
  test needs its line in the list of `run_tests.m`.
- **`run_tests` ends with status 0 even when a test fails**: it reports by
  printing, which is the owner's choice. The `octave` job therefore looks for
  the line `ALL TESTS PASSED` in what it printed: keep that line. Octave from
  `apt` passes the 20 tests on Ubuntu 24.04 (Octave 8.4) and 26.04 (11.1) in
  under ten seconds.
- The requested standard is C++14, which the recent versions of Armadillo
  need: no source may use anything newer.
- **The version is stamped in three places**: `project(MOLE VERSION ...)`,
  `PROJECT_NUMBER` in the `Doxyfile` and the `@version` of the headers.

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
- New notes on a topic go to its file in `.claude/rules/`, and this file stays
  under 200 lines.
