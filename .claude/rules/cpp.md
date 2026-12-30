---
paths:
  - "mole_C++/*.{h,cpp}"
  - "examples_C++/*.cpp"
  - "tests_C++/*.cpp"
---

## C++ gotchas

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
