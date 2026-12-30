---
paths:
  - "**/CMakeLists.txt"
  - "**/Makefile"
  - "cmake/**"
  - ".github/workflows/*.yml"
  - "README.md"
  - "run_tests.m"
---

## Building and testing

Two ways to build the C++ version, **both kept**: CMake, which is what the
README describes, and the Makefiles of the earlier versions. The workflow runs
the steps of the README on Ubuntu, Debian, Fedora and macOS (the Ubuntu one is
the check called `build`), `make` on Ubuntu, and the MATLAB tests in Octave on
Ubuntu (the check called `octave`).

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
  `NDEBUG`, which would leave out the `assert`s that check the arguments of
  the operators (56 of them in v3.3). The Makefiles never defined it.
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
- Checked on clean systems, with the packages of each: Ubuntu 22.04, 24.04 and
  26.04, Debian 13 and Fedora 45 (CMake 3.20 to 4.3, g++ 11 to 16, Armadillo
  10.8 to 15.8), and with clang and libc++ without OpenMP. **macOS is built by
  the workflow only.**
