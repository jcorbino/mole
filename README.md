MOLE: Mimetic Operators Library Enhanced
========================================


1: Description
--------------

MOLE is a high-quality (C++ & MATLAB/Octave) library that implements 
high-order mimetic operators to solve partial differential equations. 
It provides discrete analogs of the most common vector calculus operators: 
Gradient, Divergence, Laplacian, Bilaplacian, and Curl. These operators (highly sparse matrices) act 
on staggered grids (uniform, non-uniform, curvilinear) and satisfy local and 
global conservation laws. The quadrature weights that go with them integrate
fields given on those same grids.

Mathematics is based on the work of [Corbino and Castillo, 2020](https://doi.org/10.1016/j.cam.2019.06.042). 
However, the user may find helpful previous publications, such as [Castillo and Grone, 2003](https://doi.org/10.1137/S0895479801398025),
in which similar operators were derived using a matrix analysis approach.


2: Licensing
------------

MOLE is distributed under a GNU General Public License; please refer to the _LICENSE_ 
file for more details.


3: Installation (Linux and macOS)
---------------------------------

To build MOLE (C++ version), you need a C++ compiler, _CMake_ <https://cmake.org> (3.20 or later), and _Armadillo C++_ <https://arma.sourceforge.net>
installed with _SuperLU_ <https://portal.nersc.gov/project/sparse/superlu> and a BLAS library such as _OpenBLAS_ <https://www.openblas.net>.
A package manager installs all of them with one command:

* Ubuntu: `sudo apt install cmake g++ make libarmadillo-dev libopenblas-dev`
* Debian: `sudo apt install cmake g++ make libarmadillo-dev libopenblas-dev libeigen3-dev`
* Fedora: `sudo dnf install cmake gcc-c++ make armadillo-devel eigen3-devel`
* macOS, with _Homebrew_ <https://brew.sh>: `brew install cmake armadillo eigen`

Debian 13, Fedora 45 and _Homebrew_ package _Armadillo_ without _SuperLU_: MOLE then solves with _Eigen_ <https://libeigen.gitlab.io>, which is why it is on their lists.

Now go to `mole/` and build, test, and install MOLE via:

```sh
cmake -S . -B build
cmake --build build -j 4
ctest --test-dir build
sudo cmake --install build
```

The first command looks for the compiler and for _Armadillo_. The second one builds the library, the tests, and the examples in the folder `build`, four files at a time.
The third one runs the tests, and the last one copies the library (`libmole.a`) and its headers to `/usr/local`. These options can be added to the first command:

* `-DCMAKE_INSTALL_PREFIX=$HOME/.local` installs MOLE in that folder and not in `/usr/local`; the last command then needs no `sudo`, and a _CMake_ project that uses MOLE needs `-DCMAKE_PREFIX_PATH=$HOME/.local`.
* `-DCMAKE_PREFIX_PATH=PATH_TO_ARMADILLO` says where _Armadillo_ was installed, when that is not a standard folder (one built from its sources with `-DCMAKE_INSTALL_PREFIX=PATH_TO_ARMADILLO`, for example). A _CMake_ project that uses MOLE then needs it too; two folders are separated with a semicolon: `"-DCMAKE_PREFIX_PATH=$HOME/.local;PATH_TO_ARMADILLO"`.
* `-DBUILD_SHARED_LIBS=ON` builds MOLE as a _shared library_. On Linux the loader has to find it at runtime: on Ubuntu and Debian, execute `sudo ldconfig` after installing it in `/usr/local`; on Fedora, or with a folder of your own, include the folder that holds `libmole.so` in `LD_LIBRARY_PATH` (`export LD_LIBRARY_PATH=/usr/local/lib64` on Fedora).
* `-DMOLE_USE_EIGEN=ON` solves the sparse systems with _Eigen_ and not with _SuperLU_, also where _Armadillo_ has it.
* `-DMOLE_BUILD_TESTS=OFF` and `-DMOLE_BUILD_EXAMPLES=OFF` leave out the tests and the examples.

To remove the installed files, execute `tr '\n' '\0' < build/install_manifest.txt | sudo xargs -0 rm`.

From this point, you need to include `mole.h` in your projects. If your project uses _CMake_, this is all that its `CMakeLists.txt` needs:

```cmake
cmake_minimum_required(VERSION 3.20)
project(my_program CXX)

# Without a build type, CMake compiles without optimization
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(MOLE REQUIRED)

add_executable(my_program my_program.cpp)
target_link_libraries(my_program PRIVATE MOLE::mole)
```

Without _CMake_, one command compiles your program on Linux (add `-DEIGEN` where MOLE solves with _Eigen_):

```sh
g++ -O3 -fopenmp my_program.cpp -I/usr/local/include/mole -lmole -larmadillo -o my_program
```

A _CMake_ project can also download and build MOLE by itself, so that only _Armadillo_ has to be installed. Replace `find_package(MOLE REQUIRED)` with:

```cmake
include(FetchContent)
FetchContent_Declare(mole GIT_REPOSITORY https://github.com/jcorbino/mole.git GIT_TAG master)
FetchContent_MakeAvailable(mole)
```

The Makefiles of the earlier versions are still there: `make` builds `libmole.a` in `mole_C++`, then the examples and the tests, and runs the tests.
Use `ARMA=PATH_TO_ARMADILLO_FOLDER make` if _Armadillo_ is not in a standard folder, and `make SHARED_LIB=1` for a _shared library_ (then include the `mole_C++` directory in `LD_LIBRARY_PATH`, so the loader can find the library at runtime).

**For our library's MATLAB/Octave version, the only dependency is to have MATLAB/Octave installed**
(one example, `richards.m`, also needs MATLAB's Optimization Toolbox).
The two implementations of MOLE (C++ & MATLAB/Octave) are independent; you don't need
to build the C++ version if you are just interested in using MOLE from MATLAB/Octave.


4: Running Examples & Tests
---------------------------

Here are instructions on how to run the provided examples and tests for both the C++ and MATLAB versions of the library to help you quickly get started with MOLE.

* **tests_C++:**
These tests play a crucial role in verifying the correct installation of MOLE and its dependencies: run them with `ctest --test-dir build` after building the library's C++ version (`make` runs them by itself). There are eighteen tests in total; two of them have no MATLAB counterpart: one checks the sparse-matrix helpers of the C++ version, and the other the interpolators of order k.

* **tests_MATLAB:**
We encourage MATLAB users to execute these tests before using MOLE by entering the `tests_MATLAB` directory and executing `run_tests.m` from MATLAB. There are twenty tests: sixteen check the same properties as those contained in `tests_C++`, and four more cover the consistency of the boundary operators, mixed boundary conditions, nodal operators, and the grid generators.

* **examples_C++:**
These are built together with the library, in `build/examples_C++` (next to their sources, with `make`). We encourage C++ users to make this their entry point to familiarize themselves with this library version. The twenty-one examples are self-contained and properly documented: twenty solve typical PDEs, and one integrates a function with the mimetic quadrature weights.

* **examples_MATLAB:**
Most of our examples are provided in the MATLAB scripting language. There are over 30 examples, ranging from linear one-dimensional PDEs to highly nonlinear multidimensional PDEs.


5: Documentation
----------------

The folder `doc_MATLAB` contains generated documentation about the MATLAB/Octave API.
It was generated with a tool called [_m2html_](https://www.gllmflndn.com/software/matlab/m2html). However, for a quick start on MOLE's MATLAB/Octave version, we recommend starting with this short [guide](https://github.com/jcorbino/mole/blob/master/docs/CSRC%20Report%20on%20MOLE.pdf).

For C++ users, we provide a short [guide](https://github.com/jcorbino/mole/blob/master/docs/MOLE%20C%2B%2B%20Quick%20Guide.pdf) to MOLE's C++ flavor. However, for those in need of more details to interact with the library, we suggest following these instructions:

To generate the C++ documentation, execute:

`doxygen Doxyfile` (requires _Doxygen_ and _Graphviz_)

this will create a folder called `doc_C++` containing a set of _html_ files. Please refer to the _index.html_ file 
to start browsing the documentation.

**NOTE:**
Performing non-unary operations involving operands constructed over different grids may lead to unexpected results. While MOLE allows such operations without throwing errors, users must exercise caution when manipulating operators across different grids.


6: Community Guidelines
-----------------------

We welcome contributions to MOLE, whether they involve adding new functionalities, providing examples, addressing existing issues, reporting bugs, or requesting new features. For more details, please refer to our [Contribution Guidelines](https://github.com/jcorbino/mole/blob/master/CONTRIBUTING.md).


7: Citations
------------

Please cite our work if you use MOLE in your research or software. 
Citations are useful for the continued development and maintenance of 
the library [![DOI](https://joss.theoj.org/papers/10.21105/joss.06288/status.svg)](https://doi.org/10.21105/joss.06288) [![View Mimetic Operators Library Enhanced on File Exchange](https://www.mathworks.com/matlabcentral/images/matlab-file-exchange.svg)](https://www.mathworks.com/matlabcentral/fileexchange/183579-mimetic-operators-library-enhanced)

Now, some cool pics obtained with MOLE 👇

![Electromagnetics 2D example](images/Ez_simulation.gif)
![2D Advection-Diffusion example](images/2D-adv-diff-taylor-green.gif)
![AMR Poisson example](images/amr.png)
![2D Boussinesq example](images/Boussinesq.png)
![Obtained with curvilinear operators](images/4thOrder3.png)
![Obtained with curvilinear operators](images/grid2.png)
![Obtained with curvilinear operators](images/grid.png)
![Obtained with curvilinear operators](images/burgers.png)
