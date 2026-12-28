# Building MYSTRAN from source

###### Last updated 2023-12-18.

## Setting up a build environment

In order to build (compile) MYSTRAN using CMake, you first have to set up a
proper build environment (i.e. toolchain and required programs/libraries).

You can skip this part if you've done it already (or if you really know what
you're doing).

### Steps for Windows (x86_64)

First, download and install MSYS2 from the
[official site](https://www.msys2.org/).

Open the "MSYS2 UCRT64" shell and run the following commands:

  1. **`pacman -Syu`**
This updates repository information and installed packages, and might require
you close and reopen MSYS2 terminals.
  2. **`pacman -S mingw-w64-ucrt-x86_64-gcc-fortran mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-ninja mingw-w64-ucrt-x86_64-openblas git`**
This installs the required compilers (the GNU C and Fortran compilers), CMake
itself, the Ninja build tool, OpenBLAS (the recommended BLAS/LAPACK
provider), and `git`.

### Steps for Linux (any)

Follow your distribution's steps to install the following programs/libraries:
  - **`gcc`**
  - **`g++`**
  - **`gfortran`**
  - **`ninja`** (recommended; package is usually `ninja-build`)
  - **`cmake`**
  - **`git`**
  - **`openblas`** (recommended BLAS/LAPACK provider; package is usually
    `libopenblas-dev` on Debian/Ubuntu or `openblas-devel` on Fedora/RHEL)

All of those are fairly common, so get in touch in the MYSTRAN Forums or
MYSTRAN Discord if you have trouble installing any of them. Also, note that
most distros have a "base" package group for developers (e.g. Arch's
`base-devel` or Ubuntu's `build-essential`) that includes necessary tooling
such as `gcc` and `make`. If that's the case, install it!

If your distribution doesn't ship CMake 3.18+ yet, check if your distro has a
some sort of testing/unstable channel before attempting to
[install it manually](https://cmake.org/install/).

For WSL (Linux for Windows)
===========================
Mystran won't work with Ubuntu 20.04, hasn't been tested on 22.04 and should work on 24.04 (what we're testing).

If you're upgrading your WSL, open PowerShell as Administrator and run:
```
wsl --update
wsl --install --distribution Ubuntu-24.04
```

Now that you've got into a modern version of Ubuntu
```
sudo apt update
sudo apt upgrade
sudo apt install gcc g++ gfortran ninja-build cmake git libopenblas-dev
```

---

## Building MYSTRAN

If your build environment is already set up, building MYSTRAN is quite
straightforward.

### Steps for Windows (any)

  1. Open the "MSYS2 UCRT64" terminal.
  2. Fetch the source code if you haven't already. If you're using Git, you can
  clone the repo with
  **`git clone https://github.com/MYSTRANsolver/MYSTRAN.git`**.
  3. Move the terminal to the MYSTRAN folder. If you've just run `git clone`,
     just do a **`cd MYSTRAN`**.
  4. Generate the build scripts by running **`cmake -G Ninja .`**.
  5. Compile with **`cmake --build .`**. If you have an N-core processor,
  running **`cmake --build . -jN`** will probably be much faster (Ninja already
  parallelizes by default, but `-jN` lets you cap it). You can find the number
  of cores/threads with the `nproc` command.
  6. The executable will reside at **`Binaries/mystran.exe`**.

### Steps for Linux (any)

  1. Open a terminal.
  2. Fetch the source code if you haven't already. If you're using Git, you can
  clone the repo with
  **`git clone https://github.com/MYSTRANsolver/MYSTRAN.git`**.
  3. Move the terminal to the MYSTRAN folder. If you've just run `git clone`,
  just do a **`cd MYSTRAN`**.
  1. Generate the build scripts by running **`cmake -G Ninja .`**.
  2. Compile with **`cmake --build .`**. If you have an N-core processor,
  running **`cmake --build . -jN`** will probably be much faster (Ninja already
  parallelizes by default, but `-jN` lets you cap it). You can find the number
  of cores/threads with the `nproc` command (not all distros ship it
  out-of-the-box though).
  1. The executable will reside at **`Binaries/mystran`**.

For single-configuration generators such as Ninja, the default build type is
`RelWithDebInfo` (optimized with debugging information). Select another type,
for example `-DCMAKE_BUILD_TYPE=Release` or `-DCMAKE_BUILD_TYPE=Debug`, when
configuring. An existing build directory retains its configured build type.

GNU Fortran runtime checks are not enabled by default, including in Debug
builds. A warning-free build does not guarantee that runtime errors are absent.

---

### CPU architecture and tuning

All C, C++, and Fortran code compiled by this project defaults (on x86_64
targets) to `-march=x86-64 -mtune=generic`, including the bundled GKlib, METIS,
SuperLU, and embedded BLAS/LAPACK when applicable.

Use the CMake cache settings `MYSTRAN_MARCH` and `MYSTRAN_MTUNE` to change
the instruction set and tuning independently, e.g.:

```sh
cmake -G Ninja . -DCMAKE_BUILD_TYPE=Release \
  -DMYSTRAN_MARCH=x86-64-v3 -DMYSTRAN_MTUNE=generic
cmake --build . -j8
```

For a host-specific experiment, use `-DMYSTRAN_MARCH=native
-DMYSTRAN_MTUNE=native`. Such binaries can be somewhat faster, but may not run
on other (older) CPUs!

Restore the portable defaults with:

```sh
cmake . -DMYSTRAN_MARCH=x86-64 -DMYSTRAN_MTUNE=generic
cmake --build . -j8
```

CPU names must be accepted by all three compilers; unsupported settings
fail at configure time. Set either option to an empty string to omit that
flag and use the compiler/toolchain default. On non-x86 targets or
toolchains without these flags, select appropriate supported values or
disable both with `-DMYSTRAN_MARCH= -DMYSTRAN_MTUNE=`.
Avoid adding competing `-march`/`-mtune` flags through `CMAKE_*_FLAGS`.

---

### Optional LDLT solver

The default solver is symmetric LDLT, which is built by default
(`MYSTRAN_ENABLE_LDLT=ON`). Its MIT-licensed sources, license, and MYSTRAN's C
adapter are in [`Source/Modules/LDLT/`](Source/Modules/LDLT/). The Fortran
dispatcher lives in `Source/UTIL/`. The in-tree sources retain MYSTRAN's
BLAS-threading correction. An OpenMP-capable C compiler and runtime are required
when LDLT is enabled.

For performance measurements, use a Release build with system OpenBLAS:

```sh
cmake -G Ninja . -DCMAKE_BUILD_TYPE=Release -DMYSTRAN_BLAS_LAPACK=SYSTEM
cmake --build . -j8
```

`MYSTRAN_LDLT_CBLAS` selects the LDLT numerical kernels:

- `AUTO` (default): use CBLAS when system OpenBLAS and its headers are
  available; otherwise use the library's reference kernels.
- `ON`: require CBLAS headers and symbols from the selected system BLAS.
- `OFF`: use reference kernels, independently of MYSTRAN's BLAS provider.

Set `MYSTRAN_ENABLE_LDLT=OFF` to omit the library. An LDLT solve attempt
then receives a warning and uses SuperLU.

Select the backend in Bulk Data:

```text
PARAM,SOLLIB,SPARSE
```

`SOLLIB=SPARSE` selects SuperLU; `SOLLIB=LDLT` (the default) tries pivoted LDLT.
The former `PARAM,SOLVER` is no longer recognized.
Restart runs that refactorize prompt for `SOLLIB`; enter `LDLT` to select it.
The `smp=N` command-line option sets the solver thread count for LDLT and
SuperLU_MT; omitted or zero selects the physical core count. The former
`PARAM,LDLT_NT` and `PARAM,SLU_NTHR` are no longer recognized. Small LDLT
factorizations remain single-threaded, and the previous OpenBLAS setting is
restored afterward. LDLT's independent subtrees can run in parallel even with
serial reference BLAS kernels. Only OpenBLAS is controlled by LDLT for its
top fronts; other CBLAS providers use their own thread controls. No
LDLT-specific environment variables are needed.

Link 3 prints the solver and its configured thread count before factoring
the stiffness matrix. The count is a setting, not a measurement of threads
used. For banded LAPACK, the message shows the requested BLAS thread target.

LDLT requires a symmetric matrix in full sparse storage. It checks held
and zero pivots, finite factors, `MAXRATIO` (including 2-by-2 blocks), and
solve residuals. Negative pivots alone are allowed. Rejected factorizations
or solves issue diagnostics and retry with SuperLU, retaining the original
matrix and right-hand side. SuperLU's existing `BAILOUT` policy still
applies to that retry. These checks do not guarantee small forward error
for an ill-conditioned model.

Use identical build settings and fixed BLAS thread counts when comparing
backends. Results can differ at floating-point roundoff and at the last
printed digit.

---

### Optional AMGCL iterative solver (SOL 101)

AMGCL 1.5.1 is a header-only, MIT-licensed algebraic multigrid library,
pinned in `submodules/amgcl`. MYSTRAN builds only the C++14/OpenMP CPU
adapter (no Boost, MPI, GPU or proprietary numerical libraries).
It is built by default; LDLT remains the default **selected** solver.

```sh
git submodule update --init submodules/amgcl
cmake -G Ninja . -DCMAKE_BUILD_TYPE=Release -DMYSTRAN_ENABLE_AMGCL=ON
cmake --build . -j8
```

Use `MYSTRAN_ENABLE_AMGCL=OFF` to omit AMGCL. Selecting it in a deck
then logs a setup failure and falls back to a direct sparse solver.

```text
PARAM,SOLLIB,AMGCL
PARAM,AMGTOL,1.E-10
PARAM,AMGITER,1000
PARAM,AMGSMTH,AUTO
PARAM,AMGRIGID,Y
```

Only SOLLIB is necessary; the other lines show their defaults.

- `AMGTOL`: relative 2-norm residual limit in the diagonally equilibrated
  system (strictly between 0 and 1). An independent original-system check
  additionally requires normwise backward error <= 1e-10 and componentwise
  backward error <= 1e-8.
- `AMGITER`: positive maximum PCG iterations per RHS.
- `AMGSMTH`: `AUTO` (default) selects `SGS` if any independent L-set
  rotational DOFs (GRID components 4--6) remain after reduction/AUTOSPC,
  if the model contains any higher-order elements (`TETRA10`, `PENTA15`,
  `HEXA20`, `TRIA6`, `QUAD8`), or if either classification is unavailable;
  otherwise it selects `SPAI0`. The element types are classified in LINK0,
  on fresh runs and restarts, before the element data is freed.
  `SPAI0` is a zero-fill sparse approximate inverse (parallel, low storage).
  `SGS` is symmetric Gauss-Seidel (potentially fewer iterations, but
  AMGCL's parallel SGS makes two additional reordered matrix copies).
  These selection rules are conservative heuristics, not an SPD test;
  a reference grid with surviving rotations can select SGS even on a
  predominantly solid model. Explicit `SPAI0` and `SGS` bypass AUTO
  selection and automatic smoother retries.
- `AMGRIGID`: `Y` supplies up to six scaled rigid-displacement candidates,
  constructed from grid locations and displacement coordinate systems on
  the independent L-set. `N` uses purely algebraic aggregation and is
  useful for memory/performance comparisons. Unavailable geometry or an
  SPOINT in the L-set also selects algebraic aggregation. Candidates need
  not be exact null vectors of the constrained stiffness matrix.

AMGCL uses smoothed aggregation, one V-cycle with one pre- and post-relaxation,
and a small direct coarse solve (threshold 256; hierarchy capped at 12
levels). The fully stored symmetric KLL (`SPARSTOR=NONSYM`, default) is
validated and diagonally equilibrated in an owned CSR matrix; the 32-bit
column indices and 32/64-bit row pointers follow MYSTRAN_ILP64. It keeps
the original KLL intact and reuses a single hierarchy over all load
subcases. As with LDLT, `smp=N` specifies the solver thread count, with 0
or omission selecting MYSTRAN's physical-core default.

This is an opt-in SPD solver, not a replacement for LDLT's pivoting and
inertia diagnostics. It does not perform an inertia/rank test or the
direct solver's pivot-ratio checks. Non-static solutions reject AMGCL.
Setup rejection, nonpositive CG curvature, nonfinite values, exhaustion
of the iteration budget, or failure of independent residual verification
trigger a warning. In AUTO mode only, if the chosen SPAI0 hierarchy fails
to construct (status 3), or a solve fails with numerical breakdown,
an invalid preconditioned residual product (status 8), exhaustion of the
iteration budget or failed residual verification, MYSTRAN retries once
with SGS. This replaces the previous hierarchy (never retains both);
on success SGS is reused for subsequent RHS of the same KLL, without
changing the requested PARAM. Status 9 (finite nonpositive search-direction
curvature), invalid input, unavailable AMGCL and memory failure bypass
the retry. Nonpositive curvature is not definitively remedied by changing
the preconditioner. If AMGCL still fails, or no retry applies, MYSTRAN uses
a direct sparse solve (LDLT when full storage is available, otherwise
SuperLU; LDLT can itself fall back to SuperLU). On a failed RHS solve the
original load is preserved, AMG storage is released before factoring,
and subsequent RHS use the same direct factors.

The F06 reports setup time, solve time, iteration count, number of
candidate modes, hierarchy bytes including scaling, residuals and fallback
status. AUTO additionally reports the first higher-order element type
found (or `NONE` or `UNKNOWN`), the active rotational L-set DOF count
(or unavailable classification), initial selection, and any smoother retry.
Each logged setup/solve time belongs to that attempt, while the linear
solution phase timing includes retries. Hierarchy bytes exclude the original MYSTRAN matrix, temporary
setup allocations, five PCG work vectors and allocator overhead; they are
not process peak RSS. Low residual does not guarantee small displacement
error for ill-conditioned problems. Compare full-model outputs against
LDLT before production use, especially for thin shells, contact-like
constraints, mechanisms and very disparate stiffnesses. Native allocation
failure inside an OpenMP region may terminate rather than safely fall back.


### Optional wide sparse indices (`MYSTRAN_ILP64`)

By default, sparse matrices are limited to about 2.1 billion (2^31 - 1)
stored terms. Very large models, typically severhal million elements, can
exceed this during assembly, reduction or factorization. Configure with
`-DMYSTRAN_ILP64=ON` to use 64-bit sparse term counts and offsets:

```sh
cmake -G Ninja . -DCMAKE_BUILD_TYPE=Release -DMYSTRAN_ILP64=ON
cmake --build . -j8
```

The option requires GNU Fortran and a GNU-compatible C compiler. It also
builds the bundled LDLT, SuperLU or SuperLU_MT, and METIS with 64-bit
indices. Grid, element and DOF numbers, and dense matrix dimensions, remain
32-bit integers.

BLAS and LAPACK are unaffected: both builds use an ordinary
32-bit-integer (LP64) BLAS/LAPACK, such as the standard OpenBLAS package.
Do not supply a 64-bit-integer (ILP64) BLAS, such as `libopenblas64` or
MKL's `ilp64` interface.

Results are the same as the default build. A few interfaces remain limited to
32-bit sizes: banded LAPACK, ARPACK eigenvalue workspaces, OUTPUT4 matrix
dimensions, and the LDLT debugging MatrixMarket import. A model that
exceeds any of these limits stops with a fatal error naming the limit,
instead of producing wrong results. In the default build, a sparse matrix
exceeding the 32-bit term limit likewise stops with a fatal error.

---

## Troubleshooting

While this process is meant to be straightforward, here is a list of some of
the more common issues that can arise. Other issues users find might be added
here if they're not too specific.

If your issue isn't here, you can always ask for help at the
[MYSTRAN forums](https://www.mystran.com/forums/) or the
[Discord server](https://discord.gg/9k76SkHpHM)

---

### "I'm getting "file not found" errors when running the step #2 setup command!"

Run a **`pacman -Syyu`** (note the two 'y's) and try again.

---

### "CMake is complaining about not being able to find the toolchain or the Fortran compiler or the build tool!"

Try running the commands `ninja`, `gcc`, and `gfortran`. If any of these comes
up as a "command not found", make sure they've been installed. If you're
**sure** they are, they might not be in the PATH.

---

### "CMake complains about `ARCHIVE_EXTRACT`!"

Check out the output of `cmake --version`. You must have version 3.18 or newer.
If you don't, first ensure it's up to date -- perform a system-wide update.
Windows users should not find this issue relevant -- MSYS2 ships CMake 3.27.1
as of this writing. Linux users should use their own package manager.

If your system is up to date and you still run into this issue, that means your
distro ships CMake 3.17 or older. Bad luck there. Here's what you can do:

  1. Enable a testing/unstable package channel (not all distros have one)
  2. Install the latest CMake [manually](https://cmake.org/install/)
  (might piss off your package manager)
  3. Download and extract `libf2c.zip` yourself, and comment out the
  `ARCHIVE_EXTRACT` stuff in `CMakeLists.txt`.

---

### "I'm getting random SuperLU build errors!"

SuperLU is included as a submodule. A recent update to the submodule might
require a clean build. Run `cmake --build . --target clean` and delete the
`superlu` subdirectory and run the appropriate `cmake` command again.

---

### "I'm getting cryptic linker errors related to BLAS or LAPACK!"

MYSTRAN and SuperLU both need BLAS and LAPACK. The build system
picks one of three providers via the `MYSTRAN_BLAS_LAPACK` CMake
option:

  - **`AUTO`** (default): try to locate a system BLAS and LAPACK (we
    recommend OpenBLAS); if either isn't found, fall back to the
    bundled Reference-LAPACK submodule.
  - **`SYSTEM`**: require system BLAS and LAPACK; configuration
    fails with a clear error if either cannot be found.
  - **`EMBEDDED`**: ignore the system entirely and always build the
    bundled Reference-LAPACK submodule (`submodules/lapack/`), which
    provides both BLAS and LAPACK.

Windows builds require static BLAS/LAPACK archives. The MSYS2 UCRT64
OpenBLAS package can be installed with
`pacman -S mingw-w64-ucrt-x86_64-openblas`. CMake checks for import archives
as well as static linkability: a `.a` extension alone does not guarantee
that a library is static. If no usable static libraries are found, `AUTO`
warns and uses the embedded fallback; `SYSTEM` fails instead. When supplying
`TPL_BLAS_LIBRARIES` manually on Windows, use absolute archive paths and
include any additional libraries required for static linking. The OpenMP
runtime needed by the MSYS2 OpenBLAS archive is linked statically. Use a
package matching the toolchain environment; do not mix MinGW64 and UCRT64
libraries.

The legacy `-Denable_internal_blaslib=YES` and `-DMYSTRAN_BLAS=...`
flags still work; they are mapped to `MYSTRAN_BLAS_LAPACK` with a
deprecation warning.

The bundled Reference-LAPACK is considerably slower than a tuned
implementation like OpenBLAS or MKL. That can have a significant
impact on the time it takes to run larger models. A small set of
mathematically-deviated routines (kept in
`Source/Modules/MYSTRAN_LAPACK_EXT/`) is always compiled into
MYSTRAN regardless of which provider is selected.

For `gfortran`, MYSTRAN uses `-finline-matmul-limit=16` and selects
`-fno-external-blas` for known reference BLAS, or `-fexternal-blas
-fblas-matmul-limit=16` for optimized and unidentified providers. An
unidentified provider produces a warning because its license cannot be
identified automatically. Provider identification uses library names and
resolved symlinks, so an unidentified reference library is also treated as
fast. These flags affect eligible `MATMUL` operations, not explicit BLAS
calls. The compiler's inlining depends on optimization, and for rectangular
matrices it compares the geometric mean of dimensions. MYSTRAN requires
32-bit BLAS/LAPACK integer interfaces.

---

### "I want to build offline, but the CMake script attempts to download stuff!"

Initialize the submodules before going offline:

```sh
git submodule update --init --recursive
cmake -G Ninja . -DGIT_SUBMODULE=OFF
```

The configure step applies the remaining submodule overlays locally. LDLT
is included in the MYSTRAN source tree and does not require a submodule.

---

### "The terminal output is garbled during compilation!"

Multiple threads are printing to standard output simultaneously. Ninja
serializes per-job output by default, so this should not happen with the
recommended generator. If you're using the legacy `make`/`mingw32-make`
generators and see garbled output, switch to Ninja (`cmake -G Ninja .`).

If you *really* need to keep using `make` and want readable output, ensure it
only runs with one thread by passing the option `-j1`. This will make
compilation slower, but at least you'll be able to read the output.

And if it's errors you're looking for, you can build fast with `-j[number]`,
and then `-j1` just to see the error again.

---

If your issue isn't here, you can always ask for help at the
[MYSTRAN forums](https://www.mystran.com/forums/) or the
[Discord server](https://discord.gg/9k76SkHpHM)
