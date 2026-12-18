# OSLO — Unified ODE Solver Toolbox

![License](https://img.shields.io/github/license/MarcoGrossi92/OSLO)
![Fortran](https://img.shields.io/badge/Fortran-90%2B-blue)
![Platform](https://img.shields.io/badge/platform-Linux%20%7C%20macOS-lightgrey)

**OSLO (ODE SoLver toolbOx)** is a high-performance, Fortran-based toolbox for solving systems of ordinary differential equations (ODEs).
It provides a **unified and modular interface** to multiple state-of-the-art ODE solvers, allowing users to switch between stiff and non-stiff integrators with minimal code changes.

OSLO is designed for **scientific computing and HPC environments**, bundling well-established solvers libraries under a single, consistent API.

---

## Key Features

* **Unified Solver Interface**
  Switch between different ODE solvers using a common Fortran API.

* **Broad Solver Coverage**

  * Hairer & Wanner solvers for stiff and non-stiff problems
  * **FATODE** with automatic differentiation
  * **SUNDIALS** (CVODE, IDA, etc.)

* **Parallel Execution**

  * Shared-memory parallelism via **OpenMP**
  * Distributed-memory parallelism via **MPI**

* **Compiler Flexibility**

  * GNU Fortran (`gfortran`)
  * Intel Fortran (`ifort` / `ifx`)

* **Robust Linear Algebra**

  * LAPACK integration for dense and sparse systems

* **Modular Architecture**

  * Easy to extend or embed in existing Fortran codes

---

## Requirements

### Mandatory

* **CMake** ≥ 3.23
* **Fortran compiler**: GNU or Intel
* **LAPACK**
* **C compiler** (required for SUNDIALS)

### Optional

* **OpenMP** — shared-memory parallelism
* **MPI** — distributed-memory parallelism

---

## Platform Support

OSLO has been tested on the following configurations:

| OS             | Compiler       | Status |
| -------------- | -------------- | ------ |
| macOS          | GNU (gfortran) | ✅      |
| Ubuntu Linux   | GNU            | ✅      |
| Ubuntu Linux   | Intel          | ✅      |
| OpenSUSE Linux | GNU            | ✅      |
| OpenSUSE Linux | Intel          | ✅      |

The toolbox is expected to work on most Unix-like systems with a compatible Fortran compiler.

**Known limitation: ifx with OpenMP.** Built by ifx (Intel) with OpenMP, FATODE's Rosenbrock solvers (`ros2`, `ros3`,
`ros4`, `rodas3`, `rodas4`) returned wrong results, with a successful status, when called from OpenMP parallel regions.
Until the cause is found, these builds disable them: `setup_odesolver` stops with an error for any of them. `H-rodas`
(Hairer's RODAS, the method of `rodas4`) and the other solvers are not affected. Builds with gfortran, or with ifx
without OpenMP, keep all the solvers.

---

## Installation

### Quick Start

```bash
git clone https://github.com/MarcoGrossi92/OSLO.git
cd OSLO
./install.sh build --compiler=gnu
```

### Build Variants

```bash
./install.sh [GLOBAL_OPTIONS] build [OPTIONS]
```

**Global options**

* `-v, --verbose` — verbose output

**Build options**

* `--compiler=gnu|intel`
* `--use-openmp`
* `--use-mpi`
* `--use-sundials` (enabled by default)

**Examples**

```bash
# GNU compiler + OpenMP
./install.sh build --compiler=gnu --use-openmp

# Intel compiler + MPI
./install.sh build --compiler=intel --use-mpi
```

---

## Manual CMake Build

```bash
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release \
      -DUSE_OPENMP=ON \
      -DUSE_MPI=OFF \
      -DUSE_SUNDIALS=ON \
      ..
make
make install
```

`-DOSLO_SUNDIALS_DIR=<folder>` installs SUNDIALS in `<folder>` instead of `sundials-install`. An installation is used
as long as its stamp (`oslo-stamp.txt`: the SUNDIALS commit, the compilers and the flags) matches the build, and is
rebuilt otherwise; the SUNDIALS sources (the submodule `lib/sundials`) are cloned only to build it.

---

## Testing

A full build compiles the test programs in `bin/test/`; run them with `ctest`:

```bash
ctest --test-dir build --output-on-failure
```

Each program checks its results and stops with a nonzero exit status when one is wrong:

| Test                  | What it checks                                                                                       |
| --------------------- | ---------------------------------------------------------------------------------------------------- |
| `OSLO.robertson`      | Every stiff solver on Robertson's problem, against reference values, up to t = 4e10; also with the analytical Jacobian (IJAC = 1) |
| `OSLO.exact_solutions`| Every solver on problems with a known solution: Prothero-Robinson (stiff) and the harmonic oscillator |
| `OSLO.options`        | `solout`, `hmax`, interrupting from `solout`, and the failure status when the step limit is reached   |
| `OSLO.robertsonOMP`   | (with OpenMP) every solver from a parallel region on 4 threads: each result equal to the serial one   |
| `OSLO.fatode_ros_disabled.*` | (ifx with OpenMP) `setup_odesolver` refuses each of FATODE's Rosenbrock solvers               |
| `OSLO.sdirk4_jacobian_step` | `H-sdirk4` perturbs each variable for its finite-difference Jacobian by the step of double precision |
| `OSLO.sdirk4_trial_nan` | `H-sdirk4` rejects a step whose trial state has no right-hand side (a NaN): no NaN returned, no false success |
| `OSLO.cvode_session` | Reuses CVODE resources across calls and keeps independent sessions isolated |
| `OSLO.radau5_last_step` | H-radau5 ends every call at its end time with success, also when a step not flagged as the last one rounds onto it |

GitHub Actions (`.github/workflows/tests.yml`) builds OSLO and runs the suite on every pull request into `main`, in
three configurations: gfortran with OpenMP and SUNDIALS, gfortran without either, and ifx with OpenMP and SUNDIALS.

The pre-push hook in `.githooks/` runs the same suite on the build in `build/` and stops the push when a test fails.
Activate it once per clone:

```bash
git config core.hooksPath .githooks
```

---

## Usage

OSLO builds a Fortran library that can be linked into your own applications.

### Minimal Example

```fortran
use OSLO
implicit none

integer, parameter :: neq = 3
real(8) :: y(neq), t, tout
real(8) :: rtol(neq), atol(neq)
integer :: err

call setup_odesolver(N=neq, solver='dvodef90', RT=rtol, AT=atol)
call run_odesolver(neq, t, tout, y, Fgeneral, err)
```

SUNDIALS-enabled builds also provide a caller-owned CVODE session, reusing the SUNDIALS context, vectors, linear solver,
and CVODE memory. `run` initializes or reinitializes CVODE with the supplied start time and state, for example when
starting a different cell. `advance` continues the current integration without resetting its BDF history. The relative
tolerance is a scalar, as required by CVODE's scalar-vector tolerance mode; the absolute tolerance is a vector. Sessions
own their resources and reject assignment; use separate sessions for independent integrations. They are finalized
automatically when they leave scope, or can be explicitly destroyed:

```fortran
type(cvode_session_t) :: cvode
real(8) :: rtol, atol(neq)
integer :: err
call cvode%initialize(neq, err, RT=rtol, AT=atol)
call cvode%run(t, tout, y, Fgeneral, err)
call cvode%advance(tout, y, Fgeneral, err)
call cvode%destroy()
```

### Linking Against OSLO

```bash
gfortran -c your_program.f90 -Ibuild/modules
gfortran your_program.o -Lbuild/lib -lOSLO -o your_program
```

---

## Third-Party Software

### Bundled

* **Hairer & Wanner Solvers**  
  © University of Geneva — BSD-style license  
  [https://www.unige.ch/~hairer/software.html](https://www.unige.ch/~hairer/software.html)

* **FATODE**  
  Fast and Accurate ODE solver with AD — GNUv1.3 license  
  [https://people.cs.vt.edu/~asandu/Software/FATODE/](https://people.cs.vt.edu/~asandu/Software/FATODE/)

### Optional

* **SUNDIALS**  
  © Lawrence Livermore National Laboratory — BSD license  
  [https://computing.llnl.gov/projects/sundials](https://computing.llnl.gov/projects/sundials)

---

## Project Structure

```text
OSLO/
├── src/            # Core library and solvers
├── lib/            # Third-party solver sources
├── bin/            # Executables and tests
├── cmake/          # CMake modules
├── scripts/        # Helper scripts
├── install.sh      # Build helper
└── CMakeLists.txt
```

---

## Contributing

Contributions are welcome — bug fixes, solver additions, documentation, or performance improvements.

Typical workflow:

1. Fork the repo
2. Create a feature branch
3. Commit changes
4. Open a pull request, with its entry under `[Unreleased]` in [CHANGELOG.md](CHANGELOG.md)

---

## Releases

A release is a tag `vX.Y.Z` on `main`, numbered by [Semantic Versioning](https://semver.org/); projects require OSLO by
a range of releases (FLINT and MOSE take 1.1 or later 1.x). Its changes are listed in [CHANGELOG.md](CHANGELOG.md). To
make one, rename `[Unreleased]` to `[X.Y.Z] - YYYY-MM-DD`, merge into `main` through a pull request, then tag the merge
commit: `git tag vX.Y.Z origin/main && git push origin vX.Y.Z`. A pushed tag is never moved or deleted.

---

## Support

Please use the GitHub issue tracker for:

* bug reports
* feature requests
* solver questions

👉 [https://github.com/MarcoGrossi92/OSLO/issues](https://github.com/MarcoGrossi92/OSLO/issues)

---
