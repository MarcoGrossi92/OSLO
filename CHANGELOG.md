# Changelog

All notable changes to OSLO are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and OSLO numbers its releases by
[Semantic Versioning](https://semver.org/): a release is a tag `vX.Y.Z` on `main`.

## [Unreleased]

### Added

- A reusable CVODE session for repeated integrations, without shared solver state.

## [1.1.2] - 2026-12-09

### Added

- `CHANGELOG.md`, with the changes of every release since 1.0.0, and the release steps in the README.
- Test `radau5_last_step`.

### Fixed

- `H-radau5`: a step that rounded onto the end time without being flagged as the last one stopped the
  integration with status -3 ("STEP SIZE TOO SMALL, H= 0") after the whole interval was integrated; it
  now ends it with success. Seen with fast floating point (gfortran -O3 -ffast-math, ifx -O2), where the
  end-of-interval test and the end of the step are rounded differently.
- README: the test table lists the SDIRK4 tests.

## [1.1.1] - 2026-11-26

### Fixed

- `H-sdirk4`: the finite-difference Jacobian used a rounding unit 1000 times too small (1.1e-19);
  it now uses that of double precision.
- `H-sdirk4`: a NaN or infinity in the right-hand side at a trial state rejects and halves the step;
  before, the step could be accepted and a NaN returned with success.

### Added

- Tests `sdirk4_jacobian_step` and `sdirk4_trial_nan`.

## [1.1.0] - 2026-10-28

### Added

- `OSLO_SUNDIALS_DIR`: installs SUNDIALS outside the sources, so other copies of OSLO can reuse it.
- `ctest` suite (`robertson`, `exact_solutions`, `options`, `robertsonOMP`), a pre-push hook and CI on
  pull requests (gfortran with and without OpenMP and SUNDIALS, ifx).

### Changed

- SUNDIALS v7.9.0, cloned over HTTPS and only when it has to be built; it is rebuilt once.
- The SUNDIALS stamp records its commit, the compilers and the flags; a change of any rebuilds it.
- Results change for FATODE's Rosenbrock solvers and for `H-rodas` on time-dependent problems (see Fixed).
- **Breaking.** ifx with OpenMP: `ros2`, `ros3`, `ros4`, `rodas3`, `rodas4` are disabled
  (wrong results in parallel regions); use `H-rodas`.

### Fixed

- FATODE Rosenbrock solvers: single-precision coefficients limited the error to about 1e-6.
- `H-rodas` ignored the time dependence of the right-hand side.
- OpenMP builds of OSLO alone with CMake 4: CMake's `FindOpenMP` replaces the bundled module.

### Removed

- **Breaking.** Intel ODE (`dodesol`, `lib/Intel-ODE`): it crashed on its first step on Linux.
- `scripts/test.sh`, replaced by `ctest`.

## [1.0.0] - 2026-10-19

First release: one interface (`setup_odesolver`) to the Hairer, FATODE, SUNDIALS and Intel ODE solvers.

[Unreleased]: https://github.com/MarcoGrossi92/OSLO/compare/v1.1.2...HEAD
[1.1.2]: https://github.com/MarcoGrossi92/OSLO/compare/v1.1.1...v1.1.2
[1.1.1]: https://github.com/MarcoGrossi92/OSLO/compare/v1.1.0...v1.1.1
[1.1.0]: https://github.com/MarcoGrossi92/OSLO/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/MarcoGrossi92/OSLO/releases/tag/v1.0.0
