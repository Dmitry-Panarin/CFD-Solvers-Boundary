# Changelog

## 0.1.0 — prepared, not published

First-stage Blasius Solver functionality:

- C++20 computational library with fixed-size, header-only classical RK4.
- Normalized Blasius model `f''' + f*f'' = 0` without the factor 0.5.
- Fixed-step initial-value integration with full profiles and explicit statuses.
- Bisection shooting with residual checks, iteration history and integration counts.
- Independent, one-integration Topfer solver with coordinate scaling and decay diagnostics.
- Four CMake targets separating the core, application, numerical tests and benchmarks.
- Six independent CTest groups in Debug and Release, without external frameworks.
- CSV export through `std::ostream`, locale-independent `max_digits10` formatting,
  finite-data validation and write/flush error handling.
- Minimal CLI: `--method shooting|topfer`, `--output path.csv`, `--help`.
- Reproducible grid/domain experiments and 31-run median timing comparisons.
- Russian Doxygen-style source documentation and mathematical guide in `docs/blasius.md`.
- MSVC `/W4 /permissive- /utf-8`, CMake presets and an English README.

Version 0.1.0 is set in CMake. No release tag or GitHub Release has been created.
Generated numerical results remain outside version control under `out/`.
