# Changelog

## v0.3.0-alpha.1

First experimental release of CFD Boundary Layer Laboratory. Intended for
evaluating the visualization and numerical workflows.

- Optional raylib desktop visualizer for Blasius and Falkner–Skan profiles,
  velocity fields, streamlines, passive particles, and section metrics.
- Spatial mesh and color-map overlays, interactive section selection, and
  profile plots. The interface includes the JetBrains Mono font.
- Export of profiles, reconstructed fields, metrics, and experiment settings.
- Twelve CTest groups covering numerical solvers, interpolation, velocity
  fields, boundary-layer metrics, advection, and CSV export.
- Windows and Linux build presets and a visualizer guide.
- The CLI reports the full prerelease version supplied by CMake.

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

The 0.1.0 baseline was prepared for review without a release tag.
Generated numerical results were kept under `out/`.
