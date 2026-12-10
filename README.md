# CFD Boundary Layer Laboratory

**v0.3.0-alpha.1 · Experimental prerelease**

A C++20 numerical toolkit and interactive raylib visualizer for laminar
boundary layers. Solve the Blasius or Falkner–Skan equations, inspect the
reconstructed velocity field and boundary-layer metrics, and export the
results to CSV.

This alpha is intended for evaluation of the numerical and visualization
workflows. See [release notes](CHANGELOG.md) and
[current limitations](#current-limitations).

![Blasius flow with a normalized velocity map, passive particles, and the boundary-layer thickness curve](docs/images/blasius.png)

*Blasius flow. The color scale shows `u/Ue`. The orange curve marks
`delta99`, and the panel on the right shows the similarity profile and
local metrics at the selected station.*

## Quick start

Use a C++20 compiler, CMake 3.21 or newer, and Ninja. The visualizer fetches
a pinned version of raylib on the first configure. Linux graphics
prerequisites and the MinGW-w64 build command are in the
[visualizer guide in Russian](docs/visualizer.md).

**Windows (MSVC)** · Run from the repository root in an x64 Native Tools Command Prompt.

```bat
cmake --preset x64-release -DCFD_BUILD_VISUALIZER=ON
cmake --build out/build/x64-release
out\build\x64-release\CFD-Solvers-Boundary\cfd_visualizer.exe
```

**Linux**

```sh
cmake --preset linux-release -DCFD_BUILD_VISUALIZER=ON
cmake --build out/build/linux-release
./out/build/linux-release/CFD-Solvers-Boundary/cfd_visualizer
```

### First experiment

1. Press **Space** to start or pause the particles in the initial Blasius field.
2. Select **Falkner-Skan**, enter `-0.18` in the `beta` field, and click **Recalculate flow**.
3. Click the flow field to select a station. Use the graph arrows on the right
   to browse the similarity profiles, velocity components, thickness, and skin friction.
4. Click **Export CSV** to save the active profile, field, metrics, and
   configuration under `out/visualizer/experiment-N`.

![Falkner–Skan flow at beta minus 0.18 with the transverse velocity map, grid, and transverse velocity profile](docs/images/falkner-skan.png)

*Falkner–Skan at β = −0.18. The grid, streamlines, and transverse velocity
`v` show how the flow changes across the layer.*

## Features

- Classical RK4 for fixed-size ODE systems, using C++20 and `double`.
- Full-profile initial-value integration with finite-state checks and explicit statuses.
- Bisection shooting and independent, non-iterative Topfer scaling.
- Falkner–Skan continuation on the forward-flow branch for β ∈ [−0.18, 1.0],
  with checks under mesh refinement and domain extension.
- Bilinearly sampled velocity fields, passive particles, and section metrics
  including `delta99`, displacement and momentum thickness, and skin friction.
- CSV export with exact finite-double round trips, independent of stream locale.
- Twelve CTest groups and standalone comparative benchmarks.
- Russian Doxygen-style source comments, English identifiers, UTF-8 source files.

See the [mathematical guide in Russian](docs/blasius.md) for normalization,
derivations, measured results and error interpretation, and [CHANGELOG.md](CHANGELOG.md)
for the first-version feature list.

## Requirements and architecture

The CLI, computational core, benchmarks, and tests build without raylib.
The graphics target is enabled with `CFD_BUILD_VISUALIZER=ON`.
MSVC targets use `/W4 /permissive- /utf-8`; C++ compiler extensions are disabled.

```text
CMakeLists.txt
CMakePresets.json
README.md
CHANGELOG.md
docs/
  blasius.md
  visualizer.md
  prototype-review.md
  images/
CFD-Solvers-Boundary/
  CMakeLists.txt
  CFD-Solvers-Boundary.cpp
  CFD-Solvers-Boundary.h
  numerics/
  boundary_layer/
  flow/
  simulation/
  io/
  visualization/
tests/
  numerical_tests.cpp
  flow_tests.cpp
benchmarks/blasius_benchmark.cpp
```

| CMake target | Purpose |
| --- | --- |
| `cfd_core` | Static library: solvers, profile interpolation, physical fields, particle advection and CSV writers. |
| `CFD-Solvers-Boundary` | Minimal CLI and standalone demonstration; defaults to Topfer. |
| `cfd_tests` | Six independent groups registered with CTest; enabled by `BUILD_TESTING=ON` (default). |
| `cfd_benchmarks` | Standalone Shooting/Topfer experiments and median timing table. |
| `cfd_flow_tests` | Six graphics-independent verification groups for the laboratory. |
| `cfd_visualizer` | Desktop laboratory, enabled by `-DCFD_BUILD_VISUALIZER=ON`. |

All executables link to `cfd_core`. Solver implementations are compiled once;
RK4 remains header-only. The CSV module uses the shared profile type without
calling either solver. Computation does not depend on console or file I/O.

## Headless build and tests

Open the root folder in Visual Studio and select `x64-debug` or `x64-release`.
Alternatively, use an x64 Native Tools Command Prompt with CMake and Ninja on
PATH, from the repository root:

```bat
cmake --preset x64-debug -DCFD_BUILD_VISUALIZER=OFF
cmake --build out/build/x64-debug
ctest --test-dir out/build/x64-debug --output-on-failure

cmake --preset x64-release -DCFD_BUILD_VISUALIZER=OFF
cmake --build out/build/x64-release
ctest --test-dir out/build/x64-release --output-on-failure
```

On Linux, use the `linux-debug` and `linux-release` presets and matching
directories under `out/build/`. Verified configurations and numerical results
are listed in the [prototype review report](docs/prototype-review.md).

The groups are `rk4`, `blasius_rhs`, `blasius_ivp`, `blasius_shooting`,
`blasius_topfer` and `csv_export`. Additional groups cover Falkner–Skan,
interpolation, flow fields, boundary-layer metrics, particles and experiment
export. Checks remain active in Release; no mandatory
check uses `assert`. Failures report the condition and source location.

```bat
ctest --test-dir out/build/x64-release -N
ctest --test-dir out/build/x64-release -R "^csv_export$" --output-on-failure
out\build\x64-release\CFD-Solvers-Boundary\cfd_tests.exe blasius_topfer
```

## CLI and profile export

No arguments means a Topfer demonstration without creating a file. The CLI
reports solver status, `f''(0)`, integration count, point count and actual endpoint.

```bat
out\build\x64-release\CFD-Solvers-Boundary\CFD-Solvers-Boundary.exe
out\build\x64-release\CFD-Solvers-Boundary\CFD-Solvers-Boundary.exe --help
out\build\x64-release\CFD-Solvers-Boundary\CFD-Solvers-Boundary.exe --method shooting
```

For explicit export, create the destination directory first:

```bat
mkdir out\results
out\build\x64-release\CFD-Solvers-Boundary\CFD-Solvers-Boundary.exe --method shooting --output out\results\shooting.csv
out\build\x64-release\CFD-Solvers-Boundary\CFD-Solvers-Boundary.exe --method topfer --output out\results\topfer.csv
```

Use the same paths under `out/build/x64-debug` for Debug. Quote paths containing
spaces. Existing output files are overwritten; parent directories are not created.
Export starts only after solver success. Exit codes: 0 for success/help, 1 for a
solver or file error, 2 for invalid arguments. Unknown options, unsupported methods,
missing values and duplicate method/output options are rejected.

The writer API is:

```cpp
void cfd::io::export_profile_csv(
    std::ostream& output,
    std::span<const cfd::boundary_layer::SimilaritySample> profile);
```

CSV columns are `eta,f,df,ddf`, all dimensionless, in the original point order.
The writer uses `std::to_chars` with `max_digits10`, a decimal point and newline
row separators. It preserves the stream's formatting and locale and flushes at
the end. Empty profiles produce only the header. Non-finite fields throw
`std::invalid_argument` before any output; write/flush errors raise
`std::ios_base::failure` (custom stream-buffer exceptions may propagate).
Failed I/O may leave partial output; export is not transactional.
Generated examples are kept under ignored `out/`, not in Git.

## Benchmarks

```bat
out\build\x64-release\CFD-Solvers-Boundary\cfd_benchmarks.exe
```

A Debug benchmark can also run independently, but use Release for performance
comparisons. After warm-up, 31 calls per solver are measured in alternating order
with `std::chrono::steady_clock`; medians are reported. Timings include result
construction but exclude console I/O, table preparation and result destruction.
Performance is not a CTest pass criterion.

The table reports `f''(0)`, deviation from the rounded reference `0.469599988`,
integration counts, median times, their ratio and grid parameters. Reference
deviation is not a rigorous absolute-error estimate.
Shooting uses `eta_max=10`, 1000 steps and residual tolerance `1e-10`. Topfer uses
`xi_max=10`, 1000 steps and decay tolerance `1e-10`; its transformed endpoint is
approximately `eta_max=12.86542`. Their physical domains and steps differ.
Profiles from different solvers are not compared by array index.

## Current limitations

- The flow model assumes a steady laminar similarity boundary layer.
  The Falkner–Skan solver follows the forward-flow branch.
- The solvers use fixed grids. Mesh and domain checks estimate sensitivity.
  Topfer's final slope equals one by construction, and its decay check provides
  an additional diagnostic.
- The Blasius CLI exposes solver and output selection. Its numerical settings
  are available through the C++ configuration structs.
- The visualizer recalculates synchronously. Large grids and particle counts
  can reduce playback speed.
