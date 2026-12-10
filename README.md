# CFD-Solvers-Boundary

Version **0.1.0**, prepared for review; no release tag or GitHub Release is created.
A scientific and engineering laboratory for the normalized Blasius boundary-layer
problem `f''' + f*f'' = 0` (without the factor 0.5).

The optional **CFD Boundary Layer Laboratory** desktop prototype displays
Blasius and Falkner–Skan similarity solutions, reconstructed flow fields,
passive particles, streamlines and section metrics. See the
[Russian user and build guide](docs/visualizer.md) for controls, graphics
dependencies, numerical verification criteria, and CSV output.

## Features

- Classical RK4 for fixed-size ODE systems, using C++20 and `double`.
- Full-profile initial-value integration with finite-state checks and explicit statuses.
- Bisection shooting and independent, non-iterative Topfer scaling.
- CSV export with exact finite-double round trips, independent of stream locale.
- Six independent CTest groups and standalone comparative benchmarks.
- Russian Doxygen-style source comments, English identifiers, UTF-8 source files.

See the [mathematical guide in Russian](docs/blasius.md) for normalization,
derivations, measured results and error interpretation, and [CHANGELOG.md](CHANGELOG.md)
for the first-version feature list.

## Requirements and architecture

Windows, Visual Studio with Desktop development with C++, CMake 3.21 or newer
and Ninja. No third-party runtime, CLI or test libraries are required.
MSVC targets use `/W4 /permissive- /utf-8`; C++ compiler extensions are disabled.

```text
CMakeLists.txt
CMakePresets.json
README.md
CHANGELOG.md
docs/blasius.md
CFD-Solvers-Boundary/
  CMakeLists.txt
  CFD-Solvers-Boundary.cpp
  CFD-Solvers-Boundary.h
  numerics/rk4.hpp
  boundary_layer/blasius.hpp
  boundary_layer/blasius.cpp
  io/csv_export.hpp
  io/csv_export.cpp
tests/numerical_tests.cpp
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

## Build and test

Open the root folder in Visual Studio and select `x64-debug` or `x64-release`.
Alternatively, use an x64 Native Tools Command Prompt with CMake and Ninja on
PATH, from the repository root:

```bat
cmake --preset x64-debug
cmake --build out/build/x64-debug
ctest --test-dir out/build/x64-debug --output-on-failure

cmake --preset x64-release
cmake --build out/build/x64-release
ctest --test-dir out/build/x64-release --output-on-failure
```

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

## Run and export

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

- Only the stated Blasius normalization and fixed-step RK4 are implemented.
- No adaptive error control, automatic domain extension or rigorous total-error bound.
- Topfer's final slope equals one by construction; its decay check is diagnostic.
- Successful initial-value integration alone does not solve the far-field boundary condition.
- CLI options select only the solver and output path; numerical settings use the C++ configuration structs.
- No GUI, interpolation, dimensional velocity field, additional flow models or HTML documentation generator.
- CSV contains only the four profile columns; run configuration is recorded separately in the guide and console output.
