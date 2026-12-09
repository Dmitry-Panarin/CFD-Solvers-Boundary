# CFD-Solvers-Boundary

A scientific and engineering laboratory for boundary-layer research.
The project provides a header-only classical RK4 step for fixed-size ODE systems
and temporary numerical checks in the console application. A graphical interface
is not implemented yet.

## Technologies

- C++20 with compiler extensions disabled
- CMake 3.21 or newer and Ninja
- Windows, Visual Studio and the MSVC C++ toolchain
- Git for local version control

The existing directory and executable target are named `CFD-Solvers-Boundary`.
MSVC builds use `/W4` and `/permissive-`.

## Build and run

Install Visual Studio with the Desktop development with C++ workload and CMake
tools. Open this folder in Visual Studio and select the `x64-debug` or
`x64-release` CMake preset, then build and run the application.

Alternatively, use an x64 Native Tools Command Prompt for Visual Studio with
CMake and Ninja on PATH, from the project root:

```bat
cmake --preset x64-debug
cmake --build out/build/x64-debug
out\build\x64-debug\CFD-Solvers-Boundary\CFD-Solvers-Boundary.exe

cmake --preset x64-release
cmake --build out/build/x64-release
out\build\x64-release\CFD-Solvers-Boundary\CFD-Solvers-Boundary.exe
```

Both configurations check exponential growth, a harmonic oscillator and a
nonautonomous ODE on [0, 1]. They print errors and observed convergence orders
and return zero if all checks pass (nonzero otherwise).
