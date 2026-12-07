# Project Overview

CiE is an experimental implementation of the finite cell method, focusing on GPU support, adaptive refinement strategies, multigrid preconditioners and other new developments.

# Technology Stack

Main language is `C++20`, with occasional `python` bindings via `pybind11` and `python` scripts for demos. Build system is based on `CMake`. Target platforms are `Linux` (at least `Arch`-based distros and `Ubuntu`) and `MacOS` (M-series). Target compilers are `GCC` (on `Linux`, min 14), `Clang` (`Linux` and `MacOS`, at least 19, from `Homebrew` on `MacOS` instead of `Apple Clang`), as well as `AdaptiveCpp` (currently with `Clang` 19).

# Architecture

## `linalg`

### Spaces

Classes satisfying the `LinalgSpaceLike` concept, such as `DefaultSpace` and `SYCLSpace`, define basic linear algebra operations required to implement higher level algorithms while abstracting memory management and concurrency away.

### Operators

The `LinearOperator` concept defines an object/function responsible for computing $\alpha x + \beta f(x)$.

## `fem`

### Expressions

Mathematical functions are represented through the `Expression` interface, of which several subflavors exist. `SliceableExpression` is a special type of `Expression` that builds on top of `AnsatzSpace` (or its derivative), that has an extended interface for evaluating it assuming only a subset of the ansatz functions are active. `IntegrandProcessor` is responsible for generating quadrature points and evaluating integrands (expressions satisfying `SliceableExpression`) at them, then handing the results to a consumer.

The core expression is `AnsatzSpace`, a `D`-dimensional outer product basis over `D` sets of single variate functions. `AnsatzSpace` represents that basis over a single cell. Integrands build on top of `AnsatzSpace`.

# Repository Structure

CiE is a superproject consisting of several subprojects located either in `libraries` or `executables`.
- `libraries`
    - `cieutils` : Basic data structures, algorithms and utility functions.
    - `linalg` : Simple linear algebra library primarily focusing on solving moderate/large sparse linear systems.
    - `geo` : Basic data structures and algorithms for computational geometry.
    - `fem` : FCM implementation.
    - `ciegl` : Graphics library for `geo` and `fem`. Currently out-of-date and unmaintained.

- `executables`
    - `fem_examples` : Executable demos for `fem`.
    - `geo_examples` : Executables demos for `geo`. Currently out-of-date and unmaintained.
    - `bad_apple` : Quadtree-based Bad Apple!! renderig. Currently out-of-date and unmaintained.
    - `benchmarks` : Executable benchmarks intended to provide data for performance regression tests. Currently out-of-date and unmaintained.

# Development Workflow

## Build

The default build command is:
```bash
./build.sh -c acpp -t RelWithDebInfo -a cieutils -a linalg -a geo -a fem -a fem_examples
```

This script can be queried for help (`-h`). You can select a different compiler, choose a build type, pick which subprojects to compile, etc.

Libraries are built as **static** libraries by default. Shared libraries are only built when Python bindings are requested (`-y`), because the Python modules link against shared libraries. Python bindings are disabled by default.

Compiler optimization settings live in `cmake/CIECompilerOptions.cmake` and are applied to every library, testrunner, Python module and executable. Defaults for non-Debug builds:

- **LTO** enabled (`-L` disables it).
- **Native CPU tuning** enabled (`-n` disables it). On ARM64 (Apple M1) this uses `-mcpu=native`; on x86 it uses `-march=native -mtune=native`. Override the detected flags with `-o -DCIE_NATIVE_ARCH_FLAGS_OVERRIDE=<flags>` (e.g. `-march=x86-64-v3` for a portable binary).
- **Split DWARF** enabled on ELF platforms.
- `-fno-plt`, `-Wl,--as-needed`, and, for shared builds, `-fno-semantic-interposition` and `-fvisibility-inlines-hidden`.

`RelWithDebInfo` builds default to **`-O3`** (overriding the build type's `-O2`), because that was measurably faster on the `poisson2D` benchmark. Use `-O 2` to restore the build type's optimization level.

Additional build switches:

```bash
./build.sh ... -O 2      # restore the build type's -O2
./build.sh ... -f        # -ffast-math (numerics change; benchmark only)
./build.sh ... -T        # do not build testrunners
./build.sh ... -y        # Python bindings (implies shared libraries)
```

`-ffast-math` is deliberately opt-in. The solver contains explicit `std::isfinite`/Infinity handling, so fast-math changes results and has been observed to break `poisson2D` postprocessing. Do not use it for correctness runs.

### Profile-guided optimization

`pgo.sh` runs the complete two-phase PGO workflow using `poisson2D` as the training workload:

```bash
./pgo.sh -c acpp
./pgo.sh -c acpp -r 3 -O 3 -f     # more training runs, -O3, fast-math
```

It builds an instrumented tree in `build-pgo`, runs the training workload, merges the profiles, wipes the CMake cache, and rebuilds the same directory with the profiles. The profile directory (`build-pgo-profile`) lives outside the build tree so it survives the cache wipe. GCC requires the same build directory path in both phases; the script takes care of that.

### Benchmarking

`benchmark_poisson2D.sh` builds and runs `poisson2D` under several optimization configurations and prints wall-clock and application-reported timings:

```bash
./benchmark_poisson2D.sh -c acpp
./benchmark_poisson2D.sh -c gcc -r 5 all
```

Available configurations: `baseline` (shared, `-O2`, no LTO/native), `static`, `lto`, `lto-native` (all at `-O2`), `lto-native-o3` (project default), `lto-native-fastmath`, and `pgo`.

## Tests

Each project in `libraries` has an associated executable testrunner (`*_testrunner`). All tests in those should pass, except the ones marked as expected failures. All executables, including testrunners, get built to `build/bin`.

Currently, `poisson2D` from `fem_examples` is the most comprehensive program within this repository. As a system test, run and compare its results (files, `stdout`, performance, etc.) with earlier ones.

```bash
bash -c "cd executables/fem_examples/src/poisson2D/closed_dirichlet_loop && ../../../../../build/bin/poisson2D config.json"
```

## Executables

All executables get build into `build/bin`.

## Python Scripts

`Python` modules get installed to `~/.local/lib`. Add it to `PYTHONPATH` before executing scripts from `CiE`. Non-module scripts should be executed from the repository.

# Coding Conventions

The repository has `clang-tidy` and `clang-format` configurations. Use them.

Avoid duplicate code. Reuse available functionality whenever practical. Design new abstractions to be reusable. Respect existing style and conventions.

Where possible, use non-owning ranges (like `std::span`) in function arguments instead of expecting memory managing objects (such as `std::vector`). Since this project is a single-source implementation using `SYCL`, low-level functions should be written in device code compatible fashion when possible, to enable their use in device kernels. This primarily means no memory allocations or exceptions. Of course code that is not meant to ever be executed on a device need not conform to these requirements.

# Important Constraints

ToDo

# Documentation Index

ToDO
