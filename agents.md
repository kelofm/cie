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
./build.sh -c acpp -t RelWithDebInfo -a cieutils -a linalg -a geo -a fem -a fem_examples`
```

This script can be queries for help (`-h`). You can select a different compiler, choose a build type, pick which subprojects to compile, etc.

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

Where possible, use non-owning ranges (like `std::span`) in function arguments instead of expecting memory managing objects (such as `std::vector`). Since this project is a single-source implementation using `SYCL`, low-level functions should be written in device code compatible fashion when possible, to enable their use in device kernels. This primarily means no memory allocations or exceptions. Of course code that is not meant to ever be executed on a device need not conform to these requirements.

# Important Constraints

ToDo

# Documentation Index

ToDO
