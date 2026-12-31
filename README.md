# cppmath

[![CI](https://github.com/rayyanaamir22/cppmath/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/rayyanaamir22/cppmath/actions/workflows/ci.yml)

A math library in C++, supporting numerous concepts I've learned as a math major :p

Alongside the math, it's a playground for low-level acceleration in C++: SIMD intrinsics, cache-friendly layouts, and templates, each benchmarked against a plain scalar version.

**What's in it:**
- **A symbolic engine:** parse text or LaTeX, simplify, differentiate, integrate, take limits, and solve equations and differential equations, with step-by-step working.
- **Algebra:** polynomials and factoring, groups, rings, fields, Galois groups, quaternions, Lie groups and Lie algebras.
- **Numerics:** linear algebra with SIMD, root finding, quadrature and ODE integrators.
- **And more:** number theory, sets, and small modules for combinatorics, graphs, rotations and category theory.

[CHANGELOG.md](CHANGELOG.md) lists what each release has and its known limits. [PLAN.md](PLAN.md) has the project's goals and module status, and [plans/](plans/) each module's roadmap.

## Getting started

Uses git submodules (for [doctest](https://github.com/doctest/doctest)):

```sh
git clone --recurse-submodules <repo-url>
# or, if already cloned:
git submodule update --init --recursive
```

## Build & test

```sh
make test             # build and run all tests
make test_matrix      # build a single test, then ./test_matrix
make all              # tests + examples (./example_group, ./example_set, ...)
make lib              # the optimised library, build/libcppmath.a
make run-benchmarks   # -O3 benchmarks, SIMD vs scalar
make clean
```

Without the Makefile:

```sh
g++ -std=c++17 -Iinclude -Iinclude/doctest/doctest -o test_graph tests/graph/test_graph.cpp src/graph/graph.cpp
./test_graph
```

## Use it in your project

Build the library once (C++17; GCC or Clang):

```sh
make -j8 lib          # build/libcppmath.a
```

Then include what you need:

```cpp
// main.cpp
#include "cppmath/calculus/diff.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include "cppmath/solve/solve.hpp"
#include <iostream>

int main() {
    using namespace cppmath;
    std::cout << solve::solve("x^2 - x - 1 = 0").toString() << "\n";      // x = (1 - sqrt(5)) / 2 or x = (1 + sqrt(5)) / 2

    core::parse::Parser parser;
    auto f = parser.parse("x^2 * sin(x)");
    std::cout << core::pretty(*core::simplify(*calculus::differentiate(*f, "x"))) << "\n";   // 2 * x * sin(x) + x ^ 2 * cos(x)
}
```

and link against it, with `cppmath` the path to this repo:

```sh
g++ -std=c++17 -Icppmath/include main.cpp cppmath/build/libcppmath.a -pthread -o main
```

For AVX on x86-64, build the library with `make lib EXTRA="-mavx -mfma"` and compile your code with the same two flags.

## Using the symbolic engine

Parse, simplify, differentiate and solve from C++ (see the [guide](docs/guide/symbolic.md)), or from the command line:

```sh
make example_solve
./example_solve "x^2 - x - 1 = 0"          # x = (1 - sqrt(5)) / 2 or x = (1 + sqrt(5)) / 2
./example_solve "2x + y = 1; x - y = 2"    # x = 1, y = -1
./example_solve '\frac{1}{x} = 5'          # LaTeX in, LaTeX out: x = \frac{1}{5}
./example_solve 'a^{x} = 1'                # by cases: x = 0 if a ≠ ±1; every x if a = 1; x = 2k if a = -1
./example_solve 'sin(x) = 1/2'             # x = pi / 6 + 2 * k * pi or x = 5 * pi / 6 + 2 * k * pi (k an integer)
./example_solve                            # type problems interactively
make example_ode
./example_ode "y'' + y = sin(x)"           # y = C₁ * cos(x) + C₂ * sin(x) - 1 / 2 * x * cos(x)
./example_ode "y' = -2y; y(0) = 1"         # y = exp(-(2 * x))
make example_pde
./example_pde "u_t = u_xx; u(x, 0) = sin(pi*x); u(0, t) = 0; u(1, t) = 0"   # u = exp(-(pi ^ 2 * t)) * sin(pi * x)
```

## Docs

- [PLAN.md](PLAN.md): goals, module index, cross-module priorities
- [docs/guide/symbolic.md](docs/guide/symbolic.md): how to use the symbolic engine (parse, evaluate, simplify, differentiate, solve)
- [plans/](plans/): what to do in each module, e.g. [plans/core/plan.md](plans/core/plan.md)
- [docs/architecture/core.md](docs/architecture/core.md): how the symbolic core is built
- [docs/architecture/algebra.md](docs/architecture/algebra.md): polynomials
- [docs/architecture/calculus.md](docs/architecture/calculus.md): derivatives, Taylor polynomials, limits, integrals
- [docs/architecture/solve.md](docs/architecture/solve.md): the equation solver
- [docs/architecture/diffeq.md](docs/architecture/diffeq.md): differential equations
- [docs/architecture/numerics.md](docs/architecture/numerics.md): root finding, quadrature, ODE integrators
- [docs/architecture/api.md](docs/architecture/api.md): step-by-step answers and the JSON entry point for UIs
- [docs/architecture/linalg.md](docs/architecture/linalg.md): matrices and their decompositions
- [CLAUDE.md](CLAUDE.md): repo conventions (layout, namespaces, SIMD and testing patterns)
- [docs/architecture/abstract_algebra.md](docs/architecture/abstract_algebra.md): algebraic structure class hierarchy
- [docs/architecture/sets.md](docs/architecture/sets.md): set class hierarchy
- [benchmarks/benchmarks.md](benchmarks/benchmarks.md): benchmark notes

## License

[MIT](LICENSE)
