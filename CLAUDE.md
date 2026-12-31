# CLAUDE.md

Guidance for working in this repo. For the project's goals and cross-module priorities see [PLAN.md](PLAN.md); for what to do in a module see its plan, [plans/<module>/plan.md](plans/).

## What this is

`cppmath` is a personal C++17 math library that grows with the author's math-major coursework (abstract algebra, linear algebra, set theory, number theory, combinatorics, graph theory, calculus). It has two goals, and both matter:

1. **Model the mathematics faithfully.** Class hierarchies should mirror the math (a Field *is* an algebraic structure with two operations, a Set is something you can test membership in, etc.).
2. **Learn low-level acceleration.** Where it's a natural fit, use C++-specific performance features: SIMD intrinsics, cache-friendly layouts, templates and constexpr. Keep a plain scalar path next to each one so the two can be compared and benchmarked.

The code is a learning project as well as a library. When writing code, prefer clarity and explain the non-obvious parts (why an intrinsic is used, what invariant a class keeps), and don't use a clever abstraction where a simple one would do.

## Build and test

There is no CMake. Everything goes through the hand-written [Makefile](Makefile) with `g++ -std=c++17 -Iinclude -Iinclude/doctest/doctest`.

```sh
git submodule update --init --recursive   # doctest lives in include/doctest (submodule)
make -j8 test          # build + run every target in $(TESTS); fails if any suite does
make test_prime        # build a single test binary, then ./test_prime
make all               # tests + examples
make lib               # build/libcppmath.a: every src/**/*.cpp at -O2, found automatically
make benchmarks        # build benchmarks/*/*.cpp with -O3 (+ -mavx on x86_64)
make run-benchmarks
make check-docs        # doc comments match their signatures (clang -Wdocumentation)
make clean
```

- **The Makefile lists targets by hand.** A new test, example, or `.cpp` dependency won't build until you add it to `TESTS`/`EXAMPLES` and give it a rule that lists every `src/*.cpp` it links against, inside `$(call obj,...)`.
- **Objects are shared.** Each source is compiled once, into `build/`, for all tests and examples, and a changed header rebuilds only what includes it. Benchmarks are compiled separately, with `-O3`.
- Binaries go in the repo root (`./test_matrix`, etc.) and are gitignored.
- The dev machine is **Apple Silicon (arm64)**. The `#if defined(__AVX__)` AVX paths are compiled out here; CI builds and tests them on Linux. See the SIMD section.

## Layout

Each module has its pieces at the same path under several roots:

```
include/cppmath/<module>/...hpp   public headers
src/<module>/...cpp               implementations
tests/<module>/test_*.cpp         doctest tests
examples/<module>/[<part>/]<name>.cpp   runnable examples (print to stdout); built as ./example_<name>
benchmarks/<module>/bench_*.cpp   timing harnesses (std::chrono)
docs/architecture/<module>.md     design docs / mermaid diagrams
docs/guide/                       user guides (how to use, with snippets checked by tests/guide)
plans/<module>/plan.md            what to do next: status, roadmap, decisions needed
```

Modules: `abstract_algebra`, `algebra` (polynomials), `api` (step-by-step answers for user interfaces), `calculus`, `category`, `combinatorics`, `core` (symbolic expressions), `diffeq` (differential equations), `geometry`, `graph`, `linalg`, `number_theory`, `numerics`, `sets`, `solve` (equations; the symbolic engine's entry point), `stats`, `utils`. `stats` is still an empty stub; each module's status is in [PLAN.md](PLAN.md).

## Conventions

- **Namespaces:** `cppmath::<module>`, e.g. `cppmath::linalg`, `cppmath::abstract_algebra`, `cppmath::sets`, `cppmath::core`. Example or demo concrete types go in a nested `example` namespace (e.g. `abstract_algebra::example::FiniteField`).
- **Headers:** `#pragma once`. Include paths go from `include/`: `#include "cppmath/sets/Set.hpp"`. Prefer this over `../` relative includes (a stale one broke `Vector` once).
- **Templates:** template definitions live in the header (e.g. `Matrix<T>` is header-only; `src/linalg/matrix.cpp` is intentionally empty).
- **File naming:** class-per-file modules use `PascalCase.hpp` (`sets/`, `core/`, `abstract_algebra/`). Function-collection modules use `lowercase.hpp` (`prime.hpp`, `combo.hpp`, `root.hpp`).
- **Docs:** every public API is documented. See [Documentation](#documentation) below.
- **Plans vs architecture docs:** `plans/<module>/plan.md` says what to do; `docs/architecture/<module>.md` says how it is built. When you finish a roadmap item, tick it in the module's plan and move any lasting explanation of the design into the architecture doc. Keep `PLAN.md` to goals, the module index and cross-module tracks.
- **Errors:** throw `std::invalid_argument` or `std::out_of_range` on dimension mismatch, bad index, or bad domain.

### Documentation

Doc comments are mandatory for the public API. In VS Code the C/C++ extension (cpptools) shows them on hover and in completion, much like Python docstrings, though unlike Python they aren't available at runtime.

- **What:** every public class, struct, enum and free function, and every public or protected method, declared under `include/`.
- **Where:** immediately above the declaration in the **header**, because hover reads it from there even when the definition is in a `.cpp`. `.cpp` files keep ordinary `//` comments explaining how and why, not a second copy of the doc.
- **Format:** `/** @brief One sentence. */`, plus a paragraph when the math or design needs it. Add `@param` / `@return` when the name and type don't already say it. Always add `@throws` for every exception type a function can throw. Use `@code ... @endcode` for a short example where it helps.
- **Classes:** say what mathematical object the class models, the invariant it keeps, and any ownership or lifetime rules (e.g. a non-owning pointer that must outlive the object).
- **Shortcuts:**
  - Trivial accessors may use a one-line `///`.
  - Enum values and fields use a trailing `///<`.
  - An override needs no comment if the base virtual is documented and the behaviour is the same; document it if the behaviour differs or it adds `@throws`.
  - Private members, `detail` / anonymous-namespace helpers, tests and examples are exempt.
- **Check:** `clang++ -std=c++17 -Iinclude -Wdocumentation -fsyntax-only <header>` flags `@param` names that don't match the signature.

### Abstract algebra (CRTP + virtual operations)

See [docs/architecture/abstract_algebra.md](docs/architecture/abstract_algebra.md).
- Structures are `template<typename Derived, typename ElementType>` (CRTP) and inherit `AlgebraicStructure<ElementType>`.
- Elements come in two styles. Discrete structures (`FiniteGroup`, the ring and field examples) use element types that inherit `AlgebraicElement<Derived, StructureType>`. Continuous ones (`LieGroup`, `LieAlgebra`, quaternions) use plain values, compared to a tolerance.
- Groups provide `inverse`, `equal` and `compose` at the structure level, so algorithms in `group/GroupAlgorithms.hpp` work for every group.
- Operations are `AlgebraicOperation<ElementType, StructureType>` subclasses, exposed through pure virtual accessors (`operation()`, `addition_op()`, `multiplication_op()`, `scalar_multiplication_op()`).
- Concrete finite structures (e.g. `FiniteField` mod p, S3) are examples. They are not part of the abstract hierarchy.

### Sets and symbolic core (immutable trees of `unique_ptr`)

See [docs/architecture/sets.md](docs/architecture/sets.md).
- `sets::Set` and `core::Expression` are abstract bases manipulated polymorphically through `std::unique_ptr`. Operations return **new** objects and never mutate their inputs. Every node implements `clone()` and `toString()`.
- `toString()` output is **parsed by `core::parse::Parser`**. Keep it canonical and fully parenthesised (`(x + 1)`, `([0, 1) U {1, 2})`).
- `core::Function` holds non-owning `const sets::Set*` for domain and codomain, and owns its `rule` expression.

### SIMD

New SIMD code goes through the shared helper [include/cppmath/utils/simd.hpp](include/cppmath/utils/simd.hpp); `linalg::Vector` in [src/linalg/vector.cpp](src/linalg/vector.cpp) is the reference user (see [docs/architecture/linalg.md](docs/architecture/linalg.md)):
- A public method takes a `bool vectorize` flag. The SIMD path runs only if the flag is set **and** SIMD is compiled in (`simd::enabled`). `simd::for_each_pack(n, vectorize, body, tail)` runs the pack body, then the scalar tail on the leftover elements (and on everything when `vectorize` is false).
- The helper picks the ISA: AVX when `__AVX__` is defined (the benchmarks pass `-mavx` on x86-64), NEON when `__ARM_NEON` is, otherwise a one-lane scalar stand-in. Guard on `__AVX__` rather than `__x86_64__` in any hand-written intrinsics: an x86-64 build without `-mavx` can't compile them.
- Loads and stores are unaligned unless the storage is known to be aligned.
- Each SIMD path should have a test that checks it matches the scalar path (within a stated tolerance for reductions, whose summation order differs), and a benchmark in `benchmarks/<module>/` that times both, using `utils/benchmark.hpp` (`measure`, `do_not_optimize`).
- Development happens on arm64, so NEON is the path that actually runs locally. At `-O3` clang auto-vectorises simple element-wise loops itself; explicit SIMD pays off for reductions and register-tiled kernels, so check the benchmark before claiming a speed-up.

## Testing

- Tests use **doctest**: `#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN`, `#include "doctest.h"`, `TEST_CASE` / `SUBCASE` / `CHECK`. Compare floats with `doctest::Approx`.
- **Locally, run only the tests a change touches** (`make test_solve && ./test_solve`). The full suite runs in GitHub Actions ([ci.yml](.github/workflows/ci.yml)) on every push to any branch: tests, examples and benchmarks on Linux (GCC) and macOS (Clang, NEON), the tests under ASan and UBSan, and the doc-comment check. Push the branch, then fix what breaks before the pull request is final: `gh run watch`, `gh run view --log-failed`.
- On macOS `make` is Apple's GNU Make 3.81 and `g++` is clang. If a build tool goes missing, check `which make g++`.

## Releases

The version is in [version.hpp](include/cppmath/version.hpp) and the notes in [CHANGELOG.md](CHANGELOG.md). A release PR updates both; after it merges and CI passes on `main`, tag that commit `vX.Y.Z`. `test_library` links only `libcppmath.a`, as a user's program would, and checks the program in the README.

## Git

- Work happens on feature branches named after the module (`abstract-algebra`, `calculus`, `core`) and merges to `main` via PR.
