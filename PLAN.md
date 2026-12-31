# cppmath Plan

cppmath is a personal C++17 math library that grows with a math-major's coursework, and doubles as a project for learning low-level acceleration. This file states what the project is for and how the work fits together. What to do in each module lives in [`plans/<module>/plan.md`](plans/). Build instructions and conventions are in [CLAUDE.md](CLAUDE.md); an overview is in [README.md](README.md).

_Last reviewed: 2026-12-05._

## Central goals

1. **Model the mathematics faithfully.** Class hierarchies mirror the definitions from the coursework (a field *is* a ring-like structure with two operations; a set is something you can test membership in). Correctness and the right abstraction come before features.
2. **A symbolic engine: parse → manipulate → solve.** [core](plans/core/plan.md)'s expression trees are the centre:
   - text is parsed into a tree;
   - calculus, simplification and substitution transform it;
   - interpretations evaluate it in any algebra (ℝ, ℚ, F_p, sets, matrices);
   - the end goal is solving: equations, systems and integrals, symbolically where possible and numerically otherwise.
3. **Low-level acceleration.** SIMD intrinsics (AVX and NEON), cache-friendly layouts, `constexpr`. Every fast path sits next to a plain scalar path, with a test that they agree and a benchmark that shows the difference.
4. **A learning project.** Code explains its non-obvious parts, public APIs are documented (shown on hover), and simple abstractions beat clever ones.

## Modules

| Module | What it is | Status | Plan | How it's built |
|---|---|---|---|---|
| `core` | symbolic expressions: AST, parser, printer, interpretations, substitution, simplify | active | [plan](plans/core/plan.md) | [architecture](docs/architecture/core.md) |
| `calculus` | derivatives in one and several variables, antiderivatives, Taylor polynomials, limits | active | [plan](plans/calculus/plan.md) | [architecture](docs/architecture/calculus.md) |
| `sets` | subsets of ℝ: intervals, finite sets, unions, intersections | active | [plan](plans/sets/plan.md) | [architecture](docs/architecture/sets.md) |
| `abstract_algebra` | groups, rings, fields, Galois groups, vector spaces, Lie algebras, quaternions | active | [plan](plans/abstract_algebra/plan.md) | [architecture](docs/architecture/abstract_algebra.md) |
| `linalg` | vectors, matrices, decompositions, eigenvalues, matrix functions, fast multiply; the SIMD reference module | active | [plan](plans/linalg/plan.md) | [architecture](docs/architecture/linalg.md) |
| `algebra` | concrete polynomials: arithmetic, roots, expression conversion | active | [plan](plans/algebra/plan.md) | [architecture](docs/architecture/algebra.md) |
| `number_theory` | primes, gcd, modular arithmetic, big integers | active | [plan](plans/number_theory/plan.md) | n/a |
| `combinatorics` | counting and enumeration | early | [plan](plans/combinatorics/plan.md) | n/a |
| `numerics` | root finding, quadrature, ODE integrators, finite differences | active | [plan](plans/numerics/plan.md) | [architecture](docs/architecture/numerics.md) |
| `graph` | graphs, traversal, paths, spectra | early | [plan](plans/graph/plan.md) | n/a |
| `geometry` | points, polygons, hulls, transforms in ℝⁿ; rotations and Euler angles so far | early | [plan](plans/geometry/plan.md) | n/a |
| `stats` | descriptive statistics, distributions, regression | stub | [plan](plans/stats/plan.md) | n/a |
| `solve` | solving equations: exact linear systems and polynomial roots, numerical fallback | active | [plan](plans/solve/plan.md) | [architecture](docs/architecture/solve.md) |
| `category` | category theory on core: the syntactic category and its functors | early | [plan](plans/category/plan.md) | [architecture](docs/architecture/category.md) |
| `api` | answers with their working: the step log, steps from the solver and calculus, one JSON entry point for UIs | active | [plan](plans/api/plan.md) | [architecture](docs/architecture/api.md) |
| `diffeq` | differential equations: ODEs and PDEs in two variables, exact where classical methods apply, numerical otherwise | active | [plan](plans/diffeq/plan.md) | [architecture](docs/architecture/diffeq.md) |
| `utils` | shared helpers (number formatting; SIMD, comparison, benchmarking next) | support | [plan](plans/utils/plan.md) | n/a |

_Active_ means real code and tests with a roadmap in progress. _Early_ means some functions exist, with known gaps or bugs listed in the plan. _Stub_ means an empty header and source, with a proposed scope.

## Cross-module tracks

Work that spans modules, in priority order. Each step names the plan that owns it; tick items there, not here.

### 1. Symbolic engine (first priority)
1. **Overload resolution** (done): several operators per symbol, chosen by sort.
2. **A matrix interpretation** (done): matrices and vectors as expression values (`linalg/interpretation.hpp`).
3. **Calculus** (done): antiderivatives, gradients, Jacobians and Hessians, Taylor polynomials and limits ([calculus](plans/calculus/plan.md) items 1–7). Definite and double integrals, exact and checked by quadrature ([numerics](plans/numerics/plan.md) item 2). Next: series arithmetic ([calculus](plans/calculus/plan.md) item 8).
4. **Polynomials** (done): `Polynomial<T>`, conversion to and from expressions, like-term collection (`algebra::collect`), real and complex roots with multiplicities, factoring over finite fields and ℚ ([algebra](plans/algebra/plan.md) items 1–13).
5. **Solving** (first stage done, in the `solve` module; see the [guide](docs/guide/symbolic.md)): `solve(equation, x)` that dispatches by shape:
   - linear systems → [linalg](plans/linalg/plan.md) decompositions;
   - polynomial equations → [algebra](plans/algebra/plan.md) roots;
   - anything else → [numerics](plans/numerics/plan.md) root finding on the expression.
   It returns exact solutions where it can and numerical ones (with tolerance) otherwise. Next: inequalities, parameters and nonlinear systems ([solve](plans/solve/plan.md)); parameters and transcendental equations start with stored identities and their cases ([identities](plans/identities/plan.md)).

6. **Fundamental theorems** (issue #29, first stage done; see [identities](plans/identities/plan.md) item 8): the quadratic formula in the solver (symbolic coefficients, and after a substitution), the fundamental theorem of algebra (`algebra::factor_over_complex`, non-real roots in solutions) and of calculus (named derivative steps, symbolic bounds). Next (issue #31): ℂ in core, with complex roots as solutions, then the fundamental theorems of the other modules, listed in the identities plan.

7. **Differential equations** (first stage done, in the `diffeq` module): ODEs by classical exact methods (integrating factor, separation, exact equations, constant coefficients with undetermined coefficients), conditions fitted, every answer verified, and Dormand–Prince otherwise. PDEs in two variables (first stage done): characteristics, separation of variables, Crank–Nicolson, the method of lines and SOR. Next: ODE systems, 2-D evolution (ADI), conservation laws, BVPs and stiff solvers ([diffeq](plans/diffeq/plan.md)).

### 2. SIMD and performance
1. **The shared helper** (done): `utils/simd.hpp` with AVX and NEON ([utils](plans/utils/plan.md) item 1), so SIMD runs on the arm64 dev machine.
2. **linalg kernels** (done): NEON add/sub, FMA dot product (5–7x), and a SIMD micro-kernel matrix multiply, threaded (1.7 → 140 GFLOP/s at n = 1024) ([linalg](plans/linalg/plan.md) items 1–4).
3. **SIMD reductions** in [stats](plans/stats/plan.md) (item 2).
4. **Batch evaluation** of expressions over many points ([numerics](plans/numerics/plan.md), [core](plans/core/plan.md)).
5. **A benchmark harness** (done) and recorded results ([utils](plans/utils/plan.md) item 3, [benchmarks/benchmarks.md](benchmarks/benchmarks.md)); the older benchmarks outside linalg could move onto it.
6. **`constexpr` tables** ([combinatorics](plans/combinatorics/plan.md), [number_theory](plans/number_theory/plan.md)) and Cayley tables ([abstract_algebra](plans/abstract_algebra/plan.md)), each benchmarked.

### 3. Abstract algebra
Clean-up → polynomial rings (needs [algebra](plans/algebra/plan.md)) → quotient structures and GF(pⁿ) → Sₙ → modules → Galois theory → representations (needs [linalg](plans/linalg/plan.md)) → Lie groups and Lie algebras, starting from the quaternions. See [abstract_algebra](plans/abstract_algebra/plan.md). Category theory is exploratory: see [category](plans/category/plan.md).

### 4. A GUI (issue #25)
A Symbolab-style web calculator over the engine:
- the step-by-step engine work is done in cppmath ([api](plans/api/plan.md));
- the UI (MathLive input with keyboard tabs, KaTeX answers and collapsible steps, cppmath compiled to WebAssembly) is in its own repository, [cppmath-ui](https://github.com/rayyanaamir22/cppmath-ui), with its own plan.

### 5. Correctness backlog
Small fixes worth clearing before building on the modules, each listed in its module's plan:
- **abstract_algebra:** its private copies of primality and modular inverse (the relative includes and the header cycle are fixed, #43).
- **sets:** `FiniteSet::elements` is public and mutable.

### 6. Infrastructure
- **Build system.** The Makefile is hand-maintained: every new test or `.cpp` needs a manual rule. Options: wildcard rules (`core` already uses `$(wildcard ...)`), or CMake (installed on the dev machine). `make` here is Apple's GNU Make 3.81, so avoid newer GNU Make features.
- **Documentation upkeep:** the CLAUDE.md documentation rules (Doxygen on every public API, `-Wdocumentation` clean) and the plan/doc split below.

## How plans work

- **One plan per module:** `plans/<module>/plan.md`, mirroring `src/<module>` and `include/cppmath/<module>`.
- **Same shape everywhere:** Status (what exists, known bugs) → Roadmap (ordered checkboxes; each with the files it touches, its tests, and when it's done) → Performance → Connections → Decisions needed.
- **Proposed scope** in early modules is marked *proposed*: trim it freely.
- **Plans say what to do; [`docs/architecture/<module>.md`](docs/architecture/) says how it is built.** When a roadmap item is finished, tick it in the plan and move any lasting "how it works" explanation into the architecture doc (create one when a module's design settles).
- This file holds only goals, the module index and cross-module tracks. Resolved work is in git history.

## Long-term vision

A single symbolic mathematics engine. You type an expression or equation, then:
- it is parsed into a tree;
- it is manipulated (simplified, differentiated, integrated, substituted);
- it is solved;
- it is evaluated over whatever structure it lives in: real numbers, finite fields, sets, matrices, polynomial rings.

Abstract algebra supplies the structures, linear algebra and numerics the fast numerical machinery, and core's signature/interpretation design keeps them connected, with room for a category-theoretic view of the whole.
