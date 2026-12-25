# identities plan

_Last updated 2026-12-24 · status: **first stage done**, with the quadratic formula and fundamental theorems (#29)_

Stored identities for solving equations, with **every case** of their parameters: `a^{x} = 1` gives x = 0 when a > 0 and a ≠ 1, every x when a = 1, x = 2k when a = −1, and so on. This is a cross-module feature: the pattern matcher and the inverse trigonometric functions go in [core](../core/plan.md), and the rule book and its use in the solver go in [solve](../solve/plan.md). It is the first step of solve items 4 (symbolic parameters) and 7 (transcendental equations).

## Design

- **Rules are written in LaTeX** (`"a^{u} = 1"`, `"a > 0 \land a \ne 1"`) and read once by `parse::LatexParser`. Both readers build the same trees, so rules apply to plain and LaTeX input alike, and answers print in either syntax. Nothing is converted at solve time.
- **Slots.**
  - `u` and `v` contain the unknown; every other letter (`a`, `b`, `c`) is free of it.
  - `n` is a positive integer literal; `k` names the integer of a periodic family (`x = 2k`, k ∈ ℤ).
- **Case tables, precomputed like Cayley tables.** Each parameter has an axis, and each rule's table is the product of its axes. Every cell stores the one case that holds there.
  - A real axis is given by breakpoints (`a: {−1, 0, 1}` gives 7 cells: four intervals and three points); a parity axis is even or odd.
  - The table is built once, on first use. Each case's condition is evaluated at representative points of every cell, and the build fails unless exactly one case holds in each cell: the cases must be exhaustive and disjoint.
  - When the parameters are known numbers, solving looks up their cell. When they are symbolic, every case allowed by the assumptions is reported.
- **Isolation first.** Moves like `u + c = b → u = b − c` and `c u = b` (c = 0 is its own case) are rules too, so `3 \cdot 2^{x} - 3 = 0` reaches `2^{x} = 1`.
- **Conventions:**
  - 0⁰ = 1, as in `simplify` and `std::pow`;
  - a negative base takes integer exponents only, as in `std::pow`.

## Roadmap

- [x] **1. Inverse trig in core:** `asin acos atan`, read and written in both syntaxes (`\arcsin`), with exact values at the standard angles. Exact logarithms in `simplify` (`log(8)/log(2) → 3`, `log(e) → 1`).
- [x] **2. Matcher** (`core/Match.hpp`): patterns are expressions, a repeated variable must match equal trees, `+` and `*` match in either order, and each variable is checked by a predicate.
- [x] **3. Rule book and case tables** (`solve/identities.hpp`): parse, index by head operator, build and check the tables.
- [x] **4. Answers with cases:** `SolutionSet` gains `Kind::Cases`, `Kind::Condition` and integer parameters, printed as text and as LaTeX `\begin{cases}`.
- [x] **5. Parameters in the solver:** `SolveOptions::assumptions`, the unknown chosen among `x y z t` when there are parameters, identities in the dispatch, and `example_solve --for/--assume`.
- [x] **6. The rules** (7 isolation moves, 16 identities):

  | | Rule | Cases |
  |---|---|---|
  | I1–I4 | `u + c = b`, `u - c = b`, `c - u = b`, `-u = b` | one case each |
  | I5 | `c u = b` | c ≠ 0 · c = 0, b = 0 (all) · c = 0, b ≠ 0 (none) |
  | I6 | `\frac{u}{c} = b` | c ≠ 0 · c = 0 (none) |
  | I7 | `\frac{c}{u} = b` | b ≠ 0 · b = 0, c = 0 (all, u ≠ 0) · b = 0, c ≠ 0 (none) |
  | 1 | `a^{u} = 1` | a > 0, a ≠ 1 · a = 1 · a = 0 · a = −1 · other a < 0 |
  | 2 | `a^{u} = b` | by the sign of a, whether a = 1, and the sign of b |
  | 3 | `e^{u} = b` | b > 0 · b ≤ 0 |
  | 4 | `a^{u} = a^{v}` | as rule 1 |
  | 5 | `\ln u = b` | one case |
  | 6 | `\log_{a} u = b` | a > 0, a ≠ 1 · otherwise undefined |
  | 7 | `\ln u = \ln v` | u = v, where u > 0 |
  | 8 | `u^{2} = b` (answers with `\sqrt{b}`), `u^{n} = b` | sign of b; parity of n × sign of b |
  | 9 | `\sqrt{u} = b` | b ≥ 0 · b < 0 |
  | 10 | `\lvert u \rvert = b` | b > 0 · b = 0 · b < 0 |
  | 11 | `\lvert u \rvert = \lvert v \rvert` | u = ±v |
  | 12 | `u v = 0` | either factor is 0 |
  | 13–15 | `\sin u = b`, `\cos u = b`, `\tan u = b` | \|b\| > 1, b = ±1, b = 0, the rest; periodic families with k ∈ ℤ |

- [x] **7. Tests, docs, benchmark:** (the lookup is about 60× faster than evaluating the conditions; compiling all the tables takes about 3 ms, once)
  - `test_match`, and `test_identities` with a sweep over every rule × cell that substitutes answers back;
  - a guide section, "Parameters and identities";
  - `bench_identities`, which compares table lookup with evaluating every condition.

- [x] **8. The quadratic formula and the fundamental theorems** (issue #29):
  - **The quadratic formula** (solve): a g² + b g + c = 0 for g the unknown, a power of it or a function of it, by the sign of the discriminant, with cases when the coefficients are symbolic. See [the solve architecture](../../docs/architecture/solve.md#the-quadratic-formula).
  - **The fundamental theorem of algebra** (algebra, solve): `factor_over_complex`, and the solver's non-real roots with a step that counts all n.
  - **The fundamental theorem of calculus** (calculus): d/dx ∫ₐ^{g(x)} f = f(g(x)) g′(x), named in the steps; the evaluation theorem for definite integrals, also with symbolic bounds.

## Later

- More identities: `\log_{a} u = \log_{a} v`, `a^{u} = b^{v}` (take logarithms), `\sin u = \sin v`, and quadratics in `e^{u}` (`e^{2x} - 3e^{x} + 2 = 0`, by substituting t = e^{x}).
- Inverse-function rules for `\arcsin u = b` and friends (b in the principal range).
- **Complex numbers** (issue #31): the imaginary unit `i` in core with `evaluate_complex`, and complex solutions of polynomial equations (`Domain::Complex`) are done. Euler's formula is done too: `core::rectangular` and `core::euler`, De Moivre's formula, Euler's identity in `simplify`, and steps in the API's simplify. So are irreducible, prime and coprime polynomials (`algebra/irreducible.hpp`).
- **More fundamental theorems** (issue #31), each in its own module, the ones the solver can use first:
  - number_theory: the fundamental theorem of arithmetic: done (`number_theory::factorize`, see [number_theory](../number_theory/plan.md) item 6);
  - linalg: the fundamental theorem of linear algebra: done (`linalg/subspaces.hpp` and `svd.hpp`, [linalg](../linalg/plan.md) item 11);
  - calculus: the gradient theorem for line integrals and Green's theorem on rectangles: done (`calculus/line_integral.hpp`, [calculus](../calculus/plan.md) item 12); Stokes' and the divergence theorem need surface integrals;
  - abstract_algebra: finitely generated abelian groups: done (`group/AbelianGroup.hpp`); later the fundamental theorem of Galois theory (track 3);
  - diffeq: existence and uniqueness: done (`diffeq/existence.hpp`, Picard–Lindelöf and Peano, and `solve_ode` notes when an answer may not be unique);
  - the FTC's hypothesis: done (`calculus/continuity.hpp`; `definite_integral` splits where the integrand or its antiderivative is not continuous).
- Solving for a base (`a^{x} = 1` for a): `u^{c} = b` with a symbolic exponent.
- Conditional rewrite identities for `simplify` (`\sqrt{u^{2}} = |u|`, `\ln(a^{u}) = u \ln a` for a > 0), using the same matcher and tables.
- Conditions that couple parameters (a = b), which need more than axis-aligned cells.
- Inequalities as answers (`where` cases such as u > 0 are left unsolved until [solve](../solve/plan.md) item 2).

## Decisions needed

- **Choosing the unknown:** with no `--for`, a single nonlinear equation with parameters is solved for the one of `x y z t` that appears. Should other letters be allowed, or should the solver always ask?
