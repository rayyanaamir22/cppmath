# solve plan

_Last updated 2026-12-24 · status: **active**_

Solving equations: the last step of the symbolic engine's parse → manipulate → solve pipeline ([PLAN.md](../../PLAN.md) track 1). `solve` reads equations, classifies them, and hands each to the module that can solve it, preferring exact answers. It is a consumer of [core](../core/plan.md), like every module but sets.

How it is built: [docs/architecture/solve.md](../../docs/architecture/solve.md). How to use it: [docs/guide/symbolic.md](../../docs/guide/symbolic.md).

## Status

- **`solve/solve.hpp`:** `solve(text)` and `solve(equations)`, with `SolveOptions` (the unknowns, a numerical search interval).
- **`solve/problem.hpp`:** `Equation` and `parse_equations` (statements separated by `;` or new lines; parse errors positioned in the whole text).
- **`solve/solution.hpp`:** `SolutionSet`, with exact values as expressions, numeric values, multiplicities, the method and caveats; answers by cases, conditions, and integer families.
- **`solve/identities.hpp`:** the rule book and its case tables.
- **Methods:**
  - exact linear systems, by Gaussian elimination over ℚ;
  - exact roots of polynomials over ℚ: linear and quadratic factors in radicals, higher degrees numerically, and the non-real roots reported;
  - the quadratic formula, also with symbolic coefficients and after a substitution (`e^{2x} - 3e^{x} + 2 = 0`);
  - exact rational equations, with poles left out;
  - identities with every case of their parameters (`a^{x} = 1`), periodic families (`\sin x = \frac{1}{2}`), and isolation of the unknown, from a precomputed rule book ([identities](../identities/plan.md));
  - numeric roots of real polynomials;
  - a numerical search for any other equation in one unknown.
- **Interfaces:** `example_solve` (command line and interactive); `test_solve`; `test_guide`, which checks the guide's snippets.

## Roadmap

- [x] **1. Single equations and linear systems** (issue #12), with the API guide and a command-line entry point.
- [ ] **2. Inequalities in one unknown,** answered as sets: `x^2 < 4` → `(-2, 2)`. A sign chart between the real roots, built with `sets::from_pieces` ([sets](../sets/plan.md) normal form).
- [x] **3. Rational equations:** clear denominators (`algebra::to_rational_function`), and drop roots where a denominator of the equation as written is 0.
- [x] **3b. LaTeX** (issue #17): equations in LaTeX, answers as LaTeX (`toLatex`), auto-detection.
- [ ] **4. Symbolic parameters:** `a*x + b = 0` → `x = -b/a` when `a ≠ 0`, with the conditions reported. Uses algebra's `Symbolic` coefficients. In part through [identities](../identities/plan.md): one equation in one unknown with parameters is solved case by case when its isolation moves and identities apply (`a*x + b = 0`, `x^{2} = a`). Quadratics with symbolic coefficients are done (#29): one case per sign of the discriminant, and a = 0. Open: parameters in systems, and symbolic polynomials of degree 3 and up.
- [ ] **5. Nonlinear systems:** Newton's method with a Jacobian. Both prerequisites are done: `calculus::jacobian` ([calculus](../calculus/plan.md) item 1) and LU ([linalg](../linalg/plan.md) item 5); `example_calculus` already runs Newton's method on a 2 x 2 system.
- [ ] **6. More domains and formulas:** complex solutions are done for polynomial equations and symbolic quadratics (`Domain::Complex`, #31); open: complex solutions of other equations (eˣ = −1 needs the complex logarithm in the identities), cubic and quartic formulas in radicals, and solving over F_p (enumeration, or `algebra::factor`).
- [ ] **7. Equations with transcendental structure** (`exp(2x) = 3`, `sin(x) = 1/2`): inverse functions, with periodic families of solutions. In part through [identities](../identities/plan.md): one occurrence of the unknown inside `exp`, `log`, powers, `sin`, `cos`, `tan`, `abs` is isolated exactly. Open: several occurrences (`2^{x} = 3^{x+1}`, `\sin x = \cos x`).
- [x] **7b. Radicals, absolute values and inverse functions** (found testing the UI): one square root with polynomials (`\sqrt{x} = x - 2`), squared and checked; `\sqrt{u} = \sqrt{v}`; `|u| = v` with the unknown on both sides; `x^{n} = c` in radicals; `\arcsin`, `\arccos`, `\arctan`, `\sinh`, `\cosh` inverted within their ranges.
- [x] **8. Substitution** (#29): a quadratic in eˣ, aˣ, sin x, ln x or xᵏ, solved by the quadratic formula for that, then for x: `e^{2x} - 3e^{x} + 2 = 0`, `4^{x} - 2^{x} - 2 = 0`, `2\sin^{2} x - \sin x - 1 = 0`, `x^{4} - x^{2} - 1 = 0`. *Later:* polynomials of degree 3 and up in such a g (`e^{3x} - 6e^{2x} + 11e^{x} - 6 = 0`), and quadratics in √x, which the radical method solves now.
- [ ] **9. More radicals:** two or more square roots (`\sqrt{x+1} + \sqrt{x} = 3`), other fractional powers (`x^{2/3} = 4`), and irrational coefficients (`\sqrt{\pi x} = x`).
- [ ] **10. Logarithm laws:** `\ln x + \ln(x-1) = \ln 2`, by combining the logarithms and checking the domain.
- [ ] **11. Quotients equal to 0** beyond rational functions: `\frac{\sin x}{x} = 0` from the numerator, dropping the zeros of the denominator. Also `\tanh x = c`, which is read as a quotient.
- [ ] **12. Recognise exact values among numerical roots:** `x^{x} = 4` finds x ≈ 2; substituting 2 exactly would prove it.

## Connections

- **Needs:** [core](../core/plan.md) (parsing, simplifying), [algebra](../algebra/plan.md) (`to_rational_polynomial`, `linear_coefficients`, `factor_rational`, `real_roots`), [numerics](../numerics/plan.md) (`find_roots`, Brent), [number_theory](../number_theory/plan.md) (`BigRational`).
- **Offers:** the user-facing entry point of the library.

## Decisions needed

- **Search interval:** the numerical search looks in [-100, 100] by default. Should it widen automatically when it finds nothing?
- **Output format:** should `toString` also offer a parseable form (`x = sqrt(2) or x = -sqrt(2)` as a Bool expression)?
