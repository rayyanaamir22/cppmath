# calculus plan

_Last updated 2026-12-05 · status: **active**_

Calculus on symbolic expressions: differentiation and antiderivatives now; limits, series and multivariable calculus next. It is the main consumer of [core](../core/plan.md)'s AST, and the "manipulate" step of the root plan's parse → manipulate → solve pipeline.

How differentiation works (rule table keyed by operator name, chain rule, `simplify` afterwards) is documented in `include/cppmath/calculus/diff.hpp` and in the "Consumers outside core" section of [docs/architecture/core.md](../../docs/architecture/core.md). Antiderivatives (`calculus/integrate.hpp`) are documented in their header; their main consumer is [diffeq](../diffeq/plan.md) ([architecture](../../docs/architecture/diffeq.md)).

## Status

- **`differentiate(expr, var, rules)`:**
  - `DerivativeRules::standard()` covers `+ − × / ^` (three power-rule cases), `neg`, `sin cos tan exp log sqrt abs` and the constants `pi e inf`.
  - Custom operators get rules by copying the table and calling `define`.
  - Differentiates under `sum` when its bounds don't depend on `var`.
  - The result is simplified.
- **Unknown functions:** `differentiate(expr, var, dependencies)` treats y as a function of x (d/dx y = `diff(y, x)`), for differential equations.
- **`antiderivative(f, x)`:** linearity, a table for linear arguments, partial fractions over ℚ, substitution (derivative-divides) and integration by parts; throws when no rule applies. `test_integrate` checks every answer by differentiating it.
- **Errors:** relations, logic, sets and `prod` have no rule and throw `std::invalid_argument`.
- **Tests:** `test_diff` (11 cases), including agreement with numerical derivatives on 23 functions and second derivatives. `example_core` shows it.

## Roadmap

- [ ] **1. Several variables.**
  - `gradient(expr, vars)`, `jacobian(exprs, vars)`, `hessian(expr, vars)` returning expressions (or a matrix of expressions once [linalg](../linalg/plan.md) has an interpretation).
  - `core::Function` with several parameters, together with [core](../core/plan.md).
  - *Tests:* compare against finite differences, as `test_diff` does.
- [ ] **2. `prod`:** the logarithmic derivative `prod · sum(f'/f)`, with a documented failure when a factor is zero.
- [ ] **3. Taylor polynomials:** `taylor(expr, var, a, n)` builds `sum(k, 0, n, f^(k)(a) / k! * (x - a)^k)` as an expression, or as a [Polynomial](../algebra/plan.md) once algebra exists.
- [ ] **4. Limits:** numerical first (one-sided limits by sequences, with tolerance), then symbolic rules for indeterminate forms (L'Hôpital through `differentiate`).
- [x] **5. Integration** (`calculus/integrate.hpp`; still open: repeated irreducible quadratic denominators, trigonometric powers, a numerical fallback for `antiderivative` itself).
  - The binder `integral(x, a, b, f)` exists in core, with numerical evaluation and a derivative. Still to do: `antiderivative(f, x)`.
  - A symbolic rule table: linearity, polynomials, the elementary functions, simple substitutions.
  - A numerical fallback through [numerics](../numerics/plan.md) quadrature when no symbolic rule applies.
  - *Done when:* d/dx of every symbolic antiderivative matches the integrand (differentiate as the checker), and numerical integrals match closed forms.
- [x] **6. ODEs:** now their own module, [diffeq](../diffeq/plan.md), on top of `antiderivative`, dependencies in `differentiate`, and [numerics](../numerics/plan.md)' integrators.
- [x] **7. Conditional functions:** `if` is differentiated branch by branch. Leibniz's rule for `integral` is also done.

## Performance

- Differentiation output can grow fast (product rule chains). Measure the size of `node_count(differentiate(...))` before and after `simplify` on a corpus; consider memoising shared subexpressions only if trees grow large.
- Numerical integration evaluates the integrand many times. Batch evaluation (shared with [numerics](../numerics/plan.md) and core) is where SIMD pays.

## Connections

- **Needs:** [core](../core/plan.md) (AST, binders, simplify), [numerics](../numerics/plan.md) (quadrature, ODE solvers), [algebra](../algebra/plan.md) (polynomials), [linalg](../linalg/plan.md) (Jacobians/Hessians as matrices).
- **Offers:** derivatives to [numerics](../numerics/plan.md) (Newton's method on expressions) and to the solving track in the root [PLAN.md](../../PLAN.md).

## Decisions needed

- **Scope of symbolic integration:** a rule table plus simple substitution, or something closer to a Risch-style algorithm for elementary functions? (A table is recommended for this project.)
- **Where `gradient`/`jacobian` return values live:** a vector of expressions, or a matrix expression (now possible: `linalg/interpretation.hpp`)?
