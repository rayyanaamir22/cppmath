# calculus plan

_Last updated 2026-12-24 · status: **active** · roadmap items 1–7, 9 and 11 done_

Calculus on symbolic expressions: derivatives (one and several variables), antiderivatives, Taylor polynomials and limits. It is the main consumer of [core](../core/plan.md)'s AST, and the "manipulate" step of the root plan's parse → manipulate → solve pipeline.

How it is built: [docs/architecture/calculus.md](../../docs/architecture/calculus.md). Antiderivatives' main consumer is [diffeq](../diffeq/plan.md) ([architecture](../../docs/architecture/diffeq.md)).

## Status

- **`differentiate(expr, var, rules)`:**
  - `DerivativeRules::standard()` covers `+ − × / ^` (three power-rule cases), `neg`, `sin cos tan exp log sqrt abs` and the constants `pi e inf`.
  - Custom operators get rules by copying the table and calling `define`.
  - Differentiates under `sum` when its bounds don't depend on `var`.
  - The result is simplified.
- **Unknown functions:** `differentiate(expr, var, dependencies)` treats y as a function of x (d/dx y = `diff(y, x)`), for differential equations.
- **`antiderivative(f, x)`:** linearity, a table for linear arguments, partial fractions over ℚ, substitution (derivative-divides) and integration by parts; throws when no rule applies. `test_integrate` checks every answer by differentiating it.
- **`prod`:** the logarithmic derivative.
- **Several variables** (`multivariable.hpp`): `gradient`, `jacobian`, `hessian`, `divergence`, `laplacian`, `curl`, as expressions, and `evaluate` into `linalg::Vector` / `linalg::Matrix<double>`.
- **Taylor polynomials** (`taylor.hpp`): exact coefficients about any point, as an expression or an exact `algebra::Polynomial`.
- **Definite integrals** (`integrate.hpp`): `definite_integral` and `double_integral`, exact and checked by quadrature, with infinite bounds and singular ends.
- **Limits** (`limit.hpp`): limit laws and L'Hôpital's rule for every indeterminate form (1^∞ first as the standard limit (1 + a/u)^u → e^a, in one step), at finite points and ±∞, one- or two-sided, checked by Richardson extrapolation, which is also the fallback.
- **Errors:** relations, logic and sets have no derivative rule and throw `std::invalid_argument`; a limit that doesn't exist throws `std::domain_error`.
- **Tests:** `test_diff`, `test_integrate`, `test_definite`, `test_multivariable`, `test_taylor`, `test_limit`. Examples: `example_core`, `example_calculus` (Newton's method with a symbolic Jacobian, Taylor errors, limits).

## Roadmap

- [x] **1. Several variables** (`multivariable.hpp`): gradient, Jacobian, Hessian, divergence, Laplacian and curl as expressions, evaluated into linalg types; tested against finite differences and the identities curl ∇f = 0, ∇·curl F = 0. (`core::Function` with several parameters moved to [core](../core/plan.md) item 11, where function sorts are planned.)
- [x] **2. `prod`:** the logarithmic derivative `prod · sum(f'/f)`, with the documented failure where a factor is zero.
- [x] **3. Taylor polynomials** (`taylor.hpp`): `taylor`, `taylor_coefficients`, `taylor_polynomial`, with exact coefficients (simplify now knows sin and cos at multiples of π/6 and π/4).
- [x] **4. Limits** (`limit.hpp`): numerical by Richardson extrapolation, and symbolic by the limit laws and L'Hôpital's rule (0/0, ∞/∞, 0·∞, ∞−∞, 1^∞, 0⁰, ∞⁰), each symbolic answer checked against the numerical one.
  - 1^∞ is recognised directly: u^v → e^L when L = lim (u − 1)·v follows from the limit laws without L'Hôpital's rule, so (1 + 2/x)^(3x) → e^6 is one step. The rewrite as e^(v ln u) is the fallback (cos(x)^(1/x²)).
- [x] **12. Line integrals and the gradient theorem** (#31): `line_integral` (∫ F·dr, by the gradient theorem when F has a potential, checked against the parametrisation), `scalar_line_integral` (∫ f ds), `potential` (with the symmetric-Jacobian test), and Green's theorem on rectangles (`green_rectangle`), in `line_integral.hpp`. *Later:* Green's theorem on other regions, surface integrals with Stokes' and the divergence theorem.
- [ ] **8. Series arithmetic** *(proposed)*: truncated power series as coefficient lists (add, multiply, divide, compose with exp, log, sin), so long Taylor series cost O(n²) instead of exponential repeated differentiation; also asymptotic expansions for limits where L'Hôpital cycles (sqrt(x² + x) − x).
- [ ] **10. More antiderivatives** (found testing the UI): `e^{x} \sin x` (by parts twice, then solved for), `\sec x`, `\sin^{3} x` and higher powers, `\sqrt{1 - x^{2}}` (trigonometric substitution), and repeated irreducible quadratics (`\frac{1}{(x^{2} + 1)^{2}}`).
- [x] **11. Definite integrals with symbolic bounds or parameters** (#29): F(b) − F(a) by substitution, the fundamental theorem of calculus; `\int_{0}^{x} \sin t \, dt = 1 - \cos x`. *Later:* check that the integrand is continuous between symbolic bounds (now stated as a condition in the method), and infinite bounds with parameters (∫₀^∞ e^{−at} dt for a > 0).
- [x] **13. The fundamental theorem's hypothesis** (#31): `discontinuities` and `continuous_on` (`continuity.hpp`) find where an expression is not continuous on an interval, from its domain conditions. `definite_integral` splits at those points, and at jumps of the antiderivative, so the theorem is applied only where it holds. A singularity inside the interval is reported as divergence of a piece, and an interval where the integrand is undefined is an error. *Later:* integrands with `if`, which `evaluate_real` can't evaluate yet.
- [x] **9. Multiple integrals:** `double_integral` over rectangles, iterated exactly where antiderivatives exist, and numerically by nested quadrature (`numerics::integrate2d`). *Later:* non-rectangular regions (bounds depending on the outer variable), and triple integrals.
- [x] **5. Integration** (`calculus/integrate.hpp`): antiderivatives, and `definite_integral`, exact by the antiderivative and limits at the bounds, checked by [numerics](../numerics/plan.md) quadrature, which is also the fallback. Squares of sin, cos and tan go through an identity, and the inverse trigonometric functions by parts. Still open: item 10.
  - The binder `integral(x, a, b, f)` exists in core, with numerical evaluation and a derivative. Still to do: `antiderivative(f, x)`.
  - A symbolic rule table: linearity, polynomials, the elementary functions, simple substitutions.
  - A numerical fallback through [numerics](../numerics/plan.md) quadrature when no symbolic rule applies.
  - *Done when:* d/dx of every symbolic antiderivative matches the integrand (differentiate as the checker), and numerical integrals match closed forms.
- [x] **6. ODEs:** now their own module, [diffeq](../diffeq/plan.md), on top of `antiderivative`, dependencies in `differentiate`, and [numerics](../numerics/plan.md)' integrators.
- [x] **7. Conditional functions:** `if` is differentiated branch by branch. Leibniz's rule for `integral` is also done, with steps named by the fundamental theorem of calculus (#29): F′(x) = f(x), the chain-rule corollary f(g(x)) g′(x), and moving lower bounds.

## Performance

- Differentiation output can grow fast (product rule chains). Measure the size of `node_count(differentiate(...))` before and after `simplify` on a corpus; consider memoising shared subexpressions only if trees grow large.
- Numerical integration evaluates the integrand many times. Batch evaluation (shared with [numerics](../numerics/plan.md) and core) is where SIMD pays.

## Connections

- **Needs:** [core](../core/plan.md) (AST, binders, simplify), [numerics](../numerics/plan.md) (quadrature, ODE solvers), [algebra](../algebra/plan.md) (polynomials), [linalg](../linalg/plan.md) (Jacobians and Hessians evaluated as matrices).
- **Offers:** derivatives to [numerics](../numerics/plan.md) (Newton's method on expressions); Jacobians to [solve](../solve/plan.md) (nonlinear systems) and [diffeq](../diffeq/plan.md) (stiff solvers); Taylor polynomials to diffeq (series solutions).

## Decisions needed

- **Scope of symbolic integration:** a rule table plus simple substitution, or something closer to a Risch-style algorithm for elementary functions? (A table is recommended for this project.)
