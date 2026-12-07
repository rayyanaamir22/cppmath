# numerics plan

_Last updated 2026-12-07 · status: **active** · items 1–3 done; the rest *proposed*_

Numerical methods: root finding, quadrature, ODE solvers and floating-point care. How it is built: [docs/architecture/numerics.md](../../docs/architecture/numerics.md). It is the numerical fallback behind the symbolic engine: when [calculus](../calculus/plan.md) can't integrate symbolically, or the solving track can't solve in closed form, numerics does it to a tolerance. Methods should accept core expressions as well as plain C++ callables.

## Status

- `root.hpp`: `bisect`, `brent`, `newton`, `sign_changes`; `expression.hpp`: `as_function`, `newton` and `find_roots` on core expressions (derivatives from calculus). Used by [solve](../solve/plan.md).
- `root.hpp`: `newton_sqrt(x, tolerance, max_iterations)` and `newton_cbrt(...)`. Negative input to `newton_sqrt` throws `std::invalid_argument`; a TODO notes complex roots for later.
- `quadrature.hpp`: trapezoid, Simpson, Gauss–Legendre (any order), adaptive Simpson, adaptive Gauss–Kronrod with error estimates, `integrate` with infinite bounds, `integrate2d`. Used by [calculus](../calculus/plan.md)' `definite_integral`.
- `stencil.hpp`: `second_difference` (scalar, AVX and NEON paths; `bench_stencil`) and `first_difference`, for the method of lines. Used by [diffeq](../diffeq/plan.md)'s PDE solvers.
- `ode.hpp`: `euler`, `rk4` and adaptive `dormand_prince` on `Y' = F(t, Y)` over `linalg::Vector`, returning a `Trajectory` with dense output. Used by [diffeq](../diffeq/plan.md).
- `test_root`, `test_ode`, `test_quadrature`, `test_stencil`; `bench_root_newton` (Newton vs `std::sqrt`), `bench_ode` (work against precision, RK4 vs Dormand–Prince), `bench_quadrature` (evaluations against error), `bench_stencil`.

## Roadmap *(proposed)*

- [x] **1. Root finding** (`root.hpp`, `expression.hpp`; secant left out, since Brent covers it) on `f: double → double` and on a core `Expression` in one variable:
  - bisection (bracketing, guaranteed);
  - Newton, where for an `Expression` the derivative comes from `calculus::differentiate`, so no hand-written derivative is needed;
  - secant; Brent's method (bracketing and fast, the default).
  - All of them report non-convergence by throwing, with the iteration count.
  - *Tests:* polynomials with known roots, multiple roots (Newton's slowdown), functions without a bracket.
- [x] **2. Quadrature** (`quadrature.hpp`, `bench_quadrature`): trapezoid and Simpson (composite), Gauss–Legendre (any order), adaptive Simpson and Gauss–Kronrod with error estimates, infinite bounds, double integrals. It is the check and the fallback of [calculus](../calculus/plan.md)' `definite_integral`. *Later:* Gauss–Hermite and Gauss–Laguerre for weighted infinite integrals, and oscillatory integrands (Filon, Levin).
- [x] **3. ODE solvers:** explicit Euler, RK4, and adaptive RK45 (Dormand–Prince) for systems `y' = f(t, y)` over `linalg::Vector`. Implicit methods for stiff systems: [diffeq](../diffeq/plan.md) item 8.
- [ ] **4. Numerical differentiation:** central differences with Richardson extrapolation. Used to cross-check calculus, as `test_diff` already does by hand.
- [ ] **5. Floating-point helpers** (shared through [utils](../utils/plan.md)): ULP distance and `approx_equal`, Kahan/Neumaier compensated summation, and a guide to tolerances.
- [ ] **6. Interpolation and approximation:** cubic splines, Chebyshev approximation (complementing [algebra](../algebra/plan.md)'s polynomial interpolation).
- [ ] **7. Complex roots:** once complex numbers exist (see [core](../core/plan.md) item 5), lift the `newton_sqrt` negative-input TODO.

## Performance

- **Batch evaluation of a core expression** at many points: compile the tree to a flat instruction sequence and evaluate lanes with SIMD. Quadrature and plotting benefit most; shared with [core](../core/plan.md).
- `bench_root_newton` already exists; extend it with a fast inverse-sqrt style approximation as a learning comparison, and record results in [benchmarks/benchmarks.md](../../benchmarks/benchmarks.md).

## Connections

- **Needs:** [core](../core/plan.md) (expressions), [calculus](../calculus/plan.md) (derivatives), [linalg](../linalg/plan.md) (vectors for ODE systems), [utils](../utils/plan.md) (floating-point helpers).
- **Offers:** numerical integration and ODEs to [calculus](../calculus/plan.md); roots to [algebra](../algebra/plan.md) and the solving track in the root [PLAN.md](../../PLAN.md); special functions (erf, Γ) to [stats](../stats/plan.md).

## Decisions needed

- **Special functions** (erf, Γ, Bessel): here or in stats?
