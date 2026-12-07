# numerics: architecture

How the numerical methods are built. What to do next is in [plans/numerics/plan.md](../../plans/numerics/plan.md).

numerics is the fallback behind the symbolic engine: when [calculus](calculus.md) can't integrate in closed form, or [solve](solve.md) can't solve, a method here gets the answer to a tolerance.

## Files

| Header | What it holds | Main consumers |
|---|---|---|
| `numerics/root.hpp` | `bisect`, `brent`, `newton`, `sign_changes` on `RealFunction` | solve |
| `numerics/expression.hpp` | the same on core expressions: `as_function`, `newton` (derivative from calculus), `find_roots` | solve |
| `numerics/quadrature.hpp` | trapezoid, Simpson, Gauss–Legendre, adaptive Simpson, adaptive Gauss–Kronrod, `integrate` (infinite bounds), `integrate2d` | calculus (`definite_integral`) |
| `numerics/ode.hpp` | Euler, RK4, adaptive Dormand–Prince with dense output | [diffeq](diffeq.md) |
| `numerics/stencil.hpp` | finite differences, with the AVX/NEON second-difference kernel | diffeq (method of lines) |

## Conventions

- **Functions are `std::function<double(double)>`** (`RealFunction`), not templates. The cost of the indirect call is small next to evaluating a core expression, which is what most callers pass, and it keeps the implementations in `.cpp` files.
- **Failure throws** `std::invalid_argument`: no bracket, non-convergence, a non-finite value. Methods that have an error estimate also return it (`QuadratureResult`), so a caller can see how close a converged answer is.

## Quadrature

### The fixed rules

- **Trapezoid** (error O(h²)) and **Simpson** (O(h⁴), exact for cubics) are the composite Newton–Cotes rules. They're simple, and the right choice for tabulated data. The trapezoid rule converges exponentially for a periodic integrand over a whole period, because the error terms of the Euler–Maclaurin formula cancel. `test_quadrature` checks this on e^(cos x).
- **Gauss–Legendre** chooses the nodes as well as the weights. With the n roots of the Legendre polynomial Pₙ as nodes, the rule is exact for polynomials of degree up to 2n − 1, the most any n-point rule can achieve.
  - **Finding the nodes:** Newton's method from Tricomi's estimates cos(π(i + ¾)/(n + ½)), with Pₙ from the three-term recurrence (k + 1)Pₖ₊₁ = (2k + 1)xPₖ − kPₖ₋₁. Only the positive half is computed, by symmetry.
  - **The weights** are 2 / ((1 − x²) Pₙ′(x)²).
  - **Cost:** O(n²) per rule. Reuse `gauss_legendre_rule(n)` when integrating repeatedly.

### The adaptive rules

- **Adaptive Simpson** compares Simpson's rule on an interval with its two halves. The difference is about 15 times the halves' error, since Simpson's error falls by 2⁴ per halving. An interval is refined when that difference exceeds 15 · tolerance, with half the tolerance for each half. When it is accepted, the difference / 15 is added back as a Richardson correction.
- **Gauss–Kronrod (G7–K15)** is the default:
  - **A panel:** 15 Kronrod points, which include the 7 Gauss points, so the difference between the two values is an error estimate that costs no extra evaluations.
  - **Refinement:** the panels sit in a max-heap on their error. The worst one is split until the summed error is at most tolerance · max(1, |value|).
  - **The total** is re-summed from the panels at every step, rather than updated by subtraction, which would accumulate cancellation error.
  - **Endpoint singularities:** no node lies on a panel's end, so integrable singularities at the ends (1/√x, log x on [0, 1]) work without special handling.
- **Infinite bounds** (`integrate`) are mapped to a finite interval: [a, ∞) by x = a + t/(1 − t), and (−∞, ∞) by x = t/(1 − t²). The Jacobian goes into the integrand. The transformed integrand blows up only at the ends t → ±1, which the Kronrod nodes never touch.
- **Double integrals** (`integrate2d`) are iterated: the outer integrand at x is the inner integral over y, computed to a tenth of the outer tolerance so its error doesn't swamp the outer estimate.

`bench_quadrature` (results in [benchmarks.md](../../benchmarks/benchmarks.md)):
- **Smooth integrand:** Gauss–Legendre reaches machine precision with 10 evaluations; Simpson needs thousands.
- **A peak of width 0.01:** every fixed rule fails until its grid resolves the peak. Gauss–Kronrod needs 420 evaluations against adaptive Simpson's 18,473 at the same tolerance.

### Relation to core's `integral`

core evaluates the binder `integral(x, a, b, f)` with its own copy of adaptive G7–K15 (in `RealInterpretation.cpp`). core is the bottom layer and can't depend on numerics, so the duplication is deliberate. `numerics::gauss_kronrod` is the documented, configurable version, with error estimates, evaluation counts and infinite bounds.

## Root finding and ODEs

- **Brent's method** is the default for a bracketed root. It uses inverse quadratic interpolation and secant steps, with bisection as a safeguard when they don't make enough progress, so it is as certain as bisection and usually as fast as the secant method.
- **`find_roots`** samples for sign changes, refines each with Brent, and rejects poles (where |f| stays large).
- **The ODE integrators** work on `linalg::Vector` states. Dormand–Prince RK45 adapts its step from the embedded 4th-order estimate. Its `Trajectory` interpolates between steps with a cubic Hermite polynomial (dense output). [diffeq](diffeq.md) builds its numerical solvers on them.
