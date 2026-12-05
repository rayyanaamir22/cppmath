# Diffeq Architecture

What to do next: [plans/diffeq/plan.md](../../plans/diffeq/plan.md). How to use it: [docs/guide/symbolic.md](../guide/symbolic.md) (section 12).

## Flow

```
text --parse_problem--> Problem { Ode (lhs, rhs, y, x, order, linear), conditions }
Problem --solve_ode--> linear 1st order | separable | exact | constant coefficients --fit--> OdeSolution
                   \--> otherwise, an initial value problem: numerics::dormand_prince --> OdeSolution (Numeric)
```

## Representing derivatives

- **In trees:** a derivative is the core operator `diff(y, x, ...)`. Its first argument is the unknown function, and the rest are the variables it is differentiated by, in order (a multi-index). ODEs use one variable (`diff(y, x, x)` is y''); PDEs will use several (`diff(u, x, t)`).
  - The LaTeX reader and printer use `\frac{d^{2}y}{dx^{2}}` and `\frac{\partial^{2} u}{\partial x \partial t}`, so derivatives round-trip like everything else in core.
  - `diff` has no numerical value: evaluating it throws.
- **While computing:** `Ode::residual()` uses **primed names** instead, `y`, `y'`, `y''` as ordinary variables (core identifiers may end in `'`). Then the existing machinery works unchanged:
  - `calculus::differentiate` with respect to y' gives ∂f/∂y', which classifies the equation;
  - `Substitution` puts a candidate solution in, for verification;
  - `evaluate_real` computes the right-hand side of the first-order system.

  `to_primes` and `to_derivatives` convert between the two forms.
- **Dependencies:** `calculus::differentiate(e, x, {{"y", {"x"}}})` treats y as a function of x, so d/dx y = diff(y, x), and d/dx diff(y, x) = diff(y, x, x).
- **Reading:** `parse_problem` splits statements and recognises conditions `y(0) = 1`, `y'(0) = 0` by their shape. It rewrites `y(x)` to `y`, and chooses the variable from a derivative, from `y(t)`, or else x, else t.

## Classification

From the residual f(x, y, y', …, y⁽ⁿ⁾):
- **Order:** the highest prime that appears.
- **Linearity:** every ∂f/∂y⁽ᵏ⁾ is free of y and its derivatives.
- **Normal form:** `highest_derivative()` gives F with y⁽ⁿ⁾ = F. It writes f = c·y⁽ⁿ⁾ + rest, with c = ∂f/∂y⁽ⁿ⁾ (which must not contain y⁽ⁿ⁾), so F = −rest/c.
- **First-order system:** `system()` turns that into Y = (y, …, y⁽ⁿ⁻¹⁾), Y' = (Y₁, …, F), an `OdeFunction` for numerics.

## Methods (src/diffeq/solve.cpp)

1. **Linear first order:** y' = q − p y, read off as p = −∂g/∂y and q = g at y = 0. With P = ∫p, y = C e^{−P} + e^{−P} ∫ e^{P} q.
   - e^{−P} is distributed over the integral's terms, and exponentials in a product are merged, so e^{−x}(x eˣ − eˣ) comes out as x − 1.
2. **Separable:** g is split into factors free of y (A) and factors free of x (B). If a factor has both, the equation isn't separable.
   - ∫ dy/B = ∫ A dx + C, then y is isolated by `solve::solve`.
   - Isolating may give cases, as for −1/y = x + C. Then the **generic** case is taken: the one whose condition holds at sample values of x and C.
   - The roots of B are reported as constant solutions that the division loses.
3. **Exact:** M + N y' = 0, where N = ∂f/∂y' and M is f at y' = 0.
   - **The test:** ∂M/∂y = ∂N/∂x, symbolically, or else at sample points.
   - **The potential:** Φ = ∫M dx + h(y), with h' = N − ∂/∂y ∫M dx, which must be free of x. The answer is Φ = C.
4. **Constant coefficients:** the coefficients aₖ = ∂f/∂y⁽ᵏ⁾ must be exact rationals. They give the characteristic polynomial P(λ) = Σ aₖ λᵏ.
   - **Homogeneous basis,** from `algebra::factor_rational(P)`:
     - **linear factors:** x^j e^{rx};
     - **quadratic factors:** e^{αx} cos βx and e^{αx} sin βx, or e^{(α±√d)x} when the roots are real, with radicals simplified by `algebra::sqrt_expression`;
     - **higher-degree factors:** numerical roots, with a note.
   - **Particular solution:** the forcing r(x) = −f(y = 0) is split into groups e^{ax}(P_c(x) cos bx + P_s(x) sin bx), each of which must have rational a and b.
     - For μ = a + ib, P(D)(e^{μx}u) = e^{μx} Σₖ P⁽ᵏ⁾(μ)/k! u⁽ᵏ⁾.
     - If μ is a root of multiplicity s (resonance), u = x^s w. The polynomial w is solved from its top coefficient down, in **complex rationals** (`CQ`), so the answer is exact.
     - Then y_p = Re(e^{μx} u).
5. **Numerical:** an initial value problem (y, …, y⁽ⁿ⁻¹⁾ at one point) is integrated by `numerics::dormand_prince` on `system()`.

## Conditions and verification

- **Fitting:** a general solution has constants C₁, C₂, ….
  - **Linear in them:** the conditions give a linear system, solved by Gaussian elimination on simplified expressions (pivots checked numerically). This also handles boundary conditions at two points.
  - **One constant, entering nonlinearly:** it is found with `solve::solve`, and each branch (such as ±√) is kept only if it meets the condition.
  - **Implicit solutions:** C comes from y(x₀) = y₀.
- **Verification:** every exact answer is substituted back (`verified`).
  - **Explicit answers:** y and its derivatives replace y, y', …, and the residual must simplify to 0, or vanish at sample points (with the constants at sample values).
  - **Implicit answers** R(x, y) = 0: the slope −R_x/R_y must equal y' = g(x, y) at sample points.

## Numerical integrators (numerics/ode.hpp)

- **Methods:** `euler` and `rk4` take fixed steps; `dormand_prince` takes adaptive 5(4) steps.
  - Its error is estimated from the difference of the embedded solutions, in an RMS norm scaled by atol + rtol|y|.
  - Each next step is scaled by 0.9·err^(−1/5), within [0.2, 5].
  - The last stage is reused as the next step's first (first same as last), and it can integrate backwards.
- **`Trajectory`** keeps the states and the derivatives at the steps. `at(t)` interpolates with cubic Hermite polynomials between them.
- **Tests:** `test_ode` checks the observed orders (Euler 1, RK4 4), the tolerances, energy on the oscillator, the Van der Pol limit cycle, dense output, and that blow-up is reported.
- **Benchmark:** `bench_ode` prints work against precision for RK4 and Dormand–Prince.

## Toward PDEs

`diff` already carries several variables, `differentiate` already takes dependencies on several variables, and the integrators take any vector state. So the next steps are new solvers over the same representation: the method of lines, characteristics, and separation of variables. See the plan's PDE section.
