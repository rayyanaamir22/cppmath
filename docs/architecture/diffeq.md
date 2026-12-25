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

## Existence and uniqueness (existence.hpp)

`existence_uniqueness` checks the hypotheses of Picard–Lindelöf for y′ = f(x, y), y(x₀) = y₀.
- **The rectangle:** f and ∂f/∂y must be continuous, hence bounded, on R = [x₀ − a, x₀ + a] × [y₀ − b, y₀ + b]. Then exactly one solution exists on |x − x₀| ≤ h = min(a, b/M).
- **How it is checked:** numerically, on a 21 × 21 grid, and by `calculus::discontinuities` along the lines through (x₀, y₀). R starts at a = b = 1 and shrinks to 0.01 if f misbehaves.
- **Peano:** if f is continuous but ∂f/∂y isn't bounded, only Peano's theorem applies: a solution exists, but may not be unique (y′ = √|y| from 0).
- **Linear equations** y′ = p y + q get the global statement: uniqueness on the whole interval around x₀ where p and q are continuous, searched within ±100.
- **In `solve_ode`:** a first-order initial value problem gets a step saying which theorem applies, and a note when the answer may not be the only one.

## Numerical integrators (numerics/ode.hpp)

- **Methods:** `euler` and `rk4` take fixed steps; `dormand_prince` takes adaptive 5(4) steps.
  - Its error is estimated from the difference of the embedded solutions, in an RMS norm scaled by atol + rtol|y|.
  - Each next step is scaled by 0.9·err^(−1/5), within [0.2, 5].
  - The last stage is reused as the next step's first (first same as last), and it can integrate backwards.
- **`Trajectory`** keeps the states and the derivatives at the steps. `at(t)` interpolates with cubic Hermite polynomials between them.
- **Tests:** `test_ode` checks the observed orders (Euler 1, RK4 4), the tolerances, energy on the oscillator, the Van der Pol limit cycle, dense output, and that blow-up is reported.
- **Benchmark:** `bench_ode` prints work against precision for RK4 and Dormand–Prince.

## PDEs

```
text --parse_pde--> PdeProblem { Pde (u, independents, order, linear), domain, conditions, periodic }
PdeProblem --solve_pde--> characteristics | separation of variables      (exact)
                     \--> Crank-Nicolson | method of lines | red-black SOR  (a grid)
```

### Representation (pde.hpp)

- **Derivatives:** the same `diff` node, with several variables.
  - **Computing form:** for computing, the derivatives are **subscript names** (`u_x`, `u_xx`, `u_xt`) rather than primes. `to_subscripts` and `from_subscripts` convert.
  - **Canonical order:** mixed partials are put in the order of `independents` (space first, then t), which is Clairaut's theorem for smooth solutions, so `diff(u, t, x)` and `diff(u, x, t)` are one tree.
  - **Input:** the reader accepts `u_xx` as written (both parsers already read it as a name), `diff(…)`, and `\partial` fractions.
  - **LaTeX output:** `Pde::toLatex` rewrites core's ordinary `\frac{d…}{d…}` to `\partial`, since every derivative in a PDE is partial.
- **Classification** (`classify`):
  - For second order in two variables, A = ∂f/∂u_xx, B = ½ ∂f/∂u_xy and C = ∂f/∂u_yy are read off the residual. B² − AC is combined, and its sign gives the type.
  - A discriminant with variables gives Mixed, described by region ("hyperbolic where y < 0").
  - First-order equations are Transport (linear) or Quasilinear (the coefficients of the derivatives may contain u).
- **Problems** (`PdeProblem`): conditions are `PdeCondition`s holding one variable fixed, with an optional derivative (Neumann, or u_t for the wave equation).
  - **The domain** is given (`x in [0, 1]`) or inferred: two points give an interval, and one point gives [p, ∞).

### Exact methods (pde_exact.cpp)

- **Characteristics:**
  - **Constant coefficients** in a u_t + b u_x = c u + d: ξ = x − (b/a)(t − t₀), and u = f(ξ), times e^{c(t−t₀)/a} with the d terms when c and d are nonzero.
  - **Variable coefficients** (c = d = 0): the curves dx/dt = b/a are an ODE, solved by `solve_ode`. The constant C(x, t) is isolated (the generic case, shared with the ODE solver's `isolate`), and u = f(X(t₀; C(x, t))).
  - **Quasilinear** u_t + s(u) u_x = 0 gives the implicit u = f(x − s(u)(t − t₀)). The shock time is t₀ − 1/min (s∘f)′, scanned over the domain. `evaluate` solves the relation by bracketing and Brent's method.
- **Separation of variables:** recognised by the shape of `as_evolution`'s F (α u_xx only, α > 0 constant) and homogeneous ends, or by the residual being ±(u_xx + u_yy) with one nonzero side of a rectangle.
  - **The modes:** sin(nπ(x − a)/L), or cos for insulated ends, with a constant term. In time, e^{−αλ²t} for heat and cos/sin(√α λ t) for waves; across a rectangle, sinh(λ(y − y_far))/sinh(λ(y_hot − y_far)). (`sinh` and `cosh` were added to core for this.)
  - **Coefficients, three ways:**
    1. **Finite combinations** of modes are read off term by term, giving an Exact answer.
    2. **Closed form:** (2/L)∫ f φₙ by `calculus::antiderivative` with n symbolic. An integer rule then turns sin(kπn) into 0 and cos(kπn) into (−1)^{kn}; the result is checked against quadrature for n = 1…6, and tidied by normalising powers and gathering like terms (4/(n³π³) − 4(−1)ⁿ/(n³π³)).
    3. **Numerically,** by Simpson's rule on one sampling of f. That gives all coefficients at once: sampling f costs more than the sums, so this is about 100× faster than an adaptive integral per coefficient.
  - **Verification:** modes are substituted into the PDE, and the series must reproduce the data inside the interval. The tolerance is loose (1e-2), since data that breaks the boundary conditions converges like 1/n, and that case is noted.

### Numerical methods (pde_solve.cpp)

- **`as_evolution`** puts an equation in the form u_t = F or u_tt = F, with F in x, t, u, u_x, u_xx (and u_t). A linear F is split into α u_xx + β u_x + γ u + δ u_t + source.
- **Method of lines:** a uniform grid (periodic grids leave out the duplicated end), giving an `OdeFunction` for Dormand–Prince.
  - **Derivatives:** u_xx by `numerics::second_difference` (with SIMD paths) and u_x by central differences, upwinded where there is no diffusion.
  - **Ends:** Neumann ends use a ghost point, u₋₁ = u₁ − 2hq. Dirichlet nodes move with g′(t), and g″(t) for waves.
  - **Coefficients** independent of t are evaluated once. A nonlinear F goes through the interpreter at every node, which is the slow path, and is noted.
- **Crank–Nicolson:** for a linear equation, first order in time, with time-independent coefficients. It solves (I − Δt/2 L) Uⁿ⁺¹ = (I + Δt/2 L) Uⁿ + Δt/2 (fⁿ + fⁿ⁺¹), with one `linalg::solve_tridiagonal` (Thomas) per step.
  - **Neumann ends** fold their ghost points into the matrix and the forcing.
  - **Properties:** second order in space and time, and unconditionally stable, so Δt = h works where explicit steps need about h²/2.
- **Poisson:** A u_xx + C u_yy = f on a rectangle, with Dirichlet sides, on the 5-point stencil.
  - **Red–black SOR:** each colour reads only the other, with ω = 2/(1 + sin(π/(n−1))), optimal for the model problem.
  - **Stopping:** when the max residual is below `tolerance` × max(1, |f|).

### Performance notes

- **The stencil:** clang auto-vectorises the scalar loop at -O3, so the explicit NEON path ties with it. With auto-vectorisation off, NEON is about 2× faster (`bench_stencil`).
- **What dominates:** for linear problems the cost is RK45's step count, which diffusion keeps near h², the reason Crank–Nicolson is the default for them. For nonlinear problems it is the interpreter.
