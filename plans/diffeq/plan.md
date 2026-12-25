# diffeq plan

_Last updated 2026-12-19 · status: **active** (first stage done: items 1–6, issue #15)_

Differential equations: ordinary now, partial later. `diffeq` reads a differential equation, classifies it, and solves it exactly where a classical method applies, or numerically otherwise. It is a consumer of [core](../core/plan.md) (the `diff` node), [calculus](../calculus/plan.md) (derivatives and antiderivatives), [numerics](../numerics/plan.md) (integrators), [algebra](../algebra/plan.md) (characteristic polynomials) and [solve](../solve/plan.md) (isolating y, fitting constants).

How it is built: [docs/architecture/diffeq.md](../../docs/architecture/diffeq.md). How to use it: [docs/guide/symbolic.md](../../docs/guide/symbolic.md).

## Design (chosen with PDEs in mind)

- **Derivatives are core nodes:** `diff(y, x)`, `diff(y, x, x)`, `diff(u, x, t)`, with the dependent variable first, then the independent variables in the order of differentiation (a multi-index). ODEs and PDEs share this representation.
  - LaTeX writes them `\frac{dy}{dx}`, `\frac{d^{2}y}{dx^{2}}`, `\frac{\partial u}{\partial t}`.
  - Prime notation (`y'`, `y''`) is sugar that `diffeq` rewrites once it knows the independent variable.
- **Problems name their variables:** dependent (y) and independent (x, or x and t).
- **Numerical solvers work on a vector state:** `F(t, Y) → Y'` on `linalg::Vector`. A PDE discretised in space is such a system.

## Roadmap

- [x] **1. Antiderivatives** ([calculus](../calculus/plan.md) item 5): `calculus::antiderivative(f, x)`, a rule table on `core::match` (linearity, powers, the elementary functions, linear substitution, u'·g(u), partial fractions over ℚ). Every answer is checked by differentiating it.
- [x] **2. The `diff` node:** in `Signature::standard()`, LaTeX `\frac{d…}{d…}` and `\partial`, and `differentiate` with dependencies (d/dx y = y' when y depends on x).
- [x] **3. Numerical integrators** ([numerics](../numerics/plan.md) item 3): Euler, RK4, adaptive Dormand–Prince RK45 with dense output, returning a `Trajectory`.
- [x] **4. Problems:** `Ode`, `InitialValueProblem`, `parse_problem` (`y' = -2y; y(0) = 1`), and order reduction to a first-order system.
- [x] **5. Symbolic solvers:**
  - separable, linear first-order, exact;
  - linear with constant coefficients (any order), and undetermined coefficients;
  - constants fitted to initial conditions;
  - a numerical fallback. Every answer is checked by substitution.
- [x] **6. Answers, `example_ode`, guide and architecture docs.**
- [x] **6b. Existence and uniqueness** (#31): `existence_uniqueness` (`existence.hpp`) checks Picard–Lindelöf (f and ∂f/∂y continuous on a rectangle, with h = min(a, b/M)) and Peano, and finds the interval for linear equations. `solve_ode` adds a step, and a note when the answer may not be unique (y′ = √|y|, y(0) = 0). *Later:* systems and higher orders, through the first-order system.
- [ ] **7. Boundary value problems** by shooting (`numerics::brent` on the endpoint mismatch).
- [ ] **8. Stiff equations:** backward Euler, BDF2 or implicit RK, with Newton steps. Both prerequisites are done: `calculus::jacobian` ([calculus](../calculus/plan.md) item 1) and LU ([linalg](../linalg/plan.md) item 5).
- [ ] **9. Linear systems x' = Ax + f:** x(t) = exp(tA) x₀ + ∫ exp((t − s)A) f(s) ds; `linalg::expm` is done ([linalg](../linalg/plan.md) item 10).
- [ ] **10. Lie-group integrators:** Lie–Euler and RKMK for R' = R ω̂(t) on SO(3) and SU(2) through `LieGroup::exp` ([abstract_algebra](../abstract_algebra/plan.md)), which stays on the group where RK45 drifts off it.
- [ ] **11. Series solutions:** Taylor about ordinary points (`calculus::taylor`, [calculus](../calculus/plan.md) item 3, done), and Frobenius at regular singular points.
- [ ] **12. Lie point symmetries** *(proposed)*: find a symmetry and reduce the order. This unifies the separable and homogeneous methods.
- [x] **13. Steps** for every exact method (standard form, integrating factor, separation, exactness, characteristic equation, particular solution, constants) through `OdeOptions::steps`.
- [ ] **14. Steps for PDEs,** and the fitting of the constants written out equation by equation.
- [ ] **15. Tidier general solutions:** absorb constants (`y = \sqrt{2(\frac{x^{2}}{2} + C_{1})}` is `\sqrt{x^{2} + C_{1}}`).

## PDEs

Partial differential equations share the `diff` node (several independent variables), `differentiate` with dependencies, and the vector-state integrators. They are solved numerically on grids, or exactly by separation of variables and characteristics.

- [x] **P1. Representation and classification:**
  - `Pde`, with mixed partials in a canonical order (Clairaut);
  - subscript sugar `u_t`, `u_xx`;
  - order, linearity, and for second order the type (elliptic, parabolic or hyperbolic, from B² − AC, which may depend on position);
  - `PdeProblem` with a domain, initial conditions, and Dirichlet, Neumann or periodic boundaries.
- [x] **P2. Finite-difference building blocks:** the second-difference stencil with AVX and NEON paths (test against the scalar path, `bench_stencil`), and a tridiagonal (Thomas) solver.
- [x] **P3. Method of lines** for 1-D evolution equations (heat, wave, advection–diffusion), through Dormand–Prince, with Crank–Nicolson for linear parabolic equations, which are stiff for explicit methods.
- [x] **P4. Poisson and Laplace in 2-D:** the 5-point stencil, red–black SOR. (Its sweeps stride by 2, so they stay scalar; the 1-D stencil is the SIMD kernel.)
- [x] **P5. Separation of variables:** heat, wave and Laplace on intervals and rectangles.
  - Coefficients read off exactly for finite combinations of eigenfunctions, or found in closed form (n symbolic) or numerically (Gauss–Kronrod).
  - Each mode is verified by substitution.
- [x] **P6. Characteristics:**
  - linear first-order equations: exact for constant coefficients; through `solve_ode` for variable ones;
  - quasilinear equations traced numerically, with the time a shock forms (Burgers).
- [ ] **P7. Systems of ODEs** in `diffeq`, for general characteristics and item 9.
- [ ] **P8. 2-D evolution** by ADI (alternating directions).
- [ ] **P9. Conservation laws:** finite volumes (Godunov, Lax–Friedrichs), shocks.
- [ ] **P10. Further methods:** spectral methods (FFT), 1-D finite elements, multigrid, conjugate gradient on sparse matrices, and similarity solutions from Lie scaling symmetries (the heat kernel).

## Decisions needed

- **PDE conditions:** boundaries are inferred from conditions like `u(0, t) = 0`. Should the domain also be required explicitly (`x in [0, 1]`)?

- **Default independent variable:** `x`, else `t`. Should a problem with both (`y' = t x`) have to name it?
