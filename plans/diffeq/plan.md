# diffeq plan

_Last updated 2026-12-05 · status: **active** (first stage done: items 1–6, issue #15)_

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
- [ ] **7. Boundary value problems** by shooting (`numerics::brent` on the endpoint mismatch).
- [ ] **8. Stiff equations:** backward Euler, BDF2 or implicit RK, with Newton steps. Needs `calculus::jacobian` (calculus item 1) and LU ([linalg](../linalg/plan.md) item 5).
- [ ] **9. Linear systems x' = Ax + f:** exp(tA) by scaling and squaring ([linalg](../linalg/plan.md) item 10).
- [ ] **10. Lie-group integrators:** Lie–Euler and RKMK for R' = R ω̂(t) on SO(3) and SU(2) through `LieGroup::exp` ([abstract_algebra](../abstract_algebra/plan.md)), which stays on the group where RK45 drifts off it.
- [ ] **11. Series solutions:** Taylor about ordinary points ([calculus](../calculus/plan.md) item 3), and Frobenius at regular singular points.
- [ ] **12. Lie point symmetries** *(proposed)*: find a symmetry and reduce the order. This unifies the separable and homogeneous methods.

## PDEs

- **Representation and classification:** the same `diff` node with several independent variables (`u_t = k u_{xx}`).
  - Classified by order and linearity.
  - For second order, the principal part's discriminant B² − AC makes it elliptic, parabolic or hyperbolic. It is computed symbolically, so it may vary with position.
- **Method of lines:** finite differences in space turn a PDE into an ODE system in t for item 3 (or item 8, since heat equations are stiff and want banded LU). The stencil u[i−1] − 2u[i] + u[i+1] is the natural SIMD kernel, with a scalar path and a benchmark.
- **Characteristics** (first-order PDEs): the characteristic curves solve an ODE system (items 3 and 5).
- **Separation of variables:** u = X(x) T(t) gives ODEs and a Sturm–Liouville eigenproblem. Fourier coefficients need quadrature ([numerics](../numerics/plan.md) item 2).

## Decisions needed

- **Default independent variable:** `x`, else `t`. Should a problem with both (`y' = t x`) have to name it?
