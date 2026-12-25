# calculus: architecture

How calculus on symbolic expressions is built. What to do next is in [plans/calculus/plan.md](../../plans/calculus/plan.md); how to use it, in section 7 of the [guide](../guide/symbolic.md).

Everything here works on [core](core.md) expression trees and returns new trees; nothing is mutated.

## Files

| Header | What it holds |
|---|---|
| `calculus/diff.hpp` | `differentiate` (a rule table keyed by operator name), with dependencies for unknown functions |
| `calculus/integrate.hpp` | `antiderivative`: table, partial fractions, substitution, parts (its main consumer is [diffeq](diffeq.md)); `definite_integral` and `double_integral`, exact and checked by quadrature |
| `calculus/multivariable.hpp` | `gradient`, `jacobian`, `hessian`, `divergence`, `laplacian`, `curl`, and `evaluate` into linalg types |
| `calculus/taylor.hpp` | `taylor_coefficients`, `taylor`, `taylor_polynomial` |
| `calculus/limit.hpp` | `limit` (symbolic, checked numerically) and `numeric_limit` |

```mermaid
graph LR
    D[differentiate] --> MV[multivariable]
    D --> T[taylor]
    D --> L[limit: L'Hôpital]
    D --> I[antiderivative: checks]
    S[core::simplify] --> D
    MV --> LA[linalg::Vector / Matrix]
    T --> P[algebra::Polynomial]
```

## Differentiation

- **The rule table:** `DerivativeRules` maps an operator name to a function that gets the node and the derivatives of its arguments, with the chain rule already applied (`sin(u)` → `cos(u) · u'`). New operators get rules by copying `standard()` and calling `define`.
- **Binders:**
  - `sum` is linear, so the derivative goes under it.
  - `integral` follows the **fundamental theorem of calculus**: if f is continuous, F(x) = ∫ₐˣ f(t) dt has F′(x) = f(x). With the chain rule, an upper bound g(x) gives f(g(x)) g′(x), and a lower bound h(x) subtracts f(h(x)) h′(x), since ∫_{h}^{g} = ∫_c^{g} − ∫_c^{h} for a constant c. When the integrand depends on x as well, this is Leibniz's rule, which adds ∫ ∂f/∂x dt. The step is titled by which of these applies, and terms for a fixed bound are left out rather than multiplied by 0.
  - `prod` gets the logarithmic derivative (Π f)' = (Π f) · Σ f'/f. That formula divides by each factor, so the result can't be evaluated where a factor is 0, even though the product's derivative exists there (a documented limitation: the alternative, a sum of n products each missing one factor, needs the bounds to be numbers).
- **`if`** is differentiated branch by branch.
- Results go through `simplify`.

## Several variables

The functions in `multivariable.hpp` are thin loops over `differentiate`:
- **`gradient`** returns one partial derivative per variable.
- **`jacobian`** returns one gradient per function, as a row.
- **`hessian`** computes each mixed partial once and copies it across the diagonal (Clairaut).
- **`divergence`** is the trace of the Jacobian of a field.
- **`laplacian`** is the divergence of the gradient.

They return expressions rather than numbers (`ExpressionVector`, and `ExpressionMatrix` as rows of expressions), so a Jacobian can be printed, simplified or differentiated again. `evaluate` produces the `linalg::Vector` or `linalg::Matrix<double>` at a point that numerical code needs: Newton's method for systems (`example_calculus` runs it), and implicit ODE solvers.

**Line integrals** (`line_integral.hpp`) substitute the curve into the field.
- **The work integral:** F(r(t))·r′(t) is built as an expression, so `definite_integral` gives it exactly where it can, and numerically otherwise.
- **Potentials:** `potential` first checks that F is conservative, by symmetry of the Jacobian (curl F = 0 in ℝ³). Then it builds f one variable at a time: f = ∫F₁ dx₁, then for each x_k it integrates in x_k what F_k − ∂f/∂x_k still lacks.
  - **Zero tests:** a test for zero is literal after simplifying, or numerical at 12 sample points, because `simplify` doesn't prove every cancellation.
  - **The check:** f is kept only if ∇f = F at the samples.
- **The gradient theorem** gives f(r(b)) − f(r(a)), but only when it agrees with quadrature of the parametrisation.
  - **Why the check:** a curl-free field with a hole, such as the vortex (−y, x)/(x² + y²), has a local potential (an angle) that jumps along a curve around the hole. Its circulation is 2π, not the 0 the theorem would give. The theorem's hypothesis, f continuously differentiable on an open set containing C, fails there. The check detects that, and the parametrised integral is used instead.
- **Green's theorem** on a rectangle is the `double_integral` of ∂Q/∂x − ∂P/∂y. `test_line_integral` compares it with the sum of the four sides' line integrals.

**Why expressions, not a linalg matrix expression.** The linalg interpretation's matrix literal holds real entries, evaluated at once, so it can't hold symbolic entries like `2 * x`. A row-of-expressions container keeps them symbolic and needs no new sort.

## Taylor polynomials

c_k = f⁽ᵏ⁾(a) / k!:
- **Derivatives:** each is taken symbolically from the previous one, with like terms combined after every step. The product rule otherwise doubles the tree at every order.
- **The point:** substituted with `Substitution`, then the coefficient is simplified.
- **Exact values:** simplify now knows sin, cos and tan at the multiples of π/6 and π/4, and square roots of rational squares (see core's `simplify`). So coefficients about π or π/6 come out exact (`-1`, `sqrt(3) / 2`) rather than as `cos(pi)`.
- **The answer** is written in increasing powers of (x − a), with rational coefficients as `p (x − a)^k / q`. `taylor_polynomial` gives an exact `algebra::Polynomial<BigRational>` in t = x − a, for series arithmetic.
- **A closed coefficient that doesn't evaluate to a finite number** means f isn't k times differentiable at a (sqrt(x) at 0), and throws `std::domain_error`.

**Cost:** repeated differentiation is exponential in the worst case. tan(x) to order 7 takes about 0.3 s, because the derivatives of sec² grow. Truncated power-series arithmetic (multiplying and composing coefficient lists) would be linear per order, and is the step to take if long series are needed.

## Limits

`limit` combines a symbolic engine with a numerical estimate that checks it.

### Symbolically: limit laws over the extended reals

A `Limiter` computes the limit of each subexpression as one of: a finite exact expression, +∞, −∞, or unknown.

| Node | Rule |
|---|---|
| no `var` in it | itself |
| `var` | the point (or ±∞) |
| `+ −` | sums of limits; ±∞ absorbs finite values; ∞ − ∞ is indeterminate (below) |
| `·` | products; a finite nonzero c times ±∞ is ±∞ by sign; 0 · ∞ is indeterminate; 0 times a bounded factor (sin, cos, atan of anything) is 0, by the squeeze theorem |
| `/` | quotients; c/0 is ±∞ with the sign the denominator has beside the point (sampled numerically); 0/0 and ∞/∞ go to L'Hôpital's rule |
| `u^v` | for constant v: powers of the limit; ∞^p and (−∞)^n by sign and parity; for v depending on the variable, u^v = exp(v log u) |
| exp, log, sqrt, sin, … | continuous functions pass the limit through (checked to be in the domain); at ±∞: exp(−∞) = 0, atan(±∞) = ±π/2, log(0⁺) = −∞; sin and cos at ±∞ are unknown (they oscillate); tan at a pole becomes sin/cos, for its sign |

**Indeterminate forms** are rewritten until L'Hôpital's rule applies:
- **0/0 and ∞/∞:** differentiate the numerator and denominator, cancel their common factors, and take the limit again (at most 12 times).
- **0 · ∞:** u·v becomes v / (1/u) (∞/∞) or u / (1/v) (0/0). Which one works depends on what differentiates well: a log factor belongs in the numerator, since its derivative is algebraic, and an exponential belongs in the denominator. A heuristic picks one, and the other is tried if it fails. `x log x` works one way, `x⁵ e^(−x)` only the other.
- **∞ − ∞:** a − d = a (1 − d/a). If d/a tends to r ≠ 1, the difference is ±∞ outright, which covers polynomials like 2x² − x. Only when r = 1 is the finer rewrite (1/d − 1/a) / (1/(ad)), a 0/0 form, needed (1/x − 1/sin x).
- **1^∞:** first as the standard limit (1 + a/t)^t → e^a. With w = u − 1 → 0, u^v = ((1 + w)^(1/w))^(w·v), so u^v → e^L where L = lim (u − 1)·v. This is used only when L is finite and the limit laws find it without L'Hôpital's rule, once common factors cancel ((2/x)·3x = 6).
- **The rest of 1^∞, 0⁰, ∞⁰:** through exp(v log u), whose exponent is a 0 · ∞ form.

**Two helpers make L'Hôpital's rule work:**
- **`cancel`** flattens the numerator and denominator into a constant times a product of bases with numeric exponents, merges equal bases, and rebuilds the quotient. After differentiating log(1 + 1/x) / (1/x), the quotient (−1/x²)/(1 + 1/x) over −1/x² is 0/0 forever unless the 1/x² factors cancel.
- **`reciprocal`** writes 1/e without a new layer: 1/(1/y) = y, 1/exp(u) = exp(−u), 1/bᶜ = b^(−c). With it, the rewrite of x⁵ e^(−x) is x⁵ / exp(x), not x⁵ / (1 / exp(−x)).

**At ±∞** the variable itself tends to ±∞ in the same rules. If that fails, the substitution x → ±1/x, with the limit at 0⁺, is tried symbolically.

**Two-sided limits** are computed as two one-sided limits and must agree; otherwise `std::domain_error` names both. At the end of the domain (√x at 0) only one side exists, and the limit is taken from there.

### Numerically: Richardson extrapolation

f is sampled at a ± h_k (at ±1/h_k for ±∞) with h_k = 0.1 / 2ᵏ, k < 20. For f analytic in h, f(h_k) = L + c₁h_k + c₂h_k² + …. The Neville table T[i][j] = T[i][j−1] + (T[i][j−1] − T[i−1][j−1]) / (2ʲ − 1) removes one power of h per column. Each entry's error is estimated by its distance from the entry above it (the previous estimate of the same order), and the entry with the smallest estimate wins.
- **Why h stops near 10⁻⁷:** in a 0/0 form the subtraction loses digits as h shrinks (1 − cos h at h = 10⁻⁸ is all rounding). The late entries are then noisy, disagree with their neighbours, and aren't chosen.
- **Divergence** is checked first, much closer in (h = 10⁻⁴ … 10⁻¹²): values of one sign, growing, ending a million times larger.
- **Reliability:** an estimate is trusted when its error is at most 10⁻⁷ relative.

### Putting them together

- **The symbolic result is kept** when it agrees with a reliable numerical estimate, or when there is no reliable estimate (x log x converges too slowly for extrapolation; the symbolic rules have no such problem).
- **The numerical value is the answer** when the symbolic route fails or disagrees, with `exact = false`. Examples: piecewise functions, and sqrt(x² + x) − x at ∞, where square-root ratios cycle under L'Hôpital's rule. An estimate within its error of 0 is reported as 0.
- **Neither:** `std::domain_error`.

Evaluation goes through the real interpretation, and falls back to the general value interpretation for operators it lacks, such as the comparisons inside `if`.

## Continuity, the fundamental theorem's hypothesis

`discontinuities(f, x, a, b)` (`continuity.hpp`) finds where f fails to be continuous. The elementary functions are continuous wherever they are defined, so it collects the conditions for f to be defined from its tree:
- **Must not be 0:** denominators, and bases of negative integer powers.
- **Must be positive:** arguments of `log`, and bases with a variable or negative fractional exponent.
- **Must not be negative:** arguments of `sqrt`, and bases of other fractional powers.
- **Must lie in [−1, 1]:** arguments of `asin` and `acos`.
- **Must not be 0, for `tan`:** cos of its argument.
- **Jumps of `if`:** where the condition switches and the branches differ.

Each condition's zeros come from 2000 samples, refined by Brent's method. Zeros where the function only touches 0, as x² does, come from minimising |g| near the smallest samples. The sign between zeros then decides the intervals where the condition fails.

`definite_integral` runs it on f, and on its antiderivative F, before using F(b) − F(a).
- **Points:** an isolated discontinuity inside the interval splits it. Each piece takes F's limits at its ends, so ∫₋₁¹ dx/x² is reported as divergent at 0 rather than as −2, and ∫₋₁¹ dx/√|x| = 4.
- **Why F too:** F can jump where f is continuous, as an antiderivative built from tan(x/2) does.
- **Intervals:** where f is undefined on a whole interval, that is an error.
- **The quadrature check** still runs on each piece.

## Definite integrals

`definite_integral(f, x, a, b)` (in `src/calculus/definite.cpp`, apart from `integrate.cpp` so that `antiderivative` alone doesn't link limits and quadrature):

1. **Exactly:** F = `antiderivative(f, x)`, then lim F at b from below minus lim F at a from above, by `limit`. Using limits rather than substitution is what makes improper integrals work: ∫₀^∞ x e^(−x) needs F at ∞, and ∫₀¹ dx/√x and ∫₀¹ log x need F at 0⁺. An infinite limit means the integral diverges, and that is reported.
2. **Numerically, always:** adaptive Gauss–Kronrod ([numerics](numerics.md)) runs as well, and the exact value is kept only if the two agree.
   - **Why always:** the fundamental theorem needs F continuous on [a, b], and a singularity inside the interval breaks that without any sign in F's limits at the ends. ∫₋₁¹ dx/x² would come out as −2.
   - **When quadrature fails to converge,** that is the signal, so the integral is reported as divergent or singular rather than trusting F. The error message names the value the antiderivative alone would give.
3. **Otherwise** the numerical value is the answer (`exact = false`), as for e^(−x²), sin(x)/x, or sin³x (only squares of trigonometric functions are rewritten).

**Symbolic bounds or parameters** (∫₀ˣ sin t dt, ∫₀¹ a t dt) skip both: the limits and the quadrature need numbers. F(b) − F(a) is found by substitution, which is the fundamental theorem of calculus again (as a function of its upper bound x, ∫ₐˣ f is the antiderivative of f that vanishes at a). Nothing checks continuity between the bounds, so the method says the answer holds where the integrand is continuous there, and `numeric` is NaN unless the value is a number. An infinite bound is refused.

`double_integral` over a rectangle is iterated:
- **The inner integral in y** uses the antiderivative and substitutes the bounds (x is a parameter, so these aren't limits).
- **The outer integral in x** uses `definite_integral`, which checks itself.
- **Numerically,** `numerics::integrate2d` checks the whole and is the fallback, and the only route for infinite bounds.
