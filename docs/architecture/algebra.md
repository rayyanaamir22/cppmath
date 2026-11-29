# Algebra (polynomials) Architecture

Concrete one-variable polynomials and their conversion to and from [core](core.md) expressions. What to do next is in [plans/algebra/plan.md](../../plans/algebra/plan.md).

| Header | Contents |
|---|---|
| `algebra/polynomial.hpp` | `Polynomial<T>` (header-only), `gcd`, `interpolate`; `real_roots` and `evaluate_many` for `double` |
| `algebra/expression.hpp` | `from_expression`, `to_expression`, `collect` |

## Representation

Dense coefficients, lowest degree first, with no trailing zeros. So the zero polynomial is the empty list (degree -1), and equality is list equality. Zero tests are exact; with `double` a rounding residue is a nonzero coefficient, which is why `gcd` has an overload with a tolerance.

`T` needs `T(0)`, `T(1)`, `+ - *`, unary `-` and `==`. Operations that divide also need `/` and refuse integer types at compile time. The tests run the same class over `long long`, `double` and a hand-written field mod 7. A type whose zero depends on run-time data, such as `FiniteFieldElement` (which needs its field), doesn't fit yet.

## Expressions

One template converts a tree into `Polynomial<T>`, with two coefficient types:

- `from_expression` uses `double`, so every part free of the variable must be a number.
- `collect` uses an internal `Symbolic` type (an expression whose operators simplify), so coefficients may contain other variables: `a*x + b*x` becomes `((a + b) * x)`.

Dependencies point from algebra to core. Core's `simplify` therefore can't call `collect`; callers combine them.

## Real roots

Degrees 1 and 2 use closed forms, the quadratic in the form that avoids cancellation. Above that, the roots of p' (found recursively) split the line into pieces where p is monotone, so each piece holds at most one root, which bisection finds to the last bit. A value within rounding error of zero counts as zero; that is how roots of even multiplicity, which never change sign, are found. Nearly repeated roots are ill-conditioned in any method and may merge or be missed.

## SIMD

`evaluate_many` runs Horner's rule for a different point in each lane, because the steps for one point depend on each other. It keeps four registers in flight to hide the latency of each multiply-add. NEON (with fused multiply-add) and AVX paths both exist next to the scalar one; results may differ in the last bit. See [benchmarks.md](../../benchmarks/benchmarks.md).
