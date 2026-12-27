# algebra plan

_Last updated 2026-12-24 · status: **active** · every roadmap item done_

Concrete polynomials: a `Polynomial<T>` type with arithmetic, evaluation, calculus and root finding. It is the computational counterpart of [abstract_algebra](../abstract_algebra/plan.md)'s planned `PolynomialRing`, which uses these polynomials as its elements. It also gives [core](../core/plan.md) a normal form for collecting like terms.

How it is built: [docs/architecture/algebra.md](../../docs/architecture/algebra.md).

## Status

- **`Polynomial<T>`** (`algebra/polynomial.hpp`): ring operations, `pow`, division with remainder, `gcd` (exact, or with a tolerance), Horner evaluation, composition, derivative, antiderivative, interpolation, canonical `toString()` that core parses.
- **`real_roots`** (all distinct real roots, any degree) and **`evaluate_many`** (SIMD: NEON and AVX) for `double`.
- **Expressions** (`algebra/expression.hpp`): `from_expression`, `to_expression`, `collect` (like terms with symbolic coefficients), and the exact `exact_value`, `to_rational_polynomial`, `linear_coefficients` used by [solve](../solve/plan.md).
- **Roots with multiplicities** (`algebra/roots.hpp`): `square_free_factors` (exact), `complex_roots`, `real_roots_with_multiplicity` (from `double` or exact `Rational` coefficients).
- **Coefficient rings:** `Polynomial<T, Ring>` carries its ring, so it works over F_p (`FiniteFieldPolynomial` in [abstract_algebra](../abstract_algebra/plan.md)).
- **Factoring over finite fields** (`algebra/factor.hpp`): `factor`, `distinct_degree_factors`, `is_irreducible`.
- **Factoring over ℚ** (`algebra/factor_rational.hpp`): `factor_rational`, `is_irreducible_rational`, on `RationalPolynomial` (big rationals).
- Tests: `test_polynomial` (12 cases), `test_roots` (7), `test_factor` (4), `test_factor_rational` (4), `test_field_polynomial` (6). Benchmark: `bench_polynomial`.

**Known limits**
- `real_roots` may merge or miss nearly repeated roots; `complex_roots` has an explicit tolerance instead.
- With `core::Rational` (64-bit) coefficients, exact square-free factorisation overflows and throws at moderate degrees; `RationalPolynomial` (big rationals) doesn't, at some cost in speed.
- Recombination in `factor_rational` is exponential in the worst case (many factors modulo every prime, as for Swinnerton-Dyer polynomials); lattice reduction (van Hoeij) would avoid it.
- `collect` leaves a coefficient that is zero in disguise (`a*b - b*a`) as written.

## Roadmap

- [x] **1. Layout.** Header moved to `algebra/polynomial.hpp`; the unused `algebra.hpp` deleted.
- [x] **2. `Polynomial<T>` core type.**
- [x] **3. Division and gcd.**
- [x] **4. Evaluation and calculus.**
- [x] **5. Expressions ↔ polynomials**, including `collect`.
- [x] **6. Real roots.**
- [x] **7. Interpolation** (Newton form; the Lagrange form gives the same polynomial, so it isn't separate).
- [x] **8. Complex roots,** by Aberth's method (no eigenvalues needed).
- [x] **9. Repeated roots:** square-free factorisation, and multiplicities.
- [x] **10. Coefficients in run-time fields:** the polynomial carries its ring.
- [x] **11. Square-free factorisation in characteristic p:** multiplicities that p divides, through p-th roots, for rings that provide `characteristic()` and `pth_root` (F_p does).
- [x] **12. Factoring over finite fields:** `factor`, `distinct_degree_factors` and `is_irreducible` (`algebra/factor.hpp`), by Cantor–Zassenhaus and Rabin's test. Gives the irreducible polynomials that GF(pⁿ) needs ([abstract_algebra](../abstract_algebra/plan.md) item 3).
- [x] **15. Irreducible, prime and coprime** (#31): `is_irreducible` and `is_prime` over ℤ, ℚ, ℝ and ℂ; `coprime` and `extended_gcd` (Bézout's identity) over any exact field; `factor_over_reals` (`algebra/irreducible.hpp`).
- [x] **14. The fundamental theorem of algebra** (#29): `complex_roots` for complex coefficients, and `factor_over_complex`, which writes p as a_n (z − r₁)^m₁ ⋯ with the multiplicities adding up to the degree (checked). `polynomial_coefficients` gives symbolic coefficients as a list.
- [x] **16. Resultants and discriminants** (#43): `resultant` by the Euclidean algorithm and `discriminant` over any exact field (`algebra/resultant.hpp`). The discriminant decides whether a Galois group is inside Aₙ, and resultants build resolvents.
- [x] **13. Factoring over ℚ:** `factor_rational` and `is_irreducible_rational` (`algebra/factor_rational.hpp`), by Zassenhaus's algorithm, on [number_theory](../number_theory/plan.md)'s `BigInteger` and `BigRational`.

## Performance

- [x] Batch Horner evaluation with SIMD: 3.4–4.0x over scalar on an Apple M2 ([results](../../benchmarks/benchmarks.md)).
- Multiplication: schoolbook first; Karatsuba once a benchmark shows large degrees matter.

## Connections

- **Offers:** element type for [abstract_algebra](../abstract_algebra/plan.md)'s `PolynomialRing`; normal form for [core](../core/plan.md) `simplify`; polynomial calculus for [calculus](../calculus/plan.md) (Taylor polynomials).
- **Needs:** [core](../core/plan.md) (expression conversion), `core::Rational` (exact roots), [number_theory](../number_theory/plan.md) (`BigInteger`, `BigRational`).

## Decisions needed

- **Made, revisit if wrong:** coefficients are templated (`T`), and storage is dense. `x^1000 + 1` therefore stores 1001 coefficients.
- **Multivariate polynomials:** out of scope for now. Later (for Gröbner bases, Galois theory)?
