# algebra plan

_Last updated 2026-11-29 · status: **active**_

Concrete polynomials: a `Polynomial<T>` type with arithmetic, evaluation, calculus and root finding. It is the computational counterpart of [abstract_algebra](../abstract_algebra/plan.md)'s planned `PolynomialRing`, which uses these polynomials as its elements. It also gives [core](../core/plan.md) a normal form for collecting like terms.

How it is built: [docs/architecture/algebra.md](../../docs/architecture/algebra.md).

## Status

- **`Polynomial<T>`** (`algebra/polynomial.hpp`): ring operations, `pow`, division with remainder, `gcd` (exact, or with a tolerance), Horner evaluation, composition, derivative, antiderivative, interpolation, canonical `toString()` that core parses.
- **`real_roots`** (all distinct real roots, any degree) and **`evaluate_many`** (SIMD: NEON and AVX) for `double`.
- **Expressions** (`algebra/expression.hpp`): `from_expression`, `to_expression`, and `collect`, which combines like terms with symbolic coefficients.
- Tests: `test_polynomial` (12 cases, 12331 assertions). Benchmark: `bench_polynomial`.

**Known limits**
- Nearly repeated roots may merge or be missed by `real_roots`.
- `collect` leaves a coefficient that is zero in disguise (`a*b - b*a`) as written.
- `FiniteFieldElement` can't be a coefficient: it has no `T(0)` without its field.

## Roadmap

- [x] **1. Layout.** Header moved to `algebra/polynomial.hpp`; the unused `algebra.hpp` deleted.
- [x] **2. `Polynomial<T>` core type.**
- [x] **3. Division and gcd.**
- [x] **4. Evaluation and calculus.**
- [x] **5. Expressions ↔ polynomials**, including `collect`.
- [x] **6. Real roots.**
- [x] **7. Interpolation** (Newton form; the Lagrange form gives the same polynomial, so it isn't separate).
- [ ] **8. Complex roots,** via the companion matrix's eigenvalues ([linalg](../linalg/plan.md) item 6) or a simultaneous iteration. Needs a complex type in results.
- [ ] **9. Better repeated roots:** square-free factorisation (p / gcd(p, p')) to report multiplicities.
- [ ] **10. Coefficients in run-time fields,** so `PolynomialRing` can work over `FiniteField` ([abstract_algebra](../abstract_algebra/plan.md) item 2): pass the zero and one in, or give the element type a default.

## Performance

- [x] Batch Horner evaluation with SIMD: 3.4–4.0x over scalar on an Apple M2 ([results](../../benchmarks/benchmarks.md)).
- Multiplication: schoolbook first; Karatsuba once a benchmark shows large degrees matter.

## Connections

- **Offers:** element type for [abstract_algebra](../abstract_algebra/plan.md)'s `PolynomialRing`; normal form for [core](../core/plan.md) `simplify`; polynomial calculus for [calculus](../calculus/plan.md) (Taylor polynomials).
- **Needs:** [core](../core/plan.md) (expression conversion), [numerics](../numerics/plan.md) and [linalg](../linalg/plan.md) (roots).

## Decisions needed

- **Made, revisit if wrong:** coefficients are templated (`T`), and storage is dense. `x^1000 + 1` therefore stores 1001 coefficients.
- **Multivariate polynomials:** out of scope for now, or planned (needed for Gröbner bases, Galois theory)?
