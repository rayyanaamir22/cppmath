# Algebra (polynomials) Architecture

Concrete one-variable polynomials and their conversion to and from [core](core.md) expressions. What to do next is in [plans/algebra/plan.md](../../plans/algebra/plan.md).

| Header | Contents |
|---|---|
| `algebra/polynomial.hpp` | `Polynomial<T, Ring>` and `NumberRing` (header-only), `gcd`, `interpolate`; `real_roots` and `evaluate_many` for `double` |
| `algebra/roots.hpp` | `square_free_factors`, `complex_roots`, `real_roots_with_multiplicity` |
| `algebra/factor.hpp` | `factor`, `distinct_degree_factors`, `is_irreducible` over finite fields |
| `algebra/factor_rational.hpp` | `factor_rational`, `is_irreducible_rational` over ℚ |
| `algebra/resultant.hpp` | `resultant`, `discriminant` over an exact field (header-only) |
| `algebra/expression.hpp` | `from_expression`, `to_expression`, `collect` |

## Representation

Dense coefficients, lowest degree first, with no trailing zeros. So the zero polynomial is the empty list (degree -1), and equality is list equality. Zero tests are exact; with `double` a rounding residue is a nonzero coefficient, which is why `gcd` has an overload with a tolerance.

**Coefficient rings.** A `FiniteFieldElement` can't be made without its field, and the zero polynomial has no coefficient to ask. So `Polynomial<T, Ring>` stores a ring object that supplies zero, one and the operations. The default `NumberRing<T>` is empty and uses `T(0)`, `T(1)` and T's operators; `Polynomial<double>` never mentions it. `FiniteFieldCoefficients` holds the field. Mixing polynomials over different rings throws.

Operations that divide need a field and refuse integer types at compile time.

## Expressions

One template converts a tree into `Polynomial<T>`, with two coefficient types:

- `from_expression` uses `double`, so every part free of the variable must be a number.
- `collect` uses an internal `Symbolic` type (an expression whose operators simplify), so coefficients may contain other variables: `a*x + b*x` becomes `((a + b) * x)`. `polynomial_coefficients` returns the same coefficients as a list, which is how the solver reads a g² + b g + c with symbolic a, b, c.

Dependencies point from algebra to core. Core's `simplify` therefore can't call `collect`; callers combine them.

## Real roots

Degrees 1 and 2 use closed forms, the quadratic in the form that avoids cancellation. Above that, the roots of p' (found recursively) split the line into pieces where p is monotone, so each piece holds at most one root, which bisection finds to the last bit. A value within rounding error of zero counts as zero; that is how roots of even multiplicity, which never change sign, are found. Nearly repeated roots are ill-conditioned in any method and may merge or be missed.

## Multiplicities and complex roots

- **Exact:** gcd(p, p') holds every repeated root once less often than p, so repeated gcds sort the roots by multiplicity without finding them (`square_free_factors`). In characteristic p this misses factors repeated a multiple of p times, since (x − a)^p has derivative 0. What is left is then a p-th power (in characteristic p, (a + b)^p = a^p + b^p), so the algorithm takes its p-th root, factors that, and multiplies the multiplicities by p. A coefficient ring opts in by providing `characteristic()` and `pth_root`; without them that case throws.
- **Complex roots:** Aberth's method moves all approximations at once, each by a Newton step that the others repel. Starting points come from the Newton polygon of the coefficients, and coefficients and variable are rescaled by powers of two, so very large and very small roots work.
- **Multiplicities in floating point:** rounding splits a root of multiplicity m into m approximations about ε^(1/m) apart. The closest are merged step by step. After each merge, all roots are refitted together by Gauss–Newton (Zeng's method): with the multiplicities fixed, the problem is well conditioned again. The last merge that reproduces p's coefficients within the tolerance wins.
- **Complex coefficients:** the same code, templated on the coefficient type (`double` or `std::complex<double>`). The only difference is that real coefficients make roots come in conjugate pairs, which `symmetric` enforces; with complex coefficients it is skipped.
- **Scale of "reproduces":** errors are relative to the Newton polygon's height at each coefficient. The more obvious scale, the coefficients of ∏(x + |z|), is exponentially too generous when roots lie around a circle, and led to false merges.

## The fundamental theorem of algebra

ℂ is algebraically closed: every non-constant polynomial with complex coefficients has a complex root. Dividing it out and repeating gives the corollary, that a polynomial of degree n has exactly n complex roots counted with multiplicity, and factors uniquely as a_n (z − r₁)⋯(z − r_n).

`factor_over_complex(p)` returns that factorisation as a `ComplexFactorization`: the leading coefficient, and the distinct roots with their multiplicities from `complex_roots`. It is numerical, as roots of degree 5 and up must be (Abel–Ruffini). The invariant, that the multiplicities add up to the degree, is checked. `complex_roots` never loses an approximation when it merges them, so the check is a guard, not a filter. Evaluating the factorisation (`operator()`) reproduces p, which `test_roots` checks at sample points for random real and complex polynomials.

## Factoring over finite fields

Over F_q every factorisation is computable, because x^(q^d) − x is the product of all monic irreducibles of degree dividing d. `factor` runs the classic pipeline:
1. **Square-free factorisation** splits off multiplicities.
2. **Distinct degree:** gcd(f, x^(q^d) − x) for d = 1, 2, … collects the factors of degree d. Powers are taken modulo f, so degrees stay small.
3. **Equal degree (Cantor–Zassenhaus):** for a random a, a^((q^d − 1)/2) is ±1 modulo each factor, so a gcd with it minus 1 splits off about half of them. In characteristic 2 a trace map plays the same role. The exponent can exceed 64 bits, so it is computed as ((q − 1)/2)(1 + q + … + q^(d−1)) with repeated Frobenius steps a ↦ a^q.

The randomness uses a fixed seed, so results are reproducible; only the running time depends on it. `is_irreducible` uses Rabin's test instead. The tests count irreducibles by brute force against Gauss's formula (1/n) Σ μ(d) q^(n/d).

A finite-field coefficient ring provides `size()` and `element(k)` on top of `characteristic()` and `pth_root`. A test ring for GF(4) checks that nothing assumes q is prime.

## Factoring over ℚ

`factor_rational` uses Zassenhaus's algorithm on big integers (`number_theory::BigInteger`), because the intermediate coefficients outgrow 64 bits even when the answer is small.
1. **Square-free parts** over ℚ, with `BigRational` coefficients. Each part is scaled to a primitive integer polynomial. By Gauss's lemma, factoring that over ℤ is the same as over ℚ.
2. **A prime p** that keeps the leading coefficient and square-freeness. Of the first few, take the one with the fewest factors mod p, since step 4 grows with that count. Then factor with `factor` over F_p.
3. **Hensel lifting** turns f ≡ g h (mod p) into f ≡ G H (mod p^k), one p-adic digit at a time. Each step solves σh + τg ≡ e (mod p) using the Bézout coefficients of g and h. Factors are split off one at a time. The power k makes p^k exceed twice Mignotte's bound |lc| 2^n |f|₁ on the coefficients of lc times any true factor.
4. **Recombination:** lc times the product of a subset of the lifted factors, in representatives between −p^k/2 and p^k/2, equals lc times a true factor exactly when the subset is right. Each candidate is tested by exact division, smallest subsets first. This can be exponential, but only when many factors mod p combine into few over ℚ.

The tests check it on x^n − 1 for n ≤ 36, which must split into the cyclotomic polynomials Φ_d of degree φ(d), and on polynomials that split modulo every prime but not over ℚ (x⁴ + 1, Swinnerton-Dyer).

## Irreducible, prime and coprime

`algebra/irreducible.hpp` holds the divisibility definitions, written for the ring R[x]: units, irreducibles, primes and coprime pairs.
- **Primes and irreducibles agree.** F[x] is a principal ideal domain and ℤ[x] a unique factorisation domain, so primes and irreducibles are the same elements, and `is_prime` is `is_irreducible`. They differ in rings without unique factorisation, which the library doesn't model.
- **Irreducibility depends on R**, so `is_irreducible` takes an `Over` argument and decides it exactly for rational coefficients:
  - **ℂ:** degree 1 (the fundamental theorem of algebra).
  - **ℝ:** degree 1, or degree 2 with a negative discriminant. Any higher degree has a real root or a conjugate pair, which gives a real quadratic factor.
  - **ℚ:** `is_irreducible_rational`.
  - **ℤ:** a constant is irreducible when it is ± a prime. A non-constant polynomial is irreducible when it is primitive and irreducible over ℚ (Gauss's lemma). So 2x + 2 is reducible over ℤ, as 2(x + 1), where 2 is not a unit.
- **Coprimality does not depend on the field.** Euclid's algorithm runs inside the smallest field holding the coefficients, so the gcd stays the same in any extension. That is why `coprime` takes no `Over`.
- **Bézout's identity:** `extended_gcd` keeps s·a + t·b = r alongside each remainder, then scales the last nonzero remainder to be monic. It is the same computation Hensel lifting uses for σh + τg ≡ e above.
- **Factoring over ℝ:** `factor_over_reals` builds the real factorisation from `complex_roots`. A real root gives a linear factor, and each conjugate pair a ± bi gives the quadratic x² − 2a x + (a² + b²).

## SIMD

`evaluate_many` runs Horner's rule for a different point in each lane, because the steps for one point depend on each other. It keeps four registers in flight to hide the latency of each multiply-add. NEON (with fused multiply-add) and AVX paths both exist next to the scalar one; results may differ in the last bit. See [benchmarks.md](../../benchmarks/benchmarks.md).
