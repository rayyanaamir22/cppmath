# number_theory plan

_Last updated 2026-12-05 · status: **active**_

Integers and their arithmetic: primes, divisibility, modular arithmetic and factorisation. It supplies [abstract_algebra](../abstract_algebra/plan.md) (finite fields need primality and inverses) and [combinatorics](../combinatorics/plan.md) (gcd for exact binomials), and is the natural home of an exact `Integer` for [core](../core/plan.md).

## Status

- `prime.hpp`: `is_prime` (deterministic Miller–Rabin, exact for 64 bits), `generate_primes` (odd-only sieve), `next_prime`, `gcd`, `lcm`, `gcd_lcm`, `prime_factorization` (trial division).
- `modular.hpp`: `extended_gcd`, `mul_mod`, `pow_mod`, `mod_inverse`, `chinese_remainder` (any moduli), `euler_phi`.
- `big_integer.hpp`, `big_rational.hpp`: `BigInteger` (any size; Knuth's long division) and `BigRational`, used by [algebra](../algebra/plan.md)'s factoring over ℚ.
- Tests: `test_prime`, `test_modular`, `test_big_integer`.

**Known limits**
- **Slow factoring:** `prime_factorization` takes up to 2³² steps on a product of two large primes (item 4).
- **Duplication:** abstract_algebra still has its own primality check and extended-Euclid inverse in `field/Field.cpp` (see Decisions).
- `mul_mod` uses `unsigned __int128`, a GCC/Clang extension.

## Roadmap

- [x] **1. Make it work.** `gcd`, `lcm`, `next_prime`, `gcd_lcm`, conventional exceptions, value tests. (Binary GCD as a benchmarked alternative is still open, under Performance.)
- [x] **2. Modular arithmetic.** Done here; `FiniteField` switching to it waits on the dependency decision below.
- [ ] **3. More arithmetic functions:** CRT and Euler φ are done; still open: Möbius μ, divisor count and sum, Jacobi/Legendre symbols, primitive roots.
- [ ] **4. Fast primality and factoring:** deterministic Miller–Rabin is done; still open: Pollard's rho with Brent's cycle detection, a segmented sieve for large ranges.
- [ ] **5. Exact integers (in part).** Done: `BigInteger` and `BigRational`, arbitrary precision. Open: Karatsuba multiplication (with a benchmark against schoolbook) for very large numbers; using them in [combinatorics](../combinatorics/plan.md) (binomials past 64 bits) and as exact sorts in [core](../core/plan.md) (item 5), where `core::Rational` is 64-bit.

## Performance

- `constexpr` small-prime tables and a `constexpr` `is_prime` for compile-time constants.
- Benchmarks: binary vs Euclidean GCD; trial division vs Miller–Rabin crossover; sieve vs segmented sieve (`benchmarks/number_theory/`).
- Batched modular multiplication with SIMD for F_p arithmetic, shared with [abstract_algebra](../abstract_algebra/plan.md).

## Connections

- **Offers:** primality, gcd and inverses to [abstract_algebra](../abstract_algebra/plan.md) and [combinatorics](../combinatorics/plan.md); `Integer`/`Rational` to [core](../core/plan.md); irreducibility tests over F_p for GF(pⁿ) (with [algebra](../algebra/plan.md) polynomials).
- **Needs:** nothing (a leaf module).

## Decisions needed

- **Made, revisit if wrong:** `gcd(0, 0)` is 0 (the common convention, and what `std::gcd` does).
- **Integer width:** stay `unsigned long long` with checked overflow, add signed versions, or build arbitrary precision now?
- **Dependency direction:** confirm `abstract_algebra → number_theory` (fields import primality and inverses from here).
