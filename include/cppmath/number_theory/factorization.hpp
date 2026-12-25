#pragma once
#include "cppmath/number_theory/big_integer.hpp"
#include <string>
#include <utility>
#include <vector>

/**
 * @brief The fundamental theorem of arithmetic, and what follows from it.
 *
 * **Theorem.** Every integer n > 1 is a product of primes, and the product is unique up to the order of the factors:
 * n = p₁^e₁ p₂^e₂ ⋯ p_k^e_k with p₁ < p₂ < ⋯ < p_k prime and every e_i ≥ 1. Existence is by induction (a composite
 * splits into two smaller factors); uniqueness follows from Euclid's lemma, that a prime dividing ab divides a or b.
 *
 * So the factorisation, written with primes ascending, is a canonical form of n. Many arithmetic functions are read
 * off it directly, which is what the corollaries below do: divisors, τ(n), σ(n), φ(n), and n = a^k b with b free of
 * k-th powers, which is how √72 becomes 6√2.
 */
namespace cppmath {
namespace number_theory {

/** @brief One prime power p^e of a factorisation. */
struct PrimePower {
    BigInteger prime;   ///< p, prime
    unsigned exponent;  ///< e, at least 1
};

/**
 * @brief An integer n ≠ 0 as sign · p₁^e₁ ⋯ p_k^e_k, primes ascending: the form the fundamental theorem of arithmetic
 *        says is unique.
 *
 * Invariant: the primes are distinct, prime and ascending, and each exponent is at least 1. ±1 has no prime powers.
 */
struct Factorization {
    int sign = 1;                    ///< +1 or -1
    std::vector<PrimePower> powers;  ///< the prime powers, by ascending prime

    /** @brief The number itself: the product. */
    BigInteger value() const;
    /** @brief e.g. `2^3 * 3^2 * 5`, `-1 * 7`, `1`. */
    std::string toString() const;
    /** @brief e.g. `2^{3} \cdot 3^{2} \cdot 5`, `-7`. */
    std::string toLatex() const;
};

/**
 * @brief Whether n is prime, by Miller–Rabin with the first 13 primes as bases and 8 more fixed ones.
 *
 * Exact below 3.3 · 10^24 (no composite there passes the first 13 bases). Above that it is probabilistic: a composite
 * passes each base with probability at most 1/4, so a wrong answer needs 21 independent failures.
 */
bool is_probable_prime(const BigInteger& n);

/**
 * @brief The prime factorisation of n (the fundamental theorem of arithmetic).
 *
 * Small primes by trial division, then Pollard's rho with Brent's cycle finding on what is left, recursively, with
 * `is_probable_prime` to stop. That finds a prime factor p in about √p steps, so what decides the time is the
 * second-largest prime factor: up to 10 or 12 digits is quick, while a product of two 20-digit primes would take
 * hours (and two 50-digit ones, the size of a weak RSA key, is out of reach without a quadratic sieve).
 * @throws std::invalid_argument if n is 0, which has no factorisation (every prime divides it).
 */
Factorization factorize(const BigInteger& n);

/** @brief τ(n), the number of positive divisors: ∏ (e_i + 1). */
BigInteger divisor_count(const Factorization& f);

/** @brief σ(n), the sum of the positive divisors: ∏ (p_i^(e_i + 1) - 1) / (p_i - 1). */
BigInteger divisor_sum(const Factorization& f);

/** @brief φ(n), Euler's totient, the count of 1 ≤ m ≤ |n| coprime to n: ∏ p_i^(e_i - 1) (p_i - 1). */
BigInteger totient(const Factorization& f);

/**
 * @brief The positive divisors of n, ascending: every ∏ p_i^(a_i) with 0 ≤ a_i ≤ e_i.
 * @throws std::invalid_argument if n is 0, or has more than a million divisors.
 */
std::vector<BigInteger> divisors(const BigInteger& n);

/**
 * @brief n = a^k · b with b free of k-th powers (no prime appears k or more times): 72 = 6² · 2, 54 = 3³ · 2.
 *
 * Each exponent e splits as k ⌊e/k⌋ + (e mod k). So √72 = 6√2 and ∛54 = 3∛2, and b = 1 exactly when n is a perfect
 * k-th power.
 * @return (a, b); a > 0, and b carries the sign of n.
 * @throws std::invalid_argument if n is 0 or k is 0.
 */
std::pair<BigInteger, BigInteger> power_part(const BigInteger& n, unsigned k);

} // namespace number_theory
} // namespace cppmath
