#pragma once
#include <utility>
#include <vector>

/**
 * @brief Modular arithmetic on 64-bit unsigned integers.
 */
namespace cppmath {
namespace number_theory {

/** @brief Result of the extended Euclidean algorithm: Bézout's identity a*x + b*y = g. */
struct BezoutResult {
    unsigned long long g;  ///< gcd(a, b)
    long long x;           ///< coefficient of a
    long long y;           ///< coefficient of b
};

/**
 * @brief gcd(a, b) together with integers x, y such that a*x + b*y = gcd(a, b).
 *
 * `extended_gcd(0, 0)` gives g = 0. The coefficients always fit a signed 64-bit integer.
 */
BezoutResult extended_gcd(unsigned long long a, unsigned long long b);

/**
 * @brief (a * b) mod m, without overflow (the product is formed in 128 bits).
 * @throws std::invalid_argument if m is 0.
 */
unsigned long long mul_mod(unsigned long long a, unsigned long long b, unsigned long long m);

/**
 * @brief base^exponent mod m, by repeated squaring (O(log exponent) multiplications).
 *
 * `pow_mod(0, 0, m)` is 1 mod m, the usual convention for modular powers.
 * @throws std::invalid_argument if m is 0.
 */
unsigned long long pow_mod(unsigned long long base, unsigned long long exponent, unsigned long long m);

/**
 * @brief The inverse of a modulo m: the x in 0..m-1 with a*x = 1 (mod m).
 * @throws std::invalid_argument if m is 0, or if a and m are not coprime (no inverse exists).
 */
unsigned long long mod_inverse(unsigned long long a, unsigned long long m);

/**
 * @brief Chinese remainder theorem: solve x = r_i (mod m_i) for every pair (r_i, m_i).
 *
 * The moduli need not be coprime; the congruences then have a solution only if they agree.
 * @return (x, M): the solution x in 0..M-1 and its modulus M = lcm of the m_i. Every solution is x + kM.
 * @throws std::invalid_argument if the list is empty, a modulus is 0, or the congruences contradict each other.
 * @throws std::out_of_range if the lcm of the moduli does not fit 64 bits.
 */
std::pair<unsigned long long, unsigned long long> chinese_remainder(
    const std::vector<std::pair<unsigned long long, unsigned long long>>& congruences);

/**
 * @brief Euler's totient: how many of 1..n are coprime to n.
 * @throws std::invalid_argument if n is 0.
 */
unsigned long long euler_phi(unsigned long long n);

} // namespace number_theory
} // namespace cppmath
