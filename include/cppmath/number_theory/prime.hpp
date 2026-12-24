#pragma once
#include <utility>
#include <vector>

/**
 * @brief Number theory functions (gcd, primes, etc.)
 */
namespace cppmath {
namespace number_theory {

/**
 * @brief Tests if a number is prime (deterministic Miller-Rabin, exact for every 64-bit n).
 * @param n The number to test.
 * @return true if n is prime, false otherwise.
 */
bool is_prime(unsigned long long n);

/**
 * @brief Generates all prime numbers up to a limit using Sieve of Eratosthenes.
 * @param limit The upper bound for prime generation.
 * @return All primes less than or equal to limit, ascending. Uses about limit/16 bytes while sieving.
 */
std::vector<unsigned long long> generate_primes(unsigned long long limit);

/**
 * @brief Finds the next prime number greater than n.
 * @param n The starting number.
 * @return The smallest prime strictly greater than n.
 * @throws std::out_of_range if that prime does not fit 64 bits.
 */
unsigned long long next_prime(unsigned long long n);

/**
 * @brief Computes the greatest common divisor of two numbers using Euclidean algorithm.
 * @param a First number.
 * @param b Second number.
 * @return GCD of a and b; gcd(a, 0) = a, so gcd(0, 0) = 0.
 */
unsigned long long gcd(unsigned long long a, unsigned long long b);

/**
 * @brief Computes the least common multiple of two numbers.
 * @param a First number.
 * @param b Second number.
 * @return LCM of a and b; 0 if either is 0.
 * @throws std::out_of_range if the result does not fit 64 bits.
 */
unsigned long long lcm(unsigned long long a, unsigned long long b);

/**
 * @brief Computes GCD and LCM of multiple numbers.
 * @param numbers Vector of numbers.
 * @return Pair containing (GCD, LCM) of all numbers.
 * @throws std::invalid_argument if the list is empty.
 * @throws std::out_of_range if the LCM does not fit 64 bits.
 */
std::pair<unsigned long long, unsigned long long> gcd_lcm(const std::vector<unsigned long long>& numbers);

/**
 * @brief Computes the prime factorization of a number.
 *
 * Trial division by the primes below 1000, then Pollard's rho (Brent's variant) on what is left, which needs about
 * n^(1/4) steps per factor rather than n^(1/2). For integers of any size see `factorize` (`factorization.hpp`).
 * @param n The number to factorize.
 * @return Prime factors with multiplicity, ascending; empty for n = 1.
 * @throws std::invalid_argument if n is 0.
 */
std::vector<unsigned long long> prime_factorization(unsigned long long n);

} // namespace number_theory
} // namespace cppmath
