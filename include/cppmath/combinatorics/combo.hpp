#pragma once
#include <vector>

/**
 * @brief Combinatorics functions (permutations, combinations, etc.)
 *
 * All results are exact 64-bit integers; a result that does not fit throws std::out_of_range.
 */
namespace cppmath {
namespace combinatorics {

/**
 * @brief The nth term of 0, 1, 1, 2, 3, 5, ..., counting from 1: fibonacci(1) = 0, fibonacci(2) = 1.
 * @param n The position of the term, 1 to 94.
 * @throws std::invalid_argument if n is 0.
 * @throws std::out_of_range if n > 94 (the result does not fit 64 bits).
 */
unsigned long long fibonacci(unsigned int n);

/**
 * @brief n! = 1 * 2 * ... * n, with 0! = 1.
 * @throws std::out_of_range if n > 20 (the result does not fit 64 bits).
 */
unsigned long long factorial(unsigned int n);

/**
 * @brief The first `limit` terms of the Fibonacci sequence 0, 1, 1, 2, ...
 * @param limit How many terms to generate (a count, not a largest value), 1 to 94.
 * @throws std::invalid_argument if limit is 0.
 * @throws std::out_of_range if limit > 94 (the last term does not fit 64 bits).
 */
std::vector<unsigned long long> fibonacci_sequence(unsigned long long limit);

/**
 * @brief Binomial coefficient C(n, k): the number of k-element subsets of an n-element set.
 * @return n!/(k!(n-k)!), or 0 if k > n. Correct whenever the result itself fits 64 bits.
 * @throws std::out_of_range if the result does not fit 64 bits.
 */
unsigned long long binomial_coefficient(unsigned int n, unsigned int k);

/**
 * @brief Number of ordered selections of k distinct items from n: n!/(n-k)!, or 0 if k > n.
 * @throws std::out_of_range if the result does not fit 64 bits.
 */
unsigned long long permutations(unsigned int n, unsigned int k);

/**
 * @brief The nth Catalan number 1, 1, 2, 5, 14, ... (n from 0): e.g. the number of balanced strings of n bracket pairs.
 * @throws std::out_of_range if n > 36 (the result does not fit 64 bits).
 */
unsigned long long catalan(unsigned int n);

} // namespace combinatorics
} // namespace cppmath
