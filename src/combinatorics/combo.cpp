/**
 * @file combo.cpp
 * @brief Combinatorics functions implementation.
 */
#include "cppmath/combinatorics/combo.hpp"
#include "cppmath/number_theory/prime.hpp"
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>

namespace cppmath {
namespace combinatorics {

namespace {
const unsigned long long MAX = std::numeric_limits<unsigned long long>::max();
const unsigned int FIBONACCI_TERMS = 94;  // the 95th term (counting from 0, 1, 1, ...) exceeds 64 bits
const unsigned int LARGEST_FACTORIAL = 20;

unsigned long long checked_multiply(unsigned long long a, unsigned long long b, const char* what) {
    if (b != 0 && a > MAX / b) throw std::out_of_range(std::string(what) + ": the result does not fit 64 bits");
    return a * b;
}
} // namespace

unsigned long long fibonacci(unsigned int n) {
    if (n < 1) throw std::invalid_argument("fibonacci: n must be at least 1");
    if (n > FIBONACCI_TERMS) throw std::out_of_range("fibonacci: the result does not fit 64 bits");
    // At most 93 additions, so a plain loop needs no memo table (the old static one was not thread-safe).
    unsigned long long a = 0, b = 1;
    for (unsigned int i = 1; i < n; ++i) {
        unsigned long long next = a + b;
        a = b;
        b = next;  // on the very last step this may wrap, but then it is never used
    }
    return a;
}

unsigned long long factorial(unsigned int n) {
    if (n > LARGEST_FACTORIAL) throw std::out_of_range("factorial: the result does not fit 64 bits");
    unsigned long long result = 1;
    for (unsigned int i = 2; i <= n; ++i) result *= i;
    return result;
}

std::vector<unsigned long long> fibonacci_sequence(unsigned long long limit) {
    if (limit < 1) throw std::invalid_argument("fibonacci_sequence: at least 1 term is required");
    if (limit > FIBONACCI_TERMS) throw std::out_of_range("fibonacci_sequence: the last term does not fit 64 bits");
    std::vector<unsigned long long> sequence;
    unsigned long long a = 0, b = 1;
    for (unsigned long long count = 0; count < limit; ++count) {
        sequence.push_back(a);
        unsigned long long next = a + b;
        a = b;
        b = next;
    }
    return sequence;
}

unsigned long long binomial_coefficient(unsigned int n, unsigned int k) {
    if (k > n) return 0;
    k = std::min(k, n - k);  // C(n, k) = C(n, n-k)
    // After step i, result = C(n-k+i, i) exactly: C(m, i) = C(m-1, i-1) * m / i.
    // Cancelling i against the result first (gcd) and then against m keeps every
    // intermediate value no larger than the answer, so it overflows only if the answer does.
    unsigned long long result = 1;
    for (unsigned long long i = 1; i <= k; ++i) {
        const unsigned long long m = static_cast<unsigned long long>(n - k) + i;
        const unsigned long long g = number_theory::gcd(result, i);
        result = checked_multiply(result / g, m / (i / g), "binomial_coefficient");
    }
    return result;
}

unsigned long long permutations(unsigned int n, unsigned int k) {
    if (k > n) return 0;
    unsigned long long result = 1;
    for (unsigned int i = 0; i < k; ++i) result = checked_multiply(result, n - i, "permutations");
    return result;
}

unsigned long long catalan(unsigned int n) {
    if (n > 36) throw std::out_of_range("catalan: the result does not fit 64 bits");
    // C_{i+1} = sum_j C_j C_{i-j}: slower than the closed form, but it never leaves 64 bits.
    std::vector<unsigned long long> c(n + 1, 0);
    c[0] = 1;
    for (unsigned int i = 0; i < n; ++i)
        for (unsigned int j = 0; j <= i; ++j) c[i + 1] += c[j] * c[i - j];
    return c[n];
}

} // namespace combinatorics
} // namespace cppmath
