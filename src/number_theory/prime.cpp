/**
 * @file prime.cpp
 * @brief Prime number and divisibility functions implementation.
 */
#include "cppmath/number_theory/prime.hpp"
#include "cppmath/number_theory/modular.hpp"
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace cppmath {
namespace number_theory {

namespace {
const unsigned long long LARGEST_64_BIT_PRIME = 18446744073709551557ULL;  // 2^64 - 59
} // namespace

bool is_prime(unsigned long long n) {
    if (n < 2) return false;
    // These are also the Miller-Rabin bases below, so small n are settled here.
    const unsigned long long bases[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (unsigned long long p : bases) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }

    // Miller-Rabin. Write n - 1 = d * 2^s with d odd. If n is prime then for every a,
    // either a^d = 1, or a^(d * 2^r) = -1 (mod n) for some r < s, because +-1 are the only
    // square roots of 1. A composite fails this for most a, and no composite below
    // 3.3e24 passes for all twelve bases, so for 64-bit n the answer is exact.
    unsigned long long d = n - 1;
    int s = 0;
    while (d % 2 == 0) { d /= 2; ++s; }
    for (unsigned long long a : bases) {
        unsigned long long x = pow_mod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool composite = true;
        for (int r = 1; r < s && composite; ++r) {
            x = mul_mod(x, x, n);
            if (x == n - 1) composite = false;
        }
        if (composite) return false;
    }
    return true;
}

std::vector<unsigned long long> generate_primes(unsigned long long limit) {
    if (limit < 2) return {};
    std::vector<unsigned long long> primes{2};
    // Sieve of Eratosthenes over odd numbers only: index i stands for 2i + 1.
    const unsigned long long count = (limit - 1) / 2;  // odd numbers 3, 5, ..., <= limit
    std::vector<bool> composite(count + 1, false);
    for (unsigned long long i = 1; i <= count; ++i) {
        if (composite[i]) continue;
        const unsigned long long p = 2 * i + 1;
        primes.push_back(p);
        // Smaller multiples of p have a smaller prime factor, so start crossing out at p^2.
        if (p <= limit / p)
            for (unsigned long long j = (p * p - 1) / 2; j <= count; j += p) composite[j] = true;
    }
    return primes;
}

unsigned long long next_prime(unsigned long long n) {
    if (n >= LARGEST_64_BIT_PRIME) throw std::out_of_range("next_prime: the next prime does not fit 64 bits");
    if (n < 2) return 2;
    unsigned long long candidate = n + 1 + (n % 2);  // the first odd number above n
    while (!is_prime(candidate)) candidate += 2;
    return candidate;
}

unsigned long long gcd(unsigned long long a, unsigned long long b) {
    // Euclid: gcd(a, b) = gcd(b, a mod b)
    while (b != 0) {
        unsigned long long r = a % b;
        a = b;
        b = r;
    }
    return a;
}

unsigned long long lcm(unsigned long long a, unsigned long long b) {
    if (a == 0 || b == 0) return 0;
    const unsigned long long reduced = a / gcd(a, b);  // divide first, so the product is the lcm itself
    if (reduced > std::numeric_limits<unsigned long long>::max() / b)
        throw std::out_of_range("lcm: the result does not fit 64 bits");
    return reduced * b;
}

std::pair<unsigned long long, unsigned long long> gcd_lcm(const std::vector<unsigned long long>& numbers) {
    if (numbers.empty()) throw std::invalid_argument("gcd_lcm: the list must not be empty");
    unsigned long long g = numbers[0], l = numbers[0];
    for (size_t i = 1; i < numbers.size(); ++i) {
        g = gcd(g, numbers[i]);
        l = lcm(l, numbers[i]);
    }
    return {g, l};
}

namespace {
// x² + c mod n without overflow: x and c are below n.
unsigned long long step(unsigned long long x, unsigned long long c, unsigned long long n) {
    const unsigned long long r = mul_mod(x, x, n);
    return r >= n - c ? r - (n - c) : r + c;
}

unsigned long long distance(unsigned long long a, unsigned long long b) { return a > b ? a - b : b - a; }

// A nontrivial factor of an odd composite n, by Pollard's rho with Brent's cycle finding. The sequence x -> x² + c
// mod n is eventually periodic mod every prime p dividing n, after about √p steps (the birthday paradox), and
// gcd(x - y, n) catches that. Products of 128 differences share one gcd, which is the expensive part.
unsigned long long pollard_brent(unsigned long long n) {
    for (unsigned long long c = 1;; ++c) {
        unsigned long long y = 2, x = 2, ys = 2, q = 1, g = 1;
        const unsigned long long batch = 128;
        for (unsigned long long r = 1; g == 1; r *= 2) {
            x = y;
            for (unsigned long long i = 0; i < r; ++i) y = step(y, c, n);
            for (unsigned long long k = 0; k < r && g == 1; k += batch) {
                ys = y;
                for (unsigned long long i = 0; i < batch && i < r - k; ++i) {
                    y = step(y, c, n);
                    q = mul_mod(q, distance(x, y), n);
                }
                g = gcd(q, n);
            }
        }
        if (g == n) {   // the batch overshot: walk it again one step at a time
            do {
                ys = step(ys, c, n);
                g = gcd(distance(x, ys), n);
            } while (g == 1);
        }
        if (g != n) return g;   // otherwise this c cycled mod n itself: try the next
    }
}

void split(unsigned long long n, std::vector<unsigned long long>& out) {
    if (n == 1) return;
    if (is_prime(n)) {
        out.push_back(n);
        return;
    }
    const unsigned long long d = pollard_brent(n);
    split(d, out);
    split(n / d, out);
}
} // namespace

std::vector<unsigned long long> prime_factorization(unsigned long long n) {
    if (n < 1) throw std::invalid_argument("prime_factorization: n must be at least 1");
    std::vector<unsigned long long> factors;
    // Small primes by trial division (most numbers are mostly made of them), then Pollard's rho for the rest, which
    // takes about n^(1/4) steps instead of trial division's n^(1/2).
    for (unsigned long long p = 2; p < 1000 && p <= n / p; p += (p == 2 ? 1 : 2)) {
        while (n % p == 0) {
            factors.push_back(p);
            n /= p;
        }
    }
    split(n, factors);
    std::sort(factors.begin(), factors.end());
    return factors;
}

} // namespace number_theory
} // namespace cppmath
