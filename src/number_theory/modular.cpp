/**
 * @file modular.cpp
 * @brief Modular arithmetic implementation.
 */
#include "cppmath/number_theory/modular.hpp"
#include "cppmath/number_theory/prime.hpp"
#include <stdexcept>

namespace cppmath {
namespace number_theory {

namespace {
using u64 = unsigned long long;
using u128 = unsigned __int128;  // GCC/Clang extension: exact 64x64 -> 128-bit products
using i128 = __int128;
} // namespace

BezoutResult extended_gcd(u64 a, u64 b) {
    // Invariants: r0 = a*x0 + b*y0 and r1 = a*x1 + b*y1. The last step can produce a
    // coefficient as large as a or b (up to 2^64), so the working values are 128-bit.
    i128 r0 = a, r1 = b, x0 = 1, x1 = 0, y0 = 0, y1 = 1;
    while (r1 != 0) {
        i128 q = r0 / r1, t;
        t = r0 - q * r1; r0 = r1; r1 = t;
        t = x0 - q * x1; x0 = x1; x1 = t;
        t = y0 - q * y1; y0 = y1; y1 = t;
    }
    return {static_cast<u64>(r0), static_cast<long long>(x0), static_cast<long long>(y0)};
}

u64 mul_mod(u64 a, u64 b, u64 m) {
    if (m == 0) throw std::invalid_argument("mul_mod: modulus must not be 0");
    return static_cast<u64>(static_cast<u128>(a) * b % m);
}

u64 pow_mod(u64 base, u64 exponent, u64 m) {
    if (m == 0) throw std::invalid_argument("pow_mod: modulus must not be 0");
    u64 result = 1 % m;  // 0 when m == 1
    base %= m;
    for (; exponent > 0; exponent >>= 1) {
        if (exponent & 1) result = mul_mod(result, base, m);
        base = mul_mod(base, base, m);
    }
    return result;
}

u64 mod_inverse(u64 a, u64 m) {
    if (m == 0) throw std::invalid_argument("mod_inverse: modulus must not be 0");
    BezoutResult e = extended_gcd(a % m, m);
    if (e.g != 1) throw std::invalid_argument("mod_inverse: no inverse, the number and the modulus are not coprime");
    // a*x + m*y = 1 means x is the inverse; shift it into 0..m-1.
    i128 x = static_cast<i128>(e.x) % static_cast<i128>(m);
    if (x < 0) x += m;
    return static_cast<u64>(x);
}

std::pair<u64, u64> chinese_remainder(const std::vector<std::pair<u64, u64>>& congruences) {
    if (congruences.empty()) throw std::invalid_argument("chinese_remainder: no congruences given");
    u64 x = 0, M = 1;  // every integer satisfies x = 0 (mod 1)
    for (const auto& congruence : congruences) {
        const u64 m = congruence.second;
        if (m == 0) throw std::invalid_argument("chinese_remainder: modulus must not be 0");
        const u64 r = congruence.first % m;
        const u64 g = gcd(M, m);
        // Look for x + M*t = r (mod m), i.e. M*t = r - x (mod m). Solvable iff g divides r - x.
        const u64 xm = x % m;
        const u64 difference = r >= xm ? r - xm : m - (xm - r);
        if (difference % g != 0) throw std::invalid_argument("chinese_remainder: the congruences contradict each other");
        const u64 combined = lcm(M, m);  // throws std::out_of_range if it doesn't fit
        const u64 reduced = m / g;
        const u64 t = mul_mod(difference / g, mod_inverse(M / g, reduced), reduced);
        x += M * t;  // t < m/g, so this stays below lcm(M, m) and cannot overflow
        M = combined;
    }
    return {x, M};
}

u64 euler_phi(u64 n) {
    if (n == 0) throw std::invalid_argument("euler_phi: n must be at least 1");
    // phi(n) = n * product over distinct primes p | n of (1 - 1/p)
    u64 result = n, previous = 0;
    for (u64 p : prime_factorization(n)) {
        if (p == previous) continue;  // factors come out in ascending order
        result -= result / p;
        previous = p;
    }
    return result;
}

} // namespace number_theory
} // namespace cppmath
