/**
 * @file factorization.cpp
 * @brief Prime factorisation of integers of any size: trial division, Miller–Rabin and Pollard's rho.
 */
#include "cppmath/number_theory/factorization.hpp"
#include "cppmath/number_theory/prime.hpp"
#include <algorithm>
#include <map>
#include <stdexcept>

namespace cppmath {
namespace number_theory {

namespace {
const BigInteger ONE(1), TWO(2);

// base^e mod m, by repeated squaring from the lowest bit of e up.
BigInteger pow_mod(BigInteger base, BigInteger e, const BigInteger& m) {
    BigInteger result(1);
    base = base % m;
    while (!e.is_zero()) {
        if (e.is_odd()) result = result * base % m;
        base = base * base % m;
        e = e / TWO;
    }
    return result;
}

// The primes below 10^4, for trial division and as Miller-Rabin bases.
const std::vector<unsigned long long>& small_primes() {
    static const std::vector<unsigned long long> primes = generate_primes(10000);
    return primes;
}

// A nontrivial factor of an odd composite n, by Pollard's rho with Brent's cycle finding (as prime_factorization does
// for 64-bit n, with BigInteger arithmetic).
BigInteger pollard_brent(const BigInteger& n) {
    auto distance = [](const BigInteger& a, const BigInteger& b) { return a < b ? b - a : a - b; };
    for (long long c = 1;; ++c) {
        auto f = [&](const BigInteger& x) { return (x * x + BigInteger(c)) % n; };
        BigInteger y(2), x(2), ys(2), q(1), g(1);
        const long long batch = 64;
        for (long long r = 1; g == ONE; r *= 2) {
            x = y;
            for (long long i = 0; i < r; ++i) y = f(y);
            for (long long k = 0; k < r && g == ONE; k += batch) {
                ys = y;
                for (long long i = 0; i < batch && i < r - k; ++i) {
                    y = f(y);
                    q = q * distance(x, y) % n;
                }
                g = gcd(q, n);
            }
        }
        if (g == n) {
            do {
                ys = f(ys);
                g = gcd(distance(x, ys), n);
            } while (g == ONE);
        }
        if (g != n) return g;
    }
}

// The integer k-th root ⌊n^(1/k)⌋ of n > 0, by Newton's method from above.
BigInteger integer_root(const BigInteger& n, unsigned k) {
    const std::size_t digits = n.toString().size();
    BigInteger x(1);
    for (std::size_t i = 0; i < digits / k + 1; ++i) x *= BigInteger(10);   // above the root
    const BigInteger K(static_cast<long long>(k)), K1(static_cast<long long>(k - 1));
    for (;;) {
        BigInteger power(1);   // x^(k-1)
        for (unsigned i = 1; i < k; ++i) power *= x;
        const BigInteger next = (K1 * x + n / power) / K;
        if (!(next < x)) return x;
        x = next;
    }
}

// (r, k) with n = r^k for the largest such k > 1, or (n, 1). Pollard's rho can't split a prime power p^k (it would
// need about √p steps to find p), so powers are taken out first.
std::pair<BigInteger, unsigned> perfect_power(const BigInteger& n) {
    const unsigned most = static_cast<unsigned>(n.toString().size() * 10 / 3) + 1;   // about log2 n
    for (unsigned k = most; k >= 2; --k) {
        const BigInteger r = integer_root(n, k);
        if (r < TWO) continue;
        BigInteger power(1);
        for (unsigned i = 0; i < k; ++i) power *= r;
        if (power == n) return {r, k};
    }
    return {n, 1};
}

// Adds the prime factors of n > 0 (no prime below 10^4 left in it), each `times` times, to `count`.
void split(const BigInteger& n, std::map<BigInteger, unsigned>& count, unsigned times = 1) {
    if (n == ONE) return;
    if (n.fits_long_long()) {   // the 64-bit routine is much faster
        for (unsigned long long p : prime_factorization(static_cast<unsigned long long>(n.to_long_long())))
            count[BigInteger(static_cast<long long>(p))] += times;
        return;
    }
    if (is_probable_prime(n)) {
        count[n] += times;
        return;
    }
    const auto power = perfect_power(n);
    if (power.second > 1) {
        split(power.first, count, times * power.second);
        return;
    }
    const BigInteger d = pollard_brent(n);
    split(d, count, times);
    split(n / d, count, times);
}

std::string power_text(const PrimePower& p, const char* open, const char* close) {
    return p.prime.toString() + (p.exponent > 1 ? "^" + std::string(open) + std::to_string(p.exponent) + close : "");
}
} // namespace

bool is_probable_prime(const BigInteger& n) {
    if (n < TWO) return false;
    const auto& primes = small_primes();
    for (std::size_t i = 0; i < 25; ++i) {   // the primes below 100, which also settle small n
        const BigInteger p(static_cast<long long>(primes[i]));
        if (n == p) return true;
        if ((n % p).is_zero()) return false;
    }
    if (n.fits_long_long()) return is_prime(static_cast<unsigned long long>(n.to_long_long()));
    // Miller-Rabin: n - 1 = d 2^s with d odd; a prime n has a^d = 1 or a^(d 2^r) = -1 for some r < s.
    BigInteger d = n - ONE;
    unsigned s = 0;
    while (!d.is_odd()) {
        d = d / TWO;
        ++s;
    }
    const BigInteger minus_one = n - ONE;
    for (std::size_t i = 0; i < 21; ++i) {   // the first 13 primes, then 8 more
        const BigInteger a(static_cast<long long>(primes[i < 13 ? i : 13 + 7 * (i - 13)]));
        BigInteger x = pow_mod(a, d, n);
        if (x == ONE || x == minus_one) continue;
        bool composite = true;
        for (unsigned r = 1; r < s && composite; ++r) {
            x = x * x % n;
            if (x == minus_one) composite = false;
        }
        if (composite) return false;
    }
    return true;
}

Factorization factorize(const BigInteger& n) {
    if (n.is_zero()) throw std::invalid_argument("factorize: 0 has no prime factorisation (every prime divides it)");
    Factorization f;
    f.sign = n < BigInteger(0) ? -1 : 1;
    BigInteger m = n < BigInteger(0) ? -n : n;
    std::map<BigInteger, unsigned> count;   // ordered by prime
    for (unsigned long long p : small_primes()) {
        const BigInteger bp(static_cast<long long>(p));
        if (bp * bp > m) break;
        while ((m % bp).is_zero()) {
            ++count[bp];
            m = m / bp;
        }
    }
    split(m, count);
    for (const auto& kv : count) f.powers.push_back({kv.first, kv.second});
    return f;
}

BigInteger Factorization::value() const {
    BigInteger v(sign);
    for (const auto& p : powers)
        for (unsigned e = 0; e < p.exponent; ++e) v *= p.prime;
    return v;
}

std::string Factorization::toString() const {
    std::string out;
    for (const auto& p : powers) out += (out.empty() ? "" : " * ") + power_text(p, "", "");
    if (out.empty()) return sign < 0 ? "-1" : "1";
    return sign < 0 ? "-1 * " + out : out;
}

std::string Factorization::toLatex() const {
    std::string out;
    for (const auto& p : powers) out += (out.empty() ? "" : " \\cdot ") + power_text(p, "{", "}");
    if (out.empty()) return sign < 0 ? "-1" : "1";
    return sign < 0 ? "-" + out : out;
}

BigInteger divisor_count(const Factorization& f) {
    BigInteger t(1);
    for (const auto& p : f.powers) t *= BigInteger(static_cast<long long>(p.exponent) + 1);
    return t;
}

BigInteger divisor_sum(const Factorization& f) {
    BigInteger s(1);
    for (const auto& p : f.powers) {
        BigInteger term(1), power(1);   // 1 + p + ... + p^e
        for (unsigned e = 0; e < p.exponent; ++e) {
            power *= p.prime;
            term += power;
        }
        s *= term;
    }
    return s;
}

BigInteger totient(const Factorization& f) {
    BigInteger t(1);
    for (const auto& p : f.powers) {
        t *= p.prime - ONE;
        for (unsigned e = 1; e < p.exponent; ++e) t *= p.prime;
    }
    return t;
}

std::vector<BigInteger> divisors(const BigInteger& n) {
    const Factorization f = factorize(n);
    if (BigInteger(1000000) < divisor_count(f)) throw std::invalid_argument("divisors: more than a million divisors");
    std::vector<BigInteger> out{BigInteger(1)};
    for (const auto& p : f.powers) {   // each existing divisor times p^1, ..., p^e
        const std::size_t before = out.size();
        BigInteger power(1);
        for (unsigned e = 0; e < p.exponent; ++e) {
            power *= p.prime;
            for (std::size_t i = 0; i < before; ++i) out.push_back(out[i] * power);
        }
    }
    std::sort(out.begin(), out.end());
    return out;
}

std::pair<BigInteger, BigInteger> power_part(const BigInteger& n, unsigned k) {
    if (k == 0) throw std::invalid_argument("power_part: k must be at least 1");
    const Factorization f = factorize(n);   // throws for 0
    BigInteger a(1), b(f.sign);
    for (const auto& p : f.powers) {
        for (unsigned e = 0; e < p.exponent / k; ++e) a *= p.prime;
        for (unsigned e = 0; e < p.exponent % k; ++e) b *= p.prime;
    }
    return {a, b};
}

} // namespace number_theory
} // namespace cppmath
