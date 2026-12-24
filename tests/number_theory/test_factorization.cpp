#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/number_theory/factorization.hpp"
#include "cppmath/number_theory/prime.hpp"
#include <chrono>
#include <random>
#include <stdexcept>

using namespace cppmath::number_theory;

namespace {
BigInteger B(const char* s) { return BigInteger(std::string(s)); }
} // namespace

TEST_CASE("the fundamental theorem of arithmetic: a unique factorisation into primes") {
    CHECK(factorize(BigInteger(72)).toString() == "2^3 * 3^2");
    CHECK(factorize(BigInteger(72)).toLatex() == "2^{3} \\cdot 3^{2}");
    CHECK(factorize(BigInteger(-30)).toString() == "-1 * 2 * 3 * 5");
    CHECK(factorize(BigInteger(-30)).toLatex() == "-2 \\cdot 3 \\cdot 5");
    CHECK(factorize(BigInteger(1)).toString() == "1");
    CHECK(factorize(BigInteger(-1)).toString() == "-1");
    CHECK(factorize(BigInteger(97)).toString() == "97");
    CHECK_THROWS_AS(factorize(BigInteger(0)), std::invalid_argument);

    // beyond 64 bits: 2^64 + 1 = 274177 · 67280421310721 (Landry, 1880), and a 9-digit prime times a 20-digit one.
    // Pollard's rho finds a prime factor p in about √p steps, so the smaller factor is what decides the time.
    CHECK(factorize(B("18446744073709551617")).toString() == "274177 * 67280421310721");
    const BigInteger p = B("1000000007"), q = B("10000000000000000051");
    CHECK(factorize(p * q).toString() == "1000000007 * 10000000000000000051");
    CHECK(factorize(q * q * BigInteger(12)).toString() == "2^2 * 3 * 10000000000000000051^2");   // q is found by the primality test

    std::mt19937_64 rng(31);   // the product is n, the primes are prime and ascending: the canonical form
    for (int t = 0; t < 200; ++t) {
        BigInteger n(static_cast<long long>(rng() % 1000000000000ULL) + 2);
        if (t % 3 == 0) n *= BigInteger(static_cast<long long>(rng() % 1000000000ULL) + 2);
        const Factorization f = factorize(n);
        CHECK(f.value() == n);
        for (std::size_t i = 0; i < f.powers.size(); ++i) {
            CHECK(is_probable_prime(f.powers[i].prime));
            CHECK(f.powers[i].exponent >= 1);
            if (i > 0) CHECK(f.powers[i - 1].prime < f.powers[i].prime);
        }
    }
}

TEST_CASE("64-bit factoring by Pollard's rho is fast on hard cases") {
    const auto start = std::chrono::steady_clock::now();
    // a product of two primes near 2^32: trial division would need about 2 · 10^9 divisions
    CHECK(prime_factorization(4294967291ULL * 4294967279ULL) == std::vector<unsigned long long>{4294967279ULL, 4294967291ULL});
    CHECK(prime_factorization(18446744073709551557ULL) == std::vector<unsigned long long>{18446744073709551557ULL});   // the largest 64-bit prime
    CHECK(prime_factorization(1ULL << 63) == std::vector<unsigned long long>(63, 2));
    CHECK(std::chrono::steady_clock::now() - start < std::chrono::seconds(2));
}

TEST_CASE("primality, exact and probable") {
    CHECK(is_probable_prime(BigInteger(2)));
    CHECK_FALSE(is_probable_prime(BigInteger(1)));
    CHECK_FALSE(is_probable_prime(BigInteger(-7)));
    CHECK(is_probable_prime(B("170141183460469231731687303715884105727")));   // 2^127 - 1, a Mersenne prime
    CHECK_FALSE(is_probable_prime(B("170141183460469231731687303715884105729")));
    CHECK_FALSE(is_probable_prime(B("3825123056546413051")));                 // a strong pseudoprime to bases 2..23
    CHECK_FALSE(is_probable_prime(B("318665857834031151167461")));            // one to the first 12 prime bases
}

TEST_CASE("corollaries: divisors, tau, sigma, phi, and k-th power parts") {
    const Factorization f = factorize(BigInteger(360));   // 2^3 3^2 5
    CHECK(divisor_count(f) == BigInteger(24));
    CHECK(divisor_sum(f) == BigInteger(1170));
    CHECK(totient(f) == BigInteger(96));
    CHECK(totient(factorize(BigInteger(1))) == BigInteger(1));
    const auto d = divisors(BigInteger(12));
    CHECK(d == std::vector<BigInteger>{BigInteger(1), BigInteger(2), BigInteger(3), BigInteger(4), BigInteger(6), BigInteger(12)});
    for (long long n = 1; n <= 300; ++n) {   // against brute force
        long long count = 0, sum = 0, coprime_count = 0;
        for (long long k = 1; k <= n; ++k) {
            if (n % k == 0) { ++count; sum += k; }
            if (gcd(static_cast<unsigned long long>(n), static_cast<unsigned long long>(k)) == 1) ++coprime_count;
        }
        const Factorization g = factorize(BigInteger(n));
        CHECK(divisor_count(g) == BigInteger(count));
        CHECK(divisor_sum(g) == BigInteger(sum));
        CHECK(totient(g) == BigInteger(coprime_count));
    }
    CHECK(power_part(BigInteger(72), 2) == std::make_pair(BigInteger(6), BigInteger(2)));     // √72 = 6√2
    CHECK(power_part(BigInteger(54), 3) == std::make_pair(BigInteger(3), BigInteger(2)));     // ∛54 = 3∛2
    CHECK(power_part(BigInteger(-8), 3) == std::make_pair(BigInteger(2), BigInteger(-1)));
    CHECK(power_part(BigInteger(49), 2).second == BigInteger(1));                             // a perfect square
    CHECK_THROWS_AS(power_part(BigInteger(5), 0), std::invalid_argument);
}
