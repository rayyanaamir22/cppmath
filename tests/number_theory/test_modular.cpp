#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <numeric>
#include <stdexcept>
#include "cppmath/number_theory/modular.hpp"
#include "cppmath/number_theory/prime.hpp"

using namespace cppmath::number_theory;

TEST_CASE("extended_gcd satisfies Bezout's identity") {
    for (unsigned long long a = 0; a < 80; ++a)
        for (unsigned long long b = 0; b < 80; ++b) {
            auto e = extended_gcd(a, b);
            CHECK(e.g == std::gcd(a, b));
            CHECK(static_cast<long long>(a) * e.x + static_cast<long long>(b) * e.y == static_cast<long long>(e.g));
        }
    // full-width inputs: checked in wrap-around arithmetic, which is exact here since the result is small
    for (auto p : {std::make_pair(18446744073709551557ULL, 18446744073709551533ULL),
                   std::make_pair(18446744073709551615ULL, 2ULL), std::make_pair(3ULL, 18446744073709551615ULL)}) {
        auto e = extended_gcd(p.first, p.second);
        CHECK(p.first * static_cast<unsigned long long>(e.x) + p.second * static_cast<unsigned long long>(e.y) == e.g);
        CHECK(e.g == std::gcd(p.first, p.second));
    }
}

TEST_CASE("mul_mod and pow_mod") {
    CHECK(mul_mod(7, 8, 10) == 6);
    CHECK(mul_mod(18446744073709551614ULL, 18446744073709551614ULL, 18446744073709551615ULL) == 1);   // (-1)^2
    CHECK(pow_mod(2, 10, 1000) == 24);
    CHECK(pow_mod(0, 0, 7) == 1);
    CHECK(pow_mod(5, 0, 1) == 0);
    for (unsigned long long p : {7ULL, 1000000007ULL, 18446744073709551557ULL})
        for (unsigned long long a : {2ULL, 3ULL, 5ULL}) CHECK(pow_mod(a, p - 1, p) == 1);               // Fermat
    CHECK_THROWS_AS(mul_mod(1, 1, 0), std::invalid_argument);
    CHECK_THROWS_AS(pow_mod(1, 1, 0), std::invalid_argument);
}

TEST_CASE("mod_inverse") {
    for (unsigned long long m = 1; m < 60; ++m)
        for (unsigned long long a = 0; a < 70; ++a) {
            if (std::gcd(a, m) == 1) {
                auto x = mod_inverse(a, m);
                CHECK(x < m);
                CHECK(mul_mod(a, x, m) == 1 % m);
            } else {
                CHECK_THROWS_AS(mod_inverse(a, m), std::invalid_argument);
            }
        }
    const unsigned long long p = 18446744073709551557ULL;
    CHECK(mul_mod(p - 2, mod_inverse(p - 2, p), p) == 1);
    CHECK_THROWS_AS(mod_inverse(3, 0), std::invalid_argument);
}

TEST_CASE("chinese_remainder: coprime, overlapping and contradictory moduli") {
    auto sunzi = chinese_remainder({{2, 3}, {3, 5}, {2, 7}});
    CHECK(sunzi.first == 23);
    CHECK(sunzi.second == 105);
    auto overlap = chinese_remainder({{3, 4}, {5, 6}});
    CHECK(overlap.first == 11);
    CHECK(overlap.second == 12);
    CHECK_THROWS_AS(chinese_remainder({{1, 4}, {2, 6}}), std::invalid_argument);   // odd and even at once

    // against brute force for all small pairs
    for (unsigned long long m = 1; m <= 12; ++m)
        for (unsigned long long n = 1; n <= 12; ++n)
            for (unsigned long long r = 0; r < m; ++r)
                for (unsigned long long s = 0; s < n; ++s) {
                    long long expected = -1;
                    for (unsigned long long x = 0; x < std::lcm(m, n); ++x)
                        if (x % m == r && x % n == s) { expected = static_cast<long long>(x); break; }
                    if (expected < 0) CHECK_THROWS_AS(chinese_remainder({{r, m}, {s, n}}), std::invalid_argument);
                    else CHECK(chinese_remainder({{r, m}, {s, n}}).first == static_cast<unsigned long long>(expected));
                }
    CHECK_THROWS_AS(chinese_remainder({}), std::invalid_argument);
    CHECK_THROWS_AS(chinese_remainder({{1, 0}}), std::invalid_argument);
    CHECK_THROWS_AS(chinese_remainder({{1, 18446744073709551557ULL}, {1, 3}}), std::out_of_range);
}

TEST_CASE("euler_phi against its definition") {
    for (unsigned long long n = 1; n <= 300; ++n) {
        unsigned long long count = 0;
        for (unsigned long long k = 1; k <= n; ++k) count += std::gcd(k, n) == 1;
        CHECK(euler_phi(n) == count);
    }
    CHECK_THROWS_AS(euler_phi(0), std::invalid_argument);
}
