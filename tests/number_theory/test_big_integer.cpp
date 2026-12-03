#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <limits>
#include <random>
#include <stdexcept>
#include "cppmath/number_theory/big_integer.hpp"
#include "cppmath/number_theory/big_rational.hpp"

using namespace cppmath::number_theory;
using B = BigInteger;

namespace {
std::string to_string(__int128 v) {
    if (v == 0) return "0";
    const bool negative = v < 0;
    unsigned __int128 m = negative ? -static_cast<unsigned __int128>(v) : static_cast<unsigned __int128>(v);
    std::string s;
    for (; m > 0; m /= 10) s.insert(s.begin(), static_cast<char>('0' + m % 10));
    return negative ? "-" + s : s;
}
B random_big(std::mt19937_64& rng, std::size_t max_digits) {
    std::string s = rng() % 2 ? "-" : "";
    const std::size_t n = 1 + rng() % max_digits;
    for (std::size_t i = 0; i < n; ++i) s += static_cast<char>('0' + rng() % 10);
    return B(s);
}
}

TEST_CASE("agrees with __int128 on 64-bit operands") {
    std::mt19937_64 rng(1);
    for (int t = 0; t < 20000; ++t) {
        // a mix of sizes, signs and the extremes
        auto pick = [&]() -> long long {
            switch (rng() % 5) {
                case 0: return std::numeric_limits<long long>::min();
                case 1: return std::numeric_limits<long long>::max();
                case 2: return static_cast<long long>(rng() % 100) - 50;
                case 3: return static_cast<long long>(rng() >> (rng() % 64));
                default: return static_cast<long long>(rng());
            }
        };
        const long long a = pick(), b = pick();
        const __int128 x = a, y = b;
        CHECK((B(a) + B(b)).toString() == to_string(x + y));
        CHECK((B(a) - B(b)).toString() == to_string(x - y));
        CHECK((B(a) * B(b)).toString() == to_string(x * y));
        if (b != 0) {
            CHECK((B(a) / B(b)).toString() == to_string(x / y));
            CHECK((B(a) % B(b)).toString() == to_string(x % y));
        }
        CHECK((B(a) < B(b)) == (a < b));
        CHECK(B(a).to_long_long() == a);
        CHECK(B(B(a).toString()) == B(a));
    }
}

TEST_CASE("large numbers") {
    CHECK(B(2).pow(100).toString() == "1267650600228229401496703205376");
    B factorial(1);
    for (int k = 2; k <= 30; ++k) factorial *= B(k);
    CHECK(factorial.toString() == "265252859812191058636308480000000");
    CHECK(B("-000123").toString() == "-123");
    CHECK(B("-0").toString() == "0");
    CHECK(B("-0").sign() == 0);
    CHECK(B(2).pow(64).bit_length() == 65);
    CHECK(B(0).pow(0) == B(1));
    CHECK(gcd(factorial, B(2).pow(100)) == B(2).pow(26));
    CHECK(gcd(B(0), B(0)) == B(0));

    std::mt19937_64 rng(2);
    for (int t = 0; t < 3000; ++t) {
        const B a = random_big(rng, 120), b = random_big(rng, 60), c = random_big(rng, 40);
        CHECK(a * (b + c) == a * b + a * c);
        CHECK((a + b) - b == a);
        if (b.is_zero()) continue;
        const auto qr = a.divmod(b);
        CHECK(qr.first * b + qr.second == a);
        CHECK(qr.second.abs() < b.abs());
        CHECK((qr.second.is_zero() || qr.second.sign() == a.sign()));
        CHECK((a * b) / b == a);
        CHECK((a * b) % b == B(0));
        CHECK(B(a.toString()) == a);
    }
    // divisors whose top limb makes the quotient estimate too large, the case of Knuth's add-back step
    for (int t = 0; t < 3000; ++t) {
        const B d = B(2).pow(64 + rng() % 64) - B(static_cast<long long>(rng() % 3));
        const B a = d * random_big(rng, 40) + B(static_cast<long long>(rng() % 1000));
        const auto qr = a.divmod(d);
        CHECK(qr.first * d + qr.second == a);
        CHECK(qr.second.abs() < d.abs());
    }
}

TEST_CASE("errors and conversions") {
    CHECK_THROWS_AS(B(1) / B(0), std::invalid_argument);
    CHECK_THROWS_AS(B(1) % B(0), std::invalid_argument);
    CHECK_THROWS_AS(B("12a"), std::invalid_argument);
    CHECK_THROWS_AS(B(""), std::invalid_argument);
    CHECK_THROWS_AS(B("-"), std::invalid_argument);
    CHECK_THROWS_AS(B(2).pow(64).to_long_long(), std::out_of_range);
    CHECK(B(2).pow(70).to_double() == doctest::Approx(1180591620717411303424.0));
}

TEST_CASE("BigRational") {
    using Q = BigRational;
    CHECK(Q(B(6), B(-4)).toString() == "-3/2");
    CHECK((Q(B(1), B(3)) + Q(B(1), B(6))) == Q(B(1), B(2)));
    CHECK((Q(B(2), B(3)) / Q(B(4), B(9))).toString() == "3/2");
    CHECK(Q(B(4), B(2)).is_integer());
    CHECK(Q(B(-1), B(3)) < Q(B(1), B(4)));
    CHECK_THROWS_AS(Q(B(1), B(0)), std::invalid_argument);
    CHECK_THROWS_AS(Q(1) / Q(0), std::invalid_argument);
    std::mt19937_64 rng(3);
    for (int t = 0; t < 500; ++t) {
        auto r = [&] { B d = random_big(rng, 20); return Q(random_big(rng, 25), d.is_zero() ? B(1) : d); };
        const Q a = r(), b = r(), c = r();
        CHECK((a + b) * c == a * c + b * c);
        CHECK(a - a == Q(0));
        if (b.sign() != 0) CHECK(a / b * b == a);
    }
}
