#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <algorithm>
#include <numeric>
#include <stdexcept>
#include "cppmath/number_theory/prime.hpp"
#include <vector>
#include <algorithm>

TEST_CASE("Prime testing - is_prime()") {
    // Test small numbers
    CHECK(cppmath::number_theory::is_prime(2) == true);
    CHECK(cppmath::number_theory::is_prime(3) == true);
    CHECK(cppmath::number_theory::is_prime(4) == false);
    CHECK(cppmath::number_theory::is_prime(5) == true);
    CHECK(cppmath::number_theory::is_prime(6) == false);
    CHECK(cppmath::number_theory::is_prime(7) == true);
    CHECK(cppmath::number_theory::is_prime(8) == false);
    CHECK(cppmath::number_theory::is_prime(9) == false);
    CHECK(cppmath::number_theory::is_prime(10) == false);
    CHECK(cppmath::number_theory::is_prime(11) == true);
    CHECK(cppmath::number_theory::is_prime(12) == false);
    CHECK(cppmath::number_theory::is_prime(13) == true);
    CHECK(cppmath::number_theory::is_prime(14) == false);
    CHECK(cppmath::number_theory::is_prime(15) == false);
    CHECK(cppmath::number_theory::is_prime(16) == false);
    CHECK(cppmath::number_theory::is_prime(17) == true);
    CHECK(cppmath::number_theory::is_prime(18) == false);
    CHECK(cppmath::number_theory::is_prime(19) == true);
    CHECK(cppmath::number_theory::is_prime(20) == false);
    
    // Test larger numbers
    CHECK(cppmath::number_theory::is_prime(23) == true);
    CHECK(cppmath::number_theory::is_prime(29) == true);
    CHECK(cppmath::number_theory::is_prime(31) == true);
    CHECK(cppmath::number_theory::is_prime(37) == true);
    CHECK(cppmath::number_theory::is_prime(41) == true);
    CHECK(cppmath::number_theory::is_prime(43) == true);
    CHECK(cppmath::number_theory::is_prime(47) == true);
    CHECK(cppmath::number_theory::is_prime(53) == true);
    CHECK(cppmath::number_theory::is_prime(59) == true);
    CHECK(cppmath::number_theory::is_prime(61) == true);
    CHECK(cppmath::number_theory::is_prime(67) == true);
    CHECK(cppmath::number_theory::is_prime(71) == true);
    CHECK(cppmath::number_theory::is_prime(73) == true);
    CHECK(cppmath::number_theory::is_prime(79) == true);
    CHECK(cppmath::number_theory::is_prime(83) == true);
    CHECK(cppmath::number_theory::is_prime(89) == true);
    CHECK(cppmath::number_theory::is_prime(97) == true);
    
    // Test non-prime numbers
    CHECK(cppmath::number_theory::is_prime(25) == false);
    CHECK(cppmath::number_theory::is_prime(27) == false);
    CHECK(cppmath::number_theory::is_prime(33) == false);
    CHECK(cppmath::number_theory::is_prime(35) == false);
    CHECK(cppmath::number_theory::is_prime(39) == false);
    CHECK(cppmath::number_theory::is_prime(45) == false);
    CHECK(cppmath::number_theory::is_prime(49) == false);
    CHECK(cppmath::number_theory::is_prime(51) == false);
    CHECK(cppmath::number_theory::is_prime(55) == false);
    CHECK(cppmath::number_theory::is_prime(57) == false);
    CHECK(cppmath::number_theory::is_prime(63) == false);
    CHECK(cppmath::number_theory::is_prime(65) == false);
    CHECK(cppmath::number_theory::is_prime(69) == false);
    CHECK(cppmath::number_theory::is_prime(75) == false);
    CHECK(cppmath::number_theory::is_prime(77) == false);
    CHECK(cppmath::number_theory::is_prime(81) == false);
    CHECK(cppmath::number_theory::is_prime(85) == false);
    CHECK(cppmath::number_theory::is_prime(87) == false);
    CHECK(cppmath::number_theory::is_prime(91) == false);
    CHECK(cppmath::number_theory::is_prime(93) == false);
    CHECK(cppmath::number_theory::is_prime(95) == false);
    CHECK(cppmath::number_theory::is_prime(99) == false);
    
    // Test edge cases
    CHECK(cppmath::number_theory::is_prime(1) == false);
    CHECK(cppmath::number_theory::is_prime(0) == false);
}

TEST_CASE("Prime generation - generate_primes()") {
    // Test small limits
    auto primes0 = cppmath::number_theory::generate_primes(0);
    CHECK(primes0.size() == 0);
    
    auto primes1 = cppmath::number_theory::generate_primes(1);
    CHECK(primes1.size() == 0);
    
    auto primes2 = cppmath::number_theory::generate_primes(2);
    CHECK(primes2.size() == 1);
    CHECK(primes2[0] == 2);
    
    auto primes3 = cppmath::number_theory::generate_primes(3);
    CHECK(primes3.size() == 2);
    CHECK(primes3[0] == 2);
    CHECK(primes3[1] == 3);
    
    // Test larger limits
    auto primes10 = cppmath::number_theory::generate_primes(10);
    CHECK(primes10.size() == 4);
    CHECK(primes10[0] == 2);
    CHECK(primes10[1] == 3);
    CHECK(primes10[2] == 5);
    CHECK(primes10[3] == 7);
    
    auto primes20 = cppmath::number_theory::generate_primes(20);
    CHECK(primes20.size() == 8);
    std::vector<unsigned long long> expected20 = {2, 3, 5, 7, 11, 13, 17, 19};
    CHECK(primes20 == expected20);
    
    auto primes30 = cppmath::number_theory::generate_primes(30);
    CHECK(primes30.size() == 10);
    std::vector<unsigned long long> expected30 = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29};
    CHECK(primes30 == expected30);
}

TEST_CASE("Prime generation - error handling") {
    // Test invalid input (should not throw, just return empty)
    auto primes0 = cppmath::number_theory::generate_primes(0);
    CHECK(primes0.empty());
}

TEST_CASE("is_prime: strong pseudoprimes, squares and the 64-bit boundary") {
    using cppmath::number_theory::is_prime;
    for (unsigned long long n : {2047ULL, 3215031751ULL, 341550071728321ULL, 3825123056546413051ULL, 561ULL, 41041ULL})
        CHECK_FALSE(is_prime(n));                                  // fool weaker tests
    CHECK_FALSE(is_prime(4294967291ULL * 4294967291ULL));          // square of a large prime
    CHECK(is_prime(4294967291ULL));
    CHECK(is_prime(18446744073709551557ULL));                      // largest 64-bit prime
    CHECK_FALSE(is_prime(18446744073709551615ULL));
}

TEST_CASE("the sieve and Miller-Rabin agree") {
    auto primes = cppmath::number_theory::generate_primes(20000);
    CHECK(primes.size() == 2262);                                  // pi(20000)
    std::vector<unsigned long long> tested;
    for (unsigned long long n = 0; n <= 20000; ++n)
        if (cppmath::number_theory::is_prime(n)) tested.push_back(n);
    CHECK(primes == tested);
    CHECK(cppmath::number_theory::generate_primes(25).back() == 23);   // limits around a square of a prime
    CHECK(cppmath::number_theory::generate_primes(24).size() == 9);
}

TEST_CASE("Next prime - next_prime()") {
    using cppmath::number_theory::next_prime;
    CHECK(next_prime(0) == 2);
    CHECK(next_prime(1) == 2);
    CHECK(next_prime(2) == 3);
    CHECK(next_prime(10) == 11);
    CHECK(next_prime(17) == 19);                                   // strictly greater
    CHECK(next_prime(113) == 127);
    CHECK(next_prime(18446744073709551556ULL) == 18446744073709551557ULL);
    CHECK_THROWS_AS(next_prime(18446744073709551557ULL), std::out_of_range);
    CHECK_THROWS_AS(next_prime(18446744073709551615ULL), std::out_of_range);
}

TEST_CASE("GCD - gcd()") {
    using cppmath::number_theory::gcd;
    CHECK(gcd(48, 18) == 6);
    CHECK(gcd(54, 24) == 6);
    CHECK(gcd(7, 13) == 1);
    CHECK(gcd(0, 5) == 5);
    CHECK(gcd(5, 0) == 5);
    CHECK(gcd(0, 0) == 0);
    for (unsigned long long a = 0; a < 60; ++a)
        for (unsigned long long b = 0; b < 60; ++b) CHECK(gcd(a, b) == std::gcd(a, b));
}

TEST_CASE("LCM - lcm()") {
    using cppmath::number_theory::lcm;
    CHECK(lcm(12, 18) == 36);
    CHECK(lcm(8, 12) == 24);
    CHECK(lcm(0, 5) == 0);
    CHECK(lcm(1ULL << 63, 1ULL << 62) == 1ULL << 63);              // fits, though the plain product doesn't
    CHECK_THROWS_AS(lcm(1ULL << 63, 3), std::out_of_range);
}

TEST_CASE("GCD and LCM for multiple numbers - gcd_lcm()") {
    using cppmath::number_theory::gcd_lcm;
    auto r = gcd_lcm({12, 18, 24});
    CHECK(r.first == 6);
    CHECK(r.second == 72);
    CHECK(gcd_lcm({7}).second == 7);
    CHECK_THROWS_AS(gcd_lcm({}), std::invalid_argument);
}

TEST_CASE("Prime factorization - prime_factorization()") {
    // Test small numbers
    auto factors2 = cppmath::number_theory::prime_factorization(2);
    CHECK(factors2.size() == 1);
    CHECK(factors2[0] == 2);
    
    auto factors3 = cppmath::number_theory::prime_factorization(3);
    CHECK(factors3.size() == 1);
    CHECK(factors3[0] == 3);
    
    auto factors4 = cppmath::number_theory::prime_factorization(4);
    CHECK(factors4.size() == 2);
    CHECK(factors4[0] == 2);
    CHECK(factors4[1] == 2);
    
    auto factors6 = cppmath::number_theory::prime_factorization(6);
    CHECK(factors6.size() == 2);
    CHECK(factors6[0] == 2);
    CHECK(factors6[1] == 3);
    
    auto factors8 = cppmath::number_theory::prime_factorization(8);
    CHECK(factors8.size() == 3);
    CHECK(factors8[0] == 2);
    CHECK(factors8[1] == 2);
    CHECK(factors8[2] == 2);
    
    auto factors9 = cppmath::number_theory::prime_factorization(9);
    CHECK(factors9.size() == 2);
    CHECK(factors9[0] == 3);
    CHECK(factors9[1] == 3);
    
    auto factors10 = cppmath::number_theory::prime_factorization(10);
    CHECK(factors10.size() == 2);
    CHECK(factors10[0] == 2);
    CHECK(factors10[1] == 5);
    
    // Test larger numbers
    auto factors12 = cppmath::number_theory::prime_factorization(12);
    CHECK(factors12.size() == 3);
    CHECK(factors12[0] == 2);
    CHECK(factors12[1] == 2);
    CHECK(factors12[2] == 3);
    
    auto factors15 = cppmath::number_theory::prime_factorization(15);
    CHECK(factors15.size() == 2);
    CHECK(factors15[0] == 3);
    CHECK(factors15[1] == 5);
    
    auto factors16 = cppmath::number_theory::prime_factorization(16);
    CHECK(factors16.size() == 4);
    for (size_t i = 0; i < 4; ++i) {
        CHECK(factors16[i] == 2);
    }
    
    auto factors18 = cppmath::number_theory::prime_factorization(18);
    CHECK(factors18.size() == 3);
    CHECK(factors18[0] == 2);
    CHECK(factors18[1] == 3);
    CHECK(factors18[2] == 3);
    
    auto factors20 = cppmath::number_theory::prime_factorization(20);
    CHECK(factors20.size() == 3);
    CHECK(factors20[0] == 2);
    CHECK(factors20[1] == 2);
    CHECK(factors20[2] == 5);
    
    // Test prime numbers
    auto factors17 = cppmath::number_theory::prime_factorization(17);
    CHECK(factors17.size() == 1);
    CHECK(factors17[0] == 17);
    
    auto factors19 = cppmath::number_theory::prime_factorization(19);
    CHECK(factors19.size() == 1);
    CHECK(factors19[0] == 19);
    
    auto factors23 = cppmath::number_theory::prime_factorization(23);
    CHECK(factors23.size() == 1);
    CHECK(factors23[0] == 23);
    
    // Test larger composite numbers
    auto factors84 = cppmath::number_theory::prime_factorization(84);
    CHECK(factors84.size() == 4);
    std::sort(factors84.begin(), factors84.end());
    CHECK(factors84[0] == 2);
    CHECK(factors84[1] == 2);
    CHECK(factors84[2] == 3);
    CHECK(factors84[3] == 7);
    
    auto factors100 = cppmath::number_theory::prime_factorization(100);
    CHECK(factors100.size() == 4);
    std::sort(factors100.begin(), factors100.end());
    CHECK(factors100[0] == 2);
    CHECK(factors100[1] == 2);
    CHECK(factors100[2] == 5);
    CHECK(factors100[3] == 5);
}

TEST_CASE("Prime factorization - error handling") {
    // Test invalid input
    CHECK_THROWS_AS(cppmath::number_theory::prime_factorization(0), std::invalid_argument);
} 