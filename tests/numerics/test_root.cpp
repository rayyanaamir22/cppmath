#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/numerics/root.hpp"
#include <stdexcept>
#include <cmath>

TEST_CASE("Newton's sqrt method") {
    // Test basic cases
    CHECK(std::abs(cppmath::numerics::newton_sqrt(4.0) - 2.0) < 1e-10);
    CHECK(std::abs(cppmath::numerics::newton_sqrt(9.0) - 3.0) < 1e-10);
    CHECK(std::abs(cppmath::numerics::newton_sqrt(16.0) - 4.0) < 1e-10);
    
    // Test edge cases
    CHECK(cppmath::numerics::newton_sqrt(0.0) == 0.0);
    CHECK(std::abs(cppmath::numerics::newton_sqrt(1.0) - 1.0) < 1e-10);
    
    // Test irrational numbers
    CHECK(std::abs(cppmath::numerics::newton_sqrt(2.0) - std::sqrt(2.0)) < 1e-10);
    CHECK(std::abs(cppmath::numerics::newton_sqrt(3.0) - std::sqrt(3.0)) < 1e-10);
    
    // Test negative number (should throw)
    CHECK_THROWS_AS(cppmath::numerics::newton_sqrt(-1.0), std::invalid_argument);
}

TEST_CASE("Newton's cbrt method") {
    // Test basic cases
    CHECK(std::abs(cppmath::numerics::newton_cbrt(8.0) - 2.0) < 1e-10);
    CHECK(std::abs(cppmath::numerics::newton_cbrt(27.0) - 3.0) < 1e-10);
    CHECK(std::abs(cppmath::numerics::newton_cbrt(64.0) - 4.0) < 1e-10);
    
    // Test edge cases
    CHECK(cppmath::numerics::newton_cbrt(0.0) == 0.0);
    CHECK(std::abs(cppmath::numerics::newton_cbrt(1.0) - 1.0) < 1e-10);
    
    // Test irrational numbers
    CHECK(std::abs(cppmath::numerics::newton_cbrt(2.0) - std::cbrt(2.0)) < 1e-10);
    CHECK(std::abs(cppmath::numerics::newton_cbrt(3.0) - std::cbrt(3.0)) < 1e-10);
    
    // Test negative numbers (should work for cube root)
    CHECK(std::abs(cppmath::numerics::newton_cbrt(-8.0) - (-2.0)) < 1e-10);
} 
TEST_CASE("bisection, Brent and Newton on known roots") {
    using cppmath::numerics::bisect;
    using cppmath::numerics::brent;
    using cppmath::numerics::newton;
    const auto f = [](double x) { return x * x * x - 2 * x - 5; };   // Newton's own example; root near 2.0945514815
    const auto df = [](double x) { return 3 * x * x - 2; };
    const double root = 2.0945514815423265;
    CHECK(bisect(f, 2, 3) == doctest::Approx(root).epsilon(1e-12));
    CHECK(brent(f, 2, 3) == doctest::Approx(root).epsilon(1e-12));
    CHECK(newton(f, df, 2) == doctest::Approx(root).epsilon(1e-12));
    CHECK(brent([](double x) { return std::cos(x) - x; }, 0, 1) == doctest::Approx(0.7390851332151607));
    CHECK(brent([](double x) { return x; }, -1, 1) == doctest::Approx(0).scale(1));
    CHECK(bisect([](double x) { return x - 3; }, 3, 5) == 3);                 // a root at an end
    // a triple root: no sign trouble for the bracketing methods; Newton converges, only slowly
    const auto cube = [](double x) { return (x - 1) * (x - 1) * (x - 1); };
    CHECK(brent(cube, 0, 3) == doctest::Approx(1).epsilon(1e-4));
    CHECK(newton(cube, [](double x) { return 3 * (x - 1) * (x - 1); }, 2, 1e-12, 200) == doctest::Approx(1).epsilon(1e-4));
    CHECK_THROWS_AS(bisect(f, 3, 4), std::invalid_argument);                  // no sign change
    CHECK_THROWS_AS(brent(f, 3, 4), std::invalid_argument);
    CHECK_THROWS_AS(newton([](double x) { return x * x + 1; }, [](double x) { return 2 * x; }, 0), std::invalid_argument);
    CHECK_THROWS_AS(newton([](double x) { return x * x + 1; }, [](double x) { return 2 * x; }, 1, 1e-12, 50), std::invalid_argument);
}

TEST_CASE("sign changes") {
    using cppmath::numerics::sign_changes;
    const auto changes = sign_changes([](double x) { return std::sin(x); }, -0.5, 10, 1000);
    REQUIRE(changes.size() == 4);   // 0, π, 2π, 3π
    for (const auto& c : changes) CHECK(c.first <= c.second);
    CHECK(sign_changes([](double x) { return std::log(x); }, -1, 2, 100).size() == 1);   // undefined points skipped
    CHECK_THROWS_AS(sign_changes([](double x) { return x; }, 1, 0), std::invalid_argument);
}
