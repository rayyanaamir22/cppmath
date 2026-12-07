#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/linalg/lazy.hpp"
#include <type_traits>

using namespace cppmath::linalg;

TEST_CASE("lazy expressions equal the eager ones") {
    const Vector a{1, 2, 3}, b{10, 20, 30}, c{0.5, 0.25, 0.125}, d{-1, 0, 1};
    CHECK(lazy::evaluate(lazy::ref(a) + b) == a + b);
    CHECK(lazy::evaluate(lazy::ref(a) + b + c + d) == a + b + c + d);
    CHECK(lazy::evaluate(lazy::ref(a) - b) == a - b);
    CHECK(lazy::evaluate(a - (lazy::ref(b) + c)) == a - (b + c));
    CHECK(lazy::evaluate(2.0 * lazy::ref(c) - d) == c * 2.0 - d);
    CHECK(lazy::evaluate((lazy::ref(a) + b) * 0.5) == (a + b) * 0.5);
    CHECK(lazy::evaluate(lazy::ref(a)) == a);
    CHECK(lazy::evaluate(lazy::ref(Vector())).size() == 0);
}

TEST_CASE("nothing is computed until evaluate, and the expression is a type") {
    Vector a{1, 2}, b{3, 4};
    auto e = lazy::ref(a) + b;   // fine here: a and b outlive e
    static_assert(std::is_same<decltype(e), lazy::Sum<lazy::Ref, lazy::Ref, 1>>::value, "a + b is a Sum node");
    a[0] = 100;                  // the expression sees the vectors as they are when evaluated
    CHECK(lazy::evaluate(e) == Vector{103, 6});
}

TEST_CASE("sizes are checked when the expression is built") {
    const Vector a{1, 2}, b{1, 2, 3};
    CHECK_THROWS_AS(lazy::ref(a) + b, std::invalid_argument);
    CHECK_THROWS_AS(lazy::ref(a) - lazy::ref(b), std::invalid_argument);
}
