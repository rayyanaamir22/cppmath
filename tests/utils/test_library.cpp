// Built the way a user's program is: linked against libcppmath.a alone, so a source missing from the library fails here.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include "cppmath/abstract_algebra/galois/GaloisGroup.hpp"
#include "cppmath/api/api.hpp"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include "cppmath/diffeq/solve.hpp"
#include "cppmath/linalg/decomposition.hpp"
#include "cppmath/linalg/matmul.hpp"
#include "cppmath/solve/solve.hpp"
#include "cppmath/version.hpp"
#include <string>

using namespace cppmath;

TEST_CASE("the version macros agree") {
    CHECK(std::string(CPPMATH_VERSION_STRING) == std::to_string(CPPMATH_VERSION_MAJOR) + "." +
                                                     std::to_string(CPPMATH_VERSION_MINOR) + "." +
                                                     std::to_string(CPPMATH_VERSION_PATCH));
    CHECK(CPPMATH_VERSION >= 100);
}

TEST_CASE("the README's program") {
    CHECK(solve::solve("x^2 - x - 1 = 0").toString() == "x = (1 - sqrt(5)) / 2 or x = (1 + sqrt(5)) / 2");

    core::parse::Parser parser;
    auto f = parser.parse("x^2 * sin(x)");
    CHECK(core::pretty(*core::simplify(*calculus::differentiate(*f, "x"))) == "2 * x * sin(x) + x ^ 2 * cos(x)");
}

TEST_CASE("one call into the other large modules") {
    CHECK(api::run_json("solve", "x^2 - 5x + 6 = 0", "{}").find("\"ok\":true") != std::string::npos);
    CHECK_FALSE(diffeq::solve_ode("y' = -2y; y(0) = 1").toString().empty());
    const linalg::Matrix<double> a{{2, 0}, {0, 3}};
    CHECK(linalg::multiply(a, a)(1, 1) == doctest::Approx(9));   // matmul uses std::thread
    using Q = number_theory::BigRational;
    CHECK(abstract_algebra::galois_group(algebra::RationalPolynomial(std::vector<Q>{Q(-2), Q(0), Q(0), Q(1)})).name == "S3");
}
