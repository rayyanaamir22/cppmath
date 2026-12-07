#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/calculus/multivariable.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include <cmath>

using namespace cppmath;
using calculus::ExpressionMatrix;
using calculus::ExpressionVector;

namespace {
core::ExprPtr P(const std::string& s) { return core::parse::Parser().parse(s); }

core::Environment<double> point(double x, double y, double z = 0) {
    core::Environment<double> env;
    env.bind("x", x);
    env.bind("y", y);
    env.bind("z", z);
    return env;
}

// ∂f/∂var at a point by a central difference.
double numeric_partial(const core::Expression& f, const std::string& var, core::Environment<double> at) {
    const double h = 1e-6, v = at.lookup(var);
    at.bind(var, v + h);
    const double up = core::evaluate_real(f, at);
    at.bind(var, v - h);
    return (up - core::evaluate_real(f, at)) / (2 * h);
}

ExpressionVector vec(std::initializer_list<const char*> texts) {
    ExpressionVector out;
    for (const char* t : texts) out.push_back(P(t));
    return out;
}
} // namespace

TEST_CASE("gradient: exact forms and finite differences") {
    const auto f = P("x^2 * y + sin(x * y)");
    const ExpressionVector g = calculus::gradient(*f, {"x", "y"});
    REQUIRE(g.size() == 2);
    CHECK(g[1]->toString() == "((x ^ 2) + (cos((x * y)) * x))");
    for (auto at : {point(0.3, 1.2), point(-1, 2), point(2.5, -0.4)}) {
        CHECK(core::evaluate_real(*g[0], at) == doctest::Approx(numeric_partial(*f, "x", at)).epsilon(1e-7));
        CHECK(core::evaluate_real(*g[1], at) == doctest::Approx(numeric_partial(*f, "y", at)).epsilon(1e-7));
    }
    CHECK(calculus::gradient(*P("x + y"), {}).empty());
    CHECK(calculus::gradient(*P("x"), {"z"})[0]->toString() == "0");
}

TEST_CASE("jacobian: one row per function, evaluated to a matrix") {
    const ExpressionVector F = vec({"x^2 + y^2 - 4", "x * y - 1", "exp(x) * z"});
    const ExpressionMatrix J = calculus::jacobian(F, {"x", "y", "z"});
    REQUIRE(J.size() == 3);
    REQUIRE(J[0].size() == 3);
    const auto at = point(1, 2, 3);
    const linalg::Matrix<double> m = calculus::evaluate(J, at);
    const linalg::Matrix<double> expected{{2, 4, 0}, {2, 1, 0}, {3 * std::exp(1.0), 0, std::exp(1.0)}};
    CHECK(linalg::approx_equal(m, expected, 1e-14));
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            CHECK(m(i, j) == doctest::Approx(numeric_partial(*F[i], std::string(1, "xyz"[j]), at)).epsilon(1e-6));
    CHECK(calculus::evaluate(F, at)[1] == doctest::Approx(1));
    CHECK_THROWS_AS(calculus::jacobian(ExpressionVector(1), {"x"}), std::invalid_argument);   // a null function
}

TEST_CASE("hessian: symmetric second partials") {
    const auto f = P("x^3 * y + exp(x * y) + y^2");
    const ExpressionMatrix H = calculus::hessian(*f, {"x", "y"});
    const auto at = point(0.4, -0.7);
    const linalg::Matrix<double> h = calculus::evaluate(H, at);
    CHECK(h(0, 1) == h(1, 0));
    // Each row of H is the gradient of the corresponding first partial.
    const ExpressionVector g = calculus::gradient(*f, {"x", "y"});
    for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < 2; ++j)
            CHECK(h(i, j) == doctest::Approx(numeric_partial(*g[i], j ? "y" : "x", at)).epsilon(1e-6));
    // A quadratic form x^T A x / 2 has Hessian A.
    const ExpressionMatrix q = calculus::hessian(*P("3*x^2 + 2*x*y + 5*y^2"), {"x", "y"});
    CHECK(linalg::approx_equal(calculus::evaluate(q, point(9, 9)), linalg::Matrix<double>{{6, 2}, {2, 10}}));
}

TEST_CASE("divergence, Laplacian and curl, and the identities between them") {
    CHECK(calculus::laplacian(*P("x^2 - y^2"), {"x", "y"})->toString() == "0");                  // harmonic
    CHECK(calculus::divergence(vec({"x", "y", "z"}), {"x", "y", "z"})->toString() == "3");
    // 1/r is harmonic away from the origin in three dimensions.
    const auto inverse_r = P("1 / sqrt(x^2 + y^2 + z^2)");
    CHECK(std::abs(core::evaluate_real(*calculus::laplacian(*inverse_r, {"x", "y", "z"}), point(0.3, -1.1, 0.8))) < 1e-12);
    // curl of a gradient is 0, and divergence of a curl is 0.
    const auto phi = P("x * y * z + sin(x) * y^2");
    const ExpressionVector c = calculus::curl(calculus::gradient(*phi, {"x", "y", "z"}), {"x", "y", "z"});
    for (const auto& e : c) CHECK(std::abs(core::evaluate_real(*e, point(0.5, 1.5, -2))) < 1e-12);
    const ExpressionVector field = vec({"y * z^2", "x^3 - z", "sin(x * y)"});
    const auto div_curl = calculus::divergence(calculus::curl(field, {"x", "y", "z"}), {"x", "y", "z"});
    CHECK(std::abs(core::evaluate_real(*div_curl, point(0.2, 0.9, 1.4))) < 1e-12);
    // The rotation field (-y, x, 0) has curl (0, 0, 2).
    const ExpressionVector rot = calculus::curl(vec({"-y", "x", "0"}), {"x", "y", "z"});
    CHECK(rot[2]->toString() == "2");
    CHECK_THROWS_AS(calculus::divergence(vec({"x"}), {"x", "y"}), std::invalid_argument);
    CHECK_THROWS_AS(calculus::curl(vec({"x", "y"}), {"x", "y"}), std::invalid_argument);
}
