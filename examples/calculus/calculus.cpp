// Calculus beyond one derivative: Newton's method on a system with a symbolic Jacobian, Taylor polynomials and how
// well they approximate, and limits, with the method that found each one.
#include "cppmath/calculus/integrate.hpp"
#include "cppmath/calculus/limit.hpp"
#include "cppmath/calculus/multivariable.hpp"
#include "cppmath/calculus/taylor.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include "cppmath/linalg/decomposition.hpp"
#include <cmath>
#include <cstdio>
#include <string>

using namespace cppmath;

int main() {
    core::parse::Parser parser;

    std::printf("== Newton's method for x^2 + y^2 = 4, x y = 1 ==\n");
    calculus::ExpressionVector F;
    F.push_back(parser.parse("x^2 + y^2 - 4"));
    F.push_back(parser.parse("x * y - 1"));
    const calculus::ExpressionMatrix J = calculus::jacobian(F, {"x", "y"});
    std::printf("Jacobian: [[%s, %s], [%s, %s]]\n", core::pretty(*J[0][0]).c_str(), core::pretty(*J[0][1]).c_str(),
                core::pretty(*J[1][0]).c_str(), core::pretty(*J[1][1]).c_str());
    double x = 2, y = 0.5;
    for (int step = 1; step <= 6; ++step) {
        core::Environment<double> at;
        at.bind("x", x);
        at.bind("y", y);
        // Solve J d = -F and step: (x, y) += d.
        const linalg::Vector d = linalg::solve(calculus::evaluate(J, at), calculus::evaluate(F, at) * -1.0);
        x += d[0];
        y += d[1];
        std::printf("  step %d: x = %.15f, y = %.15f\n", step, x, y);
    }

    std::printf("\n== Taylor polynomials about 0, and their error at x = 0.5 ==\n");
    for (const char* f : {"exp(x)", "sin(x)", "1/(1 - x)", "atan(x)"}) {
        const auto e = parser.parse(f);
        core::Environment<double> at;
        at.bind("x", 0.5);
        const double exact = core::evaluate_real(*e, at);
        std::printf("%s\n", f);
        for (unsigned n : {1u, 3u, 5u}) {
            const auto p = calculus::taylor(*e, "x", *parser.parse("0"), n);
            std::printf("  n = %u: %-44s error %.2e\n", n, core::pretty(*p).c_str(), std::abs(core::evaluate_real(*p, at) - exact));
        }
    }

    std::printf("\n== Limits ==\n");
    struct Case { const char* f; const char* point; calculus::Side side; };
    const Case cases[] = {{"sin(x)/x", "0", calculus::Side::Both},        {"(1 - cos(x))/x^2", "0", calculus::Side::Both},
                          {"x * log(x)", "0", calculus::Side::Right},    {"(1 + 1/x)^x", "inf", calculus::Side::Both},
                          {"(3*x^2 + 1)/(2*x^2 - x)", "inf", calculus::Side::Both}, {"1/x", "0", calculus::Side::Left},
                          {"sqrt(x^2 + x) - x", "inf", calculus::Side::Both}, {"1/x", "0", calculus::Side::Both}};
    for (const Case& c : cases) {
        const char* side = c.side == calculus::Side::Left ? "-" : c.side == calculus::Side::Right ? "+" : "";
        try {
            const auto r = calculus::limit(*parser.parse(c.f), "x", *parser.parse(c.point), c.side);
            std::printf("  lim x->%s%s  %-26s = %-12s (%s)\n", c.point, side, c.f, core::pretty(*r.value).c_str(), r.method.c_str());
        } catch (const std::domain_error& e) {
            std::printf("  lim x->%s%s  %-26s   %s\n", c.point, side, c.f, e.what());
        }
    }

    std::printf("\n== Definite integrals: exact where possible, always checked by quadrature ==\n");
    struct Integral { const char* f; const char* a; const char* b; };
    const Integral integrals[] = {{"x * exp(-x)", "0", "inf"},  {"1/(1 + x^2)", "-inf", "inf"}, {"log(x)", "0", "1"},
                                  {"exp(-x^2)", "-inf", "inf"}, {"1/x^2", "-1", "1"}};
    for (const Integral& i : integrals) {
        try {
            const auto r = calculus::definite_integral(*parser.parse(i.f), "x", *parser.parse(i.a), *parser.parse(i.b));
            std::printf("  int_%s^%s %-14s = %-20s (%s)\n", i.a, i.b, i.f, core::pretty(*r.value).c_str(), r.method.c_str());
        } catch (const std::domain_error& e) {
            std::printf("  int_%s^%s %-14s   %s\n", i.a, i.b, i.f, e.what());
        }
    }
    return 0;
}
