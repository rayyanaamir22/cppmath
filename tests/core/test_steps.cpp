#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/calculus/integrate.hpp"
#include "cppmath/calculus/limit.hpp"
#include "cppmath/core/Steps.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include "cppmath/diffeq/solve.hpp"
#include "cppmath/solve/solve.hpp"
#include <functional>

using namespace cppmath;

namespace {
core::ExprPtr P(const std::string& s) { return core::parse::Parser().parse(s); }

// Every title in the tree, depth first.
std::vector<std::string> titles(const std::vector<core::Step>& steps) {
    std::vector<std::string> out;
    std::function<void(const std::vector<core::Step>&)> walk = [&](const std::vector<core::Step>& level) {
        for (const auto& s : level) {
            out.push_back(s.title);
            walk(s.substeps);
        }
    };
    walk(steps);
    return out;
}
bool has(const std::vector<std::string>& v, const std::string& prefix) {
    for (const auto& t : v)
        if (t.rfind(prefix, 0) == 0) return true;
    return false;
}

std::vector<core::Step> solve_steps(const std::string& text) {
    core::StepLog log;
    solve::SolveOptions o;
    o.steps = &log;
    solve::solve(text, o);
    return log.steps();
}
} // namespace

TEST_CASE("StepLog: nesting, results, checkpoints") {
    core::StepLog log;
    log.add("first", "a");
    log.open("group", "", "why");
    log.add("inner");
    log.set_result("b");
    log.close();
    REQUIRE(log.steps().size() == 2);
    CHECK(log.steps()[1].latex == "b");
    CHECK(log.steps()[1].detail == "why");
    CHECK(log.steps()[1].substeps.size() == 1);
    CHECK_THROWS_AS(log.close(), std::logic_error);

    const auto mark = log.checkpoint();
    log.open("abandoned");
    log.add("inside it");
    log.rollback(mark);
    CHECK(log.steps().size() == 2);
    log.add("after");   // back at the top level
    CHECK(log.steps().size() == 3);

    {
        core::StepLog::Group g(&log, "scoped");
        log.add("x");
        g.result("done");
    }
    CHECK(log.steps().back().latex == "done");
    CHECK(log.steps().back().substeps.size() == 1);
    core::StepLog::Group nothing(nullptr, "no log");   // a null log is fine
    CHECK(core::to_text(log.steps()).find("  inner") != std::string::npos);
}

TEST_CASE("step_latex drops the brackets around a negated product only") {
    CHECK(core::step_latex(*P("-(2*x)")) == "-2x");
    CHECK(core::step_latex(*P("-(x + 1)")) == "-\\left(x + 1\\right)");
}

TEST_CASE("solve records the method it used") {
    auto t = titles(solve_steps("x^2 - 5x + 6 = 0"));        // a quadratic: the formula, even though it factors
    CHECK(t == std::vector<std::string>{"Use the quadratic formula", "Compute the discriminant", "Substitute into the formula",
                                        "Simplify"});
    t = titles(solve_steps("x^3 - 6x^2 + 11x - 6 = 0"));      // higher degrees are factored
    CHECK(has(t, "Factor"));
    CHECK(has(t, "Set a factor to zero"));
    t = titles(solve_steps("x^2 + x + 1 = 0"));
    CHECK(has(t, "Use the quadratic formula"));
    CHECK(has(t, "Compute the discriminant"));
    t = titles(solve_steps("3x + 4 = 10"));
    CHECK(t == std::vector<std::string>{"Collect the terms", "Divide both sides by $3$"});
    t = titles(solve_steps("2x + y = 1; x - y = 2"));
    CHECK(has(t, "Write the system"));
    CHECK(has(t, "Eliminate $x$"));
    t = titles(solve_steps("(x + 1)/(x - 2) = 3"));
    CHECK(has(t, "Note the restriction"));
    CHECK(has(t, "Multiply both sides by the denominator"));
    t = titles(solve_steps("2^x = 8"));
    CHECK(has(t, "Power equals a constant"));
    CHECK(has(t, "Simplify"));
    t = titles(solve_steps("cos(x) = x"));
    CHECK(t == std::vector<std::string>{"Solve numerically"});
    // The identities tried and abandoned leave nothing behind: sin(x) = x is solved numerically, after they fail.
    t = titles(solve_steps("sin(x) = x/2"));
    CHECK(t.back() == "Solve numerically");
}

TEST_CASE("solve without a log is unchanged") {
    solve::SolveOptions o;
    CHECK(solve::solve("x^2 - 5x + 6 = 0", o).toString() == "x = 2 or x = 3");
}

TEST_CASE("derivatives, antiderivatives and limits record their rules") {
    core::StepLog d;
    calculus::differentiate(*P("x^3 * sin(x)"), "x", calculus::DerivativeRules::standard(), &d);
    auto t = titles(d.steps());
    CHECK(t.front() == "Product rule");
    CHECK(has(t, "Power rule"));
    CHECK(has(t, "Derivative of $\\sin$"));

    core::StepLog i;
    calculus::antiderivative(*P("2*x*cos(x^2)"), "x", &i);
    t = titles(i.steps());
    CHECK(has(t, "Substitute $t = x^{2}$"));
    CHECK(t.back() == "Simplify");

    core::StepLog l;
    calculus::limit(*P("(1 - cos(x))/x^2"), "x", *P("0"), calculus::Side::Both, &l);
    t = titles(l.steps());
    CHECK(std::count(t.begin(), t.end(), "Apply L'Hôpital's rule") == 2);
    CHECK(t.back() == "Check both sides");

    core::StepLog n;
    calculus::definite_integral(*P("x^2"), "x", *P("0"), *P("1"), &n);
    t = titles(n.steps());
    CHECK(t.front() == "Find an antiderivative");
    CHECK(has(t, "Evaluate at the bounds"));
    CHECK(t.back() == "Check numerically");
}

TEST_CASE("derivative titles are valid LaTeX, and constants have a step") {
    const std::pair<const char*, const char*> titles_for[] = {
        {"asin(x)", "$\\arcsin$"}, {"acos(x)", "$\\arccos$"}, {"atan(x)", "$\\arctan$"}, {"sqrt(x)", "$\\sqrt{u}$"},
        {"abs(x)", "$|u|$"}, {"exp(x)", "$e^{u}$"}, {"log(x)", "$\\ln$"}, {"cosh(x)", "$\\cosh$"}};
    for (const auto& c : titles_for) {
        core::StepLog d;
        calculus::differentiate(*P(c.first), "x", calculus::DerivativeRules::standard(), &d);
        CHECK(d.steps().front().title == std::string("Derivative of ") + c.second);
    }
    core::StepLog d;
    calculus::differentiate(*P("3"), "x", calculus::DerivativeRules::standard(), &d);
    CHECK(d.steps().front().title == "Constant rule");
}

TEST_CASE("solve shows the candidates it drops") {
    const auto steps = solve_steps("sqrt(x) = x - 2");
    const auto t = titles(steps);
    CHECK(has(t, "Square both sides"));
    CHECK(has(t, "Discard a value"));
}

TEST_CASE("differential equations record their method") {
    auto ode = [](const char* text) {
        core::StepLog log;
        diffeq::OdeOptions o;
        o.steps = &log;
        diffeq::solve_ode(text, o);
        return titles(log.steps());
    };
    auto t = ode("y' + 2*y = x; y(0) = 1");
    CHECK(t.front() == "Write it in the standard form");
    CHECK(has(t, "Find the integrating factor"));
    CHECK(has(t, "Find the constants from the conditions"));
    CHECK(has(t, "Check by substitution"));
    CHECK(t.back() == "The solution is unique");   // Picard–Lindelöf, for an initial value problem
    t = ode("y' = sqrt(abs(y)); y(0) = 0");
    CHECK(t.back() == "A solution exists, perhaps not the only one");
    t = ode("y' = y^2");
    CHECK(t.front() == "Separate the variables");
    t = ode("2*x*y + (x^2 + 3*y^2)*y' = 0");
    CHECK(t.front() == "Check that the equation is exact");
    t = ode("y'' - 3*y' + 2*y = exp(x)");
    CHECK(t.front() == "Write the characteristic equation");
    CHECK(has(t, "Find a particular solution"));
    t = ode("y'' = -sin(y); y(0) = 1; y'(0) = 0");
    CHECK(t == std::vector<std::string>{"Integrate numerically"});   // nothing left from the methods that didn't apply
}

TEST_CASE("the fundamental theorems and the quadratic formula are named in the steps") {
    auto diff_titles = [](const char* f) {
        core::StepLog log;
        calculus::differentiate(*P(f), "x", calculus::DerivativeRules::standard(), &log);
        return titles(log.steps());
    };
    CHECK(diff_titles("integral(t, 1, x, 1/t)").front() == "Fundamental theorem of calculus");
    auto t = diff_titles("integral(t, 0, x^2, sin(t))");
    CHECK(t.front() == "Fundamental theorem of calculus, with the chain rule");
    CHECK(has(t, "Power rule"));   // g'(x), nested
    CHECK(diff_titles("integral(t, x, x^2, exp(t))").front() == "Fundamental theorem of calculus at both bounds");
    CHECK(diff_titles("integral(t, 0, 1, x * t)").front() == "Leibniz's integral rule");

    core::StepLog n;   // symbolic bounds: the evaluation theorem, by substitution
    calculus::definite_integral(*P("sin(t)"), "t", *P("0"), *P("x"), &n);
    t = titles(n.steps());
    CHECK(t.front() == "Find an antiderivative");
    CHECK(has(t, "Evaluate at the bounds"));
    CHECK(n.steps()[1].detail.find("fundamental theorem of calculus") != std::string::npos);

    t = titles(solve_steps("exp(2*x) - 3*exp(x) + 2 = 0"));
    CHECK(t.front() == "Substitute $t = e^{x}$");
    CHECK(has(t, "Use the quadratic formula"));
    CHECK(std::count(t.begin(), t.end(), "Substitute back") == 2);
    t = titles(solve_steps("a*x^2 + b*x + c = 0"));
    CHECK(t[0] == "Use the quadratic formula");
    CHECK(t[1] == "Compute the discriminant");
    CHECK(std::count(t.begin(), t.end(), "Case") >= 4);

    const auto steps = solve_steps("x^5 - x - 1 = 0");   // 1 real root: the other 4 are counted by the FTA
    REQUIRE(!steps.empty());
    CHECK(steps.back().title == "Count the roots");
    CHECK(steps.back().detail.find("fundamental theorem of algebra") != std::string::npos);
    CHECK(steps.back().detail.find("1 real root and 4 non-real roots") != std::string::npos);
}

TEST_CASE("linear systems count their free unknowns by rank-nullity") {
    auto t = titles(solve_steps("x + y + z = 1; x - y = 0"));
    CHECK(has(t, "Count the free unknowns"));
    t = titles(solve_steps("x + y = 1; x + y = 2"));
    CHECK(has(t, "No solution"));
    t = titles(solve_steps("2x + y = 1; x - y = 2"));            // full rank: nothing free
    CHECK_FALSE(has(t, "Count the free unknowns"));
}
