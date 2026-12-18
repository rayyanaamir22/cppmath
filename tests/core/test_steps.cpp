#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/calculus/integrate.hpp"
#include "cppmath/calculus/limit.hpp"
#include "cppmath/core/Steps.hpp"
#include "cppmath/core/parse/Parser.hpp"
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
    auto t = titles(solve_steps("x^2 - 5x + 6 = 0"));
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
