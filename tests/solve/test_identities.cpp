#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <cmath>
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Match.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/core/ValueInterpretation.hpp"
#include "cppmath/core/Variable.hpp"
#include "cppmath/core/parse/LatexParser.hpp"
#include "cppmath/solve/identities.hpp"
#include "cppmath/solve/solve.hpp"

using namespace cppmath;
using solve::Axis;
using solve::Kind;
using solve::Outcome;
namespace b = core::build;

namespace {

std::string S(const std::string& text, std::vector<std::string> assume = {}) {
    solve::SolveOptions o;
    o.assumptions = std::move(assume);
    return solve::solve(text, o).toString();
}

// lhs - rhs of an equation at x (and k), or nothing where it is undefined.
std::optional<double> residual(const solve::Equation& eq, double x, double k = 0) {
    core::Environment<double> env;
    env.bind("x", x);
    env.bind("k", k);
    try {
        const double l = core::evaluate_real(*eq.lhs, env), r = core::evaluate_real(*eq.rhs, env);
        if (!std::isfinite(l) || !std::isfinite(r)) return std::nullopt;
        return l - r;
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

bool holds_at(const solve::Equation& eq, double x) {
    const auto r = residual(eq, x);
    return r && std::fabs(*r) <= 1e-9 * (1 + std::fabs(x));
}

// Points of x to sample, avoiding the integers and simple fractions where the identities' special cases sit.
std::vector<double> grid() {
    std::vector<double> out;
    for (double x = -9.87; x < 10; x += 0.731) out.push_back(x);
    return out;
}

// Checks an answer against the equation it answers: every listed solution (each member of a family, k in -3..3)
// satisfies it; "no solution" and "every x" hold at sampled points; a condition agrees with the equation there.
void check_answer(const solve::Equation& eq, const solve::SolutionSet& s) {
    INFO(eq.toString() << "  ->  " << s.toString());
    switch (s.kind) {
        case Kind::Finite:
            for (const auto& p : s.points) {
                const auto& v = p.values.at("x");
                for (int k = -3; k <= 3; ++k) {
                    core::Environment<double> env;
                    for (const auto& name : s.integers) env.bind(name, k);
                    const double x = v.is_exact() ? core::evaluate_real(*v.exact, env) : v.numeric;
                    const auto r = residual(eq, x);
                    REQUIRE(r);
                    CHECK(std::fabs(*r) <= 1e-8 * (1 + std::fabs(x)));
                }
            }
            break;
        case Kind::None:
            for (double x : grid()) {   // exactly nonzero: 0.1^x is tiny but positive for large x
                const auto r = residual(eq, x);
                if (r) CHECK(*r != 0);
            }
            break;
        case Kind::All:
            for (double x : grid())
                if (residual(eq, x)) CHECK(holds_at(eq, x));
            break;
        case Kind::Condition:
            for (double x : grid()) {
                if (!residual(eq, x)) continue;
                core::Environment<core::Value> env;
                env.bind("x", core::Value::real(x));
                CHECK(core::evaluate_value(*s.condition, env).as_bool() == holds_at(eq, x));
            }
            break;
        default:
            FAIL("unexpected kind for numeric parameters");
    }
}

core::ExprPtr literal(double v) { return v < 0 ? b::neg(b::num(-v)) : b::num(v); }

} // namespace

TEST_CASE("the rule book compiles: every table is exhaustive and disjoint") {
    const auto& book = solve::identities();
    CHECK(book.all().size() == solve::standard_identities().size());
    CHECK(book.all().size() >= 20);
    for (const auto& id : book.all()) {
        INFO(id.source().name);
        std::size_t cells = 1;
        for (const auto& a : id.source().axes) cells *= a.cells();
        CHECK(id.cell_count() == cells);
        for (std::size_t c = 0; c < id.cell_count(); ++c) {
            CHECK(id.case_at(c) < id.case_count());
            CHECK(id.cell(id.coordinates(c)) == c);
        }
    }
}

TEST_CASE("compiling rejects a table with a gap, an overlap, or a missing breakpoint") {
    const auto bad = [](std::vector<Axis> axes, std::vector<solve::IdentityCase> cases) {
        return solve::IdentitySource{"bad", "a^{u} = 1", std::move(axes), std::move(cases)};
    };
    // a = 0 has no case
    CHECK_THROWS_AS(solve::Identity(bad({Axis::real("a", {0})}, {{"a > 0", Outcome::none()}, {"a < 0", Outcome::none()}})),
                    std::logic_error);
    // both cases hold at a = 0
    CHECK_THROWS_AS(solve::Identity(bad({Axis::real("a", {0})}, {{"a \\ge 0", Outcome::none()}, {"a \\le 0", Outcome::none()}})),
                    std::logic_error);
    // the case changes at a = 1, which is not a breakpoint
    CHECK_THROWS_AS(solve::Identity(bad({Axis::real("a", {0})},
                                        {{"a \\le 0", Outcome::none()}, {"a > 0 \\land a < 1", Outcome::none()},
                                         {"a \\ge 1", Outcome::all()}})),
                    std::logic_error);
    // a condition on a letter with no axis
    CHECK_THROWS_AS(solve::Identity(bad({}, {{"b > 0", Outcome::none()}})), std::logic_error);
    // and a good one compiles
    CHECK_NOTHROW(solve::Identity(bad({Axis::real("a", {0})}, {{"a \\ge 0", Outcome::none()}, {"a < 0", Outcome::none()}})));
}

TEST_CASE("axes: cells, samples and lookup") {
    const Axis a = Axis::real("a", {-1, 0, 1});
    CHECK(a.cells() == 7);
    CHECK(a.describe(0) == "in (-inf, -1)");
    CHECK(a.describe(3) == "= 0");
    CHECK(a.describe(4) == "in (0, 1)");
    CHECK(a.samples(5) == std::vector<double>{1});
    const auto locate = [&](double v) { return a.locate([v](long long bp) { return v < bp ? -1 : (v > bp ? 1 : 0); }); };
    CHECK(locate(-5) == 0);
    CHECK(locate(-1) == 1);
    CHECK(locate(0.5) == 4);
    CHECK(locate(1) == 5);
    CHECK(locate(7) == 6);
    const Axis n = Axis::parity("n");
    CHECK(n.locate_parity(4) == 0);
    CHECK(n.locate_parity(-3) == 1);
    CHECK_THROWS_AS(Axis::real("a", {1, 0}), std::invalid_argument);
}

TEST_CASE("sweep: every identity, in every cell, answers correctly") {
    // A concrete equation per cell: the parameters at the cell's samples, u = x, and v another expression in x.
    const auto v_for = [](const std::string& name) -> std::string {
        if (name == "zero product") return "x - 3";
        if (name == "equal logarithms") return "2x - 1";
        if (name == "equal absolute values") return "x - 2";
        return "2x + 1";
    };
    std::size_t checked = 0;
    for (const auto& id : solve::identities().all()) {
        const auto& src = id.source();
        const core::Variable x("x");
        const core::ExprPtr v = core::parse::LatexParser().parse(v_for(src.name));
        for (std::size_t cell = 0; cell < id.cell_count(); ++cell) {
            const auto coords = id.coordinates(cell);
            std::vector<std::vector<double>> tuples = {{}};
            for (std::size_t i = 0; i < src.axes.size(); ++i) {
                std::vector<std::vector<double>> next;
                for (const auto& t : tuples)
                    for (double s : src.axes[i].samples(coords[i])) {
                        next.push_back(t);
                        next.back().push_back(s);
                    }
                tuples = std::move(next);
            }
            for (const auto& t : tuples) {
                std::vector<core::ExprPtr> owned;
                core::Bindings bound{{"u", &x}, {"v", v.get()}};
                for (std::size_t i = 0; i < t.size(); ++i) {
                    owned.push_back(literal(t[i]));
                    bound[src.axes[i].parameter] = owned.back().get();
                }
                // The n of u^{1/n}, which no case depends on.
                if (!bound.count("n")) {
                    owned.push_back(b::num(3));
                    bound["n"] = owned.back().get();
                }
                // Letters without an axis (c in u + c = b, b in \ln u = b): any constant will do.
                for (const char* other : {"a", "b", "c"})
                    if (!bound.count(other)) {
                        owned.push_back(b::num(other[0] == 'b' ? 0.75 : 2.5));
                        bound[other] = owned.back().get();
                    }
                const auto lhs = core::instantiate(id.lhs(), bound);
                const auto rhs = core::instantiate(id.rhs(), bound);
                solve::Equation eq{solve::ExprRef(lhs->clone()), solve::ExprRef(rhs->clone())};
                INFO(src.name << ", cell " << cell << ": " << eq.toString());
                solve::SolveOptions o;
                o.variables = {"x"};
                const bool unhandled = src.cases[id.case_at(cell)].outcome.kind == Outcome::Kind::Unhandled;
                try {
                    check_answer(eq, solve::solve(std::vector<solve::Equation>{eq}, o));
                    ++checked;
                } catch (const std::invalid_argument& e) {
                    INFO(e.what());
                    CHECK(unhandled);   // only an unhandled case may refuse
                }
            }
        }
    }
    CHECK(checked > 300);
}

TEST_CASE("named answers") {
    CHECK(S("a^{x} = 1") ==
          "if a != 1 and a != -1: x = 0; if a = 1: every value of x is a solution; if a = -1: x = 2 * k (k an integer)");
    CHECK(S("a^{x} = 1", {"a > 0"}) == "if a != 1 and a != -1: x = 0; if a = 1: every value of x is a solution");
    CHECK(S("a^{x} = 1", {"a > 1"}) == "x = 0");
    CHECK(S("2^{x} = 8") == "x = 3");
    CHECK(S("2^{x+1} = 1") == "x = -1");
    CHECK(S("(-1)^{x} = 1") == "x = 2 * k (k an integer)");
    CHECK(S("(-1)^{x} = -1") == "x = 1 + 2 * k (k an integer)");
    CHECK(S("0^{x} = 0") == "x > 0");
    CHECK(S("\\sin x = \\frac{1}{2}") == "x = pi / 6 + 2 * k * pi or x = 5 * pi / 6 + 2 * k * pi (k an integer)");
    CHECK(S("\\cos(2x) = 0") == "x = pi / 4 + k * pi / 2 (k an integer)");
    CHECK(S("\\tan x = 1") == "x = pi / 4 + k * pi (k an integer)");
    CHECK(S("\\sin x = 2") == "no solution");
    CHECK(S("\\left|2x - 1\\right| = 3") == "x = -1 or x = 2");
    CHECK(S("abs(2x - 1) = -3") == "no solution");
    CHECK(S("\\left|x\\right| = \\left|x - 2\\right|") == "x = 1");
    CHECK(S("x^{2} = a") == "if a > 0: x = sqrt(a) or x = -sqrt(a); if a = 0: x = 0; if a < 0: no solution");
    CHECK(S("3 \\cdot 2^{x} - 3 = 0") == "x = 0");
    CHECK(S("\\ln x = \\ln(2x - 1)") == "x = 1");
    CHECK(S("\\ln x = \\ln(x - 1)") == "no solution");
    CHECK(S("\\log_{2} x = 3") == "x = 8");
    CHECK(S("e^{2x} = 5") == "x = log(5) / 2");
    CHECK(S("\\sqrt{x + 1} = a") == "if a >= 0: x = a ^ 2 - 1; if a < 0: no solution");
    CHECK(S("x \\sin x = 0") == "x = 0 or x = k * pi (k an integer)");
    CHECK(S("a*x + b = 0") ==
          "if a != 0: x = -(b / a); if a = 0 and b = 0: every value of x is a solution; if a = 0 and b != 0: no solution");
}

TEST_CASE("plain and LaTeX input give the same answers") {
    CHECK(S("a^x = 1") == S("a^{x} = 1"));
    CHECK(S("sin(x) = 1/2") == S("\\sin x = \\frac{1}{2}"));
    CHECK(S("abs(2*x - 1) = 3") == S("\\left|2x - 1\\right| = 3"));
    CHECK(S("log(x) / log(2) = 3") == S("\\log_{2} x = 3"));
}

TEST_CASE("LaTeX output of cases and families") {
    CHECK(solve::solve("a^{x} = 1").toLatex() ==
          "\\begin{cases} x = 0 & \\text{if } a \\ne 1 \\land a \\ne -1 \\\\ \\text{every } x & \\text{if } a = 1 \\\\ "
          "x = 2k,\\quad k \\in \\mathbb{Z} & \\text{if } a = -1 \\end{cases}");
    CHECK(solve::solve("\\tan x = 1").toLatex() == "x = \\frac{\\pi}{4} + k \\cdot \\pi,\\quad k \\in \\mathbb{Z}");
}

TEST_CASE("parameters: the unknown, methods and errors") {
    auto s = solve::solve("a^{x} = b");
    CHECK(s.kind == Kind::Cases);
    CHECK(s.method == "exact: identities (power equals a constant); a, b are parameters");
    CHECK(s.notes.size() == 1);   // the negative-base case is reported, not solved
    CHECK(s.cases.size() == 12);
    for (const auto& br : s.cases) CHECK(br.condition->sort() == core::Sort::Bool());

    solve::SolveOptions for_a;
    for_a.variables = {"a"};
    CHECK_THROWS_AS(solve::solve("a^{x} = 1", for_a), std::invalid_argument);   // no identity for the base
    CHECK_THROWS_AS(solve::solve("a^{x} = 1; x = 2"), std::invalid_argument);   // parameters in a system
    solve::SolveOptions bad;
    bad.assumptions = {"a + 1"};
    CHECK_THROWS_AS(solve::solve("a^{x} = 1", bad), std::invalid_argument);     // not a condition
    CHECK(solve::solve("x + y = 1").kind == Kind::Parametric);                  // linear: both are unknowns, as before
}
