#include "cppmath/api/api.hpp"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/calculus/integrate.hpp"
#include "cppmath/calculus/limit.hpp"
#include "cppmath/calculus/taylor.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/parse/LatexParser.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include "cppmath/diffeq/solve.hpp"
#include "cppmath/solve/solve.hpp"
#include "cppmath/utils/format.hpp"
#include <stdexcept>

namespace cppmath {
namespace api {

namespace {
namespace b = core::build;

// The input read as LaTeX or as plain text, whichever it looks like.
core::ExprPtr parse(const std::string& text) {
    if (core::parse::looks_like_latex(text)) return core::parse::LatexParser().parse(text);
    return core::parse::Parser().parse(text);
}

// The variable to work in: the one asked for; else the only free variable; else x if it appears; else the first.
std::string variable(const core::Expression& e, const Options& options) {
    if (!options.var.empty()) return options.var;
    const auto vars = core::free_variables(e);
    if (vars.size() == 1) return *vars.begin();
    if (vars.count("x") || vars.empty()) return "x";
    return *vars.begin();
}

// The tidier of simplify's form and the one with like terms gathered.
core::ExprPtr tidy(const core::Expression& e) {
    core::ExprPtr plain = core::simplify(e);
    core::ExprPtr gathered = core::combine_like_terms(*plain);
    // The smaller tree; on a tie, the shorter text (x + x becomes 2x, but 2 x sin x isn't reordered into 2 (sin x · x)).
    const std::size_t g = core::node_count(*gathered), p = core::node_count(*plain);
    const bool take = g < p || (g == p && core::latex(*gathered).size() < core::latex(*plain).size());
    return take ? std::move(gathered) : std::move(plain);
}

std::string tex(const core::Expression& e) { return core::step_latex(e); }

// A point or bound: plain or LaTeX, with "inf" and "\infty" for infinity, "-inf" and "-\infty" for minus it.
core::ExprPtr point_expression(const std::string& text) {
    if (text.empty()) return b::num(0);
    if (text == "inf" || text == "\\infty" || text == "+inf" || text == "+\\infty" || text == "oo") return b::infinity();
    if (text == "-inf" || text == "-\\infty" || text == "-oo") return b::neg(b::infinity());
    return parse(text);
}

Response solve_operation(const std::string& input, const Options& options, core::StepLog& log) {
    Response r;
    const bool latex = core::parse::looks_like_latex(input);
    solve::SolveOptions o;
    o.syntax = latex ? solve::Syntax::Latex : solve::Syntax::Plain;
    if (!options.var.empty()) o.variables = {options.var};
    o.assumptions = options.assumptions;
    o.steps = &log;
    const auto equations = solve::parse_equations(input, {}, o.syntax);
    for (const auto& e : equations) r.input_latex += (r.input_latex.empty() ? "" : " \\\\ ") + e.toLatex();
    const solve::SolutionSet s = solve::solve(equations, o);
    r.answer_latex = s.toLatex();
    r.method = s.method;
    r.notes = s.notes;
    return r;
}

Response simplify_operation(const std::string& input, core::StepLog& log) {
    Response r;
    const core::ExprPtr e = parse(input);
    r.input_latex = tex(*e);
    const core::ExprPtr s = tidy(*e);
    r.answer_latex = tex(*s);
    r.method = "simplify, with like terms gathered";
    log.add("Simplify", r.input_latex + " = " + r.answer_latex,
            "fold constants, remove identities such as $x + 0$ and $1 \\cdot x$, and gather like terms");
    return r;
}

Response derivative_operation(const std::string& input, const Options& options, core::StepLog& log) {
    Response r;
    const core::ExprPtr e = parse(input);
    const std::string x = variable(*e, options);
    r.input_latex = "\\frac{d}{d" + x + "}\\left(" + tex(*e) + "\\right)";
    const core::ExprPtr d = calculus::differentiate(*e, x, calculus::DerivativeRules::standard(), &log);
    const core::ExprPtr best = tidy(*d);
    if (tex(*best) != tex(*d)) log.add("Simplify", tex(*best));
    r.answer_latex = tex(*best);
    r.method = "the differentiation rules, applied from the outside in";
    return r;
}

Response integral_operation(const std::string& input, const Options& options, core::StepLog& log) {
    Response r;
    const core::ExprPtr f = parse(input);
    const std::string x = variable(*f, options);
    const bool definite = !options.lower.empty() || !options.upper.empty();
    if (!definite) {
        r.input_latex = "\\int " + tex(*f) + " \\, d" + x;
        const core::ExprPtr F = calculus::antiderivative(*f, x, &log);
        r.answer_latex = tex(*F) + " + C";
        r.method = "antiderivative (checked by differentiating)";
        return r;
    }
    if (options.lower.empty() || options.upper.empty())
        throw std::invalid_argument("a definite integral needs both bounds");
    const core::ExprPtr a = point_expression(options.lower), bb = point_expression(options.upper);
    r.input_latex = "\\int_{" + tex(*a) + "}^{" + tex(*bb) + "} " + tex(*f) + " \\, d" + x;
    const calculus::IntegralResult result = calculus::definite_integral(*f, x, *a, *bb, &log);
    r.answer_latex = result.exact ? tex(*result.value) : "\\approx " + utils::format_number(result.numeric);
    r.method = result.method;
    return r;
}

Response limit_operation(const std::string& input, const Options& options, core::StepLog& log) {
    Response r;
    const core::ExprPtr f = parse(input);
    const std::string x = variable(*f, options);
    const core::ExprPtr a = point_expression(options.point);
    calculus::Side side = calculus::Side::Both;
    if (options.side == "left") side = calculus::Side::Left;
    else if (options.side == "right") side = calculus::Side::Right;
    else if (!options.side.empty() && options.side != "both")
        throw std::invalid_argument("side must be left, right or both, not " + options.side);
    const std::string arrow = side == calculus::Side::Both ? "" : side == calculus::Side::Left ? "^{-}" : "^{+}";
    r.input_latex = "\\lim_{" + x + " \\to " + tex(*a) + arrow + "} " + tex(*f);
    const calculus::LimitResult result = calculus::limit(*f, x, *a, side, &log);
    r.answer_latex = result.exact ? tex(*result.value) : "\\approx " + utils::format_number(result.numeric);
    r.method = result.method;
    return r;
}

Response taylor_operation(const std::string& input, const Options& options, core::StepLog& log) {
    Response r;
    const core::ExprPtr f = parse(input);
    const std::string x = variable(*f, options);
    const core::ExprPtr a = point_expression(options.point);
    r.input_latex = "\\text{Taylor polynomial of } " + tex(*f) + " \\text{ about } " + x + " = " + tex(*a) +
                    " \\text{, degree } " + std::to_string(options.order);
    const auto coefficients = calculus::taylor_coefficients(*f, x, *a, options.order);
    for (std::size_t k = 0; k < coefficients.size(); ++k)
        log.add("Coefficient " + std::to_string(k),
                "\\frac{f^{(" + std::to_string(k) + ")}\\left(" + tex(*a) + "\\right)}{" + std::to_string(k) + "!} = " +
                    tex(*coefficients[k]),
                k == 0 ? "$c_k = \\frac{f^{(k)}(a)}{k!}$: the k-th derivative at the point, over k factorial" : "");
    r.answer_latex = tex(*calculus::taylor(*f, x, *a, options.order));
    r.method = "derivatives at the point";
    return r;
}

Response ode_operation(const std::string& input, const Options& options) {
    Response r;
    diffeq::ProblemOptions po;
    po.syntax = core::parse::looks_like_latex(input) ? solve::Syntax::Latex : solve::Syntax::Plain;
    if (!options.var.empty()) po.independent = options.var;
    const diffeq::Problem problem = diffeq::parse_problem(input, po);
    r.input_latex = problem.ode.toLatex();
    for (const auto& c : problem.conditions)   // y(0) = 1, y'(0) = 0
        r.input_latex += ",\\; " + problem.ode.dependent + std::string(c.derivative, '\'') + "\\left(" + tex(*c.at) +
                         "\\right) = " + tex(*c.value);
    const diffeq::OdeSolution s = diffeq::solve_ode(problem);
    r.answer_latex = s.toLatex();
    r.method = s.method;
    r.notes = s.notes;
    return r;
}
} // namespace

const std::vector<std::string>& operations() {
    static const std::vector<std::string> names = {"solve", "simplify", "derivative", "integral", "limit", "taylor", "ode"};
    return names;
}

Response run(const std::string& operation, const std::string& input, const Options& options) {
    core::StepLog log;
    Response r;
    try {
        if (input.find_first_not_of(" \t\n") == std::string::npos) throw std::invalid_argument("the input is empty");
        if (operation == "solve") r = solve_operation(input, options, log);
        else if (operation == "simplify") r = simplify_operation(input, log);
        else if (operation == "derivative") r = derivative_operation(input, options, log);
        else if (operation == "integral") r = integral_operation(input, options, log);
        else if (operation == "limit") r = limit_operation(input, options, log);
        else if (operation == "taylor") r = taylor_operation(input, options, log);
        else if (operation == "ode") r = ode_operation(input, options);
        else throw std::invalid_argument("unknown operation '" + operation + "'");
        r.ok = true;
        r.steps = log.steps();
    } catch (const std::exception& e) {
        Response failed;
        failed.input_latex = r.input_latex;
        failed.error = e.what();
        return failed;
    }
    return r;
}

std::string run_json(const std::string& operation, const std::string& input, const std::string& options_json) {
    Options options;
    try {
        options = parse_options(options_json);
    } catch (const std::exception& e) {
        Response failed;
        failed.error = e.what();
        return failed.toJson();
    }
    return run(operation, input, options).toJson();
}

} // namespace api
} // namespace cppmath
