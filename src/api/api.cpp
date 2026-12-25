#include "cppmath/api/api.hpp"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/calculus/integrate.hpp"
#include "cppmath/calculus/limit.hpp"
#include "cppmath/calculus/taylor.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Complex.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/parse/LatexParser.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include "cppmath/diffeq/solve.hpp"
#include "cppmath/number_theory/factorization.hpp"
#include "cppmath/solve/solve.hpp"
#include "cppmath/utils/format.hpp"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>
#include <string>

namespace cppmath {
namespace api {

namespace {
namespace b = core::build;

// Whether a text is LaTeX: as the options say, or by its looks.
bool is_latex(const std::string& text, const Options& options) {
    if (options.syntax.empty() || options.syntax == "auto") return core::parse::looks_like_latex(text);
    if (options.syntax != "latex" && options.syntax != "plain")
        throw std::invalid_argument("syntax must be latex, plain or auto, not " + options.syntax);
    return options.syntax == "latex";
}

core::ExprPtr parse(const std::string& text, const Options& options) {
    if (is_latex(text, options)) return core::parse::LatexParser().parse(text);
    return core::parse::Parser().parse(text);
}

// The library's messages start with the function that threw ("limit: the one-sided limits differ"), which means nothing
// to someone at a calculator.
std::string without_prefix(const std::string& message) {
    std::size_t i = 0;
    while (i < message.size() && ((message[i] >= 'a' && message[i] <= 'z') || message[i] == '_')) ++i;
    return i > 0 && message.compare(i, 2, ": ") == 0 ? message.substr(i + 2) : message;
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
core::ExprPtr point_expression(const std::string& text, const Options& options) {
    if (text.empty()) return b::num(0);
    if (text == "inf" || text == "\\infty" || text == "+inf" || text == "+\\infty" || text == "oo") return b::infinity();
    if (text == "-inf" || text == "-\\infty" || text == "-oo") return b::neg(b::infinity());
    return parse(text, options);
}

// A numerical search of a periodic equation finds dozens of roots: keep the ones nearest 0, and say how many there were.
void shorten(solve::SolutionSet& s) {
    constexpr std::size_t most = 12;
    if (s.points.size() <= most || s.is_exact() || s.variables.size() != 1) return;
    const std::string var = s.variables[0];
    const std::size_t found = s.points.size();
    auto value = [&](const solve::Point& p) { return p.values.at(var).numeric; };
    std::stable_sort(s.points.begin(), s.points.end(),
                     [&](const solve::Point& p, const solve::Point& q) { return std::fabs(value(p)) < std::fabs(value(q)); });
    s.points.resize(most);
    std::sort(s.points.begin(), s.points.end(), [&](const solve::Point& p, const solve::Point& q) { return value(p) < value(q); });
    s.notes.insert(s.notes.begin(), std::to_string(found) + " solutions were found; these are the " + std::to_string(most) + " nearest 0");
}

Response solve_operation(const std::string& input, const Options& options, core::StepLog& log) {
    Response r;
    const bool latex = is_latex(input, options);
    solve::SolveOptions o;
    o.syntax = latex ? solve::Syntax::Latex : solve::Syntax::Plain;
    if (!options.var.empty()) o.variables = {options.var};
    o.assumptions = options.assumptions;
    if (options.domain == "complex") o.domain = solve::Domain::Complex;
    else if (!options.domain.empty() && options.domain != "real")
        throw std::invalid_argument("domain must be real or complex, not " + options.domain);
    o.steps = &log;
    const auto equations = solve::parse_equations(input, {}, o.syntax);
    for (const auto& e : equations) r.input_latex += (r.input_latex.empty() ? "" : " \\\\ ") + e.toLatex();
    solve::SolutionSet s = solve::solve(equations, o);
    shorten(s);
    r.answer_latex = core::drop_negation_brackets(s.toLatex());
    r.complex_latex = core::drop_negation_brackets(s.complexToLatex());
    r.method = s.method;
    r.notes = s.notes;
    return r;
}

Response simplify_operation(const std::string& input, const Options& options, core::StepLog& log) {
    Response r;
    const core::ExprPtr e = parse(input, options);
    r.input_latex = tex(*e);
    if (core::has_imaginary_unit(*e)) {   // a complex number: a + b i, by Euler's and De Moivre's formulas where needed
        try {
            const core::ExprPtr z = core::rectangular(*e, &log);
            r.answer_latex = tex(*z);
            r.method = "rectangular form a + bi (i^2 = -1, Euler's formula)";
            return r;
        } catch (const std::invalid_argument&) {   // sin(i) and the like: simplify as usual
        }
    }
    const core::ExprPtr s = tidy(*e);
    r.answer_latex = tex(*s);
    r.method = "simplify, with like terms gathered";
    if (r.answer_latex == r.input_latex) log.add("Nothing to simplify", r.answer_latex);
    else log.add("Simplify", r.input_latex + " = " + r.answer_latex,
            "fold constants, remove identities such as $x + 0$ and $1 \\cdot x$, and gather like terms");
    return r;
}

Response derivative_operation(const std::string& input, const Options& options, core::StepLog& log) {
    Response r;
    const core::ExprPtr e = parse(input, options);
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
    const core::ExprPtr f = parse(input, options);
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
    const core::ExprPtr a = point_expression(options.lower, options), bb = point_expression(options.upper, options);
    r.input_latex = "\\int_{" + tex(*a) + "}^{" + tex(*bb) + "} " + tex(*f) + " \\, d" + x;
    const calculus::IntegralResult result = calculus::definite_integral(*f, x, *a, *bb, &log);
    r.answer_latex = result.exact ? tex(*result.value) : "\\approx " + utils::format_number(result.numeric);
    r.method = result.method;
    return r;
}

Response limit_operation(const std::string& input, const Options& options, core::StepLog& log) {
    Response r;
    const core::ExprPtr f = parse(input, options);
    const std::string x = variable(*f, options);
    const core::ExprPtr a = point_expression(options.point, options);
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
    const core::ExprPtr f = parse(input, options);
    const std::string x = variable(*f, options);
    const core::ExprPtr a = point_expression(options.point, options);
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

Response ode_operation(const std::string& input, const Options& options, core::StepLog& log) {
    Response r;
    diffeq::ProblemOptions po;
    po.syntax = is_latex(input, options) ? solve::Syntax::Latex : solve::Syntax::Plain;
    if (!options.var.empty()) po.independent = options.var;
    const diffeq::Problem problem = diffeq::parse_problem(input, po);
    r.input_latex = problem.ode.toLatex();
    for (const auto& c : problem.conditions)   // y(0) = 1, y'(0) = 0
        r.input_latex += ",\\; " + problem.ode.dependent + std::string(c.derivative, '\'') + "\\left(" + tex(*c.at) +
                         "\\right) = " + tex(*c.value);
    diffeq::OdeOptions choices;
    choices.steps = &log;
    const diffeq::OdeSolution s = diffeq::solve_ode(problem, choices);
    r.answer_latex = core::drop_negation_brackets(s.toLatex());
    r.method = s.method;
    r.notes = s.notes;
    return r;
}

// An integer, written with digits and an optional sign (spaces and LaTeX thin spaces \, allowed): 360, -1 000 000.
number_theory::BigInteger integer_input(std::string text) {
    std::string digits;
    for (std::size_t i = 0; i < text.size(); ++i) {
        const char c = text[i];
        if (c == ' ' || c == '{' || c == '}') continue;
        if (c == '\\' && i + 1 < text.size() && (text[i + 1] == ',' || text[i + 1] == ' ')) {
            ++i;
            continue;
        }
        if (!(std::isdigit(static_cast<unsigned char>(c)) || ((c == '-' || c == '+') && digits.empty())))
            throw std::invalid_argument("factor: give an integer, such as 360");
        if (c != '+') digits += c;
    }
    if (digits.empty() || digits == "-") throw std::invalid_argument("factor: give an integer, such as 360");
    return number_theory::BigInteger(digits);
}

// The prime factorisation, one prime at a time: 360 = 2^3 · 45, 45 = 3^2 · 5, 5 is prime.
Response factor_operation(const std::string& input, core::StepLog& log) {
    Response r;
    const number_theory::BigInteger n = integer_input(input);
    r.input_latex = n.toString();
    const number_theory::Factorization f = number_theory::factorize(n);
    number_theory::BigInteger rest = n < number_theory::BigInteger(0) ? -n : n;
    for (std::size_t k = 0; k < f.powers.size(); ++k) {
        const auto& p = f.powers[k];
        number_theory::BigInteger power(1);
        for (unsigned e = 0; e < p.exponent; ++e) power *= p.prime;
        const number_theory::BigInteger after = rest / power;
        const std::string pe = p.prime.toString() + (p.exponent > 1 ? "^{" + std::to_string(p.exponent) + "}" : "");
        if (after == number_theory::BigInteger(1)) {
            log.add(k == 0 ? "It is prime" : "What is left is prime", pe == rest.toString() ? pe : rest.toString() + " = " + pe,
                    k == 0 ? "no prime up to its square root divides it" : "");
        } else {
            log.add("Divide by $" + p.prime.toString() + "$", rest.toString() + " = " + pe + " \\cdot " + after.toString(),
                    p.exponent > 1 ? "$" + p.prime.toString() + "$ divides it " + std::to_string(p.exponent) + " times" : "");
        }
        rest = after;
    }
    r.answer_latex = n.toString() + " = " + f.toLatex();
    if (f.powers.empty()) r.answer_latex = n.toString() + " \\text{ is a unit (no prime factors)}";
    r.method = "prime factorisation, unique by the fundamental theorem of arithmetic";
    if (f.powers.size() == 1 && f.powers[0].exponent == 1) r.notes.push_back(f.powers[0].prime.toString() + " is prime");
    return r;
}
} // namespace

const std::vector<std::string>& operations() {
    static const std::vector<std::string> names = {"solve", "simplify", "derivative", "integral", "limit", "taylor", "ode", "factor"};
    return names;
}

Response run(const std::string& operation, const std::string& input, const Options& options) {
    core::StepLog log;
    Response r;
    try {
        if (input.find_first_not_of(" \t\n") == std::string::npos) throw std::invalid_argument("the input is empty");
        if (operation == "solve") r = solve_operation(input, options, log);
        else if (operation == "simplify") r = simplify_operation(input, options, log);
        else if (operation == "derivative") r = derivative_operation(input, options, log);
        else if (operation == "integral") r = integral_operation(input, options, log);
        else if (operation == "limit") r = limit_operation(input, options, log);
        else if (operation == "taylor") r = taylor_operation(input, options, log);
        else if (operation == "ode") r = ode_operation(input, options, log);
        else if (operation == "factor") r = factor_operation(input, log);
        else throw std::invalid_argument("unknown operation '" + operation + "'");
        r.ok = true;
        r.steps = log.steps();
    } catch (const std::exception& e) {
        Response failed;
        failed.input_latex = r.input_latex;
        failed.error = without_prefix(e.what());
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
