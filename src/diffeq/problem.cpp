#include "cppmath/diffeq/problem.hpp"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/core/Variable.hpp"
#include "cppmath/core/parse/LatexParser.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include <regex>
#include <stdexcept>

namespace cppmath {
namespace diffeq {

namespace {
using core::Expression;
using core::ExprPtr;
namespace b = core::build;

// The number of trailing primes of a name, and the name without them.
std::pair<std::string, unsigned> unprime(const std::string& name) {
    std::size_t end = name.size();
    while (end > 0 && name[end - 1] == '\'') --end;
    return {name.substr(0, end), static_cast<unsigned>(name.size() - end)};
}

// Rebuild e bottom-up, replacing leaves and nodes with `rewrite` (which returns nullptr to keep a node).
template <class Rewrite>
ExprPtr rewrite_tree(const Expression& e, const Rewrite& rewrite) {
    if (ExprPtr r = rewrite(e)) return r;
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) return e.clone();
    std::vector<ExprPtr> args;
    for (const auto& k : a->args()) args.push_back(rewrite_tree(*k, rewrite));
    return std::make_unique<core::Apply>(a->op(), std::move(args));
}

ExprPtr parse_text(const std::string& text, solve::Syntax syntax) {
    const bool latex = syntax == solve::Syntax::Latex ||
                       (syntax == solve::Syntax::Auto && core::parse::looks_like_latex(text));
    return latex ? core::parse::LatexParser().parse(text) : core::parse::Parser().parse(text);
}

// The highest derivative of y in a residual written with primed names.
unsigned order_of(const Expression& residual, const std::string& y) {
    unsigned order = 0;
    for (const auto& name : core::free_variables(residual)) {
        const auto u = unprime(name);
        if (u.first == y) order = std::max(order, u.second);
    }
    return order;
}

bool free_of_all(const Expression& e, const std::string& y, unsigned order) {
    for (unsigned k = 0; k <= order; ++k)
        if (core::contains_variable(e, primed(y, k))) return false;
    return true;
}
} // namespace

std::string primed(const std::string& y, unsigned k) { return y + std::string(k, '\''); }

ExprPtr to_derivatives(const Expression& e, const std::string& dependent, const std::string& independent) {
    return rewrite_tree(e, [&](const Expression& node) -> ExprPtr {
        auto* v = dynamic_cast<const core::Variable*>(&node);
        if (!v) return nullptr;
        const auto u = unprime(v->name());
        if (u.second == 0) return nullptr;
        if (u.first != dependent)
            throw std::invalid_argument("'" + v->name() + "' is a derivative of " + u.first + ", but the unknown is " + dependent);
        return b::derivative(dependent, std::vector<std::string>(u.second, independent));
    });
}

ExprPtr to_primes(const Expression& e, const std::string& dependent, const std::string& independent) {
    return rewrite_tree(e, [&](const Expression& node) -> ExprPtr {
        auto* a = dynamic_cast<const core::Apply*>(&node);
        if (!a || a->op().name() != "diff") return nullptr;
        auto* y = dynamic_cast<const core::Variable*>(a->args()[0].get());
        if (!y || y->name() != dependent)
            throw std::invalid_argument("a derivative of something other than " + dependent + ": " + core::pretty(node));
        for (std::size_t i = 1; i < a->args().size(); ++i) {
            auto* x = dynamic_cast<const core::Variable*>(a->args()[i].get());
            if (!x || x->name() != independent)
                throw std::invalid_argument("a partial derivative (" + core::pretty(node) +
                                            ") in an ordinary differential equation in " + independent);
        }
        return b::var(primed(dependent, static_cast<unsigned>(a->args().size() - 1)));
    });
}

// ---- Ode ----------------------------------------------------------------------------------------------------------

Ode Ode::from(const Expression& equation, const std::string& dependent, const std::string& independent) {
    Ode ode;
    ode.dependent = dependent;
    ode.independent = independent;
    auto* eq = dynamic_cast<const core::Apply*>(&equation);
    const bool is_equation = eq && eq->op().name() == "eq" && eq->args().size() == 2;
    if (!is_equation && equation.sort() != core::Sort::Real())
        throw std::invalid_argument("a differential equation must be an equation, or an expression meaning = 0");
    ExprPtr lhs = is_equation ? eq->args()[0]->clone() : equation.clone();
    ExprPtr rhs = is_equation ? eq->args()[1]->clone() : b::num(0);
    ode.lhs = to_derivatives(*to_primes(*lhs, dependent, independent), dependent, independent);
    ode.rhs = to_derivatives(*to_primes(*rhs, dependent, independent), dependent, independent);

    const ExprPtr f = ode.residual();
    ode.order = order_of(*f, dependent);
    if (ode.order == 0) throw std::invalid_argument("no derivative of " + dependent + ": this is not a differential equation");
    // Linear: every partial derivative ∂f/∂y^(k) is free of y and its derivatives.
    ode.linear = true;
    for (unsigned k = 0; k <= ode.order && ode.linear; ++k) {
        try {
            ode.linear = free_of_all(*calculus::differentiate(*f, primed(dependent, k)), dependent, ode.order);
        } catch (const std::invalid_argument&) {
            ode.linear = false;
        }
    }
    return ode;
}

ExprPtr Ode::residual() const {
    return core::simplify(*to_primes(*b::sub(lhs->clone(), rhs->clone()), dependent, independent));
}

ExprPtr Ode::highest_derivative() const {
    const ExprPtr f = residual();
    const std::string top = primed(dependent, order);
    const ExprPtr c = calculus::differentiate(*f, top);   // f = c y^(n) + rest, if c is free of y^(n)
    if (core::contains_variable(*c, top))
        throw std::invalid_argument("the equation is not linear in its highest derivative " + top +
                                    ", so it can't be put in the form " + top + " = F");
    core::Substitution zero;
    zero.bind(top, core::Constant(0));
    const ExprPtr rest = zero.apply(*f);
    ExprPtr F = core::simplify(*b::neg(b::div(rest->clone(), c->clone())));
    if (auto* k = dynamic_cast<const core::Constant*>(c.get()); k && k->value() == 0)
        throw std::invalid_argument("the coefficient of " + top + " is 0");
    return F;
}

numerics::OdeFunction Ode::system() const {
    const std::shared_ptr<const Expression> F(highest_derivative().release());
    const std::string y = dependent, x = independent;
    const unsigned n = order;
    return [F, y, x, n](double t, const linalg::Vector& Y) {
        core::Environment<double> env;
        env.bind(x, t);
        for (unsigned k = 0; k < n; ++k) env.bind(primed(y, k), Y[k]);
        linalg::Vector out(n);
        for (unsigned k = 0; k + 1 < n; ++k) out[k] = Y[k + 1];
        out[n - 1] = core::evaluate_real(*F, env);
        return out;
    };
}

std::string Ode::toString() const {
    return core::pretty(*to_primes(*lhs, dependent, independent)) + " = " + core::pretty(*to_primes(*rhs, dependent, independent));
}

std::string Ode::toLatex() const { return core::latex(*lhs) + " = " + core::latex(*rhs); }

bool Problem::is_initial_value_problem() const {
    if (conditions.size() != ode.order) return false;
    std::vector<bool> seen(ode.order, false);
    for (const auto& c : conditions) {
        if (c.derivative >= ode.order || seen[c.derivative] || !c.at->equals(*conditions[0].at)) return false;
        seen[c.derivative] = true;
    }
    return true;
}

// ---- reading ------------------------------------------------------------------------------------------------------

Problem parse_problem(const std::string& text, const ProblemOptions& options) {
    // Statements: separated by ; and new lines, and in LaTeX by \\; $ and aligned environments are layout.
    std::string clean = text;
    clean = std::regex_replace(clean, std::regex(R"(\\begin\{[a-z*]*\}|\\end\{[a-z*]*\}|\$|&)"), " ");
    clean = std::regex_replace(clean, std::regex(R"(\\\\)"), ";");
    std::vector<std::string> statements;
    std::string current;
    for (char c : clean) {
        if (c == ';' || c == '\n') {
            statements.push_back(current);
            current.clear();
        } else {
            current += c;
        }
    }
    statements.push_back(current);

    // A condition: name, primes, (constant) = value.
    static const std::regex condition_form(R"(^\s*([A-Za-z])('*)\s*(?:\\left)?\(\s*([^()]*?)\s*(?:\\right)?\)\s*=\s*(.+?)\s*$)");
    struct Raw {
        std::string name;
        unsigned derivative;
        ExprPtr at, value;
    };
    std::vector<Raw> raw_conditions;
    std::vector<std::string> equations;
    for (const auto& s : statements) {
        if (s.find_first_not_of(" \t\r") == std::string::npos) continue;
        std::smatch m;
        if (std::regex_match(s, m, condition_form)) {
            ExprPtr at = parse_text(m[3].str(), options.syntax);
            if (core::free_variables(*at).empty()) {
                raw_conditions.push_back({m[1].str(), static_cast<unsigned>(m[2].length()), std::move(at),
                                          parse_text(m[4].str(), options.syntax)});
                continue;
            }
        }
        equations.push_back(s);
    }
    if (equations.size() != 1)
        throw std::invalid_argument(equations.empty() ? "no differential equation was given"
                                                      : "one differential equation at a time (systems are not supported yet)");
    std::string equation = equations[0];

    // The unknown: given, or the name with primes, or the function in a derivative, or y.
    std::string y = options.dependent, x = options.independent;
    std::smatch m;
    if (y.empty() && std::regex_search(equation, m, std::regex(R"(([A-Za-z])'+)"))) y = m[1].str();
    if (y.empty() && std::regex_search(equation, m, std::regex(R"(\\frac\{(?:d|\\partial)(?:\^\{?\d+\}?)?\s*([A-Za-z])\})")))
        y = m[1].str();
    if (y.empty() && std::regex_search(equation, m, std::regex(R"(diff\(\s*([A-Za-z]\w*))"))) y = m[1].str();
    if (y.empty()) y = "y";
    // y(x) means y, and names the variable.
    const std::regex call(y + R"(('*)\s*(?:\\left)?\(\s*([A-Za-z])\s*(?:\\right)?\))");
    if (x.empty() && std::regex_search(equation, m, call)) x = m[2].str();
    equation = std::regex_replace(equation, call, y + "$1");

    ExprPtr parsed = parse_text(equation, options.syntax);
    if (x.empty()) {   // the variable of a derivative, else x, else t
        std::function<void(const Expression&)> find = [&](const Expression& e) {
            auto* a = dynamic_cast<const core::Apply*>(&e);
            if (!a) return;
            if (a->op().name() == "diff" && x.empty())
                if (auto* v = dynamic_cast<const core::Variable*>(a->args()[1].get())) x = v->name();
            for (const auto& k : a->args()) find(*k);
        };
        find(*parsed);
    }
    if (x.empty()) {
        const auto vars = core::free_variables(*parsed);
        x = vars.count("x") ? "x" : vars.count("t") ? "t" : "x";
    }

    Problem p;
    p.ode = Ode::from(*parsed, y, x);
    for (auto& c : raw_conditions) {
        if (c.name != y) throw std::invalid_argument("a condition on " + c.name + ", but the unknown is " + y);
        p.conditions.push_back({c.derivative, ExprRef(std::move(c.at)), ExprRef(std::move(c.value))});
    }
    return p;
}

} // namespace diffeq
} // namespace cppmath
