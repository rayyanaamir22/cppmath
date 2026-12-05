#include "cppmath/diffeq/pde.hpp"
#include "internal.hpp"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Variable.hpp"
#include <algorithm>
#include <cmath>
#include <regex>
#include <functional>
#include <set>
#include <sstream>
#include <stdexcept>

namespace cppmath {
namespace diffeq {

namespace {
using core::Expression;
using core::ExprPtr;
namespace b = core::build;

std::size_t position(const std::vector<std::string>& independents, const std::string& v) {
    auto it = std::find(independents.begin(), independents.end(), v);
    if (it == independents.end()) throw std::invalid_argument("'" + v + "' is not one of the independent variables");
    return static_cast<std::size_t>(it - independents.begin());
}

// The letters of a subscript name u_xt, or nothing if `name` isn't one for u.
bool subscript_letters(const std::string& name, const std::string& u, std::vector<std::string>& letters) {
    if (name.size() <= u.size() + 1 || name.compare(0, u.size(), u) != 0 || name[u.size()] != '_') return false;
    letters.clear();
    for (std::size_t i = u.size() + 1; i < name.size(); ++i) {
        if (!std::isalpha(static_cast<unsigned char>(name[i]))) return false;
        letters.push_back(std::string(1, name[i]));
    }
    return true;
}

// u and every subscript name of u in e.
std::set<std::string> u_symbols(const Expression& e, const std::string& u) {
    std::set<std::string> out;
    std::vector<std::string> letters;
    for (const auto& v : core::free_variables(e))
        if (v == u || subscript_letters(v, u, letters)) out.insert(v);
    return out;
}

bool free_of(const Expression& e, const std::set<std::string>& names) {
    for (const auto& n : names)
        if (core::contains_variable(e, n)) return false;
    return true;
}

double constant_value(const std::string& text, solve::Syntax syntax) {
    const ExprPtr e = detail::parse_text(text, syntax);
    if (!core::free_variables(*e).empty()) throw std::invalid_argument("'" + text + "' is not a number");
    return core::evaluate_real(*e);
}
} // namespace

std::string subscripted(const std::string& u, std::vector<std::string> by, const std::vector<std::string>& independents) {
    std::sort(by.begin(), by.end(), [&](const std::string& a, const std::string& c) {
        return position(independents, a) < position(independents, c);
    });
    std::string name = u + "_";
    for (const auto& v : by) name += v;
    return name;
}

ExprPtr to_subscripts(const Expression& e, const std::string& u, const std::vector<std::string>& independents) {
    return detail::rewrite_tree(e, [&](const Expression& node) -> ExprPtr {
        auto* a = dynamic_cast<const core::Apply*>(&node);
        if (!a || a->op().name() != "diff") return nullptr;
        auto* f = dynamic_cast<const core::Variable*>(a->args()[0].get());
        if (!f || f->name() != u) throw std::invalid_argument("a derivative of something other than " + u + ": " + core::pretty(node));
        std::vector<std::string> by;
        for (std::size_t i = 1; i < a->args().size(); ++i) {
            auto* v = dynamic_cast<const core::Variable*>(a->args()[i].get());
            if (!v) throw std::invalid_argument("diff(...) takes variables");
            by.push_back(v->name());
        }
        return b::var(subscripted(u, by, independents));
    });
}

ExprPtr from_subscripts(const Expression& e, const std::string& u, const std::vector<std::string>& independents) {
    return detail::rewrite_tree(e, [&](const Expression& node) -> ExprPtr {
        auto* v = dynamic_cast<const core::Variable*>(&node);
        std::vector<std::string> letters;
        if (!v || !subscript_letters(v->name(), u, letters)) return nullptr;
        for (const auto& l : letters)
            if (std::find(independents.begin(), independents.end(), l) == independents.end()) return nullptr;
        std::sort(letters.begin(), letters.end(), [&](const std::string& a, const std::string& c) {
            return position(independents, a) < position(independents, c);
        });
        return b::derivative(u, letters);
    });
}

// ---- Pde ------------------------------------------------------------------------------------------------------------

Pde Pde::from(const Expression& equation, const std::string& dependent, const std::vector<std::string>& independents) {
    Pde p;
    p.dependent = dependent;
    p.independents = independents;
    auto* eq = dynamic_cast<const core::Apply*>(&equation);
    const bool is_equation = eq && eq->op().name() == "eq" && eq->args().size() == 2;
    if (!is_equation && equation.sort() != core::Sort::Real())
        throw std::invalid_argument("a PDE must be an equation, or an expression meaning = 0");
    ExprPtr lhs = is_equation ? eq->args()[0]->clone() : equation.clone();
    ExprPtr rhs = is_equation ? eq->args()[1]->clone() : b::num(0);
    // Both spellings (diff nodes, subscript names) to canonical diff nodes.
    p.lhs = from_subscripts(*to_subscripts(*lhs, dependent, independents), dependent, independents);
    p.rhs = from_subscripts(*to_subscripts(*rhs, dependent, independents), dependent, independents);

    const ExprPtr f = p.residual();
    const auto symbols = u_symbols(*f, dependent);
    std::vector<std::string> letters;
    for (const auto& s : symbols)
        if (subscript_letters(s, dependent, letters)) p.order = std::max(p.order, static_cast<unsigned>(letters.size()));
    if (p.order == 0) throw std::invalid_argument("no partial derivative of " + dependent + ": this is not a PDE");
    p.linear = true;
    for (const auto& s : symbols)
        p.linear = p.linear && free_of(*calculus::differentiate(*f, s), symbols);
    return p;
}

ExprPtr Pde::residual() const {
    return core::simplify(*to_subscripts(*b::sub(lhs->clone(), rhs->clone()), dependent, independents));
}

Classification Pde::classify() const {
    Classification c;
    c.order = order;
    c.linear = linear;
    const ExprPtr f = residual();
    const auto symbols = u_symbols(*f, dependent);
    const std::string kind = linear ? "linear" : "nonlinear";
    if (order == 2 && independents.size() == 2) {
        const std::string& p = independents[0];
        const std::string& q = independents[1];
        const ExprPtr A = calculus::differentiate(*f, subscripted(dependent, {p, p}, independents));
        const ExprPtr B = core::simplify(*b::div(calculus::differentiate(*f, subscripted(dependent, {p, q}, independents)), b::num(2)));
        const ExprPtr C = calculus::differentiate(*f, subscripted(dependent, {q, q}, independents));
        if (!free_of(*A, symbols) || !free_of(*B, symbols) || !free_of(*C, symbols)) {
            c.description = "second order, fully nonlinear";
            return c;
        }
        ExprPtr D = core::combine_like_terms(*b::sub(b::pow(B->clone(), b::num(2)), b::mul(A->clone(), C->clone())));
        c.discriminant = ExprRef(D->clone());
        const std::string d = core::pretty(*D);
        if (core::free_variables(*D).empty()) {
            const double v = core::evaluate_real(*D);
            c.type = std::fabs(v) < 1e-14 ? PdeType::Parabolic : v > 0 ? PdeType::Hyperbolic : PdeType::Elliptic;
            c.description = std::string(c.type == PdeType::Parabolic ? "parabolic" : c.type == PdeType::Hyperbolic ? "hyperbolic" : "elliptic") +
                            " (B^2 - AC = " + d + "), " + kind + ", second order";
        } else {
            c.type = PdeType::Mixed;
            // -y > 0 reads better as y < 0
            const auto* neg = dynamic_cast<const core::Apply*>(D.get());
            const bool flip = neg && neg->op().name() == "neg";
            const std::string e = flip ? core::pretty(*neg->args()[0]) : d;
            c.description = "mixed type: hyperbolic where " + e + (flip ? " < 0" : " > 0") + ", parabolic where " + e +
                            " = 0, elliptic where " + e + (flip ? " > 0" : " < 0");
        }
        return c;
    }
    if (order == 1) {
        std::set<std::string> derivatives = symbols;
        derivatives.erase(dependent);
        bool quasilinear = true;
        for (const auto& s : derivatives) quasilinear = quasilinear && free_of(*calculus::differentiate(*f, s), derivatives);
        c.type = linear ? PdeType::Transport : quasilinear ? PdeType::Quasilinear : PdeType::Other;
        c.description = linear ? "first order, linear (transport)" : quasilinear ? "first order, quasilinear" : "first order, fully nonlinear";
        return c;
    }
    c.description = "order " + std::to_string(order) + " in " + std::to_string(independents.size()) + " variables, " + kind;
    return c;
}

std::string Pde::toString() const {
    return core::pretty(*to_subscripts(*lhs, dependent, independents)) + " = " +
           core::pretty(*to_subscripts(*rhs, dependent, independents));
}

// In a PDE every derivative is partial, including those by one variable, which core's printer writes with d.
std::string Pde::toLatex() const {
    static const std::regex ordinary(R"(\\frac\{d(\^\{\d+\})?([^{}]+)\}\{((?:d[^{}d]+?(?:\^\{\d+\})?)+)\})");
    auto partial = [](const std::string& tex) {
        std::string out;
        std::sregex_iterator it(tex.begin(), tex.end(), ordinary), end;
        std::size_t last = 0;
        for (; it != end; ++it) {
            const std::smatch& m = *it;
            out += tex.substr(last, static_cast<std::size_t>(m.position()) - last);
            std::string bottom = m[3].str();   // dx^{2} -> \partial x^{2}
            bottom = std::regex_replace(bottom, std::regex(R"(d([^d^]+(?:\^\{\d+\})?))"), "\\partial $1");
            out += "\\frac{\\partial" + m[1].str() + " " + m[2].str() + "}{" + bottom + "}";
            last = static_cast<std::size_t>(m.position() + m.length());
        }
        return out + tex.substr(last);
    };
    return partial(core::latex(*lhs)) + " = " + partial(core::latex(*rhs));
}

const PdeCondition* PdeProblem::find(const std::string& variable, double at, const std::vector<std::string>& derivative) const {
    for (const auto& c : conditions) {
        if (c.variable != variable || std::fabs(c.at - at) > 1e-12) continue;
        auto a = c.derivative, d = derivative;
        std::sort(a.begin(), a.end());
        std::sort(d.begin(), d.end());
        if (a == d) return &c;
    }
    return nullptr;
}

// ---- reading ------------------------------------------------------------------------------------------------------

PdeProblem parse_pde(const std::string& text, const PdeOptions& options) {
    static const std::regex domain_form(R"(^\s*([A-Za-z])\s*(?:in|\\in)\s*[\[(]\s*(.+?)\s*,\s*(.+?)\s*[\])]\s*$)");
    static const std::regex periodic_form(R"(^\s*periodic\s+in\s+([A-Za-z])\s*$)");
    static const std::regex condition_form(R"(^\s*([A-Za-z])(?:_\{?([A-Za-z]+)\}?)?\s*(?:\\left)?\(([^()]*)\)(?:\\right)?\s*=\s*(.+?)\s*$)");
    struct Raw {
        std::string name, subscript;
        std::vector<std::string> args;
        std::string value;
    };
    std::vector<Raw> raw;
    std::vector<std::string> equations;
    std::map<std::string, Interval> domain;
    std::vector<std::string> periodic;

    for (const auto& s : detail::split_statements(text)) {
        std::smatch m;
        if (std::regex_match(s, m, domain_form)) {
            domain[m[1].str()] = Interval{constant_value(m[2].str(), options.syntax), constant_value(m[3].str(), options.syntax)};
            continue;
        }
        if (std::regex_match(s, m, periodic_form)) {
            periodic.push_back(m[1].str());
            continue;
        }
        if (std::regex_match(s, m, condition_form)) {
            Raw r{m[1].str(), m[2].str(), {}, m[4].str()};
            std::string arg;
            std::stringstream ss(m[3].str());
            bool has_constant = false;
            while (std::getline(ss, arg, ',')) {
                arg.erase(0, arg.find_first_not_of(" \t"));
                arg.erase(arg.find_last_not_of(" \t") + 1);
                r.args.push_back(arg);
                const bool variable = arg.size() == 1 && std::isalpha(static_cast<unsigned char>(arg[0])) && arg != "e";
                has_constant = has_constant || !variable;
            }
            if (has_constant && r.args.size() >= 2) {
                raw.push_back(r);
                continue;
            }
        }
        equations.push_back(s);
    }
    if (equations.size() != 1)
        throw std::invalid_argument(equations.empty() ? "no PDE was given" : "one PDE at a time (systems are not supported yet)");
    std::string equation = equations[0];

    // The unknown: given, or the function of a subscript derivative, a \partial fraction or diff, or u.
    std::string u = options.dependent;
    std::smatch m;
    if (u.empty() && std::regex_search(equation, m, std::regex(R"(\b([A-Za-z])_\{?[A-Za-z]+\}?)"))) u = m[1].str();
    if (u.empty() && std::regex_search(equation, m, std::regex(R"(\\partial(?:\^\{?\d+\}?)?\s*([A-Za-z])\s*\})"))) u = m[1].str();
    if (u.empty() && std::regex_search(equation, m, std::regex(R"(diff\(\s*([A-Za-z]))"))) u = m[1].str();
    if (u.empty()) u = "u";
    // u(x, t) and u_x(x, t) mean u and u_x.
    equation = std::regex_replace(equation, std::regex("\\b" + u + R"((_\{?[A-Za-z]+\}?)?\s*(?:\\left)?\(\s*[A-Za-z]\s*(?:,\s*[A-Za-z]\s*)*(?:\\right)?\))"), u + "$1");
    const ExprPtr parsed = detail::parse_text(equation, options.syntax);

    // The independent variables: given, or those of the derivatives and conditions, space first, then t.
    std::vector<std::string> independents = options.independents;
    if (independents.empty()) {
        std::set<std::string> found;
        std::function<void(const Expression&)> walk = [&](const Expression& e) {
            if (auto* v = dynamic_cast<const core::Variable*>(&e)) {
                std::vector<std::string> letters;
                if (subscript_letters(v->name(), u, letters)) found.insert(letters.begin(), letters.end());
            }
            if (auto* a = dynamic_cast<const core::Apply*>(&e)) {
                if (a->op().name() == "diff")
                    for (std::size_t i = 1; i < a->args().size(); ++i)
                        if (auto* x = dynamic_cast<const core::Variable*>(a->args()[i].get())) found.insert(x->name());
                for (const auto& k : a->args()) walk(*k);
            }
        };
        walk(*parsed);
        for (const auto& r : raw)
            for (const auto& a : r.args)
                if (a.size() == 1 && std::isalpha(static_cast<unsigned char>(a[0])) && a != "e") found.insert(a);
        for (const auto& v : found)
            if (v != "t") independents.push_back(v);
        if (found.count("t")) independents.push_back("t");
    }

    PdeProblem p;
    p.pde = Pde::from(*parsed, u, independents);
    p.periodic = periodic;
    for (const auto& r : raw) {
        if (r.name != u) throw std::invalid_argument("a condition on " + r.name + ", but the unknown is " + u);
        if (r.args.size() != independents.size())
            throw std::invalid_argument("a condition on " + u + " needs " + std::to_string(independents.size()) + " arguments");
        std::vector<std::string> named;
        std::string fixed_text;
        for (const auto& a : r.args) {
            if (a.size() == 1 && std::isalpha(static_cast<unsigned char>(a[0])) && a != "e") named.push_back(a);
            else if (fixed_text.empty()) fixed_text = a;
            else throw std::invalid_argument("a condition must hold one variable fixed, not several");
        }
        std::string fixed;
        for (const auto& v : independents)
            if (std::find(named.begin(), named.end(), v) == named.end()) fixed = v;
        PdeCondition c;
        c.variable = fixed;
        c.at = constant_value(fixed_text, options.syntax);
        for (char l : r.subscript) c.derivative.push_back(std::string(1, l));
        c.value = ExprRef(detail::parse_text(r.value, options.syntax));
        p.conditions.push_back(std::move(c));
    }
    // The domain: given, or from the conditions' points.
    for (const auto& v : independents) {
        if (domain.count(v)) continue;
        std::set<double> points;
        for (const auto& c : p.conditions)
            if (c.variable == v) points.insert(c.at);
        if (points.size() >= 2) domain[v] = Interval{*points.begin(), *points.rbegin()};
        else if (points.size() == 1) domain[v] = Interval{*points.begin(), std::numeric_limits<double>::infinity()};
    }
    p.domain = domain;
    return p;
}

} // namespace diffeq
} // namespace cppmath
