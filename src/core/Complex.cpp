/**
 * @file Complex.cpp
 * @brief Rectangular form a + b i, with Euler's and De Moivre's formulas.
 */
#include "cppmath/core/Complex.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Bind.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Simplify.hpp"
#include <cmath>
#include <stdexcept>

namespace cppmath {
namespace core {

namespace b = build;

namespace {
const Apply* as_op(const Expression& e, const char* name) {
    auto* a = dynamic_cast<const Apply*>(&e);
    return a && a->op().name() == name ? a : nullptr;
}

bool is_zero(const Expression& e) {
    auto* c = dynamic_cast<const Constant*>(&e);
    return c && c->value() == 0;
}

// The shorter of simplify's form and the one with like terms gathered, as the solver writes constants.
ExprPtr tidy(const Expression& e) {
    ExprPtr plain = simplify(e);
    try {
        ExprPtr gathered = simplify(*combine_like_terms(*plain));   // x * x is x ^ 2; sqrt(3) ^ 2 is then 3
        if (gathered->toString().size() <= plain->toString().size()) return gathered;
    } catch (const std::exception&) {
    }
    return plain;
}

ComplexParts parts(ExprPtr re, ExprPtr im) { return {simplify(*re), simplify(*im)}; }

// (a + b i)(c + d i) = (ac - bd) + (ad + bc) i
ComplexParts times(const ComplexParts& x, const ComplexParts& y) {
    return parts(b::sub(b::mul(x.real->clone(), y.real->clone()), b::mul(x.imag->clone(), y.imag->clone())),
                 b::add(b::mul(x.real->clone(), y.imag->clone()), b::mul(x.imag->clone(), y.real->clone())));
}

// cos u and sin u, if re is cos u and im is sin u for the same u (the unit circle, for De Moivre's formula)
const Expression* unit_angle(const ComplexParts& z) {
    const Apply* c = as_op(*z.real, "cos");
    const Apply* s = as_op(*z.imag, "sin");
    if (c && s && c->args()[0]->equals(*s->args()[0])) return c->args()[0].get();
    return nullptr;
}

// u, if the tree is cos u + i sin u as written (in either order), before its parts are simplified: cos(pi/6) would
// become sqrt(3)/2 and hide the angle.
const Expression* written_unit_angle(const Expression& e) {
    const Apply* sum = as_op(e, "add");
    if (!sum) return nullptr;
    for (int side = 0; side < 2; ++side) {
        const Apply* c = as_op(*sum->args()[side], "cos");
        const Apply* m = as_op(*sum->args()[1 - side], "mul");
        if (!c || !m) continue;
        for (int f = 0; f < 2; ++f) {
            const Apply* s = as_op(*m->args()[f], "sin");
            if (s && as_op(*m->args()[1 - f], "i") && s->args()[0]->equals(*c->args()[0])) return c->args()[0].get();
        }
    }
    return nullptr;
}

// Records which identities were used, once each.
struct Used {
    bool euler = false, de_moivre = false;
};

std::optional<ComplexParts> split(const Expression& e, Used& used);

// e^{a + b i} = e^a (cos b + i sin b): Euler's formula.
std::optional<ComplexParts> exponential(const Expression& exponent, Used& used) {
    auto z = split(exponent, used);
    if (!z) return std::nullopt;
    if (is_zero(*z->imag)) return ComplexParts{simplify(*b::exp(z->real->clone())), b::num(0)};
    used.euler = true;
    ExprPtr scale = is_zero(*z->real) ? nullptr : b::exp(z->real->clone());
    auto scaled = [&](ExprPtr f) { return scale ? b::mul(scale->clone(), std::move(f)) : std::move(f); };
    return parts(scaled(b::cos(z->imag->clone())), scaled(b::sin(z->imag->clone())));
}

std::optional<ComplexParts> split(const Expression& e, Used& used) {
    if (!has_imaginary_unit(e)) return ComplexParts{simplify(e), b::num(0)};
    auto* a = dynamic_cast<const Apply*>(&e);
    if (!a) return std::nullopt;   // a binder holding i
    const std::string& op = a->op().name();
    if (op == "i") return ComplexParts{b::num(0), b::num(1)};
    if (op == "exp") return exponential(*a->args()[0], used);
    if (op == "neg") {
        auto z = split(*a->args()[0], used);
        if (!z) return std::nullopt;
        return parts(b::neg(std::move(z->real)), b::neg(std::move(z->imag)));
    }
    if (op == "abs") {
        auto z = split(*a->args()[0], used);
        if (!z) return std::nullopt;
        return parts(b::sqrt(b::add(b::pow(std::move(z->real), b::num(2)), b::pow(std::move(z->imag), b::num(2)))), b::num(0));
    }
    if (a->args().size() != 2) return std::nullopt;   // sin(i), sqrt(i), ...
    if (op == "pow" && as_op(*a->args()[0], "e")) return exponential(*a->args()[1], used);
    auto x = split(*a->args()[0], used);
    if (!x) return std::nullopt;
    if (op == "pow") {
        if (has_imaginary_unit(*a->args()[1])) return std::nullopt;   // 2^i
        auto* c = dynamic_cast<const Constant*>(a->args()[1].get());
        const Apply* neg = as_op(*a->args()[1], "neg");
        if (neg) c = dynamic_cast<const Constant*>(neg->args()[0].get());
        if (!c || c->value() != std::floor(c->value()) || c->value() > 64) return std::nullopt;
        const long long n = static_cast<long long>(c->value()) * (neg ? -1 : 1);
        const Expression* u = written_unit_angle(*a->args()[0]);
        if (!u) u = unit_angle(*x);
        if (u) {   // De Moivre: (cos u + i sin u)^n = cos(nu) + i sin(nu)
            used.de_moivre = true;
            ExprPtr nu = b::mul(b::num(static_cast<double>(n)), u->clone());
            return parts(b::cos(nu->clone()), b::sin(nu->clone()));
        }
        ComplexParts power{b::num(1), b::num(0)};
        for (long long k = 0; k < (n < 0 ? -n : n); ++k) power = times(power, *x);
        if (n >= 0) return power;
        // 1 / (c + d i) = (c - d i) / (c² + d²)
        ExprPtr norm = b::add(b::pow(power.real->clone(), b::num(2)), b::pow(power.imag->clone(), b::num(2)));
        return parts(b::div(power.real->clone(), norm->clone()), b::neg(b::div(power.imag->clone(), norm->clone())));
    }
    auto y = split(*a->args()[1], used);
    if (!y) return std::nullopt;
    if (op == "add") return parts(b::add(std::move(x->real), std::move(y->real)), b::add(std::move(x->imag), std::move(y->imag)));
    if (op == "sub") return parts(b::sub(std::move(x->real), std::move(y->real)), b::sub(std::move(x->imag), std::move(y->imag)));
    if (op == "mul") return times(*x, *y);
    if (op == "div") {   // (a + b i) / (c + d i) = ((ac + bd) + (bc - ad) i) / (c² + d²)
        if (is_zero(*y->imag)) return parts(b::div(std::move(x->real), y->real->clone()), b::div(std::move(x->imag), y->real->clone()));
        ExprPtr norm = b::add(b::pow(y->real->clone(), b::num(2)), b::pow(y->imag->clone(), b::num(2)));
        ExprPtr re = b::add(b::mul(x->real->clone(), y->real->clone()), b::mul(x->imag->clone(), y->imag->clone()));
        ExprPtr im = b::sub(b::mul(x->imag->clone(), y->real->clone()), b::mul(x->real->clone(), y->imag->clone()));
        return parts(b::div(std::move(re), norm->clone()), b::div(std::move(im), norm->clone()));
    }
    return std::nullopt;
}

// Whether e applies a function such as cos or exp (not just arithmetic on numbers and constants).
bool mentions_function(const Expression& e) {
    auto* a = dynamic_cast<const Apply*>(&e);
    if (!a) return dynamic_cast<const Bind*>(&e) != nullptr;
    static const char* const arithmetic[] = {"add", "sub", "mul", "div", "neg", "pow", "sqrt", "pi", "e", "i"};
    bool plain = a->args().empty();
    for (const char* name : arithmetic) plain = plain || a->op().name() == name;
    if (!plain) return true;
    for (const auto& k : a->args())
        if (mentions_function(*k)) return true;
    return false;
}

// a + b i, real part first: 5 + 5 * i, 1 - 2 * i, -i, cos(x) + i * sin(x), 3.
ExprPtr written(const ComplexParts& z) {
    ExprPtr re = tidy(*z.real), im = tidy(*z.imag);
    if (is_zero(*im)) return re;
    bool negative = false;
    if (auto* n = as_op(*im, "neg")) {
        ExprPtr inner = n->args()[0]->clone();
        im = std::move(inner);
        negative = true;
    }
    // A number goes before i (5i, sqrt(3)/2 i); anything with a letter after it, as in cos x + i sin x.
    auto* one = dynamic_cast<const Constant*>(im.get());
    const bool symbolic = !free_variables(*im).empty() || mentions_function(*im);
    ExprPtr term = one && one->value() == 1 ? b::imaginary()
                   : symbolic             ? b::mul(b::imaginary(), std::move(im))
                                          : b::mul(std::move(im), b::imaginary());
    if (is_zero(*re)) return negative ? b::neg(std::move(term)) : std::move(term);
    return negative ? b::sub(std::move(re), std::move(term)) : b::add(std::move(re), std::move(term));
}
} // namespace

bool has_imaginary_unit(const Expression& e) {
    if (auto* a = dynamic_cast<const Apply*>(&e)) {
        if (a->args().empty()) return a->op().name() == "i";
        for (const auto& k : a->args())
            if (has_imaginary_unit(*k)) return true;
        return false;
    }
    if (auto* bind = dynamic_cast<const Bind*>(&e)) {
        for (const auto& k : bind->operands())
            if (has_imaginary_unit(*k)) return true;
    }
    return false;
}

std::optional<ComplexParts> complex_parts(const Expression& e) {
    Used used;
    return split(e, used);
}

ExprPtr rectangular(const Expression& e, StepLog* steps) {
    Used used;
    auto z = split(e, used);
    if (!z) throw std::invalid_argument("rectangular: can't write " + e.toString() + " as a + b i");
    if (steps) {
        if (used.euler)
            steps->add("Use Euler's formula", "e^{i\\theta} = \\cos\\theta + i \\sin\\theta",
                       "an exponential with an imaginary part, $e^{a + bi} = e^{a}(\\cos b + i \\sin b)$");
        if (used.de_moivre)
            steps->add("Use De Moivre's formula", "\\left(\\cos\\theta + i \\sin\\theta\\right)^{n} = \\cos n\\theta + i \\sin n\\theta");
    }
    ExprPtr out = written(*z);
    if (steps) steps->add("Write it as $a + bi$", step_latex(*out), "with $i^{2} = -1$");
    return out;
}

ExprPtr euler(const Expression& e) {
    auto* a = dynamic_cast<const Apply*>(&e);
    if (!a) return e.clone();   // binders are left alone
    const Expression* exponent = as_op(e, "exp") ? a->args()[0].get()
                                 : (as_op(e, "pow") && as_op(*a->args()[0], "e")) ? a->args()[1].get()
                                                                                  : nullptr;
    if (exponent && has_imaginary_unit(*exponent)) {   // e^{a + b i} = e^a (cos b + i sin b), kept factored
        Used used;
        if (auto z = split(*euler(*exponent), used)) {
            ExprPtr circle = written(parts(b::cos(z->imag->clone()), b::sin(z->imag->clone())));
            if (is_zero(*z->real)) return circle;
            return b::mul(simplify(*b::exp(z->real->clone())), std::move(circle));
        }
    }
    std::vector<ExprPtr> args;
    for (const auto& k : a->args()) args.push_back(euler(*k));
    return std::make_unique<Apply>(a->op(), std::move(args));
}

} // namespace core
} // namespace cppmath
