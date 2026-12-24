#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Complex.hpp"
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Bind.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Rational.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Signature.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace cppmath {
namespace core {

namespace {

// The number a literal denotes: a Constant c is c, and neg(Constant c) is -c (how negatives are written).
bool literal_value(const Expression& e, double& v) {
    if (auto* k = dynamic_cast<const Constant*>(&e)) {
        v = k->value();
        return true;
    }
    if (auto* a = dynamic_cast<const Apply*>(&e))
        if (a->op().name() == "neg")
            if (auto* k = dynamic_cast<const Constant*>(a->args()[0].get())) {
                v = -k->value();
                return true;
            }
    return false;
}

// The exact fraction an expression denotes: an integer literal, a quotient of two, or the negation of either.
// Decimals are left to floating-point folding.
bool fraction_value(const Expression& e, Rational& out) {
    if (auto* k = dynamic_cast<const Constant*>(&e)) {
        if (k->value() != std::floor(k->value()) || k->value() > 9007199254740992.0) return false;   // 2^53
        out = Rational(static_cast<long long>(k->value()));
        return true;
    }
    auto* a = dynamic_cast<const Apply*>(&e);
    if (!a) return false;
    if (a->op().name() == "neg" && fraction_value(*a->args()[0], out)) {
        out = -out;
        return true;
    }
    Rational num, den;
    if (a->op().name() != "div" || !dynamic_cast<const Constant*>(a->args()[0].get()) ||
        !dynamic_cast<const Constant*>(a->args()[1].get()) || !fraction_value(*a->args()[0], num) ||
        !fraction_value(*a->args()[1], den) || den == Rational(0))
        return false;
    out = num / den;
    return true;
}

// `e` if it is an application of the operator called `name`, else nullptr.
const Apply* as_op(const Expression& e, const char* name) {
    auto* a = dynamic_cast<const Apply*>(&e);
    return a && a->op().name() == name ? a : nullptr;
}

// A literal for v. Zero is always the plain Constant 0 (never neg(0)).
ExprPtr number(double v) { return v == 0.0 ? ExprPtr(std::make_unique<Constant>(0.0)) : build::num(v); }

ExprPtr simplify_apply(const Operator& op, std::vector<ExprPtr> k);

// Euler's formula where it gives an exact value: exp(a + b i) = e^a (cos b + i sin b) when cos b and sin b are exact,
// as at the multiples of pi/6 and pi/4 (exp(i pi) = -1, Euler's identity). nullptr otherwise.
ExprPtr euler_exact(const Expression& exponent) {
    if (!has_imaginary_unit(exponent)) return nullptr;
    std::vector<ExprPtr> arg;
    arg.push_back(exponent.clone());
    const ExprPtr e = std::make_unique<Apply>(Signature::standard().get("exp"), std::move(arg));
    ExprPtr value;
    try {
        value = rectangular(*e);
    } catch (const std::invalid_argument&) {
        return nullptr;
    }
    std::function<bool(const Expression&)> trig = [&](const Expression& x) {
        auto* a = dynamic_cast<const Apply*>(&x);
        if (!a) return false;
        if (a->op().name() == "cos" || a->op().name() == "sin") return true;
        for (const auto& c : a->args())
            if (trig(*c)) return true;
        return false;
    };
    return trig(*value) ? nullptr : std::move(value);
}

// Build op(args) through the rules (used when a rule creates a smaller node that may simplify further).
ExprPtr make(const char* name, std::vector<ExprPtr> args) {
    return simplify_apply(Signature::standard().get(name), std::move(args));
}
ExprPtr make1(const char* name, ExprPtr a) {
    std::vector<ExprPtr> v;
    v.push_back(std::move(a));
    return make(name, std::move(v));
}
ExprPtr make2(const char* name, ExprPtr a, ExprPtr b) {
    std::vector<ExprPtr> v;
    v.push_back(std::move(a));
    v.push_back(std::move(b));
    return make(name, std::move(v));
}

// The operand of a one-argument node, copied.
ExprPtr inner(const Apply* neg_node) { return neg_node->args()[0]->clone(); }

ExprPtr keep(const Operator& op, std::vector<ExprPtr> k) { return std::make_unique<Apply>(op, std::move(k)); }

// The imaginary unit's powers repeat with period 4: i^n is 1, i, -1, -i as n mod 4 is 0, 1, 2, 3.
ExprPtr power_of_i(long long n) {
    switch (((n % 4) + 4) % 4) {
        case 0: return number(1);
        case 1: return build::imaginary();
        case 2: return number(-1);
        default: return build::neg(build::imaginary());
    }
}

// x if e is i·x or x·i, with `alone` set when e is i itself; nullptr if i isn't a factor at the top.
const Expression* times_i(const Expression& e, bool& alone) {
    alone = false;
    if (as_op(e, "i")) {
        alone = true;
        return &e;
    }
    if (auto* m = as_op(e, "mul")) {
        if (as_op(*m->args()[1], "i")) return m->args()[0].get();
        if (as_op(*m->args()[0], "i")) return m->args()[1].get();
    }
    return nullptr;
}

// Replace op(k) by the number v, unless v is not finite (then the expression stays as written).
ExprPtr fold_to(double v, const Operator& op, std::vector<ExprPtr> k) {
    return std::isfinite(v) ? number(v) : keep(op, std::move(k));
}

// The fraction as an expression: an integer, (p / q), or the negation of one; nullptr if it isn't exact in doubles.
ExprPtr fraction(const Rational& r) {
    const double limit = 9007199254740992.0;
    const double num = std::fabs(static_cast<double>(r.num())), den = static_cast<double>(r.den());
    if (num > limit || den > limit) return nullptr;
    if (r.is_integer()) return number(static_cast<double>(r.num()));
    ExprPtr q = build::div(build::num(num), build::num(den));
    return r.num() < 0 ? build::neg(std::move(q)) : std::move(q);
}

// Exact arithmetic when a proper fraction is involved (1/3 + 1/6 = 1/2); nullptr if it doesn't apply.
ExprPtr fold_fractions(const std::string& op, const std::vector<ExprPtr>& k) {
    Rational x, y;
    if (k.size() != 2 || !fraction_value(*k[0], x) || !fraction_value(*k[1], y)) return nullptr;
    try {
        if (op == "div") return y == Rational(0) ? nullptr : fraction(x / y);
        if (x.is_integer() && y.is_integer()) return nullptr;   // plain integers are folded below
        if (op == "add") return fraction(x + y);
        if (op == "sub") return fraction(x - y);
        if (op == "mul") return fraction(x * y);
    } catch (const std::out_of_range&) {
        // doesn't fit: leave it as written
    }
    return nullptr;
}

// Truth values and sets; nullptr if no identity applies (then k is untouched).
ExprPtr simplify_logic_and_sets(const std::string& name, std::vector<ExprPtr>& k) {
    auto is = [&](std::size_t i, const char* op) { return as_op(*k[i], op) != nullptr; };
    if (name == "and" || name == "or" || name == "union" || name == "intersection") {
        const bool conj = name == "and", disj = name == "or", uni = name == "union";
        const char* unit = conj ? "true" : disj ? "false" : uni ? "empty_set" : "universe";   // unit op p = p
        const char* zero = conj ? "false" : disj ? "true" : uni ? "universe" : "empty_set";   // zero op p = zero
        if (is(0, zero)) return std::move(k[0]);
        if (is(1, zero)) return std::move(k[1]);
        if (is(0, unit)) return std::move(k[1]);
        if (is(1, unit) || k[0]->equals(*k[1])) return std::move(k[0]);
    } else if (name == "difference") {
        if (is(0, "empty_set") || is(1, "universe") || k[0]->equals(*k[1])) return build::empty_set();
        if (is(1, "empty_set")) return std::move(k[0]);
    } else if (name == "not") {
        if (is(0, "true")) return build::boolean(false);
        if (is(0, "false")) return build::boolean(true);
        if (auto* twice = as_op(*k[0], "not")) return inner(twice);
    } else if (name == "complement") {
        if (is(0, "empty_set")) return build::reals();
        if (is(0, "universe")) return build::empty_set();
        if (auto* twice = as_op(*k[0], "complement")) return inner(twice);
    } else if (name == "if" || name == "if_bool" || name == "if_set") {
        if (is(0, "true")) return std::move(k[1]);
        if (is(0, "false")) return std::move(k[2]);
        if (k[1]->equals(*k[2])) return std::move(k[1]);
    }
    return nullptr;
}

// log(p) / log(q) for positive rationals p, q, when it is a rational m/n: then p^n = q^m exactly (log(8)/log(2) = 3,
// log(4)/log(8) = 2/3). The candidate comes from the floating-point ratio, and is accepted only if the powers agree
// exactly, so a near miss never becomes a wrong exact answer.
ExprPtr exact_log_ratio(const Expression& top, const Expression& bottom) {
    const Apply* lp = as_op(top, "log");
    const Apply* lq = as_op(bottom, "log");
    Rational p, q;
    if (!lp || !lq || !fraction_value(*lp->args()[0], p) || !fraction_value(*lq->args()[0], q)) return nullptr;
    if (!(Rational(0) < p) || !(Rational(0) < q) || q == Rational(1)) return nullptr;
    const double r = std::log(p.to_double()) / std::log(q.to_double());
    for (long long n = 1; n <= 12; ++n) {
        const double m = std::round(r * n);
        if (std::fabs(r * n - m) > 1e-9 || std::fabs(m) > 64) continue;
        try {
            if (p.pow(n) == q.pow(static_cast<long long>(m))) return fraction(Rational(static_cast<long long>(m), n));
        } catch (const std::exception&) {   // too large to check exactly: leave the quotient as it is
            return nullptr;
        }
    }
    return nullptr;
}

// Exact values of the inverse trigonometric functions at the standard arguments: a small table, parsed and
// simplified once so that its arguments are in the same form simplify produces (sqrt(2) / 2, (1 / 2), ...).
const std::vector<std::pair<ExprPtr, ExprPtr>>& inverse_trig_table(const std::string& name) {
    static const std::map<std::string, std::vector<std::pair<ExprPtr, ExprPtr>>> tables = [] {
        const std::map<std::string, std::vector<std::pair<const char*, const char*>>> text = {
            {"asin", {{"0", "0"}, {"1/2", "pi/6"}, {"sqrt(2)/2", "pi/4"}, {"sqrt(3)/2", "pi/3"}, {"1", "pi/2"},
                      {"-1/2", "-pi/6"}, {"-sqrt(2)/2", "-pi/4"}, {"-sqrt(3)/2", "-pi/3"}, {"-1", "-pi/2"}}},
            {"acos", {{"1", "0"}, {"sqrt(3)/2", "pi/6"}, {"sqrt(2)/2", "pi/4"}, {"1/2", "pi/3"}, {"0", "pi/2"},
                      {"-1/2", "2*pi/3"}, {"-sqrt(2)/2", "3*pi/4"}, {"-sqrt(3)/2", "5*pi/6"}, {"-1", "pi"}}},
            {"atan", {{"0", "0"}, {"sqrt(3)/3", "pi/6"}, {"1", "pi/4"}, {"sqrt(3)", "pi/3"},
                      {"-sqrt(3)/3", "-pi/6"}, {"-1", "-pi/4"}, {"-sqrt(3)", "-pi/3"}}},
        };
        std::map<std::string, std::vector<std::pair<ExprPtr, ExprPtr>>> out;
        parse::Parser parser;
        for (const auto& f : text)
            for (const auto& row : f.second)
                out[f.first].emplace_back(simplify(*parser.parse(row.first)), simplify(*parser.parse(row.second)));
        return out;
    }();
    static const std::vector<std::pair<ExprPtr, ExprPtr>> none;
    auto it = tables.find(name);
    return it == tables.end() ? none : it->second;
}

// Whether `e` mentions the constant pi.
bool mentions_pi(const Expression& e) {
    auto* a = dynamic_cast<const Apply*>(&e);
    if (!a) return false;
    if (a->op().name() == "pi") return true;
    for (const auto& child : a->args())
        if (mentions_pi(*child)) return true;
    return false;
}

// Exact values of sin, cos and tan at the multiples of pi/6 and pi/4, the forward counterpart of the inverse table
// above. The argument must be a closed expression in pi (pi / 3, 5 * pi / 4, -pi); it is located on the circle
// numerically, in steps of 15 degrees, and only exact steps are taken. Returns nullptr otherwise (and for tan where
// it is undefined).
ExprPtr exact_trig(const std::string& name, const Expression& arg) {
    if (name != "sin" && name != "cos" && name != "tan") return nullptr;
    if (!mentions_pi(arg) || dynamic_cast<const Bind*>(&arg)) return nullptr;
    double v;
    try {
        v = evaluate_real(arg);   // throws on a variable, so only closed arguments get here
    } catch (const std::exception&) {
        return nullptr;
    }
    const double steps = v / std::acos(-1.0) * 12;   // the angle in units of 15 degrees
    const double m = std::round(steps);
    if (std::fabs(steps - m) > 1e-9 || std::fabs(m) > 1e9) return nullptr;
    const long long k = ((static_cast<long long>(m) % 24) + 24) % 24;
    if (k % 2 != 0 && k % 3 != 0) return nullptr;   // 15, 75, ... degrees: not tabled
    // sin at 0, 15, ..., 165 degrees (odd multiples of 15 other than 45 and 135 are never looked up); the rest of
    // the circle follows from sin(t + 180) = -sin(t), cos(t) = sin(t + 90), and tan = sin / cos.
    static const std::vector<ExprPtr> sin_table = [] {
        const char* text[12] = {"0", "", "1/2", "sqrt(2)/2", "sqrt(3)/2", "", "1", "", "sqrt(3)/2", "sqrt(2)/2", "1/2", ""};
        std::vector<ExprPtr> out;
        parse::Parser parser;
        for (const char* t : text) out.push_back(*t ? simplify(*parser.parse(t)) : nullptr);
        return out;
    }();
    static const std::vector<ExprPtr> tan_table = [] {
        const char* text[12] = {"0", "", "sqrt(3)/3", "1", "sqrt(3)", "", "", "", "-sqrt(3)", "-1", "-sqrt(3)/3", ""};
        std::vector<ExprPtr> out;
        parse::Parser parser;
        for (const char* t : text) out.push_back(*t ? simplify(*parser.parse(t)) : nullptr);
        return out;
    }();
    auto sine = [&](long long at) -> ExprPtr {
        at %= 24;
        if (at % 12 == 0) return number(0);
        ExprPtr value = sin_table[at % 12]->clone();
        return at < 12 ? std::move(value) : simplify(*build::neg(std::move(value)));
    };
    if (name == "sin") return sine(k);
    if (name == "cos") return sine(k + 6);
    if (k % 12 == 6) return nullptr;   // tan(pi/2) is undefined
    return tan_table[k % 12]->clone();
}

// sqrt of a rational that is a perfect square: sqrt(4) = 2, sqrt(9/4) = 3/2.
ExprPtr exact_sqrt(const Expression& arg) {
    Rational q;
    if (!fraction_value(arg, q) || q < Rational(0)) return nullptr;
    auto root = [](long long n, long long& r) {
        r = static_cast<long long>(std::llround(std::sqrt(static_cast<double>(n))));
        for (long long c = std::max(0LL, r - 1); c <= r + 1; ++c)
            if (c * c == n) return r = c, true;
        return false;
    };
    long long rn, rd;
    if (!root(q.num(), rn) || !root(q.den(), rd)) return nullptr;
    return fraction(Rational(rn, rd));
}

// base^(p/q) for non-negative rationals, when the q-th root is rational: 4^(3/2) = 8, (8/27)^(1/3) = 2/3, 0^(3/2) = 0.
ExprPtr exact_power(const Expression& base, const Expression& exponent) {
    Rational x, y;
    if (!fraction_value(base, x) || !fraction_value(exponent, y)) return nullptr;
    if (y.is_integer()) {   // (1/2)^2 = 1/4; whole numbers are folded by the caller
        if (x.is_integer() || y.num() > 64 || y.num() < -64) return nullptr;
        try {
            return fraction(x.pow(y.num()));
        } catch (const std::exception&) {
            return nullptr;
        }
    }
    if (x < Rational(0) || y.den() > 64) return nullptr;
    if (x == Rational(0)) return Rational(0) < y ? number(0) : nullptr;
    auto root = [&](long long n, long long& r) {   // the exact q-th root, checked in integers
        r = std::llround(std::pow(static_cast<double>(n), 1.0 / static_cast<double>(y.den())));
        try {
            return Rational(r).pow(y.den()) == Rational(n);
        } catch (const std::exception&) {   // out of range: not a root
            return false;
        }
    };
    long long rn, rd;
    if (!root(x.num(), rn) || !root(x.den(), rd)) return nullptr;
    try {
        return fraction(Rational(rn, rd).pow(y.num()));
    } catch (const std::exception&) {
        return nullptr;
    }
}

// exp(e) for e = c log(u), up to a sign: u^c or 1 / u^c; nullptr for anything else.
ExprPtr exp_of_log(const Expression& e) {
    if (auto* minus = as_op(e, "neg")) {
        ExprPtr positive = exp_of_log(*minus->args()[0]);
        return positive ? simplify(*build::div(number(1), std::move(positive))) : nullptr;
    }
    if (auto* l = as_op(e, "log")) return inner(l);
    if (auto* m = as_op(e, "mul")) {
        double c;
        auto* l = as_op(*m->args()[1], "log");
        if (l && literal_value(*m->args()[0], c)) return simplify(*build::pow(inner(l), m->args()[0]->clone()));
    }
    return nullptr;
}

ExprPtr simplify_apply(const Operator& op, std::vector<ExprPtr> k) {
    if (ExprPtr folded = fold_fractions(op.name(), k)) return folded;
    if (ExprPtr simpler = simplify_logic_and_sets(op.name(), k)) return simpler;
    const std::string& n = op.name();
    double a = 0, b = 0;
    const bool la = !k.empty() && literal_value(*k[0], a);
    const bool lb = k.size() > 1 && literal_value(*k[1], b);

    if ((n == "lt" || n == "le" || n == "gt" || n == "ge" || n == "eq" || n == "ne") && k.size() == 2) {
        // A comparison of two numbers is decided: exactly for fractions, else as the doubles they are.
        int c = 0;
        Rational p, q;
        if (fraction_value(*k[0], p) && fraction_value(*k[1], q)) c = p < q ? -1 : (q < p ? 1 : 0);
        else if (la && lb) c = a < b ? -1 : (b < a ? 1 : 0);
        else {
            // -x = 0 is x = 0 (and the same for !=), which is how conditions on a parameter read best.
            if ((n == "eq" || n == "ne") && lb && b == 0)
                if (auto* na = as_op(*k[0], "neg")) return make2(n.c_str(), inner(na), std::move(k[1]));
            if ((n == "lt" || n == "le" || n == "gt" || n == "ge") && lb && b == 0)   // -x >= 0 is x <= 0
                if (auto* na = as_op(*k[0], "neg"))
                    return make2(n == "lt" ? "gt" : n == "le" ? "ge" : n == "gt" ? "lt" : "le", inner(na), std::move(k[1]));
            return keep(op, std::move(k));
        }
        const bool r = n == "lt" ? c < 0 : n == "le" ? c <= 0 : n == "gt" ? c > 0 : n == "ge" ? c >= 0 : n == "eq" ? c == 0 : c != 0;
        return build::boolean(r);
    }
    if (n == "add") {
        if (la && lb) return fold_to(a + b, op, std::move(k));
        if (la && a == 0) return std::move(k[1]);
        if (lb && b == 0) return std::move(k[0]);
        if (auto* nb = as_op(*k[1], "neg")) return make2("sub", std::move(k[0]), inner(nb));   // x + (-y) = x - y
        if (auto* na = as_op(*k[0], "neg")) return make2("sub", std::move(k[1]), inner(na));   // (-x) + y = y - x
    } else if (n == "sub") {
        if (la && lb) return fold_to(a - b, op, std::move(k));
        if (lb && b == 0) return std::move(k[0]);
        if (la && a == 0) return make1("neg", std::move(k[1]));
        if (k[0]->equals(*k[1])) return number(0);
        if (auto* nb = as_op(*k[1], "neg")) return make2("add", std::move(k[0]), inner(nb));   // x - (-y) = x + y
    } else if (n == "mul") {
        if (la && lb) return fold_to(a * b, op, std::move(k));
        if ((la && a == 0) || (lb && b == 0)) return number(0);
        if (la && a == 1) return std::move(k[1]);
        if (lb && b == 1) return std::move(k[0]);
        if (la && a == -1) return make1("neg", std::move(k[1]));
        if (lb && b == -1) return make1("neg", std::move(k[0]));
        auto* na = as_op(*k[0], "neg");
        auto* nb = as_op(*k[1], "neg");
        bool ia = false, ib = false;                                                            // (x i)(y i) = -(x y)
        const Expression* xa = times_i(*k[0], ia);
        const Expression* xb = times_i(*k[1], ib);
        if (xa && xb) {
            if (ia && ib) return number(-1);
            if (ia) return make1("neg", xb->clone());
            if (ib) return make1("neg", xa->clone());
            return make1("neg", make2("mul", xa->clone(), xb->clone()));
        }
        if (na && nb) return make2("mul", inner(na), inner(nb));                               // (-x)(-y) = xy
        if (na) return make1("neg", make2("mul", inner(na), std::move(k[1])));                 // (-x)y = -(xy)
        if (nb) return make1("neg", make2("mul", std::move(k[0]), inner(nb)));
    } else if (n == "div") {
        if (la && lb && b != 0 && std::fmod(a, b) == 0) return fold_to(a / b, op, std::move(k));   // exact quotients only
        if (lb && b == 1) return std::move(k[0]);
        if (lb && b == -1) return make1("neg", std::move(k[0]));
        if (la && a == 0 && !(lb && b == 0)) return number(0);                           // 0 / x = 0
        if (!la && k[0]->equals(*k[1])) return number(1);                                      // x / x = 1
        if (as_op(*k[1], "i")) return make1("neg", make2("mul", std::move(k[0]), build::imaginary()));   // x / i = -x i
        if (auto* d = as_op(*k[1], "div"))                                                    // a / (1 / b) = a b
            if (double one; literal_value(*d->args()[0], one) && one == 1)
                return simplify(*build::mul(std::move(k[0]), d->args()[1]->clone()));
        if (ExprPtr r = exact_log_ratio(*k[0], *k[1])) return r;                               // log(8) / log(2) = 3
        auto* na = as_op(*k[0], "neg");
        auto* nb = as_op(*k[1], "neg");
        if (na && nb) return make2("div", inner(na), inner(nb));
        if (na) return make1("neg", make2("div", inner(na), std::move(k[1])));
        if (nb) return make1("neg", make2("div", std::move(k[0]), inner(nb)));
    } else if (n == "pow") {
        if (lb && b == 0) return number(1);
        if (lb && b == 1) return std::move(k[0]);
        if (la && a == 1) return number(1);
        if (la && lb && b > 0 && b <= 64 && b == std::floor(b)) return fold_to(std::pow(a, b), op, std::move(k));
        if (la && a == 0 && lb && b > 0) return number(0);
        if (ExprPtr exact = exact_power(*k[0], *k[1])) return exact;                          // 4^(3/2) = 8
        if (lb && b == 2)
            if (auto* r = as_op(*k[0], "sqrt")) return inner(r);                               // sqrt(u)^2 = u
        if (lb && b == std::floor(b) && std::fabs(b) <= 1e15 && as_op(*k[0], "i"))            // i^2 = -1, i^3 = -i, ...
            return power_of_i(static_cast<long long>(b));
        if (as_op(*k[0], "i"))                                                                  // i^(-n): a neg literal
            if (auto* m = as_op(*k[1], "neg"); m && dynamic_cast<const Constant*>(m->args()[0].get())) {
                const double v = static_cast<const Constant&>(*m->args()[0]).value();
                if (v == std::floor(v) && v <= 1e15) return power_of_i(-static_cast<long long>(v));
            }
        if (lb && b >= 1 && b <= 64 && b == std::floor(b))
            if (auto* m = as_op(*k[0], "neg")) {                                                // (-u)^2 = u^2, (-u)^3 = -(u^3)
                ExprPtr power = make2("pow", inner(m), std::move(k[1]));
                return std::fmod(b, 2) == 0 ? std::move(power) : make1("neg", std::move(power));
            }
    } else if (n == "neg") {
        if (la) return number(-a);                                              // -(3) stays neg(3); -(neg 3) becomes 3
        if (auto* nn = as_op(*k[0], "neg")) return inner(nn);                   // -(-x) = x
    } else if (n == "log" && as_op(*k[0], "e")) {
        return number(1);                                                       // log(e) = 1
    } else if (n == "log" && as_op(*k[0], "exp")) {
        return inner(as_op(*k[0], "exp"));                                      // log(exp(u)) = u
    } else if (ExprPtr exact = n == "exp" ? euler_exact(*k[0]) : nullptr) {
        return exact;                                                           // exp(i pi) = -1, exp(i pi / 3) = 1/2 + sqrt(3)/2 i
    } else if (ExprPtr power = n == "exp" ? exp_of_log(*k[0]) : nullptr) {
        return power;                                                           // exp(2 log(u)) = u^2, exp(-log(u)) = 1 / u
    } else if (n == "exp" && la && a == 1) {
        return build::euler();                                                  // exp(1) = e
    } else if ((n == "cos" || n == "cosh") && as_op(*k[0], "neg")) {
        return make1(n.c_str(), inner(as_op(*k[0], "neg")));                    // cos(-u) = cos(u): even
    } else if ((n == "sin" || n == "tan" || n == "sinh") && as_op(*k[0], "neg")) {
        return make1("neg", make1(n.c_str(), inner(as_op(*k[0], "neg"))));     // sin(-u) = -sin(u): odd
    } else if (n == "abs" && as_op(*k[0], "i")) {
        return number(1);                                                       // |i| = 1
    } else if (n == "abs" && (as_op(*k[0], "e") || as_op(*k[0], "pi") || as_op(*k[0], "exp") || as_op(*k[0], "abs"))) {
        return std::move(k[0]);                                                 // |u| = u where u is never negative
    } else if (n == "asin" || n == "acos" || n == "atan") {
        for (const auto& row : inverse_trig_table(n))
            if (row.first->equals(*k[0])) return row.second->clone();
    } else if (ExprPtr exact = k.size() == 1 ? exact_trig(n, *k[0]) : nullptr) {
        return exact;                                                           // sin(pi / 6) = 1 / 2
    } else if (n == "sqrt" && (la || as_op(*k[0], "div"))) {
        if (ExprPtr exact = exact_sqrt(*k[0])) return exact;                    // sqrt(9 / 4) = 3 / 2
        if (la && a == 1) return number(1);
    } else if (la) {
        // exact values of elementary functions
        if ((n == "sin" || n == "tan" || n == "sqrt" || n == "sinh") && a == 0) return number(0);
        if ((n == "cos" || n == "exp" || n == "cosh") && a == 0) return number(1);
        if (n == "log" && a == 1) return number(0);
        if (n == "sqrt" && a == 1) return number(1);
        if (n == "abs") return number(std::fabs(a));
    }
    return keep(op, std::move(k));
}

} // namespace

ExprPtr simplify(const Expression& expr) {
    if (auto* a = dynamic_cast<const Apply*>(&expr)) {
        std::vector<ExprPtr> kids;
        kids.reserve(a->args().size());
        for (const auto& child : a->args()) kids.push_back(simplify(*child));
        return simplify_apply(a->op(), std::move(kids));
    }
    if (auto* b = dynamic_cast<const Bind*>(&expr)) {
        std::vector<ExprPtr> operands;
        operands.reserve(b->operands().size());
        for (const auto& o : b->operands()) operands.push_back(simplify(*o));
        double v;
        if (b->op().name() == "integral" && literal_value(*operands[2], v) && v == 0) return number(0);
        return std::make_unique<Bind>(b->op(), b->variable().name(), std::move(operands));
    }
    return expr.clone();
}

namespace {

// A sum, as terms coefficient * base; a base that is nullptr stands for 1 (the constant term).
struct Term {
    Rational coefficient;
    ExprPtr base;
};

// A product of powers: base^exponent.
struct Factor {
    ExprPtr base;
    Rational exponent;
};

bool as_rational(const Expression& e, Rational& out) {
    double v;
    if (fraction_value(e, out)) return true;
    if (!literal_value(e, v)) return false;
    out = Rational::from_decimal(v);
    return true;
}

// A literal for r. Fractions from decimals (0.5) come back as fractions (1 / 2), which is the same number.
ExprPtr rational_literal(const Rational& r) {
    ExprPtr e = fraction(r);
    if (!e) throw std::out_of_range("literal too large");
    return e;
}

ExprPtr combine(const Expression& e);

void add_factor(std::vector<Factor>& factors, ExprPtr base, const Rational& exponent) {
    for (Factor& f : factors)
        if (f.base->equals(*base)) {
            f.exponent = f.exponent + exponent;
            return;
        }
    factors.push_back({std::move(base), exponent});
}

// Multiply `e` into coefficient * factors. `e` is already combined below this level.
void collect_factors(const Expression& e, Rational& coefficient, std::vector<Factor>& factors) {
    Rational r;
    if (as_rational(e, r)) {
        coefficient = coefficient * r;
        return;
    }
    if (auto* m = as_op(e, "mul")) {
        for (const auto& a : m->args()) collect_factors(*a, coefficient, factors);
    } else if (auto* n = as_op(e, "neg")) {
        coefficient = -coefficient;
        collect_factors(*n->args()[0], coefficient, factors);
    } else if (auto* d = as_op(e, "div"); d && as_rational(*d->args()[1], r) && r != Rational(0)) {
        coefficient = coefficient / r;
        collect_factors(*d->args()[0], coefficient, factors);
    } else if (auto* p = as_op(e, "pow"); p && as_rational(*p->args()[1], r) && r.is_integer()) {
        add_factor(factors, p->args()[0]->clone(), r);
    } else {
        add_factor(factors, e.clone(), Rational(1));
    }
}

ExprPtr rebuild_product(std::vector<Factor> factors) {   // nullptr for an empty product
    // A fixed order, so that x*y and y*x are recognised as the same product.
    std::sort(factors.begin(), factors.end(), [](const Factor& a, const Factor& b) { return a.base->toString() < b.base->toString(); });
    ExprPtr out;
    for (Factor& f : factors) {
        if (f.exponent == Rational(0)) continue;
        ExprPtr power = f.exponent == Rational(1) ? std::move(f.base) : build::pow(std::move(f.base), rational_literal(f.exponent));
        out = out ? build::mul(std::move(out), std::move(power)) : std::move(power);
    }
    return out;
}

void collect_terms(const Expression& e, const Rational& scale, std::vector<Term>& terms) {
    if (auto* a = as_op(e, "add")) {
        collect_terms(*a->args()[0], scale, terms);
        collect_terms(*a->args()[1], scale, terms);
        return;
    }
    if (auto* s = as_op(e, "sub")) {
        collect_terms(*s->args()[0], scale, terms);
        collect_terms(*s->args()[1], -scale, terms);
        return;
    }
    if (auto* n = as_op(e, "neg")) {
        collect_terms(*n->args()[0], -scale, terms);
        return;
    }
    Rational coefficient = scale;
    std::vector<Factor> factors;
    collect_factors(e, coefficient, factors);
    ExprPtr base = rebuild_product(std::move(factors));
    for (Term& t : terms)
        if ((!t.base && !base) || (t.base && base && t.base->equals(*base))) {
            t.coefficient = t.coefficient + coefficient;
            return;
        }
    terms.push_back({coefficient, std::move(base)});
}

ExprPtr combine(const Expression& e) {
    if (auto* b = dynamic_cast<const Bind*>(&e)) {
        std::vector<ExprPtr> operands;
        for (const auto& o : b->operands()) operands.push_back(combine(*o));
        return std::make_unique<Bind>(b->op(), b->variable().name(), std::move(operands));
    }
    auto* a = dynamic_cast<const Apply*>(&e);
    if (!a) return e.clone();
    std::vector<ExprPtr> kids;
    for (const auto& child : a->args()) kids.push_back(combine(*child));
    ExprPtr node = simplify_apply(a->op(), std::move(kids));
    bool arithmetic = false;
    for (const char* op : {"add", "sub", "neg", "mul", "div"}) arithmetic = arithmetic || as_op(*node, op);
    if (!arithmetic) return node;

    std::vector<Term> terms;
    try {
        collect_terms(*node, Rational(1), terms);
        // Constants go last, as they are usually written.
        std::stable_partition(terms.begin(), terms.end(), [](const Term& t) { return t.base != nullptr; });
        // Start with a positive term if there is one: simplify writes -a + b as b - a, and the two must agree.
        auto positive = std::find_if(terms.begin(), terms.end(), [](const Term& t) { return t.base && Rational(0) < t.coefficient; });
        if (positive != terms.end()) std::rotate(terms.begin(), positive, positive + 1);
        ExprPtr out;
        for (Term& t : terms) {
            if (t.coefficient == Rational(0)) continue;
            const bool negative = t.coefficient < Rational(0);
            const Rational size = negative ? -t.coefficient : t.coefficient;
            ExprPtr term = !t.base ? rational_literal(size)
                         : size == Rational(1) ? std::move(t.base)
                         : build::mul(rational_literal(size), std::move(t.base));
            if (!out) out = negative ? build::neg(std::move(term)) : std::move(term);
            else out = negative ? build::sub(std::move(out), std::move(term)) : build::add(std::move(out), std::move(term));
        }
        return out ? std::move(out) : number(0);
    } catch (const std::out_of_range&) {
        return node;   // a coefficient doesn't fit exactly: leave this sum as it was
    }
}
} // namespace

ExprPtr combine_like_terms(const Expression& expr) { return combine(*simplify(expr)); }

} // namespace core
} // namespace cppmath
