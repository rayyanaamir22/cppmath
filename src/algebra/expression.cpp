/**
 * @file expression.cpp
 * @brief Conversions between polynomials and core expressions.
 */
#include "cppmath/algebra/expression.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Variable.hpp"
#include "cppmath/core/Evaluate.hpp"
#include "cppmath/core/Interpretation.hpp"
#include "cppmath/utils/format.hpp"
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>

namespace cppmath {
namespace algebra {

namespace {
using core::ExprPtr;
namespace b = core::build;

const double MAX_EXPONENT = 1000;

[[noreturn]] void not_polynomial(const core::Expression& e, const std::string& var) {
    throw std::invalid_argument("not a polynomial in " + var + ": " + e.toString());
}

double numeric_value(const core::Expression& e) {
    try {
        return core::evaluate_real(e);
    } catch (const std::out_of_range& error) {   // an unbound variable, or an operator with no real value
        throw std::invalid_argument("not a numeric constant: " + e.toString() + " (" + error.what() + ")");
    }
}

bool is_number(const core::Expression& e, double v) {
    auto* c = dynamic_cast<const core::Constant*>(&e);
    return c && c->value() == v;
}

/**
 * An expression used as a coefficient, so that Polynomial<Symbolic> is a polynomial over expressions.
 * Every operation simplifies, so obvious cancellations (a - a) reach the literal 0. Equality is
 * structural: a coefficient that is zero in disguise, such as a*b - b*a, stays as written.
 * Expressions are immutable, so copies share one tree.
 */
class Symbolic {
public:
    explicit Symbolic(int v) : e_(b::num(v)) {}
    explicit Symbolic(const core::Expression& e) : e_(core::simplify(e)) {}
    const core::Expression& expr() const { return *e_; }
    Symbolic operator+(const Symbolic& o) const { return Symbolic(*b::add(e_->clone(), o.e_->clone())); }
    Symbolic operator-(const Symbolic& o) const { return Symbolic(*b::sub(e_->clone(), o.e_->clone())); }
    Symbolic operator*(const Symbolic& o) const { return Symbolic(*b::mul(e_->clone(), o.e_->clone())); }
    Symbolic operator/(const Symbolic& o) const {
        // simplify keeps 0/y, because it is undefined at y = 0. Here the whole expression was divided
        // by y, so it was undefined there anyway, and 0/y is just an absent term.
        if (*this == Symbolic(0)) return *this;
        return Symbolic(*b::div(e_->clone(), o.e_->clone()));
    }
    Symbolic operator-() const { return Symbolic(*b::neg(e_->clone())); }
    bool operator==(const Symbolic& o) const { return e_->equals(*o.e_); }

private:
    std::shared_ptr<const core::Expression> e_;
};

using number_theory::BigInteger;
using number_theory::BigRational;
} // namespace

number_theory::BigRational exact_value(const core::Expression& expr);

namespace {

// The exact value of decimal text such as "0.1", "-2.5e-3" or "7": the digits as an integer, over a power of 10.
BigRational decimal_value(const std::string& text) {
    std::string digits;
    long long exponent = 0;
    std::size_t i = 0;
    const bool negative = !text.empty() && text[0] == '-';
    if (negative || (!text.empty() && text[0] == '+')) ++i;
    bool after_point = false;
    for (; i < text.size() && text[i] != 'e' && text[i] != 'E'; ++i) {
        if (text[i] == '.') { after_point = true; continue; }
        digits += text[i];
        if (after_point) --exponent;
    }
    if (i < text.size()) exponent += std::stoll(text.substr(i + 1));
    BigInteger value(digits.empty() ? "0" : digits);
    if (negative) value = -value;
    const BigInteger scale = BigInteger(10).pow(static_cast<unsigned>(exponent < 0 ? -exponent : exponent));
    return exponent < 0 ? BigRational(value, scale) : BigRational(value * scale);
}

// + - * / and integer powers over BigRational; anything else (pi, sin, ...) is undefined, so evaluate throws.
const core::Interpretation<BigRational>& exact_interpretation() {
    static const core::Interpretation<BigRational> interp = [] {
        using Args = std::vector<BigRational>;
        core::Interpretation<BigRational> r([](double v) {
            if (!std::isfinite(v)) throw std::invalid_argument("not a finite number");
            return decimal_value(utils::format_number(v));
        });
        r.define("add", [](const Args& a) { return a[0] + a[1]; });
        r.define("sub", [](const Args& a) { return a[0] - a[1]; });
        r.define("mul", [](const Args& a) { return a[0] * a[1]; });
        r.define("div", [](const Args& a) {
            if (a[1].sign() == 0) throw std::invalid_argument("division by zero");
            return a[0] / a[1];
        });
        r.define("neg", [](const Args& a) { return -a[0]; });
        r.define("pow", [](const Args& a) {
            if (!a[1].is_integer() || !a[1].numerator().fits_long_long() || a[1].numerator().abs() > BigInteger(10000))
                throw std::invalid_argument("not an integer exponent");
            const long long n = a[1].numerator().to_long_long();
            if (n < 0 && a[0].sign() == 0) throw std::invalid_argument("division by zero");
            BigRational result(1);
            for (long long k = 0; k < (n < 0 ? -n : n); ++k) result = result * a[0];
            return n < 0 ? BigRational(1) / result : result;
        });
        return r;
    }();
    return interp;
}

double constant_coefficient(const core::Expression& e, double*) { return numeric_value(e); }
BigRational constant_coefficient(const core::Expression& e, BigRational*) { return exact_value(e); }
Symbolic constant_coefficient(const core::Expression& e, Symbolic*) { return Symbolic(e); }

// Shared by from_expression (T = double) and collect (T = Symbolic).
template <class T>
Polynomial<T> convert(const core::Expression& e, const std::string& var) {
    using P = Polynomial<T>;
    if (!core::contains_variable(e, var)) {
        if (e.sort() != core::Sort::Real()) not_polynomial(e, var);
        return P::constant(constant_coefficient(e, static_cast<T*>(nullptr)));
    }
    if (dynamic_cast<const core::Variable*>(&e)) {
        if (e.sort() != core::Sort::Real()) not_polynomial(e, var);
        return P::x();
    }
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) not_polynomial(e, var);   // a binder whose value depends on var
    const std::string& op = a->op().name();
    const auto& args = a->args();
    if (op == "neg") return -convert<T>(*args[0], var);
    if (op == "add") return convert<T>(*args[0], var) + convert<T>(*args[1], var);
    if (op == "sub") return convert<T>(*args[0], var) - convert<T>(*args[1], var);
    if (op == "mul") return convert<T>(*args[0], var) * convert<T>(*args[1], var);
    if (op == "div" && !core::contains_variable(*args[1], var)) {
        const T divisor = constant_coefficient(*args[1], static_cast<T*>(nullptr));
        if (divisor == T(0)) throw std::invalid_argument("division by zero: " + e.toString());
        std::vector<T> c;
        const P numerator = convert<T>(*args[0], var);   // named: coefficients() returns a reference into it
        for (const T& k : numerator.coefficients()) c.push_back(k / divisor);
        return P(std::move(c));
    }
    if (op == "pow" && core::free_variables(*args[1]).empty()) {
        const double n = numeric_value(*args[1]);
        if (n >= 0 && n <= MAX_EXPONENT && n == std::floor(n))
            return convert<T>(*args[0], var).pow(static_cast<unsigned int>(n));
    }
    not_polynomial(e, var);
}

// var^i, or nullptr for i = 0
ExprPtr power_of(const std::string& var, std::size_t i) {
    if (i == 0) return nullptr;
    return i == 1 ? b::var(var) : b::pow(b::var(var), b::num(static_cast<double>(i)));
}

// coefficient * power, writing 1 * x as x
ExprPtr term(ExprPtr coefficient, ExprPtr power) {
    if (!power) return coefficient;
    return is_number(*coefficient, 1) ? std::move(power) : b::mul(std::move(coefficient), std::move(power));
}
} // namespace

BigRational exact_value(const core::Expression& expr) {
    try {
        return core::evaluate(expr, exact_interpretation(), core::Environment<BigRational>());
    } catch (const std::out_of_range& error) {   // a variable, or an operator with no exact value
        throw std::invalid_argument("not a rational constant: " + expr.toString() + " (" + error.what() + ")");
    } catch (const std::invalid_argument& error) {
        throw std::invalid_argument("not a rational constant: " + expr.toString() + " (" + error.what() + ")");
    }
}

Polynomial<BigRational> to_rational_polynomial(const core::Expression& expr, const std::string& var) {
    return convert<BigRational>(expr, var);
}

Polynomial<double> from_expression(const core::Expression& expr, const std::string& var) {
    return convert<double>(expr, var);
}

ExprPtr to_expression(const Polynomial<double>& p, const std::string& var) {
    b::var(var);   // reject a bad name even when no term uses it
    ExprPtr out;
    for (std::size_t i = p.coefficients().size(); i-- > 0;) {
        const double c = p.coefficients()[i];
        if (c == 0) continue;
        // Signs go on the operator (a - 3x, not a + -3x), matching Polynomial::toString.
        ExprPtr t = term(b::num(std::fabs(c)), power_of(var, i));
        if (!out) out = c < 0 ? b::neg(std::move(t)) : std::move(t);
        else out = c < 0 ? b::sub(std::move(out), std::move(t)) : b::add(std::move(out), std::move(t));
    }
    return out ? std::move(out) : b::num(0);
}

ExprPtr collect(const core::Expression& expr, const std::string& var) {
    const Polynomial<Symbolic> p = convert<Symbolic>(expr, var);
    ExprPtr out;
    for (std::size_t i = p.coefficients().size(); i-- > 0;) {
        if (p.coefficients()[i] == Symbolic(0)) continue;
        ExprPtr c = p.coefficients()[i].expr().clone();
        // Move a leading minus sign onto the operator, as to_expression does.
        bool negative = false;
        if (auto* a = dynamic_cast<const core::Apply*>(c.get()))
            if (a->op().name() == "neg") {
                ExprPtr inner = a->args()[0]->clone();
                c = std::move(inner);
                negative = true;
            }
        ExprPtr t = term(std::move(c), power_of(var, i));
        if (!out) out = negative ? b::neg(std::move(t)) : std::move(t);
        else out = negative ? b::sub(std::move(out), std::move(t)) : b::add(std::move(out), std::move(t));
    }
    return out ? std::move(out) : b::num(0);
}

std::vector<ExprPtr> polynomial_coefficients(const core::Expression& expr, const std::string& var) {
    const Polynomial<Symbolic> p = convert<Symbolic>(expr, var);
    std::vector<ExprPtr> out;
    for (const Symbolic& c : p.coefficients()) out.push_back(c.expr().clone());
    return out;
}

namespace {
void add_into(LinearForm& into, const LinearForm& from, const BigRational& scale) {
    for (std::size_t i = 0; i < into.coefficients.size(); ++i) into.coefficients[i] = into.coefficients[i] + from.coefficients[i] * scale;
    into.constant = into.constant + from.constant * scale;
}

bool mentions(const core::Expression& e, const std::vector<std::string>& vars) {
    for (const auto& v : vars)
        if (core::contains_variable(e, v)) return true;
    return false;
}

LinearForm linear(const core::Expression& e, const std::vector<std::string>& vars) {
    LinearForm out{std::vector<BigRational>(vars.size(), BigRational(0)), BigRational(0)};
    if (!mentions(e, vars)) {   // a constant in these variables
        out.constant = exact_value(e);
        return out;
    }
    if (auto* v = dynamic_cast<const core::Variable*>(&e)) {
        const auto it = std::find(vars.begin(), vars.end(), v->name());
        out.coefficients[static_cast<std::size_t>(it - vars.begin())] = BigRational(1);
        return out;
    }
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) throw std::invalid_argument("not linear: " + e.toString());
    const std::string& op = a->op().name();
    const auto& args = a->args();
    if (op == "neg") {
        add_into(out, linear(*args[0], vars), BigRational(-1));
        return out;
    }
    if (op == "add" || op == "sub") {
        add_into(out, linear(*args[0], vars), BigRational(1));
        add_into(out, linear(*args[1], vars), BigRational(op == "add" ? 1 : -1));
        return out;
    }
    if (op == "mul" && !(mentions(*args[0], vars) && mentions(*args[1], vars))) {
        const bool left_constant = !mentions(*args[0], vars);
        add_into(out, linear(*args[left_constant ? 1 : 0], vars), exact_value(*args[left_constant ? 0 : 1]));
        return out;
    }
    if (op == "div" && !mentions(*args[1], vars)) {
        const BigRational d = exact_value(*args[1]);
        if (d.sign() == 0) throw std::invalid_argument("division by zero: " + e.toString());
        add_into(out, linear(*args[0], vars), BigRational(1) / d);
        return out;
    }
    if (op == "pow" && !mentions(*args[1], vars) && exact_value(*args[1]) == BigRational(1)) return linear(*args[0], vars);
    throw std::invalid_argument("not linear: " + e.toString());
}
} // namespace

LinearForm linear_coefficients(const core::Expression& expr, const std::vector<std::string>& vars) { return linear(expr, vars); }

namespace {
using RP = Polynomial<BigRational>;

RationalFunction reduced(RP n, RP d) {
    if (d.is_zero()) throw std::invalid_argument("division by zero");
    const RP g = gcd(n, d);   // monic, so dividing by it is exact
    n = n / g;
    d = d / g;
    const BigRational lead = d.leading();   // make D monic
    return {n.scaled(BigRational(1) / lead), d.scaled(BigRational(1) / lead)};
}

RationalFunction rational_function(const core::Expression& e, const std::string& var) {
    if (!core::contains_variable(e, var)) return {RP::constant(exact_value(e)), RP::constant(BigRational(1))};
    if (dynamic_cast<const core::Variable*>(&e)) {
        if (e.sort() != core::Sort::Real()) not_polynomial(e, var);
        return {RP::x(), RP::constant(BigRational(1))};
    }
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) not_polynomial(e, var);
    const std::string& op = a->op().name();
    const auto& args = a->args();
    if (op == "neg") {
        auto f = rational_function(*args[0], var);
        return {-f.numerator, f.denominator};
    }
    if (op == "add" || op == "sub" || op == "mul" || op == "div") {
        const auto f = rational_function(*args[0], var), g = rational_function(*args[1], var);
        if (op == "add") return reduced(f.numerator * g.denominator + g.numerator * f.denominator, f.denominator * g.denominator);
        if (op == "sub") return reduced(f.numerator * g.denominator - g.numerator * f.denominator, f.denominator * g.denominator);
        if (op == "mul") return reduced(f.numerator * g.numerator, f.denominator * g.denominator);
        if (g.numerator.is_zero()) throw std::invalid_argument("division by zero: " + e.toString());
        return reduced(f.numerator * g.denominator, f.denominator * g.numerator);
    }
    if (op == "pow" && core::free_variables(*args[1]).empty()) {
        const double n = numeric_value(*args[1]);
        if (n == std::floor(n) && std::fabs(n) <= MAX_EXPONENT) {
            const auto f = rational_function(*args[0], var);
            const auto k = static_cast<unsigned>(std::fabs(n));
            if (n >= 0) return {f.numerator.pow(k), f.denominator.pow(k)};
            if (f.numerator.is_zero()) throw std::invalid_argument("division by zero: " + e.toString());
            return reduced(f.denominator.pow(k), f.numerator.pow(k));
        }
    }
    not_polynomial(e, var);
}
} // namespace

RationalFunction to_rational_function(const core::Expression& expr, const std::string& var) {
    return rational_function(expr, var);
}

} // namespace algebra
} // namespace cppmath

namespace cppmath {
namespace algebra {

namespace {
// A non-negative integer as an exact expression. Doubles hold integers exactly only up to 2^53, so a larger one is
// written in base 10^15, Horner style: ((d2 * 10^15) + d1) * 10^15 + d0.
core::ExprPtr natural(const number_theory::BigInteger& n) {
    namespace b = core::build;
    const number_theory::BigInteger base("1000000000000000");
    if (n < base) return b::num(static_cast<double>(n.to_long_long()));
    const auto qr = n.divmod(base);
    core::ExprPtr high = b::mul(natural(qr.first), b::pow(b::num(10), b::num(15)));
    return qr.second.is_zero() ? std::move(high) : b::add(std::move(high), natural(qr.second));
}
} // namespace

core::ExprPtr to_expression(const number_theory::BigRational& q) {
    namespace b = core::build;
    if (q.is_integer()) {
        const auto& n = q.numerator();
        return n.sign() < 0 ? b::neg(natural(-n)) : natural(n);
    }
    core::ExprPtr fraction = b::div(natural(q.numerator().abs()), natural(q.denominator()));
    return q.sign() < 0 ? b::neg(std::move(fraction)) : std::move(fraction);
}

core::ExprPtr sqrt_expression(const number_theory::BigRational& q) {
    namespace b = core::build;
    using number_theory::BigInteger;
    using number_theory::BigRational;
    if (q.sign() < 0) throw std::invalid_argument("sqrt_expression: negative argument");
    // sqrt(p/q) = sqrt(p q) / q, and p q = k^2 d with d free of small square factors: k sqrt(d) / q.
    BigInteger n = q.numerator() * q.denominator();
    BigInteger k(1);
    for (long long f = 2; f <= 10000; ++f) {
        const BigInteger sq(f * f);
        if (sq > n) break;
        while (n.divmod(sq).second.is_zero()) {
            n = n.divmod(sq).first;
            k = k * BigInteger(f);
        }
    }
    const BigRational outside(k, q.denominator());
    if (n == BigInteger(1)) return to_expression(outside);
    core::ExprPtr root = b::sqrt(to_expression(BigRational(n)));
    if (outside == BigRational(1)) return root;
    if (outside.is_integer()) return b::mul(to_expression(outside), std::move(root));
    core::ExprPtr top = outside.numerator() == BigInteger(1) ? std::move(root)
                                                             : b::mul(to_expression(BigRational(outside.numerator())), std::move(root));
    return b::div(std::move(top), to_expression(BigRational(outside.denominator())));
}

core::ExprPtr to_expression(const Polynomial<number_theory::BigRational>& p, const std::string& var) {
    namespace b = core::build;
    using number_theory::BigRational;
    core::ExprPtr out;
    for (std::size_t i = p.coefficients().size(); i-- > 0;) {
        const BigRational& c = p.coefficients()[i];
        if (c.sign() == 0) continue;
        core::ExprPtr power = i == 0 ? nullptr : i == 1 ? b::var(var) : b::pow(b::var(var), b::num(static_cast<double>(i)));
        const BigRational size = c.sign() < 0 ? -c : c;
        core::ExprPtr t = !power ? to_expression(size)
                                 : size == BigRational(1) ? std::move(power) : b::mul(to_expression(size), std::move(power));
        if (!out) out = c.sign() < 0 ? b::neg(std::move(t)) : std::move(t);
        else out = c.sign() < 0 ? b::sub(std::move(out), std::move(t)) : b::add(std::move(out), std::move(t));
    }
    return out ? std::move(out) : b::num(0);
}

} // namespace algebra
} // namespace cppmath
