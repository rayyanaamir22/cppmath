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

double constant_coefficient(const core::Expression& e, double*) { return numeric_value(e); }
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

} // namespace algebra
} // namespace cppmath
