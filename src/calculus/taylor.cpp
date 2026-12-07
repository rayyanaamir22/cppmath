#include "cppmath/calculus/taylor.hpp"
#include "cppmath/algebra/expression.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Substitution.hpp"
#include <cmath>
#include <stdexcept>

namespace cppmath {
namespace calculus {

namespace b = core::build;
using number_theory::BigRational;

namespace {
bool is_zero(const core::Expression& e) {
    auto* c = dynamic_cast<const core::Constant*>(&e);
    return c && c->value() == 0;
}

// The exact rational value of a closed expression, if it has one.
bool rational_value(const core::Expression& e, BigRational& out) {
    try {
        out = algebra::exact_value(e);
        return true;
    } catch (const std::exception&) {
        return false;
    }
}
} // namespace

std::vector<core::ExprPtr> taylor_coefficients(const core::Expression& f, const std::string& var,
                                               const core::Expression& point, unsigned n, const DerivativeRules& rules) {
    std::vector<core::ExprPtr> out;
    out.reserve(n + 1);
    core::Substitution at;
    at.bind(var, point);
    core::ExprPtr derivative = f.clone();
    BigRational factorial(1);
    for (unsigned k = 0; k <= n; ++k) {
        if (k > 0) {
            // Like terms combined after each step: repeated product rules otherwise double the tree every time.
            derivative = core::combine_like_terms(*differentiate(*derivative, var, rules));
            factorial = factorial * BigRational(static_cast<long long>(k));
        }
        core::ExprPtr value = core::combine_like_terms(*at.apply(*derivative));
        // A closed coefficient must be a finite number: otherwise f isn't k times differentiable at the point.
        if (core::free_variables(*value).empty()) {
            double v;
            try {
                v = core::evaluate_real(*value);
            } catch (const std::exception&) {
                v = NAN;
            }
            if (!std::isfinite(v))
                throw std::domain_error("taylor: derivative " + std::to_string(k) + " is not defined at " +
                                        point.toString());
        }
        out.push_back(core::combine_like_terms(*b::div(std::move(value), algebra::to_expression(factorial))));
    }
    return out;
}

core::ExprPtr taylor(const core::Expression& f, const std::string& var, const core::Expression& point, unsigned n,
                     const DerivativeRules& rules) {
    const std::vector<core::ExprPtr> c = taylor_coefficients(f, var, point, n, rules);
    // The variable of the expansion: x about 0, else (x - a).
    BigRational a;
    const bool at_zero = rational_value(point, a) && a.sign() == 0;
    auto shift = [&]() { return at_zero ? b::var(var) : b::sub(b::var(var), point.clone()); };

    core::ExprPtr sum;
    for (unsigned k = 0; k <= n; ++k) {
        if (is_zero(*c[k])) continue;
        core::ExprPtr term;
        if (k == 0) {
            term = c[k]->clone();
        } else {
            core::ExprPtr power = k == 1 ? shift() : b::pow(shift(), b::num(k));
            // A rational coefficient p/q reads best as p * (x - a)^k / q, with the sign in front.
            BigRational q;
            if (rational_value(*c[k], q)) {
                const bool negative = q.sign() < 0;
                if (negative) q = -q;
                term = power->clone();
                if (q.numerator() != number_theory::BigInteger(1))
                    term = b::mul(algebra::to_expression(BigRational(q.numerator())), std::move(term));
                if (q.denominator() != number_theory::BigInteger(1))
                    term = b::div(std::move(term), algebra::to_expression(BigRational(q.denominator())));
                if (negative) term = b::neg(std::move(term));
            } else {
                term = b::mul(c[k]->clone(), std::move(power));
            }
        }
        if (!sum) {
            sum = std::move(term);
        } else if (auto* neg = dynamic_cast<const core::Apply*>(term.get()); neg && neg->op().name() == "neg") {
            sum = b::sub(std::move(sum), neg->args()[0]->clone());   // a + (-t) reads as a - t
        } else {
            sum = b::add(std::move(sum), std::move(term));
        }
    }
    return sum ? core::simplify(*sum) : b::num(0);
}

algebra::Polynomial<BigRational> taylor_polynomial(const core::Expression& f, const std::string& var,
                                                   const core::Expression& point, unsigned n,
                                                   const DerivativeRules& rules) {
    const std::vector<core::ExprPtr> c = taylor_coefficients(f, var, point, n, rules);
    std::vector<BigRational> coefficients;
    for (unsigned k = 0; k <= n; ++k) {
        BigRational q;
        if (!rational_value(*c[k], q))
            throw std::invalid_argument("taylor_polynomial: coefficient " + std::to_string(k) + " is " +
                                        c[k]->toString() + ", which is not rational");
        coefficients.push_back(q);
    }
    return algebra::Polynomial<BigRational>(std::move(coefficients));
}

} // namespace calculus
} // namespace cppmath
