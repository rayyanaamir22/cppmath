#pragma once
#include "Environment.hpp"
#include "Evaluate.hpp"
#include "Interpretation.hpp"
#include <string>

namespace cppmath {
namespace core {

/**
 * @brief An exact rational number with 64-bit numerator and denominator.
 *
 * Invariant: lowest terms, denominator positive. Arithmetic is exact or throws: a result that doesn't fit
 * throws std::out_of_range instead of wrapping or rounding.
 */
class Rational {
public:
    /** @brief num/den in lowest terms. @throws std::invalid_argument if den is 0. @throws std::out_of_range if it doesn't fit. */
    Rational(long long num = 0, long long den = 1);

    /**
     * @brief The decimal a double is written as: 0.1 gives exactly 1/10 (not the nearest binary fraction).
     * @throws std::invalid_argument if v is not finite.
     * @throws std::out_of_range if it doesn't fit.
     */
    static Rational from_decimal(double v);

    /// Numerator (carries the sign).
    long long num() const { return num_; }
    /// Denominator (positive).
    long long den() const { return den_; }
    /// Whether the denominator is 1.
    bool is_integer() const { return den_ == 1; }
    /// The nearest double.
    double to_double() const { return static_cast<double>(num_) / static_cast<double>(den_); }

    /** @brief Sum. @throws std::out_of_range if it doesn't fit. */
    Rational operator+(const Rational& o) const;
    /** @brief Difference. @throws std::out_of_range if it doesn't fit. */
    Rational operator-(const Rational& o) const;
    /** @brief Product. @throws std::out_of_range if it doesn't fit. */
    Rational operator*(const Rational& o) const;
    /** @brief Quotient. @throws std::invalid_argument if o is 0. @throws std::out_of_range if it doesn't fit. */
    Rational operator/(const Rational& o) const;
    /** @brief Negation. @throws std::out_of_range if it doesn't fit. */
    Rational operator-() const { return Rational(0) - *this; }
    /** @brief Integer power, negative exponents included; 0^0 is 1. @throws std::invalid_argument for 0 to a negative power. @throws std::out_of_range if it doesn't fit. */
    Rational pow(long long exponent) const;

    /// Same number.
    bool operator==(const Rational& o) const { return num_ == o.num_ && den_ == o.den_; }
    /// Different number.
    bool operator!=(const Rational& o) const { return !(*this == o); }
    /// Numeric order.
    bool operator<(const Rational& o) const;

    /** @brief `3`, `-3` or `1/3`. */
    std::string toString() const;

private:
    long long num_, den_;
};

/**
 * @brief Exact arithmetic: `+ - * / ^` (integer exponents), negation, `abs`, `n!`, `sum` and `prod` over rationals.
 *
 * Numerals are read as the decimals they are written as. Everything irrational (`sin`, `pi`, `sqrt`, ...) is undefined
 * and throws `std::out_of_range`, as does overflow. Division by zero and non-integer exponents throw `std::invalid_argument`.
 */
const Interpretation<Rational>& rational_interpretation();

/** @brief Evaluate exactly: `1/3 + 1/6` is 1/2. @throws as described for rational_interpretation, or std::out_of_range for an unbound variable. */
Rational evaluate_exact(const Expression& expr, const Environment<Rational>& env = Environment<Rational>());

} // namespace core
} // namespace cppmath
