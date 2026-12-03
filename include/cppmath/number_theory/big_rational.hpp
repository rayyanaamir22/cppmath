#pragma once
#include "cppmath/number_theory/big_integer.hpp"
#include <string>

namespace cppmath {
namespace number_theory {

/**
 * @brief An exact rational number num / den with integers of any size: an element of the field ℚ.
 *
 * Invariant: lowest terms and a positive denominator, so `==` compares members. Unlike `core::Rational`, which
 * throws when its 64-bit parts overflow, this never runs out of room; the price is speed.
 */
class BigRational {
public:
    /** @brief The integer v; the default is 0. */
    BigRational(long long v = 0) : num_(v), den_(1) {}
    /** @brief The integer v. */
    BigRational(BigInteger v) : num_(std::move(v)), den_(1) {}
    /** @brief num / den in lowest terms. @throws std::invalid_argument if den is 0. */
    BigRational(BigInteger num, BigInteger den);

    /// The numerator (carries the sign).
    const BigInteger& numerator() const { return num_; }
    /// The denominator (positive).
    const BigInteger& denominator() const { return den_; }
    /// Whether the denominator is 1.
    bool is_integer() const { return den_ == BigInteger(1); }
    /// -1, 0 or 1.
    int sign() const { return num_.sign(); }

    /// Sum.
    BigRational operator+(const BigRational& o) const;
    /// Difference.
    BigRational operator-(const BigRational& o) const;
    /// Product.
    BigRational operator*(const BigRational& o) const;
    /** @brief Quotient. @throws std::invalid_argument if o is 0. */
    BigRational operator/(const BigRational& o) const;
    /// Negation.
    BigRational operator-() const;

    /// Same number.
    bool operator==(const BigRational& o) const { return num_ == o.num_ && den_ == o.den_; }
    /// Different number.
    bool operator!=(const BigRational& o) const { return !(*this == o); }
    /// Numeric order.
    bool operator<(const BigRational& o) const { return num_ * o.den_ < o.num_ * den_; }

    /// The nearest double, roughly (each part is converted separately).
    double to_double() const { return num_.to_double() / den_.to_double(); }
    /// `3`, `-3` or `1/3`.
    std::string toString() const;

private:
    BigInteger num_, den_;
};

} // namespace number_theory
} // namespace cppmath
