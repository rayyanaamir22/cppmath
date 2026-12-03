#pragma once
#include <cstdint>
#include <iosfwd>
#include <string>
#include <utility>
#include <vector>

namespace cppmath {
namespace number_theory {

/**
 * @brief An integer of any size.
 *
 * Stored as a sign and a magnitude in base 2^32, least significant limb first.
 * Invariant: no leading zero limbs, and zero is non-negative with no limbs, so every integer has exactly one
 * representation and `==` can compare members.
 *
 * Division truncates toward zero, as for built-in integers: (-7) / 2 = -3 and (-7) % 2 = -1.
 */
class BigInteger {
public:
    /** @brief The integer v; the default is 0. */
    BigInteger(long long v = 0);
    /**
     * @brief From decimal text such as "-123456789012345678901234567890" (an optional sign, then digits).
     * @throws std::invalid_argument if the text is not of that form.
     */
    explicit BigInteger(const std::string& decimal);

    /// -1, 0 or 1.
    int sign() const { return mag_.empty() ? 0 : (negative_ ? -1 : 1); }
    /// Whether this is 0.
    bool is_zero() const { return mag_.empty(); }
    /// Whether this is odd.
    bool is_odd() const { return !mag_.empty() && (mag_[0] & 1); }
    /// The absolute value.
    BigInteger abs() const;
    /// The number of bits in the absolute value (0 for 0).
    std::size_t bit_length() const;

    /// Negation.
    BigInteger operator-() const;
    /// Sum.
    BigInteger operator+(const BigInteger& o) const;
    /// Difference.
    BigInteger operator-(const BigInteger& o) const;
    /// Product (schoolbook, O(nm) in the number of limbs).
    BigInteger operator*(const BigInteger& o) const;
    /** @brief Quotient, truncated toward zero. @throws std::invalid_argument if o is 0. */
    BigInteger operator/(const BigInteger& o) const;
    /** @brief Remainder, with the sign of *this. @throws std::invalid_argument if o is 0. */
    BigInteger operator%(const BigInteger& o) const;
    /**
     * @brief Quotient and remainder at once (Knuth's algorithm D): *this = q d + r, |r| < |d|.
     * @throws std::invalid_argument if d is 0.
     */
    std::pair<BigInteger, BigInteger> divmod(const BigInteger& d) const;
    /// Sum, in place.
    BigInteger& operator+=(const BigInteger& o) { return *this = *this + o; }
    /// Difference, in place.
    BigInteger& operator-=(const BigInteger& o) { return *this = *this - o; }
    /// Product, in place.
    BigInteger& operator*=(const BigInteger& o) { return *this = *this * o; }
    /** @brief This to the power e; 0^0 is 1. */
    BigInteger pow(unsigned e) const;

    /// Same integer.
    bool operator==(const BigInteger& o) const { return negative_ == o.negative_ && mag_ == o.mag_; }
    /// Different integer.
    bool operator!=(const BigInteger& o) const { return !(*this == o); }
    /// Numeric order.
    bool operator<(const BigInteger& o) const;
    /// Numeric order.
    bool operator>(const BigInteger& o) const { return o < *this; }
    /// Numeric order.
    bool operator<=(const BigInteger& o) const { return !(o < *this); }
    /// Numeric order.
    bool operator>=(const BigInteger& o) const { return !(*this < o); }

    /// Whether the value fits a long long.
    bool fits_long_long() const;
    /** @brief The value as a long long. @throws std::out_of_range if it doesn't fit. */
    long long to_long_long() const;
    /// The nearest double (infinite if too large).
    double to_double() const;
    /// Decimal text, with a leading '-' if negative.
    std::string toString() const;

private:
    using Limbs = std::vector<std::uint32_t>;
    BigInteger(bool negative, Limbs mag);
    void trim();

    bool negative_ = false;
    Limbs mag_;
};

/** @brief The greatest common divisor, non-negative; gcd(0, 0) = 0. */
BigInteger gcd(BigInteger a, BigInteger b);

/** @brief Writes `toString()`. */
std::ostream& operator<<(std::ostream& out, const BigInteger& v);

} // namespace number_theory
} // namespace cppmath
