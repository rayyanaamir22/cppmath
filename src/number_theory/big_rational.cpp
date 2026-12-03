#include "cppmath/number_theory/big_rational.hpp"
#include <stdexcept>

namespace cppmath {
namespace number_theory {

BigRational::BigRational(BigInteger num, BigInteger den) {
    if (den.is_zero()) throw std::invalid_argument("BigRational: zero denominator");
    if (den.sign() < 0) {
        num = -num;
        den = -den;
    }
    const BigInteger g = gcd(num, den);   // at least 1, since den isn't 0
    num_ = num / g;
    den_ = den / g;
}

BigRational BigRational::operator+(const BigRational& o) const {
    return BigRational(num_ * o.den_ + o.num_ * den_, den_ * o.den_);
}
BigRational BigRational::operator-(const BigRational& o) const {
    return BigRational(num_ * o.den_ - o.num_ * den_, den_ * o.den_);
}
BigRational BigRational::operator*(const BigRational& o) const { return BigRational(num_ * o.num_, den_ * o.den_); }
BigRational BigRational::operator/(const BigRational& o) const {
    if (o.num_.is_zero()) throw std::invalid_argument("BigRational: division by zero");
    return BigRational(num_ * o.den_, den_ * o.num_);
}
BigRational BigRational::operator-() const { return BigRational(-num_, den_); }

std::string BigRational::toString() const { return is_integer() ? num_.toString() : num_.toString() + "/" + den_.toString(); }

} // namespace number_theory
} // namespace cppmath
