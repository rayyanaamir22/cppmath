#include "cppmath/core/Rational.hpp"
#include "cppmath/utils/format.hpp"
#include <cmath>
#include <cstdlib>
#include <limits>
#include <stdexcept>

namespace cppmath {
namespace core {

namespace {
using i128 = __int128;   // a product of two 64-bit values fits; so does a sum of two such products

i128 gcd(i128 a, i128 b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b != 0) {
        const i128 r = a % b;
        a = b;
        b = r;
    }
    return a;
}

Rational reduced(i128 num, i128 den) {
    if (den == 0) throw std::invalid_argument("Rational: division by zero");
    if (den < 0) {
        num = -num;
        den = -den;
    }
    const i128 g = gcd(num, den);   // den > 0, so g > 0
    num /= g;
    den /= g;
    const i128 max = std::numeric_limits<long long>::max();
    if (num > max || num < -max || den > max) throw std::out_of_range("Rational: the result does not fit 64 bits");

    return Rational(static_cast<long long>(num), static_cast<long long>(den));
}

long long integer(const Rational& r, const char* what) {
    if (!r.is_integer()) throw std::invalid_argument(std::string(what) + ": needs an integer, got " + r.toString());
    return r.num();
}
} // namespace

Rational::Rational(long long num, long long den) : num_(num), den_(den) {
    const bool lowest = den > 0 && num != std::numeric_limits<long long>::min() && gcd(num, den) == 1;
    if (!lowest) *this = reduced(num, den);
}

Rational Rational::from_decimal(double v) {
    if (!std::isfinite(v)) throw std::invalid_argument("Rational: not a finite number");
    const std::string text = utils::format_number(std::fabs(v));   // digits[.digits][e+-digits]
    i128 digits = 0;
    int exponent = 0;
    bool after_point = false;
    std::size_t i = 0;
    for (; i < text.size() && text[i] != 'e'; ++i) {
        if (text[i] == '.') {
            after_point = true;
            continue;
        }
        digits = digits * 10 + (text[i] - '0');   // at most 17 significant digits
        if (after_point) --exponent;
    }
    if (i < text.size()) exponent += std::atoi(text.c_str() + i + 1);
    if (exponent > 18 || exponent < -36) throw std::out_of_range("Rational: the number does not fit 64 bits");
    i128 scale = 1;
    for (int k = std::abs(exponent); k > 0; --k) scale *= 10;
    if (v < 0) digits = -digits;
    return exponent >= 0 ? reduced(digits * scale, 1) : reduced(digits, scale);
}

Rational Rational::operator+(const Rational& o) const {
    return reduced(static_cast<i128>(num_) * o.den_ + static_cast<i128>(o.num_) * den_, static_cast<i128>(den_) * o.den_);
}
Rational Rational::operator-(const Rational& o) const {
    return reduced(static_cast<i128>(num_) * o.den_ - static_cast<i128>(o.num_) * den_, static_cast<i128>(den_) * o.den_);
}
Rational Rational::operator*(const Rational& o) const {
    return reduced(static_cast<i128>(num_) * o.num_, static_cast<i128>(den_) * o.den_);
}
Rational Rational::operator/(const Rational& o) const {
    return reduced(static_cast<i128>(num_) * o.den_, static_cast<i128>(den_) * o.num_);
}

Rational Rational::pow(long long exponent) const {
    if (exponent < 0) {
        if (exponent == std::numeric_limits<long long>::min()) throw std::out_of_range("Rational: exponent too large");
        return Rational(1) / pow(-exponent);
    }
    Rational result(1), base = *this;
    for (;;) {
        if (exponent & 1) result = result * base;
        exponent >>= 1;
        if (exponent == 0) return result;
        base = base * base;
    }
}

bool Rational::operator<(const Rational& o) const {
    return static_cast<i128>(num_) * o.den_ < static_cast<i128>(o.num_) * den_;
}

std::string Rational::toString() const {
    return std::to_string(num_) + (den_ == 1 ? "" : "/" + std::to_string(den_));
}

namespace {
Interpretation<Rational> build_rational() {
    using Args = std::vector<Rational>;
    using Body = std::function<Rational(const Rational&)>;
    Interpretation<Rational> r([](double v) { return Rational::from_decimal(v); });
    r.define("add", [](const Args& a) { return a[0] + a[1]; });
    r.define("sub", [](const Args& a) { return a[0] - a[1]; });
    r.define("mul", [](const Args& a) { return a[0] * a[1]; });
    r.define("div", [](const Args& a) { return a[0] / a[1]; });
    r.define("neg", [](const Args& a) { return -a[0]; });
    r.define("abs", [](const Args& a) { return a[0] < Rational(0) ? -a[0] : a[0]; });
    r.define("pow", [](const Args& a) { return a[0].pow(integer(a[1], "pow")); });
    r.define("factorial", [](const Args& a) {
        const long long n = integer(a[0], "factorial");
        if (n < 0) throw std::invalid_argument("factorial: needs a non-negative integer");
        Rational result(1);
        for (long long i = 2; i <= n; ++i) result = result * Rational(i);   // throws past 20!
        return result;
    });
    auto accumulate = [&r](const char* name, long long start, Rational (*step)(const Rational&, const Rational&)) {
        r.define_binder(name, [name, start, step](const Args& bounds, const Body& body) {
            const long long lo = integer(bounds[0], name), hi = integer(bounds[1], name);
            if (hi >= lo && static_cast<i128>(hi) - lo >= 10000000) throw std::invalid_argument(std::string(name) + ": too many terms");
            Rational acc(start);
            for (long long i = lo; i <= hi; ++i) acc = step(acc, body(Rational(i)));
            return acc;
        });
    };
    accumulate("sum", 0, [](const Rational& a, const Rational& b) { return a + b; });
    accumulate("prod", 1, [](const Rational& a, const Rational& b) { return a * b; });
    return r;
}
} // namespace

const Interpretation<Rational>& rational_interpretation() {
    static const Interpretation<Rational> interp = build_rational();
    return interp;
}

Rational evaluate_exact(const Expression& expr, const Environment<Rational>& env) {
    return evaluate<Rational>(expr, rational_interpretation(), env);
}

} // namespace core
} // namespace cppmath
