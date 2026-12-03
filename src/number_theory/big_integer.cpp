#include "cppmath/number_theory/big_integer.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>

namespace cppmath {
namespace number_theory {

namespace {
using Limb = std::uint32_t;
using Wide = std::uint64_t;
using Limbs = std::vector<Limb>;
const Wide BASE = Wide(1) << 32;

void trim_limbs(Limbs& a) {
    while (!a.empty() && a.back() == 0) a.pop_back();
}

int compare_magnitudes(const Limbs& a, const Limbs& b) {
    if (a.size() != b.size()) return a.size() < b.size() ? -1 : 1;
    for (std::size_t i = a.size(); i-- > 0;)
        if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
    return 0;
}

Limbs add_magnitudes(const Limbs& a, const Limbs& b) {
    Limbs r(std::max(a.size(), b.size()) + 1);
    Wide carry = 0;
    for (std::size_t i = 0; i < r.size(); ++i) {
        const Wide s = carry + (i < a.size() ? a[i] : 0) + (i < b.size() ? b[i] : 0);
        r[i] = static_cast<Limb>(s);
        carry = s >> 32;
    }
    trim_limbs(r);
    return r;
}

Limbs subtract_magnitudes(const Limbs& a, const Limbs& b) {   // requires |a| >= |b|
    Limbs r(a.size());
    std::int64_t borrow = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        std::int64_t d = static_cast<std::int64_t>(a[i]) - (i < b.size() ? b[i] : 0) - borrow;
        borrow = d < 0;
        if (d < 0) d += static_cast<std::int64_t>(BASE);
        r[i] = static_cast<Limb>(d);
    }
    trim_limbs(r);
    return r;
}

Limbs multiply_magnitudes(const Limbs& a, const Limbs& b) {
    if (a.empty() || b.empty()) return {};
    Limbs r(a.size() + b.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        Wide carry = 0;
        for (std::size_t j = 0; j < b.size(); ++j) {
            // at most (2^32 - 1)^2 + 2 (2^32 - 1) = 2^64 - 1: fits
            const Wide t = static_cast<Wide>(a[i]) * b[j] + r[i + j] + carry;
            r[i + j] = static_cast<Limb>(t);
            carry = t >> 32;
        }
        r[i + b.size()] = static_cast<Limb>(carry);
    }
    trim_limbs(r);
    return r;
}

// |u| = q |v| + r, by Knuth's algorithm D (The Art of Computer Programming, 4.3.1), in the form of
// Hacker's Delight's divmnu. Each quotient digit is estimated from the top two limbs of the remainder and the top
// limb of v, after shifting both so that v's top bit is set; the estimate is then at most 2 too large, and is
// corrected by the two tests and, rarely, an add-back.
void divide_magnitudes(const Limbs& u, const Limbs& v, Limbs& q, Limbs& r) {
    if (compare_magnitudes(u, v) < 0) {
        q.clear();
        r = u;
        return;
    }
    const std::size_t n = v.size(), m = u.size();
    q.assign(m - n + 1, 0);
    if (n == 1) {   // one-limb divisor: plain short division
        Wide rest = 0;
        for (std::size_t i = m; i-- > 0;) {
            const Wide cur = (rest << 32) | u[i];
            q[i] = static_cast<Limb>(cur / v[0]);
            rest = cur % v[0];
        }
        r = rest ? Limbs{static_cast<Limb>(rest)} : Limbs{};
        trim_limbs(q);
        return;
    }
    int s = 0;   // shift that sets v's top bit
    for (Limb top = v[n - 1]; !(top & 0x80000000u); top <<= 1) ++s;
    Limbs vn(n), un(m + 1);
    for (std::size_t i = n - 1; i > 0; --i) vn[i] = (v[i] << s) | (s ? static_cast<Limb>(static_cast<Wide>(v[i - 1]) >> (32 - s)) : 0);
    vn[0] = v[0] << s;
    un[m] = s ? static_cast<Limb>(static_cast<Wide>(u[m - 1]) >> (32 - s)) : 0;
    for (std::size_t i = m - 1; i > 0; --i) un[i] = (u[i] << s) | (s ? static_cast<Limb>(static_cast<Wide>(u[i - 1]) >> (32 - s)) : 0);
    un[0] = u[0] << s;

    for (std::size_t j = m - n + 1; j-- > 0;) {
        const Wide top = (static_cast<Wide>(un[j + n]) << 32) | un[j + n - 1];
        Wide qhat = top / vn[n - 1], rhat = top % vn[n - 1];
        while (qhat >= BASE || qhat * vn[n - 2] > ((rhat << 32) | un[j + n - 2])) {
            --qhat;
            rhat += vn[n - 1];
            if (rhat >= BASE) break;
        }
        // un[j .. j+n] -= qhat * vn
        std::int64_t borrow = 0, t;
        for (std::size_t i = 0; i < n; ++i) {
            const Wide p = qhat * vn[i];
            t = static_cast<std::int64_t>(un[i + j]) - borrow - static_cast<std::int64_t>(p & 0xFFFFFFFFu);
            un[i + j] = static_cast<Limb>(t);
            borrow = static_cast<std::int64_t>(p >> 32) - (t >> 32);
        }
        t = static_cast<std::int64_t>(un[j + n]) - borrow;
        un[j + n] = static_cast<Limb>(t);
        q[j] = static_cast<Limb>(qhat);
        if (t < 0) {   // qhat was one too large: add v back
            --q[j];
            Wide carry = 0;
            for (std::size_t i = 0; i < n; ++i) {
                const Wide sum = static_cast<Wide>(un[i + j]) + vn[i] + carry;
                un[i + j] = static_cast<Limb>(sum);
                carry = sum >> 32;
            }
            un[j + n] = static_cast<Limb>(un[j + n] + carry);
        }
    }
    r.assign(n, 0);   // unshift the remainder
    for (std::size_t i = 0; i < n; ++i)
        r[i] = (un[i] >> s) | (s ? static_cast<Limb>(static_cast<Wide>(un[i + 1]) << (32 - s)) : 0);
    trim_limbs(q);
    trim_limbs(r);
}
} // namespace

BigInteger::BigInteger(bool negative, Limbs mag) : negative_(negative), mag_(std::move(mag)) { trim(); }

void BigInteger::trim() {
    trim_limbs(mag_);
    if (mag_.empty()) negative_ = false;
}

BigInteger::BigInteger(long long v) {
    negative_ = v < 0;
    // -v overflows for the most negative value; go through unsigned arithmetic instead
    unsigned long long m = negative_ ? 0ULL - static_cast<unsigned long long>(v) : static_cast<unsigned long long>(v);
    for (; m > 0; m >>= 32) mag_.push_back(static_cast<Limb>(m));
}

BigInteger::BigInteger(const std::string& decimal) {
    std::size_t i = 0;
    bool negative = false;
    if (i < decimal.size() && (decimal[i] == '-' || decimal[i] == '+')) negative = decimal[i++] == '-';
    if (i == decimal.size()) throw std::invalid_argument("BigInteger: '" + decimal + "' is not an integer");
    BigInteger value;
    const BigInteger billion(1000000000);
    for (; i < decimal.size(); i += 9) {   // nine digits at a time
        const std::size_t len = std::min<std::size_t>(9, decimal.size() - i);
        long long chunk = 0, scale = 1;
        for (std::size_t k = 0; k < len; ++k) {
            const char c = decimal[i + k];
            if (c < '0' || c > '9') throw std::invalid_argument("BigInteger: '" + decimal + "' is not an integer");
            chunk = chunk * 10 + (c - '0');
            scale *= 10;
        }
        value = value * BigInteger(scale) + BigInteger(chunk);
    }
    *this = negative ? -value : value;
}

BigInteger BigInteger::abs() const { return BigInteger(false, mag_); }

std::size_t BigInteger::bit_length() const {
    if (mag_.empty()) return 0;
    std::size_t bits = 32 * (mag_.size() - 1);
    for (Limb top = mag_.back(); top; top >>= 1) ++bits;
    return bits;
}

BigInteger BigInteger::operator-() const { return BigInteger(!negative_, mag_); }

BigInteger BigInteger::operator+(const BigInteger& o) const {
    if (negative_ == o.negative_) return BigInteger(negative_, add_magnitudes(mag_, o.mag_));
    // opposite signs: subtract the smaller magnitude from the larger, which decides the sign
    if (compare_magnitudes(mag_, o.mag_) >= 0) return BigInteger(negative_, subtract_magnitudes(mag_, o.mag_));
    return BigInteger(o.negative_, subtract_magnitudes(o.mag_, mag_));
}

BigInteger BigInteger::operator-(const BigInteger& o) const { return *this + (-o); }

BigInteger BigInteger::operator*(const BigInteger& o) const {
    return BigInteger(negative_ != o.negative_, multiply_magnitudes(mag_, o.mag_));
}

std::pair<BigInteger, BigInteger> BigInteger::divmod(const BigInteger& d) const {
    if (d.is_zero()) throw std::invalid_argument("BigInteger: division by zero");
    Limbs q, r;
    divide_magnitudes(mag_, d.mag_, q, r);
    return {BigInteger(negative_ != d.negative_, std::move(q)), BigInteger(negative_, std::move(r))};
}

BigInteger BigInteger::operator/(const BigInteger& o) const { return divmod(o).first; }
BigInteger BigInteger::operator%(const BigInteger& o) const { return divmod(o).second; }

BigInteger BigInteger::pow(unsigned e) const {
    BigInteger result(1), base = *this;
    for (; e > 0; e >>= 1) {
        if (e & 1) result *= base;
        if (e > 1) base *= base;
    }
    return result;
}

bool BigInteger::operator<(const BigInteger& o) const {
    if (negative_ != o.negative_) return negative_;
    const int c = compare_magnitudes(mag_, o.mag_);
    return negative_ ? c > 0 : c < 0;
}

bool BigInteger::fits_long_long() const {
    return *this >= BigInteger(std::numeric_limits<long long>::min()) &&
           *this <= BigInteger(std::numeric_limits<long long>::max());
}

long long BigInteger::to_long_long() const {
    if (!fits_long_long()) throw std::out_of_range("BigInteger: " + toString() + " does not fit a long long");
    unsigned long long m = 0;
    for (std::size_t i = mag_.size(); i-- > 0;) m = (m << 32) | mag_[i];
    return negative_ ? static_cast<long long>(0ULL - m) : static_cast<long long>(m);
}

double BigInteger::to_double() const {
    double r = 0;
    for (std::size_t i = mag_.size(); i-- > 0;) r = r * 4294967296.0 + mag_[i];
    return negative_ ? -r : r;
}

std::string BigInteger::toString() const {
    if (mag_.empty()) return "0";
    std::string digits;
    Limbs rest = mag_, q, r;
    const Limbs billion{1000000000u};
    while (!rest.empty()) {   // peel off nine decimal digits at a time
        divide_magnitudes(rest, billion, q, r);
        std::string chunk = std::to_string(r.empty() ? 0 : r[0]);
        if (!q.empty()) chunk.insert(0, 9 - chunk.size(), '0');
        digits.insert(0, chunk);
        rest = q;
    }
    return negative_ ? "-" + digits : digits;
}

BigInteger gcd(BigInteger a, BigInteger b) {
    a = a.abs();
    b = b.abs();
    while (!b.is_zero()) {
        BigInteger r = a % b;
        a = std::move(b);
        b = std::move(r);
    }
    return a;
}

std::ostream& operator<<(std::ostream& out, const BigInteger& v) { return out << v.toString(); }

} // namespace number_theory
} // namespace cppmath
