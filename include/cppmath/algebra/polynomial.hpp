#pragma once
#include "cppmath/utils/format.hpp"
#include <cstddef>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace cppmath {
namespace algebra {

/**
 * @brief A polynomial in one variable, c0 + c1 x + ... + cn x^n, with coefficients of type T.
 *
 * Models an element of the polynomial ring T[x]. Stored densely, lowest degree first.
 * Invariant: the highest stored coefficient is not zero, so the zero polynomial has no
 * coefficients and two polynomials are equal exactly when their coefficient lists are.
 * Comparison with zero is exact: for floating-point T a tiny rounding residue counts as nonzero.
 *
 * T needs `T(0)`, `T(1)`, `+`, `-`, `*`, unary `-` and `==`. Operations that divide
 * (`divmod`, `monic`, `antiderivative`, `gcd`, ...) also need `/` to be exact division,
 * so T must be a field; they do not compile for integer types.
 */
template <class T>
class Polynomial {
public:
    /** @brief The zero polynomial. */
    Polynomial() = default;
    /** @brief From coefficients, lowest degree first; trailing zeros are dropped. */
    explicit Polynomial(std::vector<T> coefficients) : c_(std::move(coefficients)) { trim(); }
    /** @brief From coefficients, lowest degree first: `Polynomial<double>{1, 3, 1}` is 1 + 3x + x^2. */
    Polynomial(std::initializer_list<T> coefficients) : c_(coefficients) { trim(); }

    /** @brief The constant polynomial c. */
    static Polynomial constant(T c) { return Polynomial(std::vector<T>(1, std::move(c))); }
    /** @brief c x^n. */
    static Polynomial monomial(T c, std::size_t n) {
        std::vector<T> v(n, T(0));
        v.push_back(std::move(c));
        return Polynomial(std::move(v));
    }
    /** @brief The polynomial x. */
    static Polynomial x() { return monomial(T(1), 1); }
    /** @brief The monic polynomial (x - r1)(x - r2)... with exactly these roots; 1 if there are none. */
    static Polynomial from_roots(const std::vector<T>& roots) {
        Polynomial p = constant(T(1));
        for (const T& r : roots) p = p * Polynomial(std::vector<T>{-r, T(1)});
        return p;
    }

    /// Whether this is the zero polynomial.
    bool is_zero() const { return c_.empty(); }
    /** @brief The degree; -1 for the zero polynomial. */
    std::ptrdiff_t degree() const { return static_cast<std::ptrdiff_t>(c_.size()) - 1; }
    /** @brief The coefficient of x^i (zero beyond the degree). */
    T coefficient(std::size_t i) const { return i < c_.size() ? c_[i] : T(0); }
    /// All coefficients, lowest degree first (empty for zero).
    const std::vector<T>& coefficients() const { return c_; }
    /** @brief The coefficient of the highest power. @throws std::invalid_argument for the zero polynomial. */
    const T& leading() const {
        if (is_zero()) throw std::invalid_argument("Polynomial: the zero polynomial has no leading coefficient");
        return c_.back();
    }

    /** @brief Same coefficients (exact comparison). */
    bool operator==(const Polynomial& o) const { return c_ == o.c_; }
    /** @brief Negation of ==. */
    bool operator!=(const Polynomial& o) const { return !(*this == o); }

    /** @brief Sum. */
    Polynomial operator+(const Polynomial& o) const {
        std::vector<T> r = c_;
        if (r.size() < o.c_.size()) r.resize(o.c_.size(), T(0));
        for (std::size_t i = 0; i < o.c_.size(); ++i) r[i] = r[i] + o.c_[i];
        return Polynomial(std::move(r));
    }
    /** @brief Additive inverse. */
    Polynomial operator-() const {
        std::vector<T> r;
        r.reserve(c_.size());
        for (const T& c : c_) r.push_back(-c);
        return Polynomial(std::move(r));
    }
    /** @brief Difference. */
    Polynomial operator-(const Polynomial& o) const {
        std::vector<T> r = c_;
        if (r.size() < o.c_.size()) r.resize(o.c_.size(), T(0));
        for (std::size_t i = 0; i < o.c_.size(); ++i) r[i] = r[i] - o.c_[i];
        return Polynomial(std::move(r));
    }
    /** @brief Product (schoolbook, O(nm)). */
    Polynomial operator*(const Polynomial& o) const {
        if (is_zero() || o.is_zero()) return Polynomial();
        std::vector<T> r(c_.size() + o.c_.size() - 1, T(0));
        for (std::size_t i = 0; i < c_.size(); ++i)
            for (std::size_t j = 0; j < o.c_.size(); ++j) r[i + j] = r[i + j] + c_[i] * o.c_[j];
        return Polynomial(std::move(r));
    }
    /** @brief Every coefficient multiplied by s. */
    Polynomial scaled(const T& s) const {
        std::vector<T> r;
        r.reserve(c_.size());
        for (const T& c : c_) r.push_back(c * s);
        return Polynomial(std::move(r));
    }
    /** @brief This polynomial to the power n, by repeated squaring; p.pow(0) is 1. */
    Polynomial pow(unsigned int n) const {
        Polynomial result = constant(T(1)), base = *this;
        while (n > 0) {
            if (n & 1) result = result * base;
            n >>= 1;
            if (n > 0) base = base * base;
        }
        return result;
    }

    /** @brief The value at `at`, by Horner's rule (n multiplications for degree n). */
    T operator()(const T& at) const {
        T acc = T(0);
        for (std::size_t i = c_.size(); i-- > 0;) acc = acc * at + c_[i];
        return acc;
    }
    /** @brief Composition p(q(x)). */
    Polynomial compose(const Polynomial& q) const {
        Polynomial acc;
        for (std::size_t i = c_.size(); i-- > 0;) acc = acc * q + constant(c_[i]);   // Horner, in T[x]
        return acc;
    }
    /** @brief The formal derivative. */
    Polynomial derivative() const {
        std::vector<T> r;
        for (std::size_t i = 1; i < c_.size(); ++i) r.push_back(c_[i] * T(static_cast<int>(i)));
        return Polynomial(std::move(r));
    }
    /** @brief The antiderivative whose constant term is `constant_term`. T must be a field of characteristic 0. */
    Polynomial antiderivative(T constant_term = T(0)) const {
        require_field();
        std::vector<T> r{std::move(constant_term)};
        for (std::size_t i = 0; i < c_.size(); ++i) r.push_back(c_[i] / T(static_cast<int>(i + 1)));
        return Polynomial(std::move(r));
    }

    /**
     * @brief Division with remainder: (q, r) with *this = q * d + r and degree(r) < degree(d).
     * @throws std::invalid_argument if d is the zero polynomial.
     */
    std::pair<Polynomial, Polynomial> divmod(const Polynomial& d) const {
        require_field();
        if (d.is_zero()) throw std::invalid_argument("Polynomial: division by the zero polynomial");
        if (degree() < d.degree()) return {Polynomial(), *this};
        std::vector<T> r = c_;
        const std::size_t n = d.c_.size();
        std::vector<T> q(r.size() - n + 1, T(0));
        for (std::size_t i = q.size(); i-- > 0;) {
            q[i] = r[i + n - 1] / d.c_.back();
            for (std::size_t j = 0; j + 1 < n; ++j) r[i + j] = r[i + j] - q[i] * d.c_[j];
            // The top term cancels by construction. It is dropped below, not computed,
            // so floating-point rounding can't leave a residue there.
        }
        r.erase(r.begin() + static_cast<std::ptrdiff_t>(n - 1), r.end());
        return {Polynomial(std::move(q)), Polynomial(std::move(r))};
    }
    /** @brief Quotient of `divmod`. @throws std::invalid_argument if d is zero. */
    Polynomial operator/(const Polynomial& d) const { return divmod(d).first; }
    /** @brief Remainder of `divmod`. @throws std::invalid_argument if d is zero. */
    Polynomial operator%(const Polynomial& d) const { return divmod(d).second; }
    /** @brief Divided by its leading coefficient, so that one is 1; zero stays zero. */
    Polynomial monic() const {
        require_field();
        if (is_zero()) return *this;
        std::vector<T> r;
        for (const T& c : c_) r.push_back(c / c_.back());
        return Polynomial(std::move(r));
    }

    /**
     * @brief Canonical, fully parenthesised text, highest degree first: `(((x ^ 2) - (3 * x)) + 1)`.
     *
     * Parseable by `core::parse::Parser`, and the same text as `to_expression(p, variable)->toString()`.
     * Available when T is a built-in number type.
     */
    std::string toString(const std::string& variable = "x") const {
        static_assert(std::is_arithmetic<T>::value, "toString needs a built-in number type");
        if (is_zero()) return "0";
        std::string out;
        for (std::size_t i = c_.size(); i-- > 0;) {
            if (c_[i] == T(0)) continue;
            const bool negative = c_[i] < T(0);
            const std::string magnitude = number(negative ? -c_[i] : c_[i]);
            std::string power = i == 0 ? "" : i == 1 ? variable : "(" + variable + " ^ " + std::to_string(i) + ")";
            std::string term = i == 0 ? magnitude : magnitude == "1" ? power : "(" + magnitude + " * " + power + ")";
            if (out.empty()) out = negative ? "(-" + term + ")" : term;
            else out = "(" + out + (negative ? " - " : " + ") + term + ")";
        }
        return out;
    }

private:
    static void require_field() {
        static_assert(!std::is_integral<T>::value, "this operation divides, so the coefficients must form a field");
    }
    static std::string number(const T& v) {
        if constexpr (std::is_integral<T>::value) return std::to_string(v);
        else return utils::format_number(static_cast<double>(v));
    }
    void trim() {
        while (!c_.empty() && c_.back() == T(0)) c_.pop_back();
    }

    std::vector<T> c_;
};

/**
 * @brief The monic greatest common divisor, by Euclid's algorithm; gcd(0, 0) = 0.
 *
 * Exact arithmetic is assumed. With floating-point coefficients rounding usually leaves a tiny
 * nonzero remainder, which makes the answer 1; use the overload with a tolerance.
 */
template <class T>
Polynomial<T> gcd(Polynomial<T> a, Polynomial<T> b) {
    while (!b.is_zero()) {
        Polynomial<T> r = a % b;
        a = std::move(b);
        b = std::move(r);
    }
    return a.monic();
}

/**
 * @brief Monic gcd for inexact (ordered) coefficients: remainder coefficients of size at most `tolerance` count as 0.
 *
 * Every remainder is taken between monic polynomials, so the tolerance is relative to a leading coefficient of 1.
 * @throws std::invalid_argument if `tolerance` is negative.
 */
template <class T>
Polynomial<T> gcd(Polynomial<T> a, Polynomial<T> b, T tolerance) {
    if (tolerance < T(0)) throw std::invalid_argument("gcd: tolerance must not be negative");
    a = a.monic();
    b = b.monic();
    while (!b.is_zero()) {
        std::vector<T> r = (a % b).coefficients();
        for (T& c : r)
            if ((c < T(0) ? -c : c) <= tolerance) c = T(0);
        a = std::move(b);
        b = Polynomial<T>(std::move(r)).monic();
    }
    return a;
}

/**
 * @brief The unique polynomial of degree < n through n points (x_i, y_i), by Newton's divided differences.
 *
 * No points give the zero polynomial.
 * @throws std::invalid_argument if two points share an x.
 */
template <class T>
Polynomial<T> interpolate(const std::vector<std::pair<T, T>>& points) {
    static_assert(!std::is_integral<T>::value, "interpolation divides, so the coefficients must form a field");
    const std::size_t n = points.size();
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < i; ++j)
            if (points[i].first == points[j].first)
                throw std::invalid_argument("interpolate: two points have the same x");
    std::vector<T> d;
    for (const auto& p : points) d.push_back(p.second);
    // After round k, d[i] (i >= k) is the divided difference f[x_{i-k}, ..., x_i].
    for (std::size_t k = 1; k < n; ++k)
        for (std::size_t i = n - 1; i >= k; --i)
            d[i] = (d[i] - d[i - 1]) / (points[i].first - points[i - k].first);
    // Newton form, evaluated like Horner: d0 + (x - x0)(d1 + (x - x1)(d2 + ...))
    Polynomial<T> p;
    for (std::size_t i = n; i-- > 0;)
        p = p * Polynomial<T>(std::vector<T>{-points[i].first, T(1)}) + Polynomial<T>::constant(d[i]);
    return p;
}

/**
 * @brief The distinct real roots of p, ascending.
 *
 * Degrees 1 and 2 use closed forms. Higher degrees isolate the roots between the critical points
 * (found recursively from the derivative), where p is monotone, and bisect to full double precision.
 * A root of even multiplicity touches zero without a sign change; it is reported when p is zero there to within
 * rounding error. Roots that are nearly repeated are ill-conditioned and may merge or be missed.
 * @throws std::invalid_argument if p is zero (every number is a root) or has a non-finite coefficient.
 */
std::vector<double> real_roots(const Polynomial<double>& p);

/**
 * @brief p at every point of `xs`.
 * @param p         the polynomial.
 * @param xs        the evaluation points.
 * @param vectorize use SIMD where the platform has it (NEON on arm64, AVX on x86_64); otherwise, and for
 *                  leftover points, plain Horner. The two paths may differ in the last bit because of
 *                  fused multiply-add.
 */
std::vector<double> evaluate_many(const Polynomial<double>& p, const std::vector<double>& xs, bool vectorize = true);

} // namespace algebra
} // namespace cppmath
