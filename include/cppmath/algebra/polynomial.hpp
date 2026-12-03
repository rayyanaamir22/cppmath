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
 * @brief The default coefficient ring: T's own operators, with `T(0)` and `T(1)`.
 *
 * A *coefficient ring* tells Polynomial how to compute with its coefficients. This one has no data.
 * A ring known only at run time, such as F_p, is a class with the same methods that holds what it needs
 * (see `abstract_algebra::example::FiniteFieldCoefficients`).
 *
 * A ring of prime characteristic p may also provide `characteristic()` (returning p) and `pth_root(a)` (the b with
 * b^p = a). `square_free_factors` uses them for multiplicities that p divides. A finite field with q elements
 * additionally provides `size()` (returning q) and `element(k)` (its k-th element, for 0 <= k < q), which
 * `factor` and `is_irreducible` need.
 */
template <class T>
struct NumberRing {
    /// The additive identity.
    T zero() const { return T(0); }
    /// The multiplicative identity.
    T one() const { return T(1); }
    /// The image of n: 1 + 1 + ... + 1.
    T integer(int n) const { return T(n); }
    /// Whether a is zero (exactly).
    bool is_zero(const T& a) const { return a == T(0); }
    /// Whether a and b are the same element.
    bool equal(const T& a, const T& b) const { return a == b; }
    /// a + b
    T add(const T& a, const T& b) const { return a + b; }
    /// a - b
    T sub(const T& a, const T& b) const { return a - b; }
    /// a * b
    T mul(const T& a, const T& b) const { return a * b; }
    /// -a
    T neg(const T& a) const { return -a; }
    /// a / b (only used when T is a field).
    T div(const T& a, const T& b) const { return a / b; }
    /// Checks that a belongs to the ring; every T does.
    void require(const T&) const {}
    /// Whether the other ring is the same one; always.
    bool operator==(const NumberRing&) const { return true; }
};

/**
 * @brief A polynomial in one variable, c0 + c1 x + ... + cn x^n, with coefficients of type T.
 *
 * Models an element of the polynomial ring R[x]. Stored densely, lowest degree first, together with R.
 * Invariant: every coefficient belongs to R and the highest stored one is not zero, so the zero polynomial has no
 * coefficients and two polynomials are equal exactly when their coefficient lists are.
 * Comparison with zero is exact: for floating-point T a tiny rounding residue counts as nonzero.
 *
 * @tparam T    the coefficient type.
 * @tparam Ring how to compute with coefficients. The default, `NumberRing<T>`, needs `T(0)`, `T(1)`, `+`, `-`, `*`,
 *              unary `-` and `==`, and never has to be mentioned. A ring with run-time data is passed to the
 *              constructors; operations on polynomials over different rings throw `std::invalid_argument`.
 *
 * Operations that divide (`divmod`, `monic`, `antiderivative`, `gcd`, ...) also need `/` to be exact division,
 * so R must be a field; they do not compile for integer types.
 */
template <class T, class Ring = NumberRing<T>>
class Polynomial {
public:
    /** @brief The zero polynomial. Needs a ring without run-time data; otherwise use `zero(ring)`. */
    Polynomial() : ring_() {}
    /**
     * @brief From coefficients, lowest degree first; trailing zeros are dropped.
     * @throws std::invalid_argument if a coefficient is not in the ring.
     */
    explicit Polynomial(std::vector<T> coefficients, Ring ring = Ring())
        : c_(std::move(coefficients)), ring_(std::move(ring)) {
        for (const T& c : c_) ring_.require(c);
        trim();
    }
    /** @brief From coefficients, lowest degree first: `Polynomial<double>{1, 3, 1}` is 1 + 3x + x^2. */
    Polynomial(std::initializer_list<T> coefficients) : c_(coefficients), ring_() { trim(); }

    /** @brief The zero polynomial over `ring`. */
    static Polynomial zero(Ring ring = Ring()) { return Polynomial(std::vector<T>(), std::move(ring)); }
    /** @brief The constant polynomial c. @throws std::invalid_argument if c is not in the ring. */
    static Polynomial constant(T c, Ring ring = Ring()) {
        return Polynomial(std::vector<T>(1, std::move(c)), std::move(ring));
    }
    /** @brief c x^n. @throws std::invalid_argument if c is not in the ring. */
    static Polynomial monomial(T c, std::size_t n, Ring ring = Ring()) {
        std::vector<T> v(n, ring.zero());
        v.push_back(std::move(c));
        return Polynomial(std::move(v), std::move(ring));
    }
    /** @brief The polynomial x. */
    static Polynomial x(Ring ring = Ring()) { return monomial(ring.one(), 1, ring); }
    /**
     * @brief The monic polynomial (x - r1)(x - r2)... with exactly these roots; 1 if there are none.
     * @throws std::invalid_argument if a root is not in the ring.
     */
    static Polynomial from_roots(const std::vector<T>& roots, Ring ring = Ring()) {
        Polynomial p = constant(ring.one(), ring);
        for (const T& r : roots) {
            ring.require(r);
            p = p * Polynomial(std::vector<T>{ring.neg(r), ring.one()}, ring);
        }
        return p;
    }

    /// The coefficient ring.
    const Ring& ring() const { return ring_; }
    /// Whether this is the zero polynomial.
    bool is_zero() const { return c_.empty(); }
    /** @brief The degree; -1 for the zero polynomial. */
    std::ptrdiff_t degree() const { return static_cast<std::ptrdiff_t>(c_.size()) - 1; }
    /** @brief The coefficient of x^i (zero beyond the degree). */
    T coefficient(std::size_t i) const { return i < c_.size() ? c_[i] : ring_.zero(); }
    /// All coefficients, lowest degree first (empty for zero).
    const std::vector<T>& coefficients() const { return c_; }
    /** @brief The coefficient of the highest power. @throws std::invalid_argument for the zero polynomial. */
    const T& leading() const {
        if (is_zero()) throw std::invalid_argument("Polynomial: the zero polynomial has no leading coefficient");
        return c_.back();
    }

    /** @brief Same ring and same coefficients (exact comparison). */
    bool operator==(const Polynomial& o) const {
        if (!(ring_ == o.ring_) || c_.size() != o.c_.size()) return false;
        for (std::size_t i = 0; i < c_.size(); ++i)
            if (!ring_.equal(c_[i], o.c_[i])) return false;
        return true;
    }
    /** @brief Negation of ==. */
    bool operator!=(const Polynomial& o) const { return !(*this == o); }

    /** @brief Sum. @throws std::invalid_argument if the rings differ. */
    Polynomial operator+(const Polynomial& o) const {
        require_same_ring(o);
        std::vector<T> r = c_;
        if (r.size() < o.c_.size()) r.resize(o.c_.size(), ring_.zero());
        for (std::size_t i = 0; i < o.c_.size(); ++i) r[i] = ring_.add(r[i], o.c_[i]);
        return make(std::move(r));
    }
    /** @brief Additive inverse. */
    Polynomial operator-() const {
        std::vector<T> r;
        r.reserve(c_.size());
        for (const T& c : c_) r.push_back(ring_.neg(c));
        return make(std::move(r));
    }
    /** @brief Difference. @throws std::invalid_argument if the rings differ. */
    Polynomial operator-(const Polynomial& o) const {
        require_same_ring(o);
        std::vector<T> r = c_;
        if (r.size() < o.c_.size()) r.resize(o.c_.size(), ring_.zero());
        for (std::size_t i = 0; i < o.c_.size(); ++i) r[i] = ring_.sub(r[i], o.c_[i]);
        return make(std::move(r));
    }
    /** @brief Product (schoolbook, O(nm)). @throws std::invalid_argument if the rings differ. */
    Polynomial operator*(const Polynomial& o) const {
        require_same_ring(o);
        if (is_zero() || o.is_zero()) return zero(ring_);
        std::vector<T> r(c_.size() + o.c_.size() - 1, ring_.zero());
        for (std::size_t i = 0; i < c_.size(); ++i)
            for (std::size_t j = 0; j < o.c_.size(); ++j) r[i + j] = ring_.add(r[i + j], ring_.mul(c_[i], o.c_[j]));
        return make(std::move(r));
    }
    /** @brief Every coefficient multiplied by s. @throws std::invalid_argument if s is not in the ring. */
    Polynomial scaled(const T& s) const {
        ring_.require(s);
        std::vector<T> r;
        r.reserve(c_.size());
        for (const T& c : c_) r.push_back(ring_.mul(c, s));
        return make(std::move(r));
    }
    /** @brief This polynomial to the power n, by repeated squaring; p.pow(0) is 1. */
    Polynomial pow(unsigned int n) const {
        Polynomial result = constant(ring_.one(), ring_), base = *this;
        while (n > 0) {
            if (n & 1) result = result * base;
            n >>= 1;
            if (n > 0) base = base * base;
        }
        return result;
    }

    /**
     * @brief The value at `at`, by Horner's rule (n multiplications for degree n).
     * @throws std::invalid_argument if `at` is not in the ring.
     */
    T operator()(const T& at) const {
        ring_.require(at);
        T acc = ring_.zero();
        for (std::size_t i = c_.size(); i-- > 0;) acc = ring_.add(ring_.mul(acc, at), c_[i]);
        return acc;
    }
    /** @brief Composition p(q(x)). @throws std::invalid_argument if the rings differ. */
    Polynomial compose(const Polynomial& q) const {
        require_same_ring(q);
        Polynomial acc = zero(ring_);
        for (std::size_t i = c_.size(); i-- > 0;) acc = acc * q + constant(c_[i], ring_);   // Horner, in R[x]
        return acc;
    }
    /** @brief The formal derivative. */
    Polynomial derivative() const {
        std::vector<T> r;
        for (std::size_t i = 1; i < c_.size(); ++i) r.push_back(ring_.mul(c_[i], ring_.integer(static_cast<int>(i))));
        return make(std::move(r));
    }
    /** @brief The antiderivative with constant term 0. R must be a field of characteristic 0. */
    Polynomial antiderivative() const { return antiderivative(ring_.zero()); }
    /**
     * @brief The antiderivative whose constant term is `constant_term`. R must be a field of characteristic 0.
     * @throws std::invalid_argument if `constant_term` is not in the ring.
     */
    Polynomial antiderivative(T constant_term) const {
        require_field();
        std::vector<T> r{std::move(constant_term)};
        for (std::size_t i = 0; i < c_.size(); ++i)
            r.push_back(ring_.div(c_[i], ring_.integer(static_cast<int>(i + 1))));
        return Polynomial(std::move(r), ring_);
    }

    /**
     * @brief Division with remainder: (q, r) with *this = q * d + r and degree(r) < degree(d).
     * @throws std::invalid_argument if d is the zero polynomial or the rings differ.
     */
    std::pair<Polynomial, Polynomial> divmod(const Polynomial& d) const {
        require_field();
        require_same_ring(d);
        if (d.is_zero()) throw std::invalid_argument("Polynomial: division by the zero polynomial");
        if (degree() < d.degree()) return {zero(ring_), *this};
        std::vector<T> r = c_;
        const std::size_t n = d.c_.size();
        std::vector<T> q(r.size() - n + 1, ring_.zero());
        for (std::size_t i = q.size(); i-- > 0;) {
            q[i] = ring_.div(r[i + n - 1], d.c_.back());
            for (std::size_t j = 0; j + 1 < n; ++j) r[i + j] = ring_.sub(r[i + j], ring_.mul(q[i], d.c_[j]));
            // The top term cancels by construction. It is dropped below, not computed,
            // so floating-point rounding can't leave a residue there.
        }
        r.erase(r.begin() + static_cast<std::ptrdiff_t>(n - 1), r.end());
        return {make(std::move(q)), make(std::move(r))};
    }
    /** @brief Quotient of `divmod`. @throws std::invalid_argument if d is zero or the rings differ. */
    Polynomial operator/(const Polynomial& d) const { return divmod(d).first; }
    /** @brief Remainder of `divmod`. @throws std::invalid_argument if d is zero or the rings differ. */
    Polynomial operator%(const Polynomial& d) const { return divmod(d).second; }
    /** @brief Divided by its leading coefficient, so that one is 1; zero stays zero. */
    Polynomial monic() const {
        require_field();
        if (is_zero()) return *this;
        std::vector<T> r;
        for (const T& c : c_) r.push_back(ring_.div(c, c_.back()));
        return make(std::move(r));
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
    void require_same_ring(const Polynomial& o) const {
        if (!(ring_ == o.ring_)) throw std::invalid_argument("Polynomial: the polynomials are over different rings");
    }
    // A polynomial over the same ring.
    Polynomial make(std::vector<T> coefficients) const { return Polynomial(std::move(coefficients), ring_); }
    void trim() {
        while (!c_.empty() && ring_.is_zero(c_.back())) c_.pop_back();
    }

    std::vector<T> c_;
    Ring ring_;
};

/**
 * @brief The monic greatest common divisor, by Euclid's algorithm; gcd(0, 0) = 0.
 *
 * Exact arithmetic is assumed. With floating-point coefficients rounding usually leaves a tiny
 * nonzero remainder, which makes the answer 1; use the overload with a tolerance.
 * @throws std::invalid_argument if the rings differ.
 */
template <class T, class Ring>
Polynomial<T, Ring> gcd(Polynomial<T, Ring> a, Polynomial<T, Ring> b) {
    if (!(a.ring() == b.ring())) throw std::invalid_argument("gcd: the polynomials are over different rings");
    while (!b.is_zero()) {
        Polynomial<T, Ring> r = a % b;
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
 * @param points the points.
 * @param ring   the coefficient ring, which must be a field.
 * @throws std::invalid_argument if two points share an x, or a coordinate is not in the ring.
 */
template <class T, class Ring = NumberRing<T>>
Polynomial<T, Ring> interpolate(const std::vector<std::pair<T, T>>& points, Ring ring = Ring()) {
    static_assert(!std::is_integral<T>::value, "interpolation divides, so the coefficients must form a field");
    using P = Polynomial<T, Ring>;
    const std::size_t n = points.size();
    for (std::size_t i = 0; i < n; ++i) {
        ring.require(points[i].first);
        ring.require(points[i].second);
        for (std::size_t j = 0; j < i; ++j)
            if (ring.equal(points[i].first, points[j].first))
                throw std::invalid_argument("interpolate: two points have the same x");
    }
    std::vector<T> d;
    for (const auto& p : points) d.push_back(p.second);
    // After round k, d[i] (i >= k) is the divided difference f[x_{i-k}, ..., x_i].
    for (std::size_t k = 1; k < n; ++k)
        for (std::size_t i = n - 1; i >= k; --i)
            d[i] = ring.div(ring.sub(d[i], d[i - 1]), ring.sub(points[i].first, points[i - k].first));
    // Newton form, evaluated like Horner: d0 + (x - x0)(d1 + (x - x1)(d2 + ...))
    P p = P::zero(ring);
    for (std::size_t i = n; i-- > 0;)
        p = p * P(std::vector<T>{ring.neg(points[i].first), ring.one()}, ring) + P::constant(d[i], ring);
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
