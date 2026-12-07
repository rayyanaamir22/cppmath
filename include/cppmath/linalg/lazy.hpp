#pragma once
#include "cppmath/linalg/vector.hpp"
#include <cstddef>
#include <stdexcept>

/**
 * @brief Expression templates: `a + b + c` on vectors computed in one loop, without temporary vectors.
 *
 * Eager `a + b + c + d` with `Vector::operator+` makes three temporary vectors: it allocates three times and walks
 * memory six times (read two, write one, per `+`). Here the sum is first built as a *type*,
 * `Sum<Sum<Sum<Ref, Ref>, Ref>, Ref>`, a small object holding pointers to the operands; nothing is computed until
 * `evaluate`, which runs one loop whose body the compiler inlines to `a[i] + b[i] + c[i] + d[i]`.
 * @code
 * using namespace cppmath::linalg;
 * Vector r = lazy::evaluate(lazy::ref(a) + b + 2.0 * lazy::ref(c) - d);
 * @endcode
 *
 * **Lifetime:** an expression holds pointers into its vectors, not copies. Evaluate it in the statement that builds
 * it (as above), while the vectors are alive; don't keep one in an `auto` variable past them.
 *
 * Whether this is worth having is a benchmark question (`benchmarks/linalg/bench_lazy`, recorded in
 * benchmarks/benchmarks.md): it pays when vectors are large, where the eager temporaries cost memory traffic.
 */
namespace cppmath {
namespace linalg {
namespace lazy {

/**
 * @brief The base of every expression node (CRTP: E is the node's own type, so `self()` needs no virtual call).
 *
 * A node has `size()` and `operator[](i)`, the i-th component of its value, computed on demand.
 */
template <class E>
struct Expr {
    /// This node as its concrete type.
    const E& self() const { return static_cast<const E&>(*this); }
};

/** @brief A leaf: a view of a vector's components (non-owning; the vector must outlive it). */
struct Ref : Expr<Ref> {
    const double* p;   ///< the components
    std::size_t n;     ///< how many
    /// Component i.
    double operator[](std::size_t i) const { return p[i]; }
    /// The dimension.
    std::size_t size() const { return n; }
};

/** @brief Wraps a vector as an expression, to start a lazy computation: `lazy::ref(a) + b`. */
inline Ref ref(const Vector& v) { return Ref{{}, v.data(), v.size()}; }

/** @brief The node l ± r. Holds its operands by value (they are small: pointers and nested nodes). */
template <class L, class R, int Sign>
struct Sum : Expr<Sum<L, R, Sign>> {
    L l;   ///< left operand
    R r;   ///< right operand
    /**
     * @brief The node for l + r (Sign = 1) or l − r (Sign = −1).
     * @throws std::invalid_argument if the operands' sizes differ.
     */
    Sum(const L& left, const R& right) : l(left), r(right) {
        if (l.size() != r.size()) throw std::invalid_argument("lazy: vectors must have the same dimension");
    }
    /// Component i.
    double operator[](std::size_t i) const { return Sign > 0 ? l[i] + r[i] : l[i] - r[i]; }
    /// The dimension.
    std::size_t size() const { return l.size(); }
};

/** @brief The node s · e. */
template <class E>
struct Scaled : Expr<Scaled<E>> {
    double s;   ///< the scalar
    E e;        ///< the expression
    /// Builds s · e.
    Scaled(double scalar, const E& expr) : s(scalar), e(expr) {}
    /// Component i.
    double operator[](std::size_t i) const { return s * e[i]; }
    /// The dimension.
    std::size_t size() const { return e.size(); }
};

/** @brief l + r, lazily. @throws std::invalid_argument if the sizes differ. */
template <class L, class R>
Sum<L, R, 1> operator+(const Expr<L>& l, const Expr<R>& r) { return {l.self(), r.self()}; }
/** @brief l − r, lazily. @throws std::invalid_argument if the sizes differ. */
template <class L, class R>
Sum<L, R, -1> operator-(const Expr<L>& l, const Expr<R>& r) { return {l.self(), r.self()}; }
/** @brief e + v, lazily. @throws std::invalid_argument if the sizes differ. */
template <class L>
Sum<L, Ref, 1> operator+(const Expr<L>& l, const Vector& r) { return {l.self(), ref(r)}; }
/** @brief e − v, lazily. @throws std::invalid_argument if the sizes differ. */
template <class L>
Sum<L, Ref, -1> operator-(const Expr<L>& l, const Vector& r) { return {l.self(), ref(r)}; }
/** @brief v + e, lazily. @throws std::invalid_argument if the sizes differ. */
template <class R>
Sum<Ref, R, 1> operator+(const Vector& l, const Expr<R>& r) { return {ref(l), r.self()}; }
/** @brief v − e, lazily. @throws std::invalid_argument if the sizes differ. */
template <class R>
Sum<Ref, R, -1> operator-(const Vector& l, const Expr<R>& r) { return {ref(l), r.self()}; }
/** @brief s · e, lazily. */
template <class E>
Scaled<E> operator*(double s, const Expr<E>& e) { return {s, e.self()}; }
/** @brief e · s, lazily. */
template <class E>
Scaled<E> operator*(const Expr<E>& e, double s) { return {s, e.self()}; }

/** @brief Computes the expression into a new vector: one loop, one allocation. */
template <class E>
Vector evaluate(const Expr<E>& expr) {
    const E& e = expr.self();
    Vector out(e.size());
    double* o = out.data();
    for (std::size_t i = 0; i < e.size(); ++i) o[i] = e[i];
    return out;
}

} // namespace lazy
} // namespace linalg
} // namespace cppmath
