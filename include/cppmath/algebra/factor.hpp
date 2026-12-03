#pragma once
#include "cppmath/algebra/polynomial.hpp"
#include "cppmath/algebra/roots.hpp"
#include <algorithm>
#include <random>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

/**
 * @brief Factoring polynomials over finite fields into irreducibles (Cantor–Zassenhaus).
 *
 * The coefficient ring must be a finite field that provides `characteristic()`, `pth_root(a)`, `size()` and
 * `element(k)` (see NumberRing), such as `abstract_algebra::example::FiniteFieldCoefficients`.
 */
namespace cppmath {
namespace algebra {

namespace detail {
template <class Ring, class T, class = void>
struct is_finite_field_ring : std::false_type {};
template <class Ring, class T>
struct is_finite_field_ring<Ring, T, std::void_t<decltype(std::declval<const Ring&>().size()),
                                                 decltype(std::declval<const Ring&>().element(0ULL))>>
    : has_pth_roots<Ring, T> {};

template <class T, class Ring>
void require_finite_field() {
    static_assert(is_finite_field_ring<Ring, T>::value,
                  "factoring needs a finite field ring: characteristic(), pth_root(a), size() and element(k)");
}

// base^e mod m, by repeated squaring, every product reduced at once so degrees stay below deg m.
template <class T, class Ring>
Polynomial<T, Ring> power_mod(Polynomial<T, Ring> base, unsigned long long e, const Polynomial<T, Ring>& m) {
    Polynomial<T, Ring> result = Polynomial<T, Ring>::constant(m.ring().one(), m.ring()) % m;
    base = base % m;
    for (; e > 0; e >>= 1) {
        if (e & 1) result = result * base % m;
        if (e > 1) base = base * base % m;
    }
    return result;
}

// Splits g, a monic product of distinct irreducibles all of degree d, into those irreducibles.
//
// For a random a, the element a^((q^d - 1)/2) is ±1 modulo each irreducible factor (F_q[x]/(f) is a field with q^d
// elements, whose nonzero elements square to 1 after (q^d - 1)/2 steps), with each sign equally likely. So
// gcd(g, that - 1) catches a random half of the factors: usually a proper split. (q^d - 1)/2 can be far beyond 64
// bits, so it is computed as ((q - 1)/2) (1 + q + ... + q^(d-1)), using a^(q^i) = a applied i times to x -> x^q.
// In characteristic 2 there is no ±1; the trace a + a^2 + a^4 + ... (to 2^(md-1), for q = 2^m) is 0 or 1 instead.
template <class T, class Ring>
void equal_degree(const Polynomial<T, Ring>& g, std::size_t d, std::mt19937_64& rng, std::vector<Polynomial<T, Ring>>& out) {
    using P = Polynomial<T, Ring>;
    if (static_cast<std::size_t>(g.degree()) == d) {
        out.push_back(g);
        return;
    }
    const auto& ring = g.ring();
    const unsigned long long q = ring.size();
    for (;;) {
        std::vector<T> c;
        for (std::ptrdiff_t i = 0; i < g.degree(); ++i) c.push_back(ring.element(rng() % q));
        const P a(c, ring);
        if (a.degree() < 1) continue;
        P test = P::zero(ring);
        if (q % 2 == 1) {
            P frobenius = a, product = a;   // a^(q^i), and the product of those so far
            for (std::size_t i = 1; i < d; ++i) {
                frobenius = power_mod(frobenius, q, g);
                product = product * frobenius % g;
            }
            test = power_mod(product, (q - 1) / 2, g) - P::constant(ring.one(), ring);
        } else {
            std::size_t m = 0;
            for (unsigned long long size = q; size > 1; size >>= 1) ++m;   // q = 2^m
            P square = a;
            test = a;
            for (std::size_t i = 1; i < m * d; ++i) {
                square = square * square % g;
                test = test + square;
            }
        }
        const P h = gcd(g, test);
        if (h.degree() > 0 && h.degree() < g.degree()) {
            equal_degree(h, d, rng, out);
            equal_degree(g / h, d, rng, out);
            return;
        }
    }
}
} // namespace detail

/**
 * @brief Groups the irreducible factors of a square-free f by degree: pairs (g_d, d), where g_d is the monic product of
 *        all irreducible factors of degree d, by ascending d.
 *
 * x^(q^d) - x is the product of every monic irreducible whose degree divides d, so gcd(f, x^(q^d) - x), taken for
 * d = 1, 2, ... after removing the factors already found, collects those of degree exactly d.
 * @throws std::invalid_argument if f is zero or not square-free (use `square_free_factors` first).
 */
template <class T, class Ring>
std::vector<std::pair<Polynomial<T, Ring>, std::size_t>> distinct_degree_factors(const Polynomial<T, Ring>& f) {
    detail::require_finite_field<T, Ring>();
    using P = Polynomial<T, Ring>;
    if (f.is_zero()) throw std::invalid_argument("distinct_degree_factors: the zero polynomial has no factorisation");
    std::vector<std::pair<P, std::size_t>> out;
    if (f.degree() < 1) return out;
    if (gcd(f, f.derivative()).degree() > 0)
        throw std::invalid_argument("distinct_degree_factors: the polynomial has a repeated factor");
    const P x = P::x(f.ring());
    P rest = f.monic(), power = x;   // power = x^(q^d) mod rest
    for (std::size_t d = 1; static_cast<std::ptrdiff_t>(2 * d) <= rest.degree(); ++d) {
        power = detail::power_mod(power, f.ring().size(), rest);
        P g = gcd(rest, power - x);
        if (g.degree() > 0) {
            rest = rest / g;
            power = power % rest;
            out.emplace_back(std::move(g), d);
        }
    }
    // No factor of degree at most half of what's left: it is irreducible.
    if (rest.degree() > 0) out.emplace_back(rest, static_cast<std::size_t>(rest.degree()));
    return out;
}

/**
 * @brief The factorisation into monic irreducibles: f = leading(f) * g_1^(m_1) * g_2^(m_2) * ...
 *
 * Square-free factorisation, then distinct-degree, then equal-degree factorisation (Cantor–Zassenhaus). The last step
 * is randomised with a fixed seed: the answer is always correct and the same each time; only the running time depends
 * on the random choices.
 * @return the pairs (g_i, m_i), sorted by degree and then multiplicity; none for a constant.
 * @throws std::invalid_argument if f is zero.
 */
template <class T, class Ring>
std::vector<std::pair<Polynomial<T, Ring>, unsigned>> factor(const Polynomial<T, Ring>& f) {
    detail::require_finite_field<T, Ring>();
    if (f.is_zero()) throw std::invalid_argument("factor: the zero polynomial has no factorisation");
    std::vector<std::pair<Polynomial<T, Ring>, unsigned>> out;
    std::mt19937_64 rng(0x5eed);
    for (const auto& square_free : square_free_factors(f))
        for (const auto& group : distinct_degree_factors(square_free.first)) {
            std::vector<Polynomial<T, Ring>> irreducibles;
            detail::equal_degree(group.first, group.second, rng, irreducibles);
            for (auto& g : irreducibles) out.emplace_back(std::move(g), square_free.second);
        }
    std::stable_sort(out.begin(), out.end(), [](const auto& a, const auto& b) {
        return a.first.degree() != b.first.degree() ? a.first.degree() < b.first.degree() : a.second < b.second;
    });
    return out;
}

/**
 * @brief Whether f is irreducible: not constant, and not a product of two polynomials of lower degree.
 *
 * Rabin's test, for f of degree n: f divides x^(q^n) - x (so every factor has degree dividing n), and for each prime
 * r dividing n, gcd(f, x^(q^(n/r)) - x) = 1 (so no factor has a smaller such degree).
 * @throws std::invalid_argument if f is zero.
 */
template <class T, class Ring>
bool is_irreducible(const Polynomial<T, Ring>& f) {
    detail::require_finite_field<T, Ring>();
    using P = Polynomial<T, Ring>;
    if (f.is_zero()) throw std::invalid_argument("is_irreducible: the zero polynomial");
    const auto n = static_cast<std::size_t>(std::max<std::ptrdiff_t>(f.degree(), 0));
    if (n < 1) return false;   // constants are units, not irreducibles
    const P g = f.monic(), x = P::x(f.ring());
    auto frobenius_power = [&](std::size_t k) {   // x^(q^k) mod g
        P power = x % g;
        for (std::size_t i = 0; i < k; ++i) power = detail::power_mod(power, f.ring().size(), g);
        return power;
    };
    if (!(frobenius_power(n) - x % g).is_zero()) return false;
    std::size_t rest = n;
    for (std::size_t r = 2; r <= rest; ++r) {
        if (rest % r != 0) continue;
        while (rest % r == 0) rest /= r;
        if (gcd(g, frobenius_power(n / r) - x).degree() > 0) return false;
    }
    return true;
}

} // namespace algebra
} // namespace cppmath
