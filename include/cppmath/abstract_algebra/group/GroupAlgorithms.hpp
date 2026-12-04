#pragma once
#include <vector>

/**
 * @brief Algorithms for any Group, finite or Lie: powers, commutators, conjugates, and checking the axioms.
 */
namespace cppmath {
namespace abstract_algebra {

/** @brief aⁿ, by repeated squaring; a negative n gives a power of a⁻¹, and a⁰ is the identity. */
template <class G>
typename G::element_type power(const G& group, const typename G::element_type& a, long long n) {
    auto base = n < 0 ? group.inverse(a) : a;
    unsigned long long e = n < 0 ? 0ULL - static_cast<unsigned long long>(n) : static_cast<unsigned long long>(n);
    auto result = group.identity();
    for (; e > 0; e >>= 1) {
        if (e & 1) result = group.compose(result, base);
        if (e > 1) base = group.compose(base, base);
    }
    return result;
}

/** @brief The commutator a b a⁻¹ b⁻¹, which is the identity exactly when a and b commute. */
template <class G>
typename G::element_type commutator(const G& group, const typename G::element_type& a, const typename G::element_type& b) {
    return group.compose(group.compose(a, b), group.compose(group.inverse(a), group.inverse(b)));
}

/** @brief The conjugate g a g⁻¹. */
template <class G>
typename G::element_type conjugate(const G& group, const typename G::element_type& g, const typename G::element_type& a) {
    return group.compose(group.compose(g, a), group.inverse(g));
}

/**
 * @brief Whether the group axioms hold on these samples: closure (`contains`), associativity on every triple, and the
 *        identity and inverses on every element, compared with the group's own `equal`.
 *
 * A finite group can pass `elements()` for a proof; for an infinite one, random samples are evidence.
 */
template <class G>
bool check_group_axioms(const G& group, const std::vector<typename G::element_type>& samples) {
    const auto e = group.identity();
    if (!group.contains(e)) return false;
    for (const auto& a : samples) {
        if (!group.equal(group.compose(a, e), a) || !group.equal(group.compose(e, a), a)) return false;
        if (!group.equal(group.compose(a, group.inverse(a)), e) || !group.equal(group.compose(group.inverse(a), a), e))
            return false;
        for (const auto& b : samples) {
            if (!group.contains(group.compose(a, b))) return false;
            for (const auto& c : samples)
                if (!group.equal(group.compose(group.compose(a, b), c), group.compose(a, group.compose(b, c)))) return false;
        }
    }
    return true;
}

/**
 * @brief Whether f: G → H respects the operations on these samples: f(ab) = f(a) f(b) for every pair, and f(e) = e.
 *
 * @param from    the group G.
 * @param to      the group H.
 * @param f       the map, from G's elements to H's.
 * @param samples elements of G to check on (all of them, for a finite G, to prove it).
 */
template <class G, class H, class F>
bool is_homomorphism(const G& from, const H& to, F f, const std::vector<typename G::element_type>& samples) {
    if (!to.equal(f(from.identity()), to.identity())) return false;
    for (const auto& a : samples)
        for (const auto& b : samples)
            if (!to.equal(f(from.compose(a, b)), to.compose(f(a), f(b)))) return false;
    return true;
}

/**
 * @brief The elements of G that f sends to the identity of H: the kernel of a homomorphism, a normal subgroup.
 *
 * Looks through `from.elements()`: for a finite group that is the kernel; for an infinite one, only the kernel's
 * elements among the sample.
 */
template <class G, class H, class F>
std::vector<typename G::element_type> kernel(const G& from, const H& to, F f) {
    std::vector<typename G::element_type> out;
    for (const auto& a : from.elements())
        if (to.equal(f(a), to.identity())) out.push_back(a);
    return out;
}

} // namespace abstract_algebra
} // namespace cppmath
