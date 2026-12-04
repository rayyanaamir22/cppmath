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

} // namespace abstract_algebra
} // namespace cppmath
