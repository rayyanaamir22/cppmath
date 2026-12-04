#pragma once
#include "cppmath/abstract_algebra/group/Group.hpp"
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace cppmath {
namespace abstract_algebra {

namespace detail {
// Whether E has inverse(const G&) and equals(const E&), as GroupElement subclasses do.
template <class E, class G, class = void>
struct is_group_element : std::false_type {};
template <class E, class G>
struct is_group_element<E, G, std::void_t<decltype(std::declval<const E&>().inverse(std::declval<const G&>())),
                                          decltype(std::declval<const E&>().equals(std::declval<const E&>()))>>
    : std::true_type {};
} // namespace detail

/**
 * @brief A finite group: a Group whose elements can all be listed, with the algorithms that need that.
 *
 * The discrete counterpart of `LieGroup`. Elements are usually `GroupElement` subclasses that know their group, in
 * which case `inverse` and `equal` are taken from the element (`a.inverse(group)`, `a.equals(b)`). A finite group of
 * plain values (such as the quaternion group Q₈) overrides `inverse` and `equal` itself.
 *
 * The algorithms here go through `elements()`, so they cost O(|G|) or O(|G|²) group operations: fine for the small
 * groups of coursework, and the place where Cayley tables would later make each operation a lookup.
 *
 * @tparam Derived     the concrete group class (CRTP).
 * @tparam ElementType its element type.
 */
template<typename Derived, typename ElementType>
class FiniteGroup : public Group<Derived, ElementType> {
public:
    using Group<Derived, ElementType>::Group;

    /**
     * @brief The inverse, from the element when it is a GroupElement.
     * @throws std::logic_error if the element type has no `inverse` and the group didn't override this.
     */
    ElementType inverse(const ElementType& a) const override {
        if constexpr (detail::is_group_element<ElementType, Derived>::value) return a.inverse(derived());
        else throw std::logic_error("FiniteGroup: override inverse() for elements that are plain values");
    }
    /**
     * @brief Equality, from the element when it is a GroupElement.
     * @throws std::logic_error if the element type has no `equals` and the group didn't override this.
     */
    bool equal(const ElementType& a, const ElementType& b) const override {
        if constexpr (detail::is_group_element<ElementType, Derived>::value) return a.equals(b);
        else throw std::logic_error("FiniteGroup: override equal() for elements that are plain values");
    }

    /**
     * @brief The order of a: the least n >= 1 with aⁿ = identity. It divides |G| (Lagrange).
     * @throws std::invalid_argument if no power up to |G| is the identity, which means a is not in the group.
     */
    std::size_t element_order(const ElementType& a) const {
        const ElementType e = this->identity();
        ElementType power = a;
        for (std::size_t n = 1; n <= this->order(); ++n) {
            if (equal(power, e)) return n;
            power = this->compose(power, a);
        }
        throw std::invalid_argument("element_order: the element is not in the group");
    }

    /** @brief The centre Z(G): the elements that commute with every element. */
    std::vector<ElementType> center() const {
        const auto all = this->elements();
        std::vector<ElementType> out;
        for (const auto& z : all) {
            bool central = true;
            for (const auto& g : all) central = central && equal(this->compose(z, g), this->compose(g, z));
            if (central) out.push_back(z);
        }
        return out;
    }

    /** @brief The conjugacy classes {g a g⁻¹ : g in G}, which partition G; in the order `elements()` meets them. */
    std::vector<std::vector<ElementType>> conjugacy_classes() const {
        const auto all = this->elements();
        std::vector<std::vector<ElementType>> classes;
        std::vector<bool> placed(all.size(), false);
        for (std::size_t i = 0; i < all.size(); ++i) {
            if (placed[i]) continue;
            std::vector<ElementType> cls;
            for (std::size_t j = 0; j < all.size(); ++j) {
                if (placed[j]) continue;
                for (const auto& g : all)
                    if (equal(this->compose(this->compose(g, all[i]), inverse(g)), all[j])) {
                        placed[j] = true;
                        cls.push_back(all[j]);
                        break;
                    }
            }
            classes.push_back(std::move(cls));
        }
        return classes;
    }

private:
    const Derived& derived() const { return static_cast<const Derived&>(*this); }
};

} // namespace abstract_algebra
} // namespace cppmath
