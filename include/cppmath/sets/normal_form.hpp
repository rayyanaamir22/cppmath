#pragma once
#include "cppmath/sets/Set.hpp"
#include <memory>
#include <optional>
#include <vector>

/**
 * @brief A canonical form for subsets of the real line, and the questions it makes decidable.
 */
namespace cppmath {
namespace sets {

/** @brief One nonempty interval; a single point is the closed interval [a, a]. Infinite ends are open. */
struct Piece {
    double lower;        ///< left endpoint
    double upper;        ///< right endpoint
    bool lower_closed;   ///< whether the left endpoint belongs to it
    bool upper_closed;   ///< whether the right endpoint belongs to it
    /// Same endpoints, same kind.
    bool operator==(const Piece& o) const {
        return lower == o.lower && upper == o.upper && lower_closed == o.lower_closed && upper_closed == o.upper_closed;
    }
};

/**
 * @brief The set as a sorted list of pieces, no two of which overlap or could be joined.
 *
 * Every set built from intervals, finite sets, unions and intersections has exactly one such list, so two sets
 * have the same elements exactly when their lists are equal. Endpoints are compared exactly (unlike
 * `Set::contains`, which has a small tolerance).
 * @throws std::invalid_argument if the set involves a kind with no interval description (a PredicateSet).
 */
std::vector<Piece> normalize(const Set& set);

/** @brief The set made of these pieces, as the simplest Set objects (points are gathered in one FiniteSet). */
std::unique_ptr<Set> from_pieces(const std::vector<Piece>& pieces);

/** @brief Whether a and b have the same elements. @throws std::invalid_argument as for normalize. */
bool equivalent(const Set& a, const Set& b);

/** @brief Whether every element of a is in b. @throws std::invalid_argument as for normalize, unless a is finite. */
bool is_subset(const Set& a, const Set& b);

/** @brief The elements of a that are not in b; an unsimplified intersection if a PredicateSet is involved. */
std::unique_ptr<Set> difference(const Set& a, const Set& b);

/**
 * @brief The elements of a set that is visibly finite, ascending; nothing if it isn't.
 *
 * Covers finite and empty sets, one-point intervals, unions of finite sets, and intersections where at least one
 * side is finite.
 */
std::optional<std::vector<double>> finite_elements(const Set& set);

/**
 * @brief Number of elements: a count, or infinity.
 * @throws std::invalid_argument if it can't be decided (a PredicateSet over an infinite domain).
 */
double cardinality(const Set& set);

} // namespace sets
} // namespace cppmath
