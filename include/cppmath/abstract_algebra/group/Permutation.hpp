#pragma once
#include <cstddef>
#include <string>
#include <vector>

namespace cppmath {
namespace abstract_algebra {

/**
 * @brief A permutation of {0, 1, ..., n − 1}: a bijection, stored as the image of each point.
 *
 * A plain value (like `Quaternion`), so permutation groups need no parent pointers. Products follow the convention
 * of functions: `p * q` applies q first, then p. Points are numbered from 0 in cycle notation too: `(0 1 2)` sends
 * 0 to 1, 1 to 2 and 2 to 0.
 *
 * Invariant: `images()` is a rearrangement of 0, ..., n − 1.
 */
class Permutation {
public:
    /** @brief The permutation sending i to images[i]. @throws std::invalid_argument if that is not a bijection of 0..n−1. */
    explicit Permutation(std::vector<std::size_t> images);
    /** @brief The identity on n points. */
    static Permutation identity(std::size_t n);
    /**
     * @brief The product of disjoint (or not) cycles on n points, applied right to left: `{{0, 1}, {1, 2}}` is (0 1)(1 2).
     * @throws std::invalid_argument if a point is ≥ n or repeats within a cycle.
     */
    static Permutation from_cycles(std::size_t n, const std::vector<std::vector<std::size_t>>& cycles);

    /// n, the number of points.
    std::size_t degree() const { return images_.size(); }
    /// The image of i (unchecked).
    std::size_t operator()(std::size_t i) const { return images_[i]; }
    /// The images of 0, ..., n − 1.
    const std::vector<std::size_t>& images() const { return images_; }

    /** @brief The composite p ∘ q: apply `q` first. @throws std::invalid_argument if the degrees differ. */
    Permutation operator*(const Permutation& q) const;
    /** @brief The inverse permutation. */
    Permutation inverse() const;

    /** @brief The disjoint cycles of length ≥ 2, each starting at its smallest point, ordered by that point. */
    std::vector<std::vector<std::size_t>> cycles() const;
    /** @brief The lengths of all cycles, fixed points included, descending: a partition of n. (0 1)(2 3 4) on 6 points is 3, 2, 1. */
    std::vector<std::size_t> cycle_type() const;
    /** @brief The order: the least k ≥ 1 with p^k = identity, the lcm of the cycle lengths. */
    unsigned long long order() const;
    /** @brief The sign, +1 for even and −1 for odd: (−1)^(n − number of cycles). A homomorphism Sₙ → {±1}. */
    int sign() const;
    /// Whether every point is fixed.
    bool is_identity() const;

    /** @brief Cycle notation: `(0 1 2)(3 4)`, and `()` for the identity. */
    std::string toString() const;

    /// The same images.
    bool operator==(const Permutation& o) const { return images_ == o.images_; }
    /// Different images.
    bool operator!=(const Permutation& o) const { return images_ != o.images_; }
    /// Lexicographic order on the images, so permutations can be sorted and kept in sets.
    bool operator<(const Permutation& o) const { return images_ < o.images_; }

private:
    std::vector<std::size_t> images_;
};

} // namespace abstract_algebra
} // namespace cppmath
