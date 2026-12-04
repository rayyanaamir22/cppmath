#pragma once
#include "cppmath/abstract_algebra/lie/LieAlgebra.hpp"
#include "cppmath/abstract_algebra/lie/LieGroup.hpp"

namespace cppmath {
namespace abstract_algebra {

/** @brief Example concrete structures for tests and demos; not part of the abstract hierarchy. */
namespace example {

/** @brief xX + yY + zZ in the Heisenberg algebra: the strictly upper triangular 3 × 3 matrix [[0, x, z], [0, 0, y], [0, 0, 0]]. */
struct HeisenbergElement {
    double x;  ///< coordinate along X
    double y;  ///< coordinate along Y
    double z;  ///< coordinate along Z, the central direction
    /// Same coordinates, exactly.
    bool operator==(const HeisenbergElement& o) const { return x == o.x && y == o.y && z == o.z; }
};

/**
 * @brief The Heisenberg Lie algebra 𝔥₃: basis X, Y, Z with [X, Y] = Z and Z central.
 *
 * The bracket is the matrix commutator: [(x, y, z), (x', y', z')] = (0, 0, xy' - yx'). Nilpotent: every bracket of
 * two brackets is 0. It is the algebra of the canonical commutation relation of quantum mechanics, and of
 * `HeisenbergGroup`.
 */
class HeisenbergAlgebra : public LieAlgebra<HeisenbergAlgebra, HeisenbergElement> {
public:
    /// The algebra, named "Heisenberg".
    HeisenbergAlgebra();
    const AlgebraicOperation<HeisenbergElement, HeisenbergAlgebra>& bracket_op() const override { return bracket_; }
    std::size_t dimension() const override { return 3; }
    std::vector<double> coordinates(const HeisenbergElement& e) const override { return {e.x, e.y, e.z}; }
    /** @brief (x, y, z). @throws std::invalid_argument unless there are 3 coordinates. */
    HeisenbergElement from_coordinates(const std::vector<double>& c) const override;

private:
    LieBracket<HeisenbergElement, HeisenbergAlgebra> bracket_;
};

/** @brief An element of the Heisenberg group: the upper unitriangular matrix [[1, x, z], [0, 1, y], [0, 0, 1]]. */
struct HeisenbergGroupElement {
    double x;  ///< entry (0, 1)
    double y;  ///< entry (1, 2)
    double z;  ///< entry (0, 2)
    /// Same entries, exactly.
    bool operator==(const HeisenbergGroupElement& o) const { return x == o.x && y == o.y && z == o.z; }
};

/**
 * @brief The Heisenberg group H₃: upper unitriangular 3 × 3 real matrices, with the matrix product
 *        (x, y, z)(x', y', z') = (x + x', y + y', z + z' + xy').
 *
 * Non-abelian but nilpotent, so its exponential is a finite sum: exp(X) = I + X + X²/2, that is
 * exp(x, y, z) = (x, y, z + xy/2). exp and log are exact inverses on the whole group.
 */
class HeisenbergGroup : public LieGroup<HeisenbergGroup, HeisenbergGroupElement, HeisenbergAlgebra> {
public:
    /** @param tolerance distance within which elements are equal. @throws std::invalid_argument if negative. */
    explicit HeisenbergGroup(double tolerance = 1e-12);
    const AlgebraicOperation<HeisenbergGroupElement, HeisenbergGroup>& operation() const override { return product_; }
    const HeisenbergAlgebra& algebra() const override { return algebra_; }
    /** @brief (-x, -y, -z + xy). */
    HeisenbergGroupElement inverse(const HeisenbergGroupElement& g) const override;
    bool is_abelian() const override { return false; }
    /** @brief (x, y, z + xy/2). */
    HeisenbergGroupElement exp(const HeisenbergElement& x) const override;
    /** @brief (x, y, z - xy/2). */
    HeisenbergElement log(const HeisenbergGroupElement& g) const override;
    /** @brief The Euclidean distance between the entries. */
    double distance(const HeisenbergGroupElement& a, const HeisenbergGroupElement& b) const override;
    /** @brief g X g⁻¹ = (x, y, z + a y - b x) for g = (a, b, c): only the central coordinate moves. */
    HeisenbergElement adjoint(const HeisenbergGroupElement& g, const HeisenbergElement& x) const override;
    /** @brief Whether every entry is finite. */
    bool contains(const HeisenbergGroupElement& g) const override;
    /** @brief A sample: the 27 elements with entries in {-1, 0, 1}. */
    std::vector<HeisenbergGroupElement> elements() const override;

private:
    HeisenbergAlgebra algebra_;
    LieGroupProduct<HeisenbergGroupElement, HeisenbergGroup> product_;
};

} // namespace example
} // namespace abstract_algebra
} // namespace cppmath
