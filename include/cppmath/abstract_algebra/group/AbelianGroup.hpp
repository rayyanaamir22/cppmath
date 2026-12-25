#pragma once
#include "cppmath/abstract_algebra/group/FiniteGroup.hpp"
#include "cppmath/number_theory/big_integer.hpp"
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

/**
 * @brief The fundamental theorem of finitely generated abelian groups, by the Smith normal form over ℤ.
 *
 * **Theorem.** Every finitely generated abelian group is isomorphic to
 *     ℤ^r ⊕ ℤ/d₁ ⊕ ℤ/d₂ ⊕ ⋯ ⊕ ℤ/d_k,   with d₁ | d₂ | ⋯ | d_k and every d_i > 1,
 * and r (the free rank) and the **invariant factors** d_i are determined by the group. Splitting each ℤ/d_i by the
 * Chinese remainder theorem gives the equivalent **elementary divisor** form ℤ^r ⊕ ⨁ ℤ/p^e, also unique (up to order).
 *
 * The proof is an algorithm: a group with n generators and relations R (one row per relation Σ a_j g_j = 0) is
 * ℤⁿ / (row space of R). Row and column operations over ℤ (invertible ones: swaps, adding an integer multiple, negating)
 * change the presentation but not the group, and bring R to its Smith normal form diag(d₁, …, d_s, 0, …): then
 * the group is ⨁ ℤ/d_i ⊕ ℤ^(n − s), and the d_i equal to 1 drop out.
 */
namespace cppmath {
namespace abstract_algebra {

/** @brief A matrix of integers, row by row. */
using IntegerMatrix = std::vector<std::vector<number_theory::BigInteger>>;

/**
 * @brief The diagonal of the Smith normal form of an integer matrix: d₁ | d₂ | ⋯, non-negative, zeros last.
 *
 * Unimodular row and column operations, choosing as pivot an entry of least size and dividing with remainder until it
 * divides its row, its column, and then the whole rest of the matrix. The d_i are unique: d₁ d₂ ⋯ d_k is the gcd of
 * the k x k minors.
 * @return min(rows, cols) entries (none for an empty matrix).
 * @throws std::invalid_argument if the rows differ in length.
 */
std::vector<number_theory::BigInteger> smith_normal_form(IntegerMatrix a);

/**
 * @brief A finitely generated abelian group up to isomorphism: ℤ^r ⊕ ℤ/d₁ ⊕ ⋯ ⊕ ℤ/d_k with d₁ | ⋯ | d_k, d_i > 1.
 *
 * The form the theorem says is unique, so two groups are isomorphic exactly when these are equal (`operator==`).
 * Invariant: every d_i > 1, and each divides the next.
 */
class FinitelyGeneratedAbelianGroup {
public:
    /**
     * @brief ℤ^r ⊕ ℤ/n₁ ⊕ ⋯ for any cyclic orders n_i ≥ 1, brought to invariant factors: ℤ/2 ⊕ ℤ/3 is ℤ/6.
     * @throws std::invalid_argument if some n_i < 1.
     */
    explicit FinitelyGeneratedAbelianGroup(std::size_t free_rank = 0, const std::vector<number_theory::BigInteger>& cyclic_orders = {});

    /**
     * @brief The group ⟨g₁, …, g_n | relations⟩ = ℤⁿ / (the rows' span), each row a relation Σ a_j g_j = 0.
     * @throws std::invalid_argument if a relation doesn't have n entries.
     */
    static FinitelyGeneratedAbelianGroup from_presentation(std::size_t generators, const IntegerMatrix& relations);

    /// r: the number of copies of ℤ.
    std::size_t free_rank() const { return rank_; }
    /// d₁ | d₂ | ⋯ | d_k, each > 1: the torsion part is ℤ/d₁ ⊕ ⋯ ⊕ ℤ/d_k.
    const std::vector<number_theory::BigInteger>& invariant_factors() const { return factors_; }
    /**
     * @brief The elementary divisors p^e, by prime then exponent: ℤ/12 is ℤ/4 ⊕ ℤ/3, written (2, 2), (3, 1).
     * @throws std::out_of_range if an invariant factor doesn't fit 63 bits (it must be factored).
     */
    std::vector<std::pair<number_theory::BigInteger, unsigned>> elementary_divisors() const;
    /// Whether the group is finite: no free part.
    bool is_finite() const { return rank_ == 0; }
    /** @brief The number of elements, d₁ ⋯ d_k (1 for the trivial group). @throws std::domain_error if it is infinite. */
    number_theory::BigInteger order() const;
    /** @brief Whether it is cyclic: ℤ, or ℤ/d, or trivial. */
    bool is_cyclic() const { return rank_ + factors_.size() <= 1; }
    /** @brief Isomorphic: the same free rank and invariant factors. */
    bool operator==(const FinitelyGeneratedAbelianGroup& o) const { return rank_ == o.rank_ && factors_ == o.factors_; }
    /// Not isomorphic.
    bool operator!=(const FinitelyGeneratedAbelianGroup& o) const { return !(*this == o); }
    /** @brief e.g. `ℤ^2 ⊕ ℤ/2 ⊕ ℤ/6`, `ℤ/12`, `0` for the trivial group. */
    std::string toString() const;
    /** @brief e.g. `\mathbb{Z}^{2} \oplus \mathbb{Z}/2\mathbb{Z} \oplus \mathbb{Z}/6\mathbb{Z}`. */
    std::string toLatex() const;

private:
    std::size_t rank_ = 0;
    std::vector<number_theory::BigInteger> factors_;
};

/**
 * @brief Every abelian group of order n, up to isomorphism, one per choice of a partition of each prime's exponent.
 *
 * So there are p(e₁) p(e₂) ⋯ of them for n = p₁^e₁ p₂^e₂ ⋯ (p the partition function): 2 of order 4 (ℤ/4, ℤ/2 ⊕
 * ℤ/2), 3 of order 8, 6 of order 72. Ordered as the partitions come, finest last per prime.
 * @throws std::invalid_argument if n is 0.
 */
std::vector<FinitelyGeneratedAbelianGroup> abelian_groups_of_order(unsigned long long n);

/**
 * @brief The isomorphism type of a finite abelian group given by its elements and operation.
 *
 * The presentation with one generator e_g per element and the relations e_a + e_b = e_{ab} (the multiplication
 * table) is the group itself; its Smith normal form gives the invariant factors. O(|G|²) relations, so this is for
 * the small groups of coursework.
 * @tparam G a FiniteGroup.
 * @throws std::invalid_argument if the group is not abelian.
 */
template <class G>
FinitelyGeneratedAbelianGroup structure_of(const G& group) {
    const auto elements = group.elements();
    const std::size_t n = elements.size();
    auto index = [&](const typename G::element_type& x) {
        for (std::size_t i = 0; i < n; ++i)
            if (group.equal(elements[i], x)) return i;
        throw std::logic_error("structure_of: a product is not among the elements");
    };
    IntegerMatrix relations;
    for (std::size_t a = 0; a < n; ++a)
        for (std::size_t b = a; b < n; ++b) {
            const auto ab = group.compose(elements[a], elements[b]);
            if (!group.equal(ab, group.compose(elements[b], elements[a])))
                throw std::invalid_argument("structure_of: " + group.name() + " is not abelian");
            std::vector<number_theory::BigInteger> row(n);
            row[a] += number_theory::BigInteger(1);
            row[b] += number_theory::BigInteger(1);
            row[index(ab)] -= number_theory::BigInteger(1);
            relations.push_back(std::move(row));
        }
    return FinitelyGeneratedAbelianGroup::from_presentation(n, relations);
}

namespace example {

class CyclicProduct;

/** @brief Componentwise addition in ℤ/n₁ × ⋯ × ℤ/n_k. */
class CyclicProductAddition : public AlgebraicOperation<std::vector<long long>, CyclicProduct> {
public:
    /// The binary operation, named "+".
    CyclicProductAddition() : AlgebraicOperation("+", 2) {}
    std::vector<long long> operate(const std::vector<long long>& a, const std::vector<long long>& b, const CyclicProduct& g) const override;
    bool is_associative(const CyclicProduct&) const override { return true; }
    bool is_commutative(const CyclicProduct&) const override { return true; }
    bool has_identity(const CyclicProduct&) const override { return true; }
    std::vector<long long> identity(const CyclicProduct& g) const override;
};

/**
 * @brief The direct product ℤ/n₁ × ⋯ × ℤ/n_k as a FiniteGroup of plain values (tuples of residues).
 *
 * The groups the theorem says every finite abelian group is isomorphic to. Its own invariant factors need not be the
 * n_i: ℤ/2 × ℤ/3 is ℤ/6 (`structure_of`).
 * Invariant: every residue is in [0, n_i).
 */
class CyclicProduct : public FiniteGroup<CyclicProduct, std::vector<long long>> {
public:
    /** @brief ℤ/n₁ × ⋯ × ℤ/n_k. @throws std::invalid_argument if some n_i < 1, or the order exceeds 10^6. */
    explicit CyclicProduct(std::vector<long long> moduli);
    const AlgebraicOperation<std::vector<long long>, CyclicProduct>& operation() const override { return op_; }
    /** @brief The negative, componentwise. */
    std::vector<long long> inverse(const std::vector<long long>& a) const override;
    /** @brief Exact equality. */
    bool equal(const std::vector<long long>& a, const std::vector<long long>& b) const override { return a == b; }
    bool is_abelian() const override { return true; }
    /** @brief Whether x is a tuple of residues of the right length. */
    bool contains(const std::vector<long long>& x) const override;
    /** @brief Every tuple, in lexicographic order. */
    std::vector<std::vector<long long>> elements() const override;
    /// The moduli n_i.
    const std::vector<long long>& moduli() const { return moduli_; }

private:
    std::vector<long long> moduli_;
    CyclicProductAddition op_;
};

} // namespace example

} // namespace abstract_algebra
} // namespace cppmath
