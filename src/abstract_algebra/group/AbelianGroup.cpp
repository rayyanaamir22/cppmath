/**
 * @file AbelianGroup.cpp
 * @brief The Smith normal form over ℤ, and the classification of finitely generated abelian groups.
 */
#include "cppmath/abstract_algebra/group/AbelianGroup.hpp"
#include "cppmath/number_theory/prime.hpp"
#include <algorithm>
#include <functional>
#include <map>

namespace cppmath {
namespace abstract_algebra {

using number_theory::BigInteger;

namespace {
BigInteger absolute(const BigInteger& x) { return x < BigInteger(0) ? -x : x; }

// q = floor-ish quotient for the remainder step: a - q b has |a - q b| < |b| (truncating division is enough).
BigInteger quotient(const BigInteger& a, const BigInteger& b) { return a / b; }
} // namespace

std::vector<BigInteger> smith_normal_form(IntegerMatrix a) {
    const std::size_t m = a.size(), n = m ? a[0].size() : 0;
    for (const auto& row : a)
        if (row.size() != n) throw std::invalid_argument("smith_normal_form: the rows differ in length");
    const std::size_t s = std::min(m, n);
    std::vector<BigInteger> d;
    for (std::size_t t = 0; t < s; ++t) {
        for (;;) {
            // The pivot: an entry of least nonzero size in the submatrix from (t, t).
            std::size_t pi = m, pj = n;
            for (std::size_t i = t; i < m; ++i)
                for (std::size_t j = t; j < n; ++j)
                    if (!a[i][j].is_zero() && (pi == m || absolute(a[i][j]) < absolute(a[pi][pj]))) {
                        pi = i;
                        pj = j;
                    }
            if (pi == m) {   // the rest is zero
                for (std::size_t k = t; k < s; ++k) d.push_back(BigInteger(0));
                return d;
            }
            std::swap(a[t], a[pi]);
            for (auto& row : a) std::swap(row[t], row[pj]);
            // Reduce the pivot's column and row by it. A nonzero remainder is smaller than the pivot: start again.
            bool clean = true;
            for (std::size_t i = t + 1; i < m; ++i) {
                if (a[i][t].is_zero()) continue;
                const BigInteger q = quotient(a[i][t], a[t][t]);
                for (std::size_t j = t; j < n; ++j) a[i][j] -= q * a[t][j];
                clean = clean && a[i][t].is_zero();
            }
            for (std::size_t j = t + 1; j < n; ++j) {
                if (a[t][j].is_zero()) continue;
                const BigInteger q = quotient(a[t][j], a[t][t]);
                for (std::size_t i = t; i < m; ++i) a[i][j] -= q * a[i][t];
                clean = clean && a[t][j].is_zero();
            }
            if (!clean) continue;
            // The pivot must divide everything left, or d₁ | d₂ fails: add a row it doesn't divide, and go again.
            std::size_t bad = m;
            for (std::size_t i = t + 1; i < m && bad == m; ++i)
                for (std::size_t j = t + 1; j < n; ++j)
                    if (!(a[i][j] % a[t][t]).is_zero()) {
                        bad = i;
                        break;
                    }
            if (bad == m) break;
            for (std::size_t j = t; j < n; ++j) a[t][j] += a[bad][j];
        }
        d.push_back(absolute(a[t][t]));
    }
    return d;
}

FinitelyGeneratedAbelianGroup::FinitelyGeneratedAbelianGroup(std::size_t free_rank, const std::vector<BigInteger>& cyclic_orders)
    : rank_(free_rank) {
    for (const auto& n : cyclic_orders)
        if (n < BigInteger(1)) throw std::invalid_argument("FinitelyGeneratedAbelianGroup: a cyclic order must be at least 1");
    // diag(n₁, n₂, …) in Smith form gives the invariant factors: ℤ/2 ⊕ ℤ/3 = ℤ/6, ℤ/2 ⊕ ℤ/4 stays.
    IntegerMatrix diag(cyclic_orders.size(), std::vector<BigInteger>(cyclic_orders.size()));
    for (std::size_t i = 0; i < cyclic_orders.size(); ++i) diag[i][i] = cyclic_orders[i];
    for (const auto& d : smith_normal_form(diag))
        if (BigInteger(1) < d) factors_.push_back(d);
}

FinitelyGeneratedAbelianGroup FinitelyGeneratedAbelianGroup::from_presentation(std::size_t generators, const IntegerMatrix& relations) {
    for (const auto& r : relations)
        if (r.size() != generators) throw std::invalid_argument("from_presentation: each relation needs one entry per generator");
    FinitelyGeneratedAbelianGroup g;
    const std::vector<BigInteger> d = relations.empty() ? std::vector<BigInteger>() : smith_normal_form(relations);
    std::size_t nonzero = 0;
    for (const auto& x : d) {
        if (x.is_zero()) continue;
        ++nonzero;
        if (BigInteger(1) < x) g.factors_.push_back(x);
    }
    g.rank_ = generators - nonzero;   // generators with no relation left are free
    return g;
}

std::vector<std::pair<BigInteger, unsigned>> FinitelyGeneratedAbelianGroup::elementary_divisors() const {
    std::vector<std::pair<BigInteger, unsigned>> out;
    for (const auto& d : factors_) {
        if (!d.fits_long_long()) throw std::out_of_range("elementary_divisors: an invariant factor is too large to factor here");
        std::map<unsigned long long, unsigned> count;
        for (unsigned long long p : number_theory::prime_factorization(static_cast<unsigned long long>(d.to_long_long()))) ++count[p];
        for (const auto& kv : count) out.emplace_back(BigInteger(static_cast<long long>(kv.first)), kv.second);
    }
    std::sort(out.begin(), out.end(), [](const auto& x, const auto& y) { return x.first != y.first ? x.first < y.first : x.second < y.second; });
    return out;
}

BigInteger FinitelyGeneratedAbelianGroup::order() const {
    if (rank_ > 0) throw std::domain_error("order: the group is infinite (it has a free part)");
    BigInteger n(1);
    for (const auto& d : factors_) n *= d;
    return n;
}

std::string FinitelyGeneratedAbelianGroup::toString() const {
    std::string out;
    if (rank_ > 0) out = rank_ == 1 ? "ℤ" : "ℤ^" + std::to_string(rank_);
    for (const auto& d : factors_) out += (out.empty() ? "" : " ⊕ ") + std::string("ℤ/") + d.toString();
    return out.empty() ? "0" : out;
}

std::string FinitelyGeneratedAbelianGroup::toLatex() const {
    std::string out;
    if (rank_ > 0) out = rank_ == 1 ? "\\mathbb{Z}" : "\\mathbb{Z}^{" + std::to_string(rank_) + "}";
    for (const auto& d : factors_) out += (out.empty() ? "" : " \\oplus ") + std::string("\\mathbb{Z}/") + d.toString() + "\\mathbb{Z}";
    return out.empty() ? "0" : out;
}

std::vector<FinitelyGeneratedAbelianGroup> abelian_groups_of_order(unsigned long long n) {
    if (n == 0) throw std::invalid_argument("abelian_groups_of_order: n must be at least 1");
    std::map<unsigned long long, unsigned> exponents;
    for (unsigned long long p : number_theory::prime_factorization(n)) ++exponents[p];
    // For each prime, the partitions of its exponent e: e = λ₁ + λ₂ + ⋯ gives ℤ/p^λ₁ ⊕ ℤ/p^λ₂ ⊕ ⋯.
    std::vector<std::vector<std::vector<BigInteger>>> choices;   // per prime: the lists of prime powers
    for (const auto& kv : exponents) {
        std::vector<std::vector<BigInteger>> per_prime;
        std::vector<unsigned> parts;
        std::function<void(unsigned, unsigned)> partitions = [&](unsigned left, unsigned largest) {
            if (left == 0) {
                std::vector<BigInteger> powers;
                for (unsigned part : parts) {
                    BigInteger q(1);
                    for (unsigned k = 0; k < part; ++k) q *= BigInteger(static_cast<long long>(kv.first));
                    powers.push_back(q);
                }
                per_prime.push_back(std::move(powers));
                return;
            }
            for (unsigned part = std::min(left, largest); part >= 1; --part) {
                parts.push_back(part);
                partitions(left - part, part);
                parts.pop_back();
            }
        };
        partitions(kv.second, kv.second);
        choices.push_back(std::move(per_prime));
    }
    std::vector<FinitelyGeneratedAbelianGroup> out;
    std::vector<BigInteger> chosen;
    std::function<void(std::size_t)> combine = [&](std::size_t k) {
        if (k == choices.size()) {
            out.emplace_back(0, chosen);
            return;
        }
        for (const auto& powers : choices[k]) {
            chosen.insert(chosen.end(), powers.begin(), powers.end());
            combine(k + 1);
            chosen.resize(chosen.size() - powers.size());
        }
    };
    combine(0);
    return out;
}

namespace example {

std::vector<long long> CyclicProductAddition::operate(const std::vector<long long>& a, const std::vector<long long>& b,
                                                      const CyclicProduct& g) const {
    std::vector<long long> out(a.size());
    for (std::size_t i = 0; i < a.size(); ++i) out[i] = (a[i] + b[i]) % g.moduli()[i];
    return out;
}

std::vector<long long> CyclicProductAddition::identity(const CyclicProduct& g) const {
    return std::vector<long long>(g.moduli().size(), 0);
}

namespace {
std::size_t product_order(const std::vector<long long>& moduli) {
    long long n = 1;
    for (long long m : moduli) {
        if (m < 1) throw std::invalid_argument("CyclicProduct: each modulus must be at least 1");
        if (n > 1000000 / m) throw std::invalid_argument("CyclicProduct: more than 10^6 elements");
        n *= m;
    }
    return static_cast<std::size_t>(n);
}
std::string product_name(const std::vector<long long>& moduli) {
    std::string out;
    for (long long m : moduli) out += (out.empty() ? "" : " x ") + std::string("Z/") + std::to_string(m);
    return out.empty() ? "0" : out;
}
} // namespace

CyclicProduct::CyclicProduct(std::vector<long long> moduli)
    : FiniteGroup(product_name(moduli), product_order(moduli)), moduli_(std::move(moduli)) {}

std::vector<long long> CyclicProduct::inverse(const std::vector<long long>& a) const {
    std::vector<long long> out(a.size());
    for (std::size_t i = 0; i < a.size(); ++i) out[i] = (moduli_[i] - a[i]) % moduli_[i];
    return out;
}

bool CyclicProduct::contains(const std::vector<long long>& x) const {
    if (x.size() != moduli_.size()) return false;
    for (std::size_t i = 0; i < x.size(); ++i)
        if (x[i] < 0 || x[i] >= moduli_[i]) return false;
    return true;
}

std::vector<std::vector<long long>> CyclicProduct::elements() const {
    std::vector<std::vector<long long>> out;
    std::vector<long long> x(moduli_.size(), 0);
    for (;;) {
        out.push_back(x);
        std::size_t i = moduli_.size();
        while (i > 0) {   // count in mixed radix, last digit fastest
            --i;
            if (++x[i] < moduli_[i]) break;
            x[i] = 0;
            if (i == 0) return out;
        }
        if (moduli_.empty()) return out;
    }
}

} // namespace example

} // namespace abstract_algebra
} // namespace cppmath
