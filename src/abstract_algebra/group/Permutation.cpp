/**
 * @file Permutation.cpp
 * @brief Permutations of {0, ..., n − 1}: products, cycles, order and sign.
 */
#include "cppmath/abstract_algebra/group/Permutation.hpp"
#include <algorithm>
#include <functional>
#include <numeric>
#include <stdexcept>

namespace cppmath {
namespace abstract_algebra {

Permutation::Permutation(std::vector<std::size_t> images) : images_(std::move(images)) {
    std::vector<bool> seen(images_.size(), false);
    for (std::size_t x : images_) {
        if (x >= images_.size() || seen[x]) throw std::invalid_argument("Permutation: the images must be a rearrangement of 0..n-1");
        seen[x] = true;
    }
}

Permutation Permutation::identity(std::size_t n) {
    std::vector<std::size_t> images(n);
    std::iota(images.begin(), images.end(), 0);
    return Permutation(std::move(images));
}

Permutation Permutation::from_cycles(std::size_t n, const std::vector<std::vector<std::size_t>>& cycles) {
    Permutation out = identity(n);
    for (auto c = cycles.rbegin(); c != cycles.rend(); ++c) {   // rightmost first: functions compose right to left
        std::vector<std::size_t> images = identity(n).images_;
        std::vector<bool> seen(n, false);
        for (std::size_t k = 0; k < c->size(); ++k) {
            const std::size_t x = (*c)[k];
            if (x >= n || seen[x]) throw std::invalid_argument("Permutation::from_cycles: a point is out of range or repeated in a cycle");
            seen[x] = true;
            images[x] = (*c)[(k + 1) % c->size()];
        }
        out = Permutation(std::move(images)) * out;
    }
    return out;
}

Permutation Permutation::operator*(const Permutation& q) const {
    if (q.degree() != degree()) throw std::invalid_argument("Permutation: can't compose permutations of different degrees");
    std::vector<std::size_t> images(degree());
    for (std::size_t i = 0; i < degree(); ++i) images[i] = images_[q.images_[i]];
    return Permutation(std::move(images));
}

Permutation Permutation::inverse() const {
    std::vector<std::size_t> images(degree());
    for (std::size_t i = 0; i < degree(); ++i) images[images_[i]] = i;
    return Permutation(std::move(images));
}

std::vector<std::vector<std::size_t>> Permutation::cycles() const {
    std::vector<std::vector<std::size_t>> out;
    std::vector<bool> seen(degree(), false);
    for (std::size_t start = 0; start < degree(); ++start) {
        if (seen[start] || images_[start] == start) continue;
        std::vector<std::size_t> cycle;
        for (std::size_t x = start; !seen[x]; x = images_[x]) {
            seen[x] = true;
            cycle.push_back(x);
        }
        out.push_back(std::move(cycle));
    }
    return out;
}

std::vector<std::size_t> Permutation::cycle_type() const {
    std::vector<std::size_t> lengths;
    std::size_t moved = 0;
    for (const auto& c : cycles()) {
        lengths.push_back(c.size());
        moved += c.size();
    }
    lengths.insert(lengths.end(), degree() - moved, 1);   // the fixed points
    std::sort(lengths.rbegin(), lengths.rend());
    return lengths;
}

unsigned long long Permutation::order() const {
    unsigned long long l = 1;
    for (const auto& c : cycles()) l = std::lcm(l, static_cast<unsigned long long>(c.size()));
    return l;
}

int Permutation::sign() const {
    // a k-cycle is a product of k − 1 transpositions
    std::size_t transpositions = 0;
    for (const auto& c : cycles()) transpositions += c.size() - 1;
    return transpositions % 2 == 0 ? 1 : -1;
}

bool Permutation::is_identity() const {
    for (std::size_t i = 0; i < degree(); ++i)
        if (images_[i] != i) return false;
    return true;
}

std::string Permutation::toString() const {
    std::string out;
    for (const auto& c : cycles()) {
        out += "(";
        for (std::size_t k = 0; k < c.size(); ++k) out += (k ? " " : "") + std::to_string(c[k]);
        out += ")";
    }
    return out.empty() ? "()" : out;
}

} // namespace abstract_algebra
} // namespace cppmath
