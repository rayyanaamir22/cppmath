/**
 * @file PermutationGroup.cpp
 * @brief Permutation groups by closure of their generators, and the algorithms on them.
 */
#include "cppmath/abstract_algebra/group/PermutationGroup.hpp"
#include <algorithm>
#include <deque>
#include <set>
#include <stdexcept>

namespace cppmath {
namespace abstract_algebra {

namespace {
constexpr std::size_t MAX_ORDER = 1000000;

// Every product of the generators: breadth-first from the identity, multiplying by each generator on the left.
std::vector<Permutation> close(std::size_t n, const std::vector<Permutation>& generators) {
    for (const auto& g : generators)
        if (g.degree() != n) throw std::invalid_argument("PermutationGroup: a generator acts on " + std::to_string(g.degree()) + " points, not " + std::to_string(n));
    std::set<Permutation> seen{Permutation::identity(n)};
    std::deque<Permutation> queue{Permutation::identity(n)};
    while (!queue.empty()) {
        const Permutation x = queue.front();
        queue.pop_front();
        for (const auto& g : generators) {
            Permutation y = g * x;
            if (seen.insert(y).second) {
                if (seen.size() > MAX_ORDER) throw std::invalid_argument("PermutationGroup: more than 10^6 elements to list");
                queue.push_back(std::move(y));
            }
        }
    }
    return std::vector<Permutation>(seen.begin(), seen.end());
}

std::string named(const std::vector<Permutation>& generators) {
    std::string out = "<";
    for (std::size_t i = 0; i < generators.size(); ++i) out += (i ? ", " : "") + generators[i].toString();
    return out + ">";
}

unsigned long long factorial(std::size_t n) {
    unsigned long long f = 1;
    for (std::size_t k = 2; k <= n; ++k) f *= k;
    return f;
}
} // namespace

bool PermutationProduct::is_commutative(const PermutationGroup& g) const { return g.is_abelian(); }
Permutation PermutationProduct::identity(const PermutationGroup& g) const { return Permutation::identity(g.degree()); }

PermutationGroup::PermutationGroup(std::size_t degree, std::vector<Permutation> generators, std::string name)
    : PermutationGroup(degree, generators, close(degree, generators), name.empty() ? named(generators) : std::move(name)) {}

PermutationGroup::PermutationGroup(std::size_t degree, std::vector<Permutation> generators, std::vector<Permutation> elements, std::string name)
    : FiniteGroup(std::move(name), elements.size()), degree_(degree), generators_(std::move(generators)), elements_(std::move(elements)) {}

PermutationGroup PermutationGroup::symmetric(std::size_t n) {
    if (factorial(n) > MAX_ORDER) throw std::invalid_argument("PermutationGroup::symmetric: n! is more than 10^6");
    std::vector<Permutation> gens;
    if (n >= 2) {
        gens.push_back(Permutation::from_cycles(n, {{0, 1}}));
        std::vector<std::size_t> all(n);
        for (std::size_t i = 0; i < n; ++i) all[i] = i;
        if (n >= 3) gens.push_back(Permutation::from_cycles(n, {all}));
    }
    return PermutationGroup(n, gens, "S_" + std::to_string(n));
}

PermutationGroup PermutationGroup::alternating(std::size_t n) {
    if (factorial(n) / 2 > MAX_ORDER) throw std::invalid_argument("PermutationGroup::alternating: n!/2 is more than 10^6");
    std::vector<Permutation> gens;
    for (std::size_t k = 2; k < n; ++k) gens.push_back(Permutation::from_cycles(n, {{0, 1, k}}));
    return PermutationGroup(n, gens, "A_" + std::to_string(n));
}

PermutationGroup PermutationGroup::cyclic(std::size_t n) {
    std::vector<std::size_t> all(n);
    for (std::size_t i = 0; i < n; ++i) all[i] = i;
    std::vector<Permutation> gens;
    if (n >= 2) gens.push_back(Permutation::from_cycles(n, {all}));
    return PermutationGroup(n, gens, "C_" + std::to_string(n));
}

PermutationGroup PermutationGroup::dihedral(std::size_t n) {
    if (n < 3) throw std::invalid_argument("PermutationGroup::dihedral: a polygon needs at least 3 vertices");
    std::vector<std::size_t> rotation(n), reflection(n);
    for (std::size_t i = 0; i < n; ++i) {
        rotation[i] = (i + 1) % n;
        reflection[i] = (n - i) % n;   // the reflection fixing vertex 0
    }
    return PermutationGroup(n, {Permutation(rotation), Permutation(reflection)}, "D_" + std::to_string(n));
}

bool PermutationGroup::is_abelian() const {
    for (std::size_t i = 0; i < generators_.size(); ++i)
        for (std::size_t j = i + 1; j < generators_.size(); ++j)
            if (generators_[i] * generators_[j] != generators_[j] * generators_[i]) return false;
    return true;
}

bool PermutationGroup::contains(const Permutation& p) const {
    return p.degree() == degree_ && std::binary_search(elements_.begin(), elements_.end(), p);
}

std::vector<std::size_t> PermutationGroup::orbit(std::size_t point) const {
    if (point >= degree_) throw std::out_of_range("orbit: the point is not acted on");
    std::set<std::size_t> seen{point};
    std::deque<std::size_t> queue{point};
    while (!queue.empty()) {   // closing under the generators is enough: the group is generated by them
        const std::size_t x = queue.front();
        queue.pop_front();
        for (const auto& g : generators_)
            if (seen.insert(g(x)).second) queue.push_back(g(x));
    }
    return std::vector<std::size_t>(seen.begin(), seen.end());
}

std::vector<std::vector<std::size_t>> PermutationGroup::orbits() const {
    std::vector<std::vector<std::size_t>> out;
    std::vector<bool> placed(degree_, false);
    for (std::size_t x = 0; x < degree_; ++x) {
        if (placed[x]) continue;
        out.push_back(orbit(x));
        for (std::size_t y : out.back()) placed[y] = true;
    }
    return out;
}

bool PermutationGroup::is_transitive() const { return degree_ == 0 || orbit(0).size() == degree_; }

PermutationGroup PermutationGroup::stabilizer(std::size_t point) const {
    if (point >= degree_) throw std::out_of_range("stabilizer: the point is not acted on");
    std::vector<Permutation> fixing;
    for (const auto& g : elements_)
        if (g(point) == point) fixing.push_back(g);
    return PermutationGroup(degree_, fixing, fixing, "Stab(" + std::to_string(point) + ")");
}

bool PermutationGroup::is_subgroup_of(const PermutationGroup& g) const {
    if (degree_ != g.degree_) return false;
    for (const auto& x : elements_)
        if (!g.contains(x)) return false;
    return true;
}

std::size_t PermutationGroup::index_in(const PermutationGroup& g) const {
    if (!is_subgroup_of(g)) throw std::invalid_argument("index_in: not a subgroup");
    return g.elements_.size() / elements_.size();
}

bool PermutationGroup::is_normal_in(const PermutationGroup& g) const {
    if (!is_subgroup_of(g)) return false;
    // Conjugates of H's generators by G's generators suffice: then gHg⁻¹ ⊆ H for every g, as G and H are generated by them.
    for (const auto& a : g.generators_)
        for (const auto& h : generators_)
            if (!contains(a * h * a.inverse())) return false;
    return true;
}

PermutationGroup normal_closure(const PermutationGroup& g, const std::vector<Permutation>& elements) {
    for (const auto& x : elements)
        if (!g.contains(x)) throw std::invalid_argument("normal_closure: an element is not in the group");
    std::vector<Permutation> gens = elements;
    for (;;) {   // add conjugates of the generators by G's generators until nothing new appears
        PermutationGroup h(g.degree(), gens);
        bool grew = false;
        for (const auto& a : g.generators())
            for (const auto& x : std::vector<Permutation>(gens))
                if (!h.contains(a * x * a.inverse())) {
                    gens.push_back(a * x * a.inverse());
                    grew = true;
                }
        if (!grew) return h;
    }
}

PermutationGroup PermutationGroup::commutator_subgroup() const {
    // G′ is the normal closure of the commutators of the generators: they generate G′ modulo conjugation.
    std::vector<Permutation> commutators;
    for (const auto& a : generators_)
        for (const auto& b : generators_) {
            const Permutation c = a * b * a.inverse() * b.inverse();
            if (!c.is_identity()) commutators.push_back(c);
        }
    PermutationGroup d = normal_closure(*this, commutators);
    return PermutationGroup(degree_, d.generators_, d.elements_, "[" + name() + ", " + name() + "]");
}

std::vector<PermutationGroup> PermutationGroup::derived_series() const {
    std::vector<PermutationGroup> out{*this};
    for (;;) {
        PermutationGroup next = out.back().commutator_subgroup();
        if (next.elements_.size() == out.back().elements_.size()) return out;   // perfect: it stops here
        out.push_back(std::move(next));
    }
}

bool PermutationGroup::is_solvable() const { return derived_series().back().elements_.size() == 1; }

std::vector<PermutationGroup> PermutationGroup::subgroups() const {
    if (elements_.size() > 200) throw std::invalid_argument("subgroups: the group has more than 200 elements");
    std::set<std::vector<Permutation>> seen;
    std::vector<PermutationGroup> found;
    auto add = [&](const PermutationGroup& h) {
        if (seen.insert(h.elements_).second) found.push_back(h);
    };
    for (const auto& x : elements_) add(PermutationGroup(degree_, {x}));   // the cyclic subgroups
    // Joins: the subgroup generated by two known ones, until no new one appears.
    for (std::size_t i = 0; i < found.size(); ++i)
        for (std::size_t j = 0; j < i; ++j) {
            const PermutationGroup& a = found[i];
            const PermutationGroup& b = found[j];
            if (a.is_subgroup_of(b) || b.is_subgroup_of(a)) continue;
            std::vector<Permutation> gens = a.generators_;
            gens.insert(gens.end(), b.generators_.begin(), b.generators_.end());
            PermutationGroup join(degree_, gens);
            add(join);
        }
    std::stable_sort(found.begin(), found.end(), [](const PermutationGroup& a, const PermutationGroup& b) {
        return a.elements_.size() < b.elements_.size();
    });
    return found;
}

std::vector<PermutationGroup> PermutationGroup::normal_subgroups() const {
    std::vector<PermutationGroup> out;
    for (auto& h : subgroups())
        if (h.is_normal_in(*this)) out.push_back(std::move(h));
    return out;
}

Permutation CosetProduct::operate(const Permutation& a, const Permutation& b, const QuotientGroup& q) const {
    return q.representative(a * b);
}
bool CosetProduct::is_commutative(const QuotientGroup& q) const { return q.is_abelian(); }
Permutation CosetProduct::identity(const QuotientGroup& q) const { return Permutation::identity(q.group().degree()); }

QuotientGroup::QuotientGroup(PermutationGroup g, PermutationGroup n)
    : FiniteGroup(g.name() + "/" + n.name(), n.order() ? g.order() / n.order() : 0), g_(std::move(g)), n_(std::move(n)) {
    if (!n_.is_normal_in(g_)) throw std::invalid_argument("QuotientGroup: " + n_.name() + " is not a normal subgroup of " + g_.name());
    std::set<Permutation> reps;
    for (const auto& x : g_.elements()) reps.insert(representative(x));
    representatives_.assign(reps.begin(), reps.end());
}

Permutation QuotientGroup::representative(const Permutation& g) const {
    if (!g_.contains(g)) throw std::invalid_argument("QuotientGroup: the permutation is not in the group");
    Permutation best = g;   // the least element of gN
    for (const auto& x : n_.elements()) {
        Permutation y = g * x;
        if (y < best) best = std::move(y);
    }
    return best;
}

bool QuotientGroup::is_abelian() const {
    const auto& gens = g_.generators();
    for (std::size_t i = 0; i < gens.size(); ++i)
        for (std::size_t j = i + 1; j < gens.size(); ++j)
            if (representative(gens[i] * gens[j]) != representative(gens[j] * gens[i])) return false;
    return true;
}

} // namespace abstract_algebra
} // namespace cppmath
