#include "cppmath/sets/normal_form.hpp"
#include "cppmath/sets/EmptySet.hpp"
#include "cppmath/sets/FiniteSet.hpp"
#include "cppmath/sets/IntersectionSet.hpp"
#include "cppmath/sets/IntervalSet.hpp"
#include "cppmath/sets/UnionSet.hpp"
#include "cppmath/sets/UniversalSet.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace cppmath {
namespace sets {

namespace {
using Pieces = std::vector<Piece>;
const double INF = std::numeric_limits<double>::infinity();

bool is_point(const Piece& p) { return p.lower == p.upper; }

void add_piece(Pieces& out, Piece p) {
    if (std::isinf(p.lower)) p.lower_closed = false;
    if (std::isinf(p.upper)) p.upper_closed = false;
    if (p.lower < p.upper || (p.lower == p.upper && p.lower_closed && p.upper_closed)) out.push_back(p);
}

// Sort, then join neighbours that overlap or meet at a point one of them contains.
Pieces merge(Pieces pieces) {
    std::sort(pieces.begin(), pieces.end(), [](const Piece& a, const Piece& b) {
        return a.lower != b.lower ? a.lower < b.lower : a.lower_closed && !b.lower_closed;
    });
    Pieces out;
    for (const Piece& p : pieces) {
        if (!out.empty()) {
            Piece& last = out.back();
            if (p.lower < last.upper || (p.lower == last.upper && (p.lower_closed || last.upper_closed))) {
                if (p.upper > last.upper) {
                    last.upper = p.upper;
                    last.upper_closed = p.upper_closed;
                } else if (p.upper == last.upper) {
                    last.upper_closed = last.upper_closed || p.upper_closed;
                }
                continue;
            }
        }
        out.push_back(p);
    }
    return out;
}

Pieces intersect(const Pieces& a, const Pieces& b) {
    Pieces out;
    for (const Piece& p : a)
        for (const Piece& q : b) {
            Piece r;
            r.lower = std::max(p.lower, q.lower);
            r.upper = std::min(p.upper, q.upper);
            r.lower_closed = (p.lower < r.lower || p.lower_closed) && (q.lower < r.lower || q.lower_closed);
            r.upper_closed = (p.upper > r.upper || p.upper_closed) && (q.upper > r.upper || q.upper_closed);
            add_piece(out, r);
        }
    return merge(std::move(out));
}

// The gaps between the pieces.
Pieces complement(const Pieces& pieces) {
    Pieces out;
    double from = -INF;
    bool from_closed = false;
    for (const Piece& p : pieces) {
        add_piece(out, {from, p.lower, from_closed, !p.lower_closed});
        from = p.upper;
        from_closed = !p.upper_closed;
    }
    if (from < INF) add_piece(out, {from, INF, from_closed, false});
    return out;
}

} // namespace

Pieces normalize(const Set& set) {
    if (dynamic_cast<const EmptySet*>(&set)) return {};
    if (dynamic_cast<const UniversalSet*>(&set)) return {{-INF, INF, false, false}};
    Pieces out;
    if (auto* i = dynamic_cast<const IntervalSet*>(&set)) {
        add_piece(out, {i->lower_bound, i->upper_bound, i->lower_inclusive, i->upper_inclusive});
        return out;
    }
    if (auto* f = dynamic_cast<const FiniteSet*>(&set)) {
        for (double v : f->elements) add_piece(out, {v, v, true, true});
        return out;
    }
    if (auto* u = dynamic_cast<const UnionSet*>(&set)) {
        out = normalize(*u->set1);
        const Pieces right = normalize(*u->set2);
        out.insert(out.end(), right.begin(), right.end());
        return merge(std::move(out));
    }
    if (auto* n = dynamic_cast<const IntersectionSet*>(&set)) return intersect(normalize(*n->set1), normalize(*n->set2));
    throw std::invalid_argument("normalize: no interval description of " + set.toString());
}

std::unique_ptr<Set> from_pieces(const Pieces& pieces) {
    if (pieces.empty()) return EmptySet::instance().clone();
    if (pieces.size() == 1 && pieces[0].lower == -INF && pieces[0].upper == INF) return UniversalSet::instance().clone();
    std::unique_ptr<Set> out;
    std::vector<double> points;
    for (const Piece& p : pieces) {
        if (is_point(p)) {
            points.push_back(p.lower);
            continue;
        }
        auto interval = std::make_unique<IntervalSet>(p.lower, p.upper, p.lower_closed, p.upper_closed);
        if (out) out = std::make_unique<UnionSet>(std::move(out), std::move(interval));
        else out = std::move(interval);
    }
    if (points.empty()) return out;
    auto finite = std::make_unique<FiniteSet>(points);
    if (!out) return finite;
    return std::make_unique<UnionSet>(std::move(out), std::move(finite));
}

bool equivalent(const Set& a, const Set& b) { return normalize(a) == normalize(b); }

bool is_subset(const Set& a, const Set& b) {
    if (auto elements = finite_elements(a))
        return std::all_of(elements->begin(), elements->end(), [&](double x) { return b.contains(x); });
    return intersect(normalize(a), complement(normalize(b))).empty();
}

std::unique_ptr<Set> difference(const Set& a, const Set& b) {
    if (auto elements = finite_elements(a)) {
        std::vector<double> kept;
        for (double x : *elements)
            if (!b.contains(x)) kept.push_back(x);
        return std::make_unique<FiniteSet>(kept);
    }
    try {
        return from_pieces(intersect(normalize(a), complement(normalize(b))));
    } catch (const std::invalid_argument&) {   // a predicate is involved: keep it as an intersection
        return std::make_unique<IntersectionSet>(a.clone(), b.complement());
    }
}

std::optional<std::vector<double>> finite_elements(const Set& set) {
    if (auto* f = dynamic_cast<const FiniteSet*>(&set)) return std::vector<double>(f->elements.begin(), f->elements.end());
    if (auto* u = dynamic_cast<const UnionSet*>(&set)) {
        auto left = finite_elements(*u->set1), right = finite_elements(*u->set2);
        if (!left || !right) return std::nullopt;
        left->insert(left->end(), right->begin(), right->end());
        std::sort(left->begin(), left->end());
        left->erase(std::unique(left->begin(), left->end()), left->end());
        return left;
    }
    if (auto* n = dynamic_cast<const IntersectionSet*>(&set)) {
        const Set* other = n->set2.get();
        auto base = finite_elements(*n->set1);
        if (!base) {
            base = finite_elements(*n->set2);
            other = n->set1.get();
        }
        if (base) {
            base->erase(std::remove_if(base->begin(), base->end(), [&](double x) { return !other->contains(x); }), base->end());
            return base;
        }
    }
    try {   // e.g. an empty or one-point interval, or two intervals that meet in a point
        std::vector<double> points;
        for (const Piece& p : normalize(set)) {
            if (!is_point(p)) return std::nullopt;
            points.push_back(p.lower);
        }
        return points;
    } catch (const std::invalid_argument&) {
        return std::nullopt;
    }
}

double cardinality(const Set& set) {
    if (auto elements = finite_elements(set)) return static_cast<double>(elements->size());
    normalize(set);   // throws if the size can't be decided
    return INF;       // some piece is a proper interval
}

} // namespace sets
} // namespace cppmath
