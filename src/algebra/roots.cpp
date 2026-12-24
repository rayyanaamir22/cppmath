/**
 * @file roots.cpp
 * @brief Complex roots by Aberth's method, and multiplicities.
 */
#include "cppmath/algebra/roots.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace cppmath {
namespace algebra {

namespace {
using C = std::complex<double>;
const double EPS = std::numeric_limits<double>::epsilon();
const double PI = 3.14159265358979323846;

// The coefficients K are double (real polynomials) or C (complex ones). The two differ only in that real coefficients
// make the roots come in conjugate pairs, which `symmetric` enforces.
template <class K>
constexpr bool is_real = std::is_same<K, double>::value;

// k * 2^e, exactly (both parts are scaled by the same power of two).
double scaled(double k, int e) { return std::ldexp(k, e); }
C scaled(C k, int e) { return {std::ldexp(k.real(), e), std::ldexp(k.imag(), e)}; }

// ---- Aberth's method ------------------------------------------------------------------------------

// The Newton polygon: the indices i at the corners of the upper convex hull of the points (i, log|c_i|).
template <class K>
std::vector<std::size_t> newton_polygon(const std::vector<K>& c) {
    std::vector<std::size_t> hull;
    auto height = [&](std::size_t i) { return std::log(std::abs(c[i])); };
    for (std::size_t i = 0; i < c.size(); ++i) {
        if (c[i] == K(0)) continue;
        while (hull.size() >= 2) {
            const std::size_t a = hull[hull.size() - 2], b = hull.back();
            const double slope_ab = (height(b) - height(a)) / static_cast<double>(b - a);
            const double slope_ai = (height(i) - height(a)) / static_cast<double>(i - a);
            if (slope_ab > slope_ai) break;
            hull.pop_back();   // b lies on or below the line from a to i
        }
        hull.push_back(i);
    }
    return hull;
}

// Starting points (Bini): each edge of the Newton polygon stands for a group of roots of similar size, which its slope
// tells. So roots of very different sizes all start about right.
template <class K>
std::vector<C> starting_points(const std::vector<K>& c) {
    const std::vector<std::size_t> hull = newton_polygon(c);
    auto height = [&](std::size_t i) { return std::log(std::abs(c[i])); };
    std::vector<C> z;
    for (std::size_t k = 0; k + 1 < hull.size(); ++k) {
        const std::size_t a = hull[k], count = hull[k + 1] - a;
        const double radius = std::exp((height(a) - height(hull[k + 1])) / static_cast<double>(count));
        // Spread over a circle. The offsets avoid symmetry about the real axis, which the iteration would preserve.
        for (std::size_t j = 0; j < count; ++j)
            z.push_back(std::polar(radius, 2 * PI * static_cast<double>(j) / static_cast<double>(count) + 0.7 + static_cast<double>(k)));
    }
    return z;
}

struct Newton {
    C step;        // p(z) / p'(z)
    bool at_root;  // |p(z)| is at most `slack` roundings of the terms it is the sum of
};

// For |z| > 1 the powers of z could overflow, so work with the reversed polynomial q(w) = w^n p(1/w) at w = 1/z:
// p'(z)/p(z) = w (n - w q'(w)/q(w)).
template <class K>
Newton newton(const std::vector<K>& c, C z, double slack) {
    const std::size_t n = c.size() - 1;
    const bool reversed = std::abs(z) > 1;
    const C at = reversed ? 1.0 / z : z;
    const double size_at = std::abs(at);
    C value = 0, slope = 0;
    double size = 0;
    for (std::size_t k = 0; k <= n; ++k) {
        const K ck = reversed ? c[k] : c[n - k];
        slope = slope * at + value;
        value = value * at + ck;
        size = size * size_at + std::abs(ck);
    }
    if (std::abs(value) <= slack * EPS * size) return {0, true};
    if (!reversed) return {value / slope, false};
    return {z / (static_cast<double>(n) - at * slope / value), false};
}

// All n roots of c, whose first and last coefficients are not zero.
template <class K>
std::vector<C> aberth(const std::vector<K>& c) {
    std::vector<C> z = starting_points(c);
    std::vector<bool> done(z.size(), false);
    for (int iteration = 0; iteration < 1000; ++iteration) {
        bool all_done = true;
        for (std::size_t i = 0; i < z.size(); ++i) {
            if (done[i]) continue;
            // Ask for a residual of a few roundings; if that isn't reached, settle for the worst case.
            const Newton nt = newton(c, z[i], iteration < 100 ? 4.0 : 4.0 + static_cast<double>(c.size()));
            if (nt.at_root) { done[i] = true; continue; }
            // Newton's method on p divided by the other factors (x - z_j), so that the approximations repel
            // each other and no two go to the same simple root.
            C repulsion = 0;
            for (std::size_t j = 0; j < z.size(); ++j)
                if (j != i && z[j] != z[i]) repulsion += 1.0 / (z[i] - z[j]);
            C step = nt.step / (1.0 - nt.step * repulsion);
            if (!std::isfinite(step.real()) || !std::isfinite(step.imag()))
                step = std::polar(0.1 * std::abs(z[i]), 1.0 + static_cast<double>(i));   // p' vanished: move off
            z[i] -= step;
            if (std::abs(step) <= EPS * std::abs(z[i])) done[i] = true;
            else all_done = false;
        }
        if (all_done) return z;
    }
    throw std::invalid_argument("complex_roots: the iteration did not converge");
}

// ---- Multiplicities -------------------------------------------------------------------------------

using Cluster = std::vector<C>;   // approximations taken to be the same root

double distance(C a, C b) {       // relative, so small and large roots are treated alike
    const double size = std::max(std::abs(a), std::abs(b));
    return size == 0 ? 0 : std::abs(a - b) / size;
}

C mean(const Cluster& cluster) {
    C sum = 0;
    for (C z : cluster) sum += z;
    return sum / static_cast<double>(cluster.size());
}

// The coefficients are real, so the roots are closed under conjugation: make that exact. The root furthest from the
// real axis is paired with the best candidate for its conjugate, unless it is nearer to its own conjugate.
std::vector<ComplexRoot> symmetric(std::vector<ComplexRoot> roots) {
    std::vector<ComplexRoot> out;
    while (!roots.empty()) {
        auto far = std::max_element(roots.begin(), roots.end(), [](const ComplexRoot& a, const ComplexRoot& b) {
            return std::fabs(a.value.imag()) < std::fabs(b.value.imag()); });
        const ComplexRoot root = *far;
        roots.erase(far);
        auto partner = roots.end();
        double best = 2 * std::fabs(root.value.imag());   // the distance from root to its own conjugate
        for (auto it = roots.begin(); it != roots.end(); ++it) {
            const double d = std::abs(it->value - std::conj(root.value));
            if (it->multiplicity == root.multiplicity && d < best) { best = d; partner = it; }
        }
        if (partner == roots.end()) {
            out.push_back({C(root.value.real(), 0), root.multiplicity});
            continue;
        }
        const C z = (root.value + std::conj(partner->value)) / 2.0;
        roots.erase(partner);
        out.push_back({z, root.multiplicity});
        out.push_back({std::conj(z), root.multiplicity});
    }
    return out;
}

// p <- p (x - z)^m, lowest degree first.
void multiply(std::vector<C>& p, C z, unsigned m) {
    for (; m > 0; --m) {
        p.push_back(0);
        for (std::size_t i = p.size(); i-- > 0;) p[i] = (i > 0 ? p[i - 1] : 0) - z * p[i];
    }
}

// The size an error in each coefficient (but the leading one) is measured against: its height on the Newton polygon, for
// p made monic. That is |c_i| or a little more, never zero, and scales along with the roots.
template <class K>
std::vector<double> coefficient_sizes(const std::vector<K>& c) {
    const std::vector<std::size_t> hull = newton_polygon(c);
    auto height = [&](std::size_t i) { return std::log(std::abs(c[i] / c.back())); };
    std::vector<double> sizes;
    for (std::size_t k = 0; k + 1 < hull.size(); ++k)
        for (std::size_t i = hull[k]; i < hull[k + 1]; ++i) {
            const double along = static_cast<double>(i - hull[k]) / static_cast<double>(hull[k + 1] - hull[k]);
            sizes.push_back(std::exp(height(hull[k]) * (1 - along) + height(hull[k + 1]) * along));
        }
    return sizes;
}

// How far the product of (x - z)^m is from p, coefficient by coefficient, relative to `sizes`.
struct Fit {
    std::vector<C> difference;
    double worst;   // NaN if anything overflowed, so `worst <= tolerance` is then false
};
template <class K>
Fit fit(const std::vector<K>& c, const std::vector<double>& sizes, const std::vector<ComplexRoot>& roots) {
    std::vector<C> product{1};
    for (const ComplexRoot& r : roots) multiply(product, r.value, r.multiplicity);
    Fit f{{}, 0};
    for (std::size_t i = 0; i + 1 < c.size(); ++i) {
        f.difference.push_back((C(c[i] / c.back()) - product[i]) / sizes[i]);
        const double d = std::abs(f.difference[i]);
        if (std::isnan(d)) return {f.difference, d};
        f.worst = std::max(f.worst, d);
    }
    return f;
}

// Moves all the roots together, keeping the multiplicities, to the least-squares fit to p's coefficients (Gauss-Newton;
// Zeng 2005). A repeated root is badly conditioned only because rounding splits it. With the multiplicities
// fixed it can't split, and it is found to about full precision.
template <class K>
std::vector<ComplexRoot> refine(const std::vector<K>& c, const std::vector<double>& sizes, std::vector<ComplexRoot> roots) {
    Fit current = fit(c, sizes, roots);
    for (int step = 0; step < 5; ++step) {
        const std::size_t n = c.size() - 1, k = roots.size();
        // Column j: the derivative of the product's coefficients in z_j, which is -m_j times the product with one
        // factor (x - z_j) fewer. QR by Gram-Schmidt, applied to the right-hand side along the way.
        std::vector<std::vector<C>> q(k), r(k, std::vector<C>(k));
        std::vector<C> rest = current.difference, x(k);
        for (std::size_t j = 0; j < k; ++j) {
            q[j] = {-static_cast<double>(roots[j].multiplicity)};
            for (std::size_t i = 0; i < k; ++i) multiply(q[j], roots[i].value, roots[i].multiplicity - (i == j ? 1 : 0));
            for (std::size_t t = 0; t < n; ++t) q[j][t] /= sizes[t];
            auto dot = [n](const std::vector<C>& a, const std::vector<C>& b) {
                C sum = 0;
                for (std::size_t t = 0; t < n; ++t) sum += std::conj(a[t]) * b[t];
                return sum;
            };
            for (std::size_t i = 0; i < j; ++i) {
                r[i][j] = dot(q[i], q[j]);
                for (std::size_t t = 0; t < n; ++t) q[j][t] -= r[i][j] * q[i][t];
            }
            const double norm = std::sqrt(dot(q[j], q[j]).real());
            if (!(norm > 0)) return roots;
            r[j][j] = norm;
            for (std::size_t t = 0; t < n; ++t) q[j][t] /= norm;
            x[j] = dot(q[j], rest);
            for (std::size_t t = 0; t < n; ++t) rest[t] -= x[j] * q[j][t];
        }
        for (std::size_t j = k; j-- > 0;) {   // back substitution
            for (std::size_t i = j + 1; i < k; ++i) x[j] -= r[j][i] * x[i];
            x[j] /= r[j][j];
        }
        std::vector<ComplexRoot> next = roots;
        for (std::size_t j = 0; j < k; ++j) next[j].value += x[j];
        if constexpr (is_real<K>) next = symmetric(std::move(next));
        Fit better = fit(c, sizes, next);
        if (!(better.worst < current.worst)) break;
        roots = std::move(next);
        current = std::move(better);
    }
    return roots;
}

template <class K>
std::vector<ComplexRoot> as_roots(const std::vector<Cluster>& clusters) {
    std::vector<ComplexRoot> roots;
    for (const Cluster& cluster : clusters) roots.push_back({mean(cluster), static_cast<unsigned>(cluster.size())});
    if constexpr (is_real<K>) roots = symmetric(std::move(roots));
    return roots;
}

// Merge the two closest clusters again and again. The last stage that still reproduces p has the fewest
// distinct roots. Earlier stages may fail (four of the five approximations of a fivefold root), so try them all.
template <class K>
std::vector<ComplexRoot> with_multiplicities(const std::vector<K>& c, const std::vector<C>& z, double tolerance) {
    std::vector<Cluster> clusters;
    for (C w : z) clusters.push_back({w});
    const std::vector<double> sizes = coefficient_sizes(c);
    std::vector<ComplexRoot> best = as_roots<K>(clusters);
    while (clusters.size() > 1) {
        std::size_t a = 0, b = 1;
        double closest = std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < clusters.size(); ++i)
            for (std::size_t j = i + 1; j < clusters.size(); ++j) {
                const double d = distance(mean(clusters[i]), mean(clusters[j]));
                if (d < closest) { closest = d; a = i; b = j; }
            }
        if (closest > 0.5) break;   // rounding doesn't scatter a root that far
        clusters[a].insert(clusters[a].end(), clusters[b].begin(), clusters[b].end());
        clusters.erase(clusters.begin() + static_cast<std::ptrdiff_t>(b));
        auto roots = as_roots<K>(clusters);
        if (!(fit(c, sizes, roots).worst <= 0.05)) continue;   // hopeless: save the cost of refining
        roots = refine(c, sizes, std::move(roots));
        if (fit(c, sizes, roots).worst <= tolerance) best = std::move(roots);
    }
    return best;
}
} // namespace

namespace {
// Aberth's method and the merging of repeated roots, for real or complex coefficients c, lowest degree first.
template <class K>
std::vector<ComplexRoot> roots_of(std::vector<K> c, double tolerance) {
    if (c.empty()) throw std::invalid_argument("complex_roots: every number is a root of the zero polynomial");
    if (!(tolerance >= 0)) throw std::invalid_argument("complex_roots: tolerance must not be negative");
    for (const K& k : c)
        if (!std::isfinite(std::abs(k))) throw std::invalid_argument("complex_roots: coefficients must be finite");

    const auto first = std::find_if(c.begin(), c.end(), [](const K& k) { return k != K(0); });
    const unsigned zeros = static_cast<unsigned>(first - c.begin());   // the root 0, exactly
    c.erase(c.begin(), first);

    // Work with 2^a p(2^b y), chosen so that the first and last coefficients have the same size and the largest is about
    // 2^900: then sums don't overflow and small coefficients aren't lost. Powers of two scale exactly.
    auto exponent = [](const K& k) { return std::ilogb(std::abs(k)); };
    const int n = static_cast<int>(c.size()) - 1;
    const int b = n == 0 ? 0 : (exponent(c.front()) - exponent(c.back())) / n;
    int largest = std::numeric_limits<int>::min();
    for (int i = 0; i <= n; ++i)
        if (c[i] != K(0)) largest = std::max(largest, exponent(c[i]) + b * i);
    for (int i = 0; i <= n; ++i) c[i] = scaled(c[i], b * i + 900 - largest);
    if (c.front() == K(0) || c.back() == K(0)) throw std::invalid_argument("complex_roots: the coefficients differ too much in size");

    std::vector<ComplexRoot> roots;
    if (c.size() == 2) roots.push_back({C(-c[0] / c[1]), 1});
    else if (c.size() > 2) roots = with_multiplicities(c, aberth(c), tolerance);
    for (ComplexRoot& r : roots) {
        r.value = scaled(r.value, b);
        if (r.value == 0.0 || !std::isfinite(std::abs(r.value)))
            throw std::invalid_argument("complex_roots: a root is too large or too small for a double");
    }
    if (zeros > 0) roots.push_back({0.0, zeros});
    std::sort(roots.begin(), roots.end(), [](const ComplexRoot& a, const ComplexRoot& b) {
        return a.value.real() != b.value.real() ? a.value.real() < b.value.real() : a.value.imag() < b.value.imag(); });
    return roots;
}

template <class K>
ComplexFactorization factorization_of(const Polynomial<K>& p, double tolerance) {
    if (p.is_zero()) throw std::invalid_argument("factor_over_complex: the zero polynomial has no factorisation");
    ComplexFactorization f;
    f.leading = C(p.coefficients().back());
    if (p.degree() > 0) f.roots = roots_of(p.coefficients(), tolerance);
    // The theorem's count: n roots, counted with multiplicity. complex_roots merges approximations without losing any,
    // so this always holds; checked because the factorisation is only correct if it does.
    std::size_t count = 0;
    for (const ComplexRoot& r : f.roots) count += r.multiplicity;
    if (count != static_cast<std::size_t>(p.degree()))
        throw std::logic_error("factor_over_complex: found " + std::to_string(count) + " roots for degree " + std::to_string(p.degree()));
    return f;
}
} // namespace

std::vector<ComplexRoot> complex_roots(const Polynomial<double>& p, double tolerance) {
    return roots_of(p.coefficients(), tolerance);
}

std::vector<ComplexRoot> complex_roots(const Polynomial<std::complex<double>>& p, double tolerance) {
    return roots_of(p.coefficients(), tolerance);
}

std::size_t ComplexFactorization::degree() const {
    std::size_t n = 0;
    for (const ComplexRoot& r : roots) n += r.multiplicity;
    return n;
}

std::complex<double> ComplexFactorization::operator()(std::complex<double> z) const {
    std::complex<double> value = leading;
    for (const ComplexRoot& r : roots)
        for (unsigned m = 0; m < r.multiplicity; ++m) value *= z - r.value;
    return value;
}

ComplexFactorization factor_over_complex(const Polynomial<double>& p, double tolerance) {
    return factorization_of(p, tolerance);
}

ComplexFactorization factor_over_complex(const Polynomial<std::complex<double>>& p, double tolerance) {
    return factorization_of(p, tolerance);
}

std::vector<RealRoot> real_roots_with_multiplicity(const Polynomial<double>& p, double tolerance) {
    std::vector<RealRoot> roots;
    for (const ComplexRoot& r : complex_roots(p, tolerance))
        if (r.value.imag() == 0) roots.push_back({r.value.real(), r.multiplicity});
    return roots;
}

std::vector<RealRoot> real_roots_with_multiplicity(const Polynomial<core::Rational>& p) {
    std::vector<RealRoot> roots;
    for (const auto& factor : square_free_factors(p)) {
        std::vector<double> c;
        for (const core::Rational& k : factor.first.coefficients()) c.push_back(k.to_double());
        for (double r : real_roots(Polynomial<double>(c))) roots.push_back({r, factor.second});
    }
    std::sort(roots.begin(), roots.end(), [](const RealRoot& a, const RealRoot& b) { return a.value < b.value; });
    return roots;
}

} // namespace algebra
} // namespace cppmath
