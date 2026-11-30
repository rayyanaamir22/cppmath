/**
 * @file polynomial.cpp
 * @brief Numerical algorithms on Polynomial<double> (the class itself is a header-only template).
 */
#include "cppmath/algebra/polynomial.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#if defined(__ARM_NEON)
#include <arm_neon.h>
#elif defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#endif

namespace cppmath {
namespace algebra {

namespace {
const double EPS = std::numeric_limits<double>::epsilon();

// The sign of p(x), or 0 when |p(x)| is within the rounding error of computing it.
int sign_at(const Polynomial<double>& p, double x) {
    double value = 0, size = 0;   // size = sum |c_i| |x|^i bounds the terms that were added up
    const auto& c = p.coefficients();
    for (std::size_t i = c.size(); i-- > 0;) {
        value = value * x + c[i];
        size = size * std::fabs(x) + std::fabs(c[i]);
    }
    if (std::fabs(value) <= 4.0 * static_cast<double>(c.size()) * EPS * size) return 0;
    return value > 0 ? 1 : -1;
}

std::vector<double> quadratic_roots(double c, double b, double a) {
    const double disc = b * b - 4 * a * c;
    if (std::fabs(disc) <= 4 * EPS * (b * b + std::fabs(4 * a * c))) return {-b / (2 * a)};   // a double root
    if (disc < 0) return {};
    // -b + sqrt(disc) cancels badly when b > 0 (and - when b < 0), so compute the root where
    // the signs agree and get the other from the product of the roots, c/a.
    const double q = -0.5 * (b + std::copysign(std::sqrt(disc), b));
    std::vector<double> roots{q / a, c / q};
    std::sort(roots.begin(), roots.end());
    return roots;
}

// p changes sign between lo and hi (signs known): bisect until no double lies strictly between.
double bisect(const Polynomial<double>& p, double lo, double hi, int sign_lo) {
    for (;;) {
        const double mid = lo + (hi - lo) / 2;
        if (mid <= lo || mid >= hi) return mid;
        const double v = p(mid);   // plain value, not sign_at: the bracket already guarantees a root
        if (v == 0) return mid;
        if ((v > 0 ? 1 : -1) == sign_lo) lo = mid; else hi = mid;
    }
}

std::vector<double> roots_of(const Polynomial<double>& p) {
    const auto& c = p.coefficients();
    if (p.degree() <= 0) return {};
    if (p.degree() == 1) return {-c[0] / c[1]};
    if (p.degree() == 2) return quadratic_roots(c[0], c[1], c[2]);

    // Between consecutive critical points p is monotone, so it has at most one root there.
    // Cauchy's bound: every root satisfies |x| < 1 + max |c_i / c_n|.
    double bound = 0;
    for (std::size_t i = 0; i + 1 < c.size(); ++i) bound = std::max(bound, std::fabs(c[i] / c.back()));
    bound += 1;
    std::vector<double> points{-bound};
    for (double x : roots_of(p.derivative()))
        if (x > -bound && x < bound) points.push_back(x);
    points.push_back(bound);

    std::vector<double> roots;
    int previous = sign_at(p, points[0]);
    for (std::size_t i = 1; i < points.size(); ++i) {
        const int here = sign_at(p, points[i]);
        if (here == 0) roots.push_back(points[i]);                       // p touches zero at a critical point
        else if (previous * here < 0) roots.push_back(bisect(p, points[i - 1], points[i], previous));
        previous = here;
    }
    return roots;
}
} // namespace

std::vector<double> real_roots(const Polynomial<double>& p) {
    if (p.is_zero()) throw std::invalid_argument("real_roots: every number is a root of the zero polynomial");
    for (double c : p.coefficients())
        if (!std::isfinite(c)) throw std::invalid_argument("real_roots: coefficients must be finite");
    std::vector<double> roots = roots_of(p);
    for (double& r : roots) r += 0.0;   // -0.0 becomes 0.0
    return roots;
}

std::vector<double> evaluate_many(const Polynomial<double>& p, const std::vector<double>& xs, bool vectorize) {
    const auto& c = p.coefficients();
    std::vector<double> out(xs.size());
    std::size_t i = 0;
    // Horner's steps depend on each other, so one evaluation can't be vectorised. Different
    // points are independent, so each SIMD lane runs Horner for its own x. A fused
    // multiply-add takes about 4 cycles but several can be in flight at once, so each pass
    // handles four registers: one alone would spend most of its time waiting on the last step.
    if (vectorize) {
#if defined(__ARM_NEON)
        for (; i + 8 <= xs.size(); i += 8) {   // 4 registers x 2 doubles
            const float64x2_t x0 = vld1q_f64(&xs[i]), x1 = vld1q_f64(&xs[i + 2]);
            const float64x2_t x2 = vld1q_f64(&xs[i + 4]), x3 = vld1q_f64(&xs[i + 6]);
            float64x2_t a0 = vdupq_n_f64(0), a1 = a0, a2 = a0, a3 = a0;
            for (std::size_t k = c.size(); k-- > 0;) {
                const float64x2_t ck = vdupq_n_f64(c[k]);
                a0 = vfmaq_f64(ck, a0, x0);   // ck + a0 * x0
                a1 = vfmaq_f64(ck, a1, x1);
                a2 = vfmaq_f64(ck, a2, x2);
                a3 = vfmaq_f64(ck, a3, x3);
            }
            vst1q_f64(&out[i], a0);
            vst1q_f64(&out[i + 2], a1);
            vst1q_f64(&out[i + 4], a2);
            vst1q_f64(&out[i + 6], a3);
        }
#elif defined(__AVX__)
        for (; i + 16 <= xs.size(); i += 16) {   // 4 registers x 4 doubles; plain AVX has no FMA
            const __m256d x0 = _mm256_loadu_pd(&xs[i]), x1 = _mm256_loadu_pd(&xs[i + 4]);
            const __m256d x2 = _mm256_loadu_pd(&xs[i + 8]), x3 = _mm256_loadu_pd(&xs[i + 12]);
            __m256d a0 = _mm256_setzero_pd(), a1 = a0, a2 = a0, a3 = a0;
            for (std::size_t k = c.size(); k-- > 0;) {
                const __m256d ck = _mm256_set1_pd(c[k]);
                a0 = _mm256_add_pd(_mm256_mul_pd(a0, x0), ck);
                a1 = _mm256_add_pd(_mm256_mul_pd(a1, x1), ck);
                a2 = _mm256_add_pd(_mm256_mul_pd(a2, x2), ck);
                a3 = _mm256_add_pd(_mm256_mul_pd(a3, x3), ck);
            }
            _mm256_storeu_pd(&out[i], a0);
            _mm256_storeu_pd(&out[i + 4], a1);
            _mm256_storeu_pd(&out[i + 8], a2);
            _mm256_storeu_pd(&out[i + 12], a3);
        }
#endif
    }
    for (; i < xs.size(); ++i) out[i] = p(xs[i]);   // scalar path, and the leftover points
    return out;
}

} // namespace algebra
} // namespace cppmath
