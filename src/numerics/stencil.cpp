#include "cppmath/numerics/stencil.hpp"
#include <stdexcept>
#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#elif defined(__ARM_NEON)
#include <arm_neon.h>
#endif

namespace cppmath {
namespace numerics {

namespace {
void check(const std::vector<double>& u, const std::vector<double>& out, double h) {
    if (out.size() != u.size()) throw std::invalid_argument("stencil: out must have the size of u");
    if (!(h > 0)) throw std::invalid_argument("stencil: the spacing h must be positive");
}
} // namespace

void second_difference(const std::vector<double>& u, std::vector<double>& out, double h, bool vectorize) {
    check(u, out, h);
    const std::size_t n = u.size();
    if (n < 3) return;
    const double inv = 1.0 / (h * h);
    const double* p = u.data();
    double* q = out.data();
    std::size_t i = 1;   // interior points 1 .. n-2
    if (vectorize) {
#if defined(__x86_64__) || defined(_M_X64)
        // Four points at once: three unaligned loads of the shifted neighbourhoods u[i-1..], u[i..], u[i+1..].
        const __m256d two = _mm256_set1_pd(2.0), scale = _mm256_set1_pd(inv);
        for (; i + 4 <= n - 1; i += 4) {
            const __m256d left = _mm256_loadu_pd(p + i - 1), mid = _mm256_loadu_pd(p + i), right = _mm256_loadu_pd(p + i + 1);
            const __m256d d = _mm256_sub_pd(_mm256_add_pd(left, right), _mm256_mul_pd(two, mid));
            _mm256_storeu_pd(q + i, _mm256_mul_pd(d, scale));
        }
#elif defined(__ARM_NEON)
        // Two points at once (a 128-bit NEON register holds two doubles). One load per step: for the points i, i+1,
        // `left` = (u[i-1], u[i]) and `right` = (u[i+1], u[i+2]) are what we hold, and the middle (u[i], u[i+1]) is
        // stitched from their halves with vextq_f64. The next step's `left` is this step's `right`.
        const float64x2_t two = vdupq_n_f64(2.0), scale = vdupq_n_f64(inv);
        if (i + 2 <= n - 1) {
            float64x2_t left = vld1q_f64(p + i - 1);
            for (; i + 2 <= n - 1; i += 2) {
                const float64x2_t right = vld1q_f64(p + i + 1);
                const float64x2_t mid = vextq_f64(left, right, 1);
                const float64x2_t d = vfmsq_f64(vaddq_f64(left, right), two, mid);   // left + right - 2 mid, fused
                vst1q_f64(q + i, vmulq_f64(d, scale));
                left = right;
            }
        }
#endif
    }
    for (; i + 1 < n; ++i) q[i] = (p[i - 1] + p[i + 1] - 2.0 * p[i]) * inv;   // scalar path, and the tail
}

void first_difference(const std::vector<double>& u, std::vector<double>& out, double h, Difference kind) {
    check(u, out, h);
    for (std::size_t i = 1; i + 1 < u.size(); ++i) {
        switch (kind) {
            case Difference::Central: out[i] = (u[i + 1] - u[i - 1]) / (2 * h); break;
            case Difference::Backward: out[i] = (u[i] - u[i - 1]) / h; break;
            case Difference::Forward: out[i] = (u[i + 1] - u[i]) / h; break;
        }
    }
}

} // namespace numerics
} // namespace cppmath
