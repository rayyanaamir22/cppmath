#pragma once
#include <cstddef>
#if defined(__AVX__)
#include <immintrin.h>
#elif defined(__ARM_NEON)
#include <arm_neon.h>
#endif

/**
 * @brief One portable layer over the SIMD instructions for doubles: AVX on x86-64, NEON on arm64, scalar elsewhere.
 *
 * A *pack* is one SIMD register of `lanes` doubles (4 with AVX, 2 with NEON, 1 in the scalar build). Code written
 * against `load`, `store`, `add`, `fma`, ... compiles to the matching intrinsics on each platform, so an operation is
 * written once instead of once per ISA:
 * @code
 * using namespace cppmath::utils::simd;
 * std::size_t i = 0;
 * if (vectorize)
 *     for (; i + lanes <= n; i += lanes) store(out + i, add(load(a + i), load(b + i)));
 * for (; i < n; ++i) out[i] = a[i] + b[i];   // the scalar path, and the tail the packs didn't cover
 * @endcode
 * `for_each_pack` packages exactly that loop.
 *
 * **Guards.** AVX is selected by `__AVX__`, which the compiler defines only when told to emit AVX (`-mavx`), not by
 * `__x86_64__`: an x86-64 build without `-mavx` can't compile AVX intrinsics, and its pack falls back to scalar. FMA
 * on AVX needs `__FMA__` (`-mfma`); without it `fma` is a multiply then an add. NEON on arm64 always has FMA.
 *
 * Loads and stores are unaligned (`loadu`, `vld1q`): `std::vector<double>` only guarantees 8-byte alignment.
 */
namespace cppmath {
namespace utils {
namespace simd {

#if defined(__AVX__)
using pack = __m256d;                                    ///< four doubles
constexpr std::size_t lanes = 4;                         ///< doubles per pack
constexpr const char* isa = "AVX";                       ///< the instruction set in use
constexpr bool enabled = true;                           ///< whether packs are real SIMD registers

/// a[0..lanes) into a pack.
inline pack load(const double* a) { return _mm256_loadu_pd(a); }
/// The pack into out[0..lanes).
inline void store(double* out, pack v) { _mm256_storeu_pd(out, v); }
/// Every lane equal to x.
inline pack broadcast(double x) { return _mm256_set1_pd(x); }
/// Lanewise a + b.
inline pack add(pack a, pack b) { return _mm256_add_pd(a, b); }
/// Lanewise a − b.
inline pack sub(pack a, pack b) { return _mm256_sub_pd(a, b); }
/// Lanewise a · b.
inline pack mul(pack a, pack b) { return _mm256_mul_pd(a, b); }
/// Lanewise a · b + c, fused (one rounding) where the hardware has FMA.
inline pack fma(pack a, pack b, pack c) {
#if defined(__FMA__)
    return _mm256_fmadd_pd(a, b, c);
#else
    return _mm256_add_pd(_mm256_mul_pd(a, b), c);
#endif
}
/// The sum of the lanes (a horizontal reduction).
inline double sum(pack v) {
    const __m128d pair = _mm_add_pd(_mm256_castpd256_pd128(v), _mm256_extractf128_pd(v, 1));   // (v0+v2, v1+v3)
    return _mm_cvtsd_f64(_mm_add_sd(pair, _mm_unpackhi_pd(pair, pair)));
}

#elif defined(__ARM_NEON)
using pack = float64x2_t;                                ///< two doubles
constexpr std::size_t lanes = 2;                         ///< doubles per pack
constexpr const char* isa = "NEON";                      ///< the instruction set in use
constexpr bool enabled = true;                           ///< whether packs are real SIMD registers

/// a[0..lanes) into a pack.
inline pack load(const double* a) { return vld1q_f64(a); }
/// The pack into out[0..lanes).
inline void store(double* out, pack v) { vst1q_f64(out, v); }
/// Every lane equal to x.
inline pack broadcast(double x) { return vdupq_n_f64(x); }
/// Lanewise a + b.
inline pack add(pack a, pack b) { return vaddq_f64(a, b); }
/// Lanewise a − b.
inline pack sub(pack a, pack b) { return vsubq_f64(a, b); }
/// Lanewise a · b.
inline pack mul(pack a, pack b) { return vmulq_f64(a, b); }
/// Lanewise a · b + c, fused (one rounding). Note NEON's argument order: vfmaq_f64(c, a, b) = c + a·b.
inline pack fma(pack a, pack b, pack c) { return vfmaq_f64(c, a, b); }
/// The sum of the lanes (a horizontal reduction).
inline double sum(pack v) { return vaddvq_f64(v); }

#else
/// The scalar stand-in: a "pack" of one double, so code written against this header still compiles and runs.
struct pack {
    double v;   ///< the one lane
};
constexpr std::size_t lanes = 1;                         ///< doubles per pack
constexpr const char* isa = "scalar";                    ///< the instruction set in use
constexpr bool enabled = false;                          ///< whether packs are real SIMD registers

/// a[0] into a pack.
inline pack load(const double* a) { return {*a}; }
/// The pack into out[0].
inline void store(double* out, pack v) { *out = v.v; }
/// A pack holding x.
inline pack broadcast(double x) { return {x}; }
/// a + b.
inline pack add(pack a, pack b) { return {a.v + b.v}; }
/// a − b.
inline pack sub(pack a, pack b) { return {a.v - b.v}; }
/// a · b.
inline pack mul(pack a, pack b) { return {a.v * b.v}; }
/// a · b + c.
inline pack fma(pack a, pack b, pack c) { return {a.v * b.v + c.v}; }
/// The one lane.
inline double sum(pack v) { return v.v; }
#endif

/**
 * @brief Runs `body(i)` on packs i = 0, lanes, 2·lanes, ... while a whole pack fits, then `tail(i)` on each remaining
 *        index, one element at a time.
 *
 * With `vectorize` false (or no SIMD compiled in) every index goes to `tail`, which is then the scalar path. So a
 * caller writes the operation twice, once per pack and once per element, and never the loop bookkeeping.
 * @param n the number of elements.
 * @param vectorize whether to use the pack body at all.
 * @param body called with the first index of each full pack.
 * @param tail called with each index the packs did not cover.
 */
template <class Body, class Tail>
inline void for_each_pack(std::size_t n, bool vectorize, Body body, Tail tail) {
    std::size_t i = 0;
    if (vectorize && enabled) {
        // Two packs per iteration: independent work the core can overlap, and half the loop overhead (the same
        // unrolling the compiler applies to the loops it vectorises itself).
        for (; i + 2 * lanes <= n; i += 2 * lanes) {
            body(i);
            body(i + lanes);
        }
        for (; i + lanes <= n; i += lanes) body(i);
    }
    for (; i < n; ++i) tail(i);
}

} // namespace simd
} // namespace utils
} // namespace cppmath
