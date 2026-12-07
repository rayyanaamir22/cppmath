#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/utils/benchmark.hpp"
#include "cppmath/utils/simd.hpp"
#include <cmath>
#include <string>
#include <vector>

using namespace cppmath::utils;

// Each wrapper against plain arithmetic, on whichever ISA this build compiled (NEON on arm64, AVX with -mavx,
// otherwise the one-lane scalar stand-in).
TEST_CASE("simd wrappers agree with scalar arithmetic") {
    INFO("ISA: " << simd::isa << ", lanes = " << simd::lanes);
    double a[simd::lanes], b[simd::lanes], c[simd::lanes], out[simd::lanes];
    for (std::size_t i = 0; i < simd::lanes; ++i) a[i] = 1.5 + i, b[i] = -0.25 * (i + 1), c[i] = 10.0 * i;
    const simd::pack A = simd::load(a), B = simd::load(b), C = simd::load(c);

    simd::store(out, A);
    for (std::size_t i = 0; i < simd::lanes; ++i) CHECK(out[i] == a[i]);
    simd::store(out, simd::add(A, B));
    for (std::size_t i = 0; i < simd::lanes; ++i) CHECK(out[i] == a[i] + b[i]);
    simd::store(out, simd::sub(A, B));
    for (std::size_t i = 0; i < simd::lanes; ++i) CHECK(out[i] == a[i] - b[i]);
    simd::store(out, simd::mul(A, B));
    for (std::size_t i = 0; i < simd::lanes; ++i) CHECK(out[i] == a[i] * b[i]);
    simd::store(out, simd::fma(A, B, C));
    for (std::size_t i = 0; i < simd::lanes; ++i) CHECK(out[i] == std::fma(a[i], b[i], c[i]));   // exact inputs: no rounding either way
    simd::store(out, simd::broadcast(7.25));
    for (std::size_t i = 0; i < simd::lanes; ++i) CHECK(out[i] == 7.25);
    double total = 0;
    for (std::size_t i = 0; i < simd::lanes; ++i) total += a[i];
    CHECK(simd::sum(A) == total);
#if defined(__ARM_NEON) || defined(__AVX__)
    CHECK(simd::enabled);
#endif
}

TEST_CASE("for_each_pack covers every index exactly once") {
    for (std::size_t n = 0; n <= 11; ++n)
        for (bool vectorize : {false, true}) {
            std::vector<int> seen(n, 0);
            std::size_t packs = 0;
            simd::for_each_pack(n, vectorize,
                                [&](std::size_t i) { ++packs; for (std::size_t k = 0; k < simd::lanes; ++k) ++seen[i + k]; },
                                [&](std::size_t i) { ++seen[i]; });
            for (int s : seen) CHECK(s == 1);
            CHECK(packs == (vectorize && simd::enabled ? n / simd::lanes : 0));
        }
}

TEST_CASE("the benchmark harness") {
    std::size_t calls = 0;
    const Timing t = measure([&] { ++calls; do_not_optimize(calls); }, 5);
    CHECK(calls == 6);   // one warm-up plus five timed runs
    CHECK(t.runs == 5);
    CHECK(t.min <= t.median);
    CHECK(t.min >= 0);
    CHECK(measure([] {}, 0).runs == 1);
}
