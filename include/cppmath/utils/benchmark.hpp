#pragma once
#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <numeric>
#include <string>
#include <vector>

/**
 * @brief A small timing harness for `benchmarks/`: repeat, report min / median / mean, and keep the work alive.
 *
 * Why each piece is there:
 *  - **Several runs:** one timing is noise (frequency scaling, other processes, a cold cache). The *minimum* is the
 *    best estimate of the code's own cost; the *median* is what a typical run sees. Both are reported.
 *  - **A warm-up run** first, uncounted, so page faults and cold caches don't land in the first measurement.
 *  - **`do_not_optimize`:** a benchmark whose result is never used can be deleted by the optimiser, which then times
 *    nothing. Passing the result through this barrier makes the compiler assume it is read.
 */
namespace cppmath {
namespace utils {

/**
 * @brief Makes the compiler treat `value` as read (and possibly modified) by something it can't see, so the
 *        computation that produced it can't be removed as dead code.
 *
 * With GCC and clang it is an empty `asm` statement that takes the value's address as an input and clobbers memory;
 * it emits no instructions. Elsewhere it falls back to a write through a `volatile` pointer.
 */
template <class T>
inline void do_not_optimize(const T& value) {
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" : : "r"(&value) : "memory");
#else
    static volatile const void* sink;
    sink = &value;
#endif
}

/** @brief Timings of repeated runs, in milliseconds. */
struct Timing {
    double min = 0;      ///< the fastest run
    double median = 0;   ///< the middle run
    double mean = 0;     ///< the average
    std::size_t runs = 0;   ///< how many runs were timed
};

/**
 * @brief Times `f()` over `runs` runs (after one uncounted warm-up) with `std::chrono::steady_clock`.
 *
 * `f` should pass its result to `do_not_optimize`.
 * @param runs at least 1.
 */
template <class F>
Timing measure(F&& f, std::size_t runs = 15) {
    runs = std::max<std::size_t>(runs, 1);
    f();   // warm-up
    std::vector<double> ms;
    ms.reserve(runs);
    for (std::size_t r = 0; r < runs; ++r) {
        const auto start = std::chrono::steady_clock::now();
        f();
        const auto stop = std::chrono::steady_clock::now();
        ms.push_back(std::chrono::duration<double, std::milli>(stop - start).count());
    }
    std::sort(ms.begin(), ms.end());
    Timing t;
    t.runs = runs;
    t.min = ms.front();
    t.median = ms[runs / 2];
    t.mean = std::accumulate(ms.begin(), ms.end(), 0.0) / static_cast<double>(runs);
    return t;
}

/** @brief One line: `label   min x ms   median y ms`, aligned for tables. */
inline void report(const std::string& label, const Timing& t) {
    std::printf("%-36s min %10.4f ms   median %10.4f ms\n", label.c_str(), t.min, t.median);
}

} // namespace utils
} // namespace cppmath
