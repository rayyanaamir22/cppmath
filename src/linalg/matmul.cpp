#include "cppmath/linalg/matmul.hpp"
#include "cppmath/utils/simd.hpp"
#include <algorithm>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace cppmath {
namespace linalg {

namespace simd = utils::simd;

namespace {
// C (m x n) = A (m x k) · B (k x n), all row-major. Each kernel fills rows [i0, i1) of C, which starts at zero.
struct Product {
    const double* a;
    const double* b;
    double* c;
    std::size_t m, k, n;
};

// ---- Naive: i, j, k -----------------------------------------------------------------------------------------------
// The inner loop reads B down a column, n doubles apart: for large n every step is a different cache line, so the
// loop runs at the speed of memory, not of the arithmetic.
void naive(const Product& p, std::size_t i0, std::size_t i1) {
    for (std::size_t i = i0; i < i1; ++i)
        for (std::size_t j = 0; j < p.n; ++j) {
            double s = 0;
            for (std::size_t q = 0; q < p.k; ++q) s += p.a[i * p.k + q] * p.b[q * p.n + j];
            p.c[i * p.n + j] = s;
        }
}

// ---- Reordered: i, k, j -------------------------------------------------------------------------------------------
// The same sum with the two inner loops swapped: row i of C += a_iq · row q of B. Both rows are contiguous, and the
// inner loop has no dependency between iterations, so the compiler vectorises it.
void reordered_range(const Product& p, std::size_t i0, std::size_t i1, std::size_t q0, std::size_t q1, std::size_t j0,
                     std::size_t j1) {
    for (std::size_t i = i0; i < i1; ++i) {
        double* crow = p.c + i * p.n;
        for (std::size_t q = q0; q < q1; ++q) {
            const double aiq = p.a[i * p.k + q];
            const double* brow = p.b + q * p.n;
            for (std::size_t j = j0; j < j1; ++j) crow[j] += aiq * brow[j];
        }
    }
}

void reordered(const Product& p, std::size_t i0, std::size_t i1) { reordered_range(p, i0, i1, 0, p.k, 0, p.n); }

// ---- Blocked ------------------------------------------------------------------------------------------------------
// Reordered streams all of B through the cache once per row of C. For n = 1024, B is 8 MB, more than the L2 cache, so
// every row of C would reload B from memory. Tiling works on a KC x NC block of B (here 256 x 512 doubles = 1 MB,
// which stays in L2) for MC rows of C before moving on, so each block of B is loaded once and reused MC times.
//
// On an Apple M2 this does *not* beat Reordered (see benchmarks/benchmarks.md): its 16 MB L2 holds B up to n ≈ 1400,
// and its prefetcher streams rows of B well beyond that. What limits Reordered is that every fused multiply-add also
// loads and stores an element of C, which tiling for the cache doesn't change; the register tiling below does.
constexpr std::size_t MC = 64, KC = 256, NC = 512;

void blocked(const Product& p, std::size_t i0, std::size_t i1) {
    for (std::size_t jj = 0; jj < p.n; jj += NC)
        for (std::size_t qq = 0; qq < p.k; qq += KC)
            for (std::size_t ii = i0; ii < i1; ii += MC)
                reordered_range(p, ii, std::min(ii + MC, i1), qq, std::min(qq + KC, p.k), jj, std::min(jj + NC, p.n));
}

// ---- SIMD micro-kernel ------------------------------------------------------------------------------------------
// Inside a block, the work is cut into micro-tiles of MR x NR entries of C (4 rows by NP packs). The tile is held in
// MR · NP SIMD registers for the whole of the k loop, so C is loaded and stored once per block instead of once per q.
// Each step q loads NP packs of row q of B and broadcasts MR entries of A, then does MR · NP fused multiply-adds:
// MR · NP · lanes · 2 flops for MR + NP loads, which keeps the arithmetic units, not the loads, the bottleneck.
// NEON has 32 vector registers, so 4 x 4 packs (16 accumulators); AVX has 16, so 4 x 2.
constexpr std::size_t MR = 4;
constexpr std::size_t NP = simd::lanes == 2 ? 4 : 2;
constexpr std::size_t NR = NP * simd::lanes;

void micro_kernel(const Product& p, std::size_t i, std::size_t j, std::size_t q0, std::size_t q1) {
    simd::pack acc[MR][NP];
    for (std::size_t r = 0; r < MR; ++r)
        for (std::size_t t = 0; t < NP; ++t) acc[r][t] = simd::load(p.c + (i + r) * p.n + j + t * simd::lanes);
    for (std::size_t q = q0; q < q1; ++q) {
        const double* brow = p.b + q * p.n + j;
        simd::pack bq[NP];
        for (std::size_t t = 0; t < NP; ++t) bq[t] = simd::load(brow + t * simd::lanes);
        for (std::size_t r = 0; r < MR; ++r) {
            const simd::pack ar = simd::broadcast(p.a[(i + r) * p.k + q]);
            for (std::size_t t = 0; t < NP; ++t) acc[r][t] = simd::fma(ar, bq[t], acc[r][t]);
        }
    }
    for (std::size_t r = 0; r < MR; ++r)
        for (std::size_t t = 0; t < NP; ++t) simd::store(p.c + (i + r) * p.n + j + t * simd::lanes, acc[r][t]);
}

void simd_blocked(const Product& p, std::size_t i0, std::size_t i1) {
    if (!simd::enabled) return blocked(p, i0, i1);
    for (std::size_t jj = 0; jj < p.n; jj += NC) {
        const std::size_t j_end = std::min(jj + NC, p.n);
        for (std::size_t qq = 0; qq < p.k; qq += KC) {
            const std::size_t q_end = std::min(qq + KC, p.k);
            std::size_t i = i0;
            for (; i + MR <= i1; i += MR) {
                std::size_t j = jj;
                for (; j + NR <= j_end; j += NR) micro_kernel(p, i, j, qq, q_end);
                reordered_range(p, i, i + MR, qq, q_end, j, j_end);   // columns left over at the right edge
            }
            reordered_range(p, i, i1, qq, q_end, jj, j_end);         // rows left over at the bottom
        }
    }
}
} // namespace

Matrix<double> multiply(const Matrix<double>& a, const Matrix<double>& b, MatmulAlgorithm algorithm, unsigned threads) {
    if (a.cols() != b.rows())
        throw std::invalid_argument("multiply: " + std::to_string(a.rows()) + "x" + std::to_string(a.cols()) +
                                    " cannot be multiplied by " + std::to_string(b.rows()) + "x" + std::to_string(b.cols()));
    Matrix<double> c(a.rows(), b.cols());
    if (c.rows() == 0 || c.cols() == 0) return c;
    if (a.cols() == 0) return c;   // an empty sum: the zero matrix
    // Matrix keeps its entries in one row-major array, so &m(0, 0) is the start of it.
    const Product p{&a(0, 0), &b(0, 0), &c(0, 0), a.rows(), a.cols(), b.cols()};
    void (*kernel)(const Product&, std::size_t, std::size_t) = nullptr;
    switch (algorithm) {
        case MatmulAlgorithm::Naive: kernel = naive; break;
        case MatmulAlgorithm::Reordered: kernel = reordered; break;
        case MatmulAlgorithm::Blocked: kernel = blocked; break;
        case MatmulAlgorithm::Simd: kernel = simd_blocked; break;
    }

    if (threads == 0) {
        // Starting a thread costs tens of microseconds, about what a 128 x 128 product takes on one core
        // (bench_matmul): below that size, threads only add their start-up cost.
        const double work = static_cast<double>(p.m) * p.k * p.n;
        threads = work < 128.0 * 128 * 128 ? 1 : std::max(1u, std::thread::hardware_concurrency());
    }
    // No more threads than bands of MR rows: a thread with nothing to do only costs its start-up.
    threads = static_cast<unsigned>(std::min<std::size_t>(threads, (p.m + MR - 1) / MR));
    if (threads <= 1) {
        kernel(p, 0, p.m);
        return c;
    }
    // Bands of rows, each a multiple of MR so the micro-kernel tiles them fully. Threads write disjoint rows of C and
    // only read A and B, so they need no locks.
    const std::size_t band = (p.m / MR + threads - 1) / threads * MR;
    std::vector<std::thread> pool;
    for (std::size_t i0 = 0; i0 < p.m; i0 += band) {
        const std::size_t i1 = std::min(i0 + band, p.m);
        pool.emplace_back([=, &p] { kernel(p, i0, i1); });
    }
    for (auto& t : pool) t.join();
    return c;
}

} // namespace linalg
} // namespace cppmath
