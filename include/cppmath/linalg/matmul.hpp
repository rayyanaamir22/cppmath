#pragma once
#include "cppmath/linalg/matrix.hpp"

/**
 * @brief Matrix multiplication, from the textbook triple loop to a cache-blocked SIMD kernel, optionally threaded.
 *
 * All algorithms compute the same C = A · B (up to rounding: they add the products in different orders). They exist
 * side by side so the benchmark `benchmarks/linalg/bench_matmul` can show what each step buys; see
 * docs/architecture/linalg.md for why each one is faster.
 */
namespace cppmath {
namespace linalg {

/** @brief How `multiply` computes the product. */
enum class MatmulAlgorithm {
    Naive,       ///< c_ij = Σ_k a_ik b_kj, loops i, j, k: walks down B's columns, one cache miss per step for large n
    Reordered,   ///< loops i, k, j: row i of C += a_ik · row k of B, so the inner loop is contiguous (and vectorisable)
    Blocked,     ///< Reordered, on tiles small enough to stay in cache while they are reused
    Simd         ///< Blocked, with a register-tiled SIMD micro-kernel (4 rows x 4 or 2 packs of C held in registers)
};

/**
 * @brief The product A · B by the given algorithm, splitting the rows of C among `threads` threads.
 *
 * @param threads 1 runs on the calling thread; 0 chooses: one thread for products smaller than 128³ multiply-adds
 *        (where starting threads costs more than they save), otherwise `std::thread::hardware_concurrency()`. Each
 *        thread computes a band of rows of C, so threads never write the same memory.
 * @throws std::invalid_argument if a.cols() != b.rows().
 */
Matrix<double> multiply(const Matrix<double>& a, const Matrix<double>& b,
                        MatmulAlgorithm algorithm = MatmulAlgorithm::Simd, unsigned threads = 1);

} // namespace linalg
} // namespace cppmath
