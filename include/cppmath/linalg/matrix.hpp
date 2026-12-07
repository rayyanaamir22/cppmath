#pragma once
#include "cppmath/linalg/vector.hpp"
#include "cppmath/utils/format.hpp"
#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace cppmath {
namespace linalg {

/**
 * @class Matrix
 * @brief A dense m x n matrix with entries of type T.
 *
 * Storage is row-major in one flat vector (entry (i, j) at index i * cols + j), so a row is contiguous in memory,
 * which is what the row operations of the decompositions in `decomposition.hpp` walk along.
 *
 * Invariant: the storage holds exactly rows() * cols() entries. `operator()` is unchecked, for speed in inner loops,
 * and `at()` is the bounds-checked access, as with `std::vector`.
 *
 * @tparam T Numeric type (int, float, double, etc.)
 */
template<typename T>
class Matrix {
public:
    /** @brief The empty 0 x 0 matrix. */
    Matrix() : m_rows(0), m_cols(0) {}

    /**
     * @brief Constructs a matrix with the given number of rows and columns.
     *        All elements are value-initialized (0 for numbers).
     * @param rows Number of rows.
     * @param cols Number of columns.
     */
    Matrix(size_t rows, size_t cols);

    /** @brief A rows x cols matrix with every entry equal to `fill`. */
    Matrix(size_t rows, size_t cols, const T& fill);

    /**
     * @brief A matrix from its rows, e.g. `Matrix<double>{{1, 2}, {3, 4}}`.
     * @throws std::invalid_argument if the rows have different lengths.
     */
    Matrix(std::initializer_list<std::initializer_list<T>> rows);

    /** @brief The n x n identity matrix. */
    static Matrix identity(size_t n);

    /**
     * @brief Accesses the element at row i, column j (modifiable). Not bounds-checked.
     * @param i Row index (0-based).
     * @param j Column index (0-based).
     * @return Reference to the element at (i, j).
     */
    T& operator()(size_t i, size_t j);

    /**
     * @brief Accesses the element at row i, column j (read-only). Not bounds-checked.
     * @param i Row index (0-based).
     * @param j Column index (0-based).
     * @return Const reference to the element at (i, j).
     */
    const T& operator()(size_t i, size_t j) const;

    /** @brief The element at (i, j), bounds-checked. @throws std::out_of_range if i >= rows() or j >= cols(). */
    T& at(size_t i, size_t j);
    /** @brief The element at (i, j), bounds-checked (read-only). @throws std::out_of_range if i >= rows() or j >= cols(). */
    const T& at(size_t i, size_t j) const;

    /**
     * @brief Returns the number of rows in the matrix.
     */
    size_t rows() const;

    /**
     * @brief Returns the number of columns in the matrix.
     */
    size_t cols() const;

    /// Whether rows() == cols().
    bool is_square() const { return m_rows == m_cols; }

    /** @brief The transpose: entry (i, j) of the result is entry (j, i) of this. */
    Matrix transpose() const;

    /**
     * @brief Matrix product (this * other), with the naive triple loop.
     * @param other The matrix to multiply with; needs other.rows() == cols().
     * @return A rows() x other.cols() matrix.
     * @throws std::invalid_argument if cols() != other.rows().
     */
    Matrix<T> operator*(const Matrix<T>& other) const;

    /** @brief Entrywise sum. @throws std::invalid_argument if the shapes differ. */
    Matrix operator+(const Matrix& other) const;
    /** @brief Entrywise difference. @throws std::invalid_argument if the shapes differ. */
    Matrix operator-(const Matrix& other) const;
    /** @brief The negation, -A. */
    Matrix operator-() const;
    /** @brief The scalar multiple A * s. */
    Matrix operator*(const T& scalar) const;

    /** @brief Same shape and exactly equal entries (no tolerance; see `approx_equal` for doubles). */
    bool operator==(const Matrix& other) const;
    /** @brief Negation of ==. */
    bool operator!=(const Matrix& other) const { return !(*this == other); }

    /**
     * @brief The matrix as text in the parser's literal syntax, e.g. `[[1, 2], [3, 4]]`.
     *
     * Doubles print with `utils::format_number`, so the text reads back to the same values.
     */
    std::string toString() const;

private:
    /**
     * @brief Number of rows in the matrix.
     */
    size_t m_rows;

    /**
     * @brief Number of columns in the matrix.
     */
    size_t m_cols;

    /**
     * @brief Matrix data stored in row-major order as a flat vector.
     *        Element (i, j) is at index i * m_cols + j.
     */
    std::vector<T> m_data;

    void require_same_shape(const Matrix& other, const char* what) const {
        if (m_rows != other.m_rows || m_cols != other.m_cols)
            throw std::invalid_argument(std::string("Matrix ") + what + ": " + std::to_string(m_rows) + "x" +
                                        std::to_string(m_cols) + " and " + std::to_string(other.m_rows) + "x" +
                                        std::to_string(other.m_cols) + " differ in shape");
    }
};

/** @brief The scalar multiple s * A. */
template<typename T>
Matrix<T> operator*(const T& scalar, const Matrix<T>& m) { return m * scalar; }

/**
 * @brief The matrix-vector product A x.
 * @throws std::invalid_argument if a.cols() != x.size().
 */
inline Vector operator*(const Matrix<double>& a, const Vector& x) {
    if (a.cols() != x.size())
        throw std::invalid_argument("Matrix * Vector: " + std::to_string(a.rows()) + "x" + std::to_string(a.cols()) +
                                    " matrix and vector of size " + std::to_string(x.size()));
    std::vector<double> out(a.rows(), 0.0);
    for (size_t i = 0; i < a.rows(); ++i)
        for (size_t j = 0; j < a.cols(); ++j) out[i] += a(i, j) * x[j];
    return Vector(out);
}

/**
 * @brief Whether two matrices have the same shape and entries within `tolerance` of each other, measured relative
 *        to the larger entry in magnitude: |a_ij − b_ij| <= tolerance · max(1, max |a_kl|, max |b_kl|).
 */
inline bool approx_equal(const Matrix<double>& a, const Matrix<double>& b, double tolerance = 1e-9) {
    if (a.rows() != b.rows() || a.cols() != b.cols()) return false;
    double scale = 1.0;
    for (size_t i = 0; i < a.rows(); ++i)
        for (size_t j = 0; j < a.cols(); ++j) scale = std::max({scale, std::abs(a(i, j)), std::abs(b(i, j))});
    for (size_t i = 0; i < a.rows(); ++i)
        for (size_t j = 0; j < a.cols(); ++j)
            if (std::abs(a(i, j) - b(i, j)) > tolerance * scale) return false;
    return true;
}

// Method definitions for Matrix<T>

template<typename T>
Matrix<T>::Matrix(size_t rows, size_t cols)
    : m_rows(rows), m_cols(cols), m_data(rows * cols) {}

template<typename T>
Matrix<T>::Matrix(size_t rows, size_t cols, const T& fill)
    : m_rows(rows), m_cols(cols), m_data(rows * cols, fill) {}

template<typename T>
Matrix<T>::Matrix(std::initializer_list<std::initializer_list<T>> rows)
    : m_rows(rows.size()), m_cols(rows.size() ? rows.begin()->size() : 0) {
    m_data.reserve(m_rows * m_cols);
    for (const auto& row : rows) {
        if (row.size() != m_cols) throw std::invalid_argument("Matrix: rows have different lengths");
        m_data.insert(m_data.end(), row.begin(), row.end());
    }
}

template<typename T>
Matrix<T> Matrix<T>::identity(size_t n) {
    Matrix<T> out(n, n);
    for (size_t i = 0; i < n; ++i) out(i, i) = T(1);
    return out;
}

template<typename T>
T& Matrix<T>::operator()(size_t i, size_t j) {
    return m_data[i * m_cols + j];
}

template<typename T>
const T& Matrix<T>::operator()(size_t i, size_t j) const {
    return m_data[i * m_cols + j];
}

template<typename T>
T& Matrix<T>::at(size_t i, size_t j) {
    if (i >= m_rows || j >= m_cols)
        throw std::out_of_range("Matrix::at(" + std::to_string(i) + ", " + std::to_string(j) + ") in a " +
                                std::to_string(m_rows) + "x" + std::to_string(m_cols) + " matrix");
    return (*this)(i, j);
}

template<typename T>
const T& Matrix<T>::at(size_t i, size_t j) const {
    return const_cast<Matrix<T>*>(this)->at(i, j);
}

template<typename T>
size_t Matrix<T>::rows() const { return m_rows; }

template<typename T>
size_t Matrix<T>::cols() const { return m_cols; }

template<typename T>
Matrix<T> Matrix<T>::transpose() const {
    Matrix<T> out(m_cols, m_rows);
    for (size_t i = 0; i < m_rows; ++i)
        for (size_t j = 0; j < m_cols; ++j) out(j, i) = (*this)(i, j);
    return out;
}

template<typename T>
Matrix<T> Matrix<T>::operator*(const Matrix<T>& other) const {
    if (m_cols != other.m_rows) {
        throw std::invalid_argument("Matrix multiplication: " + std::to_string(m_rows) + "x" +
                                    std::to_string(m_cols) + " cannot be multiplied by " +
                                    std::to_string(other.m_rows) + "x" + std::to_string(other.m_cols));
    }
    Matrix<T> result(m_rows, other.m_cols);
    for (size_t i = 0; i < m_rows; ++i) {
        for (size_t j = 0; j < other.m_cols; ++j) {
            T sum = T();
            for (size_t k = 0; k < m_cols; ++k) {
                sum += (*this)(i, k) * other(k, j);
            }
            result(i, j) = sum;
        }
    }
    return result;
}

template<typename T>
Matrix<T> Matrix<T>::operator+(const Matrix<T>& other) const {
    require_same_shape(other, "addition");
    Matrix<T> out(*this);
    for (size_t k = 0; k < m_data.size(); ++k) out.m_data[k] += other.m_data[k];
    return out;
}

template<typename T>
Matrix<T> Matrix<T>::operator-(const Matrix<T>& other) const {
    require_same_shape(other, "subtraction");
    Matrix<T> out(*this);
    for (size_t k = 0; k < m_data.size(); ++k) out.m_data[k] -= other.m_data[k];
    return out;
}

template<typename T>
Matrix<T> Matrix<T>::operator-() const {
    Matrix<T> out(*this);
    for (auto& e : out.m_data) e = -e;
    return out;
}

template<typename T>
Matrix<T> Matrix<T>::operator*(const T& scalar) const {
    Matrix<T> out(*this);
    for (auto& e : out.m_data) e *= scalar;
    return out;
}

template<typename T>
bool Matrix<T>::operator==(const Matrix<T>& other) const {
    return m_rows == other.m_rows && m_cols == other.m_cols && m_data == other.m_data;
}

template<typename T>
std::string Matrix<T>::toString() const {
    std::string out = "[";
    for (size_t i = 0; i < m_rows; ++i) {
        out += i ? ", [" : "[";
        for (size_t j = 0; j < m_cols; ++j) {
            if (j) out += ", ";
            if constexpr (std::is_floating_point<T>::value) {
                out += utils::format_number(static_cast<double>((*this)(i, j)));
            } else {
                std::ostringstream s;
                s << (*this)(i, j);
                out += s.str();
            }
        }
        out += "]";
    }
    return out + "]";
}

} // namespace linalg
} // namespace cppmath
