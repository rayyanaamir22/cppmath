#include "cppmath/linalg/interpretation.hpp"
#include "cppmath/linalg/decomposition.hpp"
#include "cppmath/linalg/matrix_functions.hpp"
#include "cppmath/utils/format.hpp"
#include <stdexcept>

namespace cppmath {
namespace linalg {

using core::Arity;
using core::Notation;
using core::Operator;
using core::Sort;
using core::Value;

Sort vector_sort() { return Sort("Vector"); }
Sort matrix_sort() { return Sort("Matrix"); }

namespace {
using M = Matrix<double>;
using Args = std::vector<Value>;

class VectorObject : public core::ValueObject {
public:
    explicit VectorObject(Vector v) : vector(std::move(v)) {}
    Sort sort() const override { return vector_sort(); }
    bool equals(const core::ValueObject& other) const override {
        auto* o = dynamic_cast<const VectorObject*>(&other);
        return o && o->vector == vector;
    }
    std::string toString() const override {
        std::string out = "vec(";
        for (std::size_t i = 0; i < vector.size(); ++i) out += (i ? ", " : "") + utils::format_number(vector[i]);
        return out + ")";
    }
    const Vector vector;
};

class MatrixObject : public core::ValueObject {
public:
    explicit MatrixObject(M m) : matrix(std::move(m)) {}
    Sort sort() const override { return matrix_sort(); }
    bool equals(const core::ValueObject& other) const override {
        auto* o = dynamic_cast<const MatrixObject*>(&other);
        if (!o || o->matrix.rows() != matrix.rows() || o->matrix.cols() != matrix.cols()) return false;
        for (std::size_t i = 0; i < matrix.rows(); ++i)
            for (std::size_t j = 0; j < matrix.cols(); ++j)
                if (matrix(i, j) != o->matrix(i, j)) return false;
        return true;
    }
    std::string toString() const override {
        std::string out = "[";
        for (std::size_t i = 0; i < matrix.rows(); ++i) {
            out += i ? ", [" : "[";
            for (std::size_t j = 0; j < matrix.cols(); ++j) out += (j ? ", " : "") + utils::format_number(matrix(i, j));
            out += "]";
        }
        return out + "]";
    }
    const M matrix;
};

// A row only exists while a matrix literal is being read.
Sort row_sort() { return Sort("MatrixRow"); }
class RowObject : public core::ValueObject {
public:
    explicit RowObject(std::vector<double> e) : entries(std::move(e)) {}
    Sort sort() const override { return row_sort(); }
    bool equals(const core::ValueObject& other) const override {
        auto* o = dynamic_cast<const RowObject*>(&other);
        return o && o->entries == entries;
    }
    std::string toString() const override { return "a matrix row"; }
    const std::vector<double> entries;
};

std::vector<double> reals(const Args& args) {
    std::vector<double> out;
    for (const Value& a : args) out.push_back(a.as_real());
    return out;
}

// The matrix whose (i, j) entry is f(i, j).
template <class F>
Value build_matrix(std::size_t rows, std::size_t cols, F f) {
    M out(rows, cols);
    for (std::size_t i = 0; i < rows; ++i)
        for (std::size_t j = 0; j < cols; ++j) out(i, j) = f(i, j);
    return matrix_value(std::move(out));
}

Value scaled(const M& m, double s) {
    return build_matrix(m.rows(), m.cols(), [&](std::size_t i, std::size_t j) { return m(i, j) * s; });
}

void same_shape(const M& a, const M& b) {
    if (a.rows() != b.rows() || a.cols() != b.cols())
        throw std::invalid_argument("matrices must have the same shape");
}

Value combine(const M& a, const M& b, double sign) {
    same_shape(a, b);
    return build_matrix(a.rows(), a.cols(), [&](std::size_t i, std::size_t j) { return a(i, j) + sign * b(i, j); });
}

double nonzero(double d) {
    if (d == 0) throw std::invalid_argument("division by zero");
    return d;
}

core::Interpretation<Value> build() {
    core::Interpretation<Value> v = core::value_interpretation();
    auto vec = as_vector;   // short names for the accessors
    auto mat = as_matrix;

    v.define("vec", [](const Args& a) { return vector_value(Vector(reals(a))); });
    v.define("matrix_row", [](const Args& a) { return Value::object(std::make_shared<RowObject>(reals(a))); });
    v.define("matrix", [](const Args& a) {
        const std::size_t cols = a[0].as_object<RowObject>("matrix row").entries.size();
        for (const Value& row : a)
            if (row.as_object<RowObject>("matrix row").entries.size() != cols)
                throw std::invalid_argument("matrix literal: rows have different lengths");
        return build_matrix(a.size(), cols, [&](std::size_t i, std::size_t j) {
            return a[i].as_object<RowObject>("matrix row").entries[j];
        });
    });

    v.define("add_vector", [vec](const Args& a) { return vector_value(vec(a[0]) + vec(a[1])); });
    v.define("sub_vector", [vec](const Args& a) { return vector_value(vec(a[0]) - vec(a[1])); });
    v.define("neg_vector", [vec](const Args& a) { return vector_value(vec(a[0]) * -1.0); });
    v.define("scale_vector", [vec](const Args& a) { return vector_value(vec(a[1]) * a[0].as_real()); });
    v.define("scale_vector_right", [vec](const Args& a) { return vector_value(vec(a[0]) * a[1].as_real()); });
    v.define("div_vector", [vec](const Args& a) { return vector_value(vec(a[0]) / a[1].as_real()); });

    v.define("add_matrix", [mat](const Args& a) { return combine(mat(a[0]), mat(a[1]), 1); });
    v.define("sub_matrix", [mat](const Args& a) { return combine(mat(a[0]), mat(a[1]), -1); });
    v.define("neg_matrix", [mat](const Args& a) { return scaled(mat(a[0]), -1); });
    v.define("scale_matrix", [mat](const Args& a) { return scaled(mat(a[1]), a[0].as_real()); });
    v.define("scale_matrix_right", [mat](const Args& a) { return scaled(mat(a[0]), a[1].as_real()); });
    v.define("div_matrix", [mat](const Args& a) { return scaled(mat(a[0]), 1 / nonzero(a[1].as_real())); });
    v.define("mul_matrix", [mat](const Args& a) { return matrix_value(mat(a[0]) * mat(a[1])); });
    v.define("mul_matrix_vector", [vec, mat](const Args& a) { return vector_value(mat(a[0]) * vec(a[1])); });

    for (const char* suffix : {"_vector", "_matrix"}) {
        v.define(std::string("eq") + suffix, [](const Args& a) { return Value::boolean(a[0].equals(a[1])); });
        v.define(std::string("ne") + suffix, [](const Args& a) { return Value::boolean(!a[0].equals(a[1])); });
    }
    v.define("dot", [vec](const Args& a) { return Value::real(vec(a[0]).dot_product(vec(a[1]))); });
    v.define("cross", [vec](const Args& a) { return vector_value(vec(a[0]).cross_product(vec(a[1]))); });
    v.define("norm", [vec](const Args& a) { return Value::real(vec(a[0]).magnitude()); });
    v.define("transpose", [mat](const Args& a) { return matrix_value(mat(a[0]).transpose()); });
    v.define("det", [mat](const Args& a) { return Value::real(determinant(mat(a[0]))); });
    v.define("inverse", [mat](const Args& a) { return matrix_value(inverse(mat(a[0]))); });
    v.define("solve", [vec, mat](const Args& a) { return vector_value(solve(mat(a[0]), vec(a[1]))); });
    v.define("exp_matrix", [mat](const Args& a) { return matrix_value(expm(mat(a[0]))); });
    v.define("log_matrix", [mat](const Args& a) { return matrix_value(logm(mat(a[0]))); });
    v.define("sqrt_matrix", [mat](const Args& a) { return matrix_value(sqrtm(mat(a[0]))); });
    return v;
}
} // namespace

const core::Signature& signature() {
    static const core::Signature sig = [] {
        core::Signature s;
        s.extend(core::Signature::standard());
        const Sort R = Sort::Real(), B = Sort::Bool(), V = vector_sort(), Mx = matrix_sort();
        // New meanings take their symbol's grouping from the standard operator, as overloads must.
        auto infix = [&](const char* name, const char* like, Sort a, Sort b, Sort out) {
            const Operator& base = s.get(like);
            s.add(Operator(name, base.symbol(), Arity::fixed(2), {a, b}, out, Notation::Infix, base.precedence(), base.assoc()));
        };
        auto function = [&](const char* name, std::vector<Sort> in, Sort out) {
            const Arity arity = Arity::fixed(in.size());
            s.add(Operator(name, name, arity, std::move(in), out, Notation::FunctionCall));
        };
        s.add(Operator("vec", "vec", Arity::at_least(1), {R}, V, Notation::FunctionCall));
        s.add(Operator("matrix_row", "[]", Arity::at_least(1), {R}, row_sort(), Notation::Bracket));
        s.add(Operator("matrix", "[]", Arity::at_least(1), {row_sort()}, Mx, Notation::Bracket));
        for (const auto& kind : {std::make_pair(std::string("vector"), V), std::make_pair(std::string("matrix"), Mx)}) {
            const std::string& n = kind.first;
            const Sort& K = kind.second;
            infix(("add_" + n).c_str(), "add", K, K, K);
            infix(("sub_" + n).c_str(), "sub", K, K, K);
            infix(("scale_" + n).c_str(), "mul", R, K, K);
            infix(("scale_" + n + "_right").c_str(), "mul", K, R, K);
            infix(("div_" + n).c_str(), "div", K, R, K);
            infix(("eq_" + n).c_str(), "eq", K, K, B);
            infix(("ne_" + n).c_str(), "ne", K, K, B);
            s.add(Operator("neg_" + n, "-", Arity::fixed(1), {K}, K, Notation::Prefix, s.get("neg").precedence()));
        }
        infix("mul_matrix", "mul", Mx, Mx, Mx);
        infix("mul_matrix_vector", "mul", Mx, V, V);
        function("dot", {V, V}, R);
        function("cross", {V, V}, V);
        function("norm", {V}, R);
        function("transpose", {Mx}, Mx);
        function("det", {Mx}, R);
        function("inverse", {Mx}, Mx);
        function("solve", {Mx, V}, V);
        // exp, log and sqrt of a matrix are the matrix functions (matrix_functions.hpp), not entrywise: overloads of
        // the standard functions, chosen when the argument is a Matrix.
        for (const char* f : {"exp", "log", "sqrt"}) {
            const Operator& base = s.get(f);
            s.add(Operator(std::string(f) + "_matrix", base.symbol(), Arity::fixed(1), {Mx}, Mx, base.notation()));
        }
        return s;
    }();
    return sig;
}

const core::Interpretation<Value>& interpretation() {
    static const core::Interpretation<Value> interp = build();
    return interp;
}

Value evaluate_linear(const core::Expression& expr, const core::Environment<Value>& env) {
    return core::evaluate<Value>(expr, interpretation(), env);
}

Value vector_value(Vector v) { return Value::object(std::make_shared<VectorObject>(std::move(v))); }
Value matrix_value(M m) { return Value::object(std::make_shared<MatrixObject>(std::move(m))); }
const Vector& as_vector(const Value& value) { return value.as_object<VectorObject>("Vector").vector; }
const M& as_matrix(const Value& value) { return value.as_object<MatrixObject>("Matrix").matrix; }

} // namespace linalg
} // namespace cppmath
