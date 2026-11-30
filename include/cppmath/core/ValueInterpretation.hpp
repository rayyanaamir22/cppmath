#pragma once
#include "Environment.hpp"
#include "Evaluate.hpp"
#include "Interpretation.hpp"
#include "Value.hpp"
#include <functional>
#include <string>

namespace cppmath {
namespace core {

/**
 * @brief A function from reals to reals as a Value: what `lambda` evaluates to.
 *
 * Two functions are equal only if they are the same object: equality of functions is not decidable.
 */
class FunctionValue : public ValueObject {
public:
    /**
     * @param fn   the function; it must own whatever it needs.
     * @param text what `toString()` returns.
     */
    FunctionValue(std::function<double(double)> fn, std::string text) : fn_(std::move(fn)), text_(std::move(text)) {}
    /** @brief The value at x. */
    double operator()(double x) const { return fn_(x); }
    Sort sort() const override { return Sort::Function(); }
    bool equals(const ValueObject& other) const override { return this == &other; }
    std::string toString() const override { return text_; }

private:
    std::function<double(double)> fn_;
    std::string text_;
};

/**
 * @brief The whole standard vocabulary interpreted over `Value`: reals, truth values, sets and functions.
 *
 *  - **Arithmetic, functions, `sum`/`prod`:** exactly as `real_interpretation()` (same domain errors).
 *  - **Relations** `< <= > >=` compare Reals; `=` and `!=` also Bools and Sets (structurally, see `Value::equals`).
 *  - **Logic** `and or not` act on Bools. `and` and `or` evaluate their right side only if the left doesn't settle it.
 *  - **`if(c, a, b)`** evaluates only the chosen branch.
 *  - **`forall(x, A, P)`, `exists(x, A, P)`** go through the elements of A, so A must be finite; otherwise
 *    `std::invalid_argument`.
 *  - **`{x in A | P}`** is a FiniteSet if A is finite; otherwise a `sets::PredicateSet`, which tests points when asked.
 *  - **`lambda(x, body)`** is a `FunctionValue` that remembers the variables in scope; `apply(f, a)` calls it.
 *  - **Sets:** `x in A` is `A.contains(x)`; `A U B`, `A ∩ B` and `complement(A)` use the `sets::Set`
 *    operations (which may simplify, e.g. merge overlapping intervals); `[a, b)`, `{a, b}`, `∅`, `ℝ`
 *    build `IntervalSet`, `FiniteSet`, `EmptySet` and `UniversalSet`.
 *    `A \\ B`, `A subset B` and `cardinality(A)` are set-theoretic (see `sets/normal_form.hpp`); the cardinality may be `inf`.
 *  - **Atoms:** `true`, `false`, `inf`, `pi`, `e`.
 *
 * Applying an operation to a value of the wrong sort throws `std::invalid_argument` (the sorts
 * in an expression are checked when it is built, but an environment may bind a variable to a value
 * of another sort).
 */
const Interpretation<Value>& value_interpretation();

/**
 * @brief Evaluate `expr` over reals, bools, sets and functions, reading variables from `env`.
 *
 * @code
 *   auto e = core::parse::Parser().parse("x in [0, 1) U {5}");
 *   core::Environment<core::Value> env;
 *   env.bind("x", core::Value::real(5));
 *   core::evaluate_value(*e, env).as_bool();   // true
 * @endcode
 * @throws std::out_of_range for an unbound variable or an operator with no meaning;
 *         std::invalid_argument for a sort mismatch or a bad domain.
 */
Value evaluate_value(const Expression& expr, const Environment<Value>& env = Environment<Value>());

} // namespace core
} // namespace cppmath
