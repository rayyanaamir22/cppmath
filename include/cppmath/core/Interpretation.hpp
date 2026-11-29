#pragma once
#include "Operator.hpp"
#include <functional>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace cppmath {
namespace core {

class Bind;

/**
 * @brief A meaning for operators in some carrier type: a Sigma-algebra.
 *
 * Core never knows what "add" means. An Interpretation<double> says it is
 * `+` on doubles; an Interpretation<FiniteFieldElement> can say it is
 * addition mod p; the same parsed tree can be evaluated in either.
 *
 * Operators are matched by canonical *name*, so an interpretation works for
 * any Signature that uses the same names.
 *
 * **Binders** (`sum`, `prod`, ...) need more than a function of values, because
 * their body must be evaluated once per value of the bound variable. They are
 * given a meaning with `define_binder`, which receives the already-evaluated
 * bounds and a callback that evaluates the body for one value of the variable.
 * A binder whose value keeps the body for later (a function, a lazily tested set) uses `define_closure`.
 *
 * **Lazy operators** (`if`, `and`) decide which arguments to evaluate: see `define_lazy`.
 */
template <class Carrier>
class Interpretation {
public:
    using OperatorFn = std::function<Carrier(const std::vector<Carrier>&)>;
    using LiteralFn = std::function<Carrier(double)>;
    /// Evaluates a binder's body with the bound variable set to the given value.
    using BodyFn = std::function<Carrier(const Carrier&)>;
    /// Meaning of a binder: gets the values of its bounds (everything before the body) and the body callback.
    using BinderFn = std::function<Carrier(const std::vector<Carrier>& bounds, const BodyFn& body)>;

    /// An argument that is evaluated only when called.
    using Thunk = std::function<Carrier()>;
    /// Meaning of a lazy operator.
    using LazyFn = std::function<Carrier(const std::vector<Thunk>& args)>;
    /// Meaning of a closure binder: gets the node, the values of its bounds, and a body callback it may keep.
    using ClosureFn = std::function<Carrier(const Bind& node, const std::vector<Carrier>& bounds, const BodyFn& body)>;

    /** @param literal how to embed a numeric literal (e.g. 3) into the carrier. */
    explicit Interpretation(LiteralFn literal) : literal_(std::move(literal)) {}

    /** @brief Give the operator called `op_name` a meaning. Returns *this for chaining. */
    Interpretation& define(const std::string& op_name, OperatorFn fn) {
        table_[op_name] = std::move(fn);
        return *this;
    }

    /**
     * @brief Give the binder called `op_name` a meaning. Returns *this for chaining.
     *
     * @code
     *   // sum(i, lo, hi, body) over doubles
     *   interp.define_binder("sum", [](const std::vector<double>& b, const auto& body) {
     *       double acc = 0;
     *       for (double i = b[0]; i <= b[1]; i += 1) acc += body(i);
     *       return acc; });
     * @endcode
     */
    Interpretation& define_binder(const std::string& op_name, BinderFn fn) {
        binders_[op_name] = std::move(fn);
        return *this;
    }

    /** @brief Give `op_name` a meaning that evaluates its arguments itself, in any order, or not at all. Returns *this. */
    Interpretation& define_lazy(const std::string& op_name, LazyFn fn) {
        lazy_[op_name] = std::move(fn);
        return *this;
    }

    /**
     * @brief Like `define_binder`, for a binder whose result keeps the body. Returns *this.
     *
     * The body callback owns copies of everything it needs (the body, the variables in scope at
     * that moment, and this interpretation), so it stays valid afterwards. The copies make it slower to set
     * up than `define_binder`'s. The Signature of the expression must still outlive it.
     */
    Interpretation& define_closure(const std::string& op_name, ClosureFn fn) {
        closures_[op_name] = std::move(fn);
        return *this;
    }

    /// The lazy meaning of `op_name`, or nullptr if it has none.
    const LazyFn* lazy(const std::string& op_name) const {
        auto it = lazy_.find(op_name);
        return it == lazy_.end() ? nullptr : &it->second;
    }
    /// The closure meaning of binder `op_name`, or nullptr if it has none.
    const ClosureFn* closure(const std::string& op_name) const {
        auto it = closures_.find(op_name);
        return it == closures_.end() ? nullptr : &it->second;
    }

    /// Embed the numeric literal `v` into the carrier.
    Carrier literal(double v) const { return literal_(v); }

    /// Whether the operator called `op_name` has a meaning here.
    bool defines(const std::string& op_name) const {
        return table_.count(op_name) || binders_.count(op_name) || lazy_.count(op_name) || closures_.count(op_name);
    }

    /** @throws std::out_of_range if the operator has no meaning in this carrier. */
    Carrier apply(const Operator& op, const std::vector<Carrier>& args) const {
        auto it = table_.find(op.name());
        if (it == table_.end())
            throw std::out_of_range("Interpretation: operator '" + op.name() + "' is not defined");
        return it->second(args);
    }

    /**
     * @brief Apply the meaning of binder `op` to its evaluated bounds and a body callback.
     * @throws std::out_of_range if the binder has no meaning in this carrier.
     */
    Carrier apply_binder(const Operator& op, const std::vector<Carrier>& bounds, const BodyFn& body) const {
        auto it = binders_.find(op.name());
        if (it == binders_.end())
            throw std::out_of_range("Interpretation: operator '" + op.name() + "' is not defined");
        return it->second(bounds, body);
    }

private:
    LiteralFn literal_;
    std::map<std::string, OperatorFn> table_;
    std::map<std::string, BinderFn> binders_;
    std::map<std::string, LazyFn> lazy_;
    std::map<std::string, ClosureFn> closures_;
};

} // namespace core
} // namespace cppmath
