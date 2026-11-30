#pragma once
#include "Sort.hpp"
#include "cppmath/sets/Set.hpp"
#include <memory>
#include <string>
#include <utility>
#include <variant>

namespace cppmath {
namespace core {

/// A set shared between Values. Sets are immutable, so sharing is safe and copying a Value stays cheap.
using SetPtr = std::shared_ptr<const sets::Set>;

/**
 * @brief A value of a sort that core doesn't know: a function, a vector, a matrix.
 *
 * Modules extend Value by subclassing this (see `linalg/interpretation.hpp`). Objects are immutable and shared.
 */
class ValueObject {
public:
    virtual ~ValueObject() = default;
    /** @brief The sort of this value. */
    virtual Sort sort() const = 0;
    /** @brief Whether `other` is the same value. */
    virtual bool equals(const ValueObject& other) const = 0;
    /** @brief Text for the value. */
    virtual std::string toString() const = 0;
};

/// A shared, immutable value of another module's sort.
using ObjectPtr = std::shared_ptr<const ValueObject>;

/**
 * @brief A value of one of the sorts an expression can have: a Real, a Bool, a Set, or an object of another sort.
 *
 * `Interpretation<Carrier>` has a single carrier type, but an expression such as
 * `x in [0, 1) U {5}` mixes sorts (a Real, a Set, a Bool). `Value` is the carrier for that:
 * a tagged union with checked accessors, so using a value as the wrong sort throws instead of
 * misbehaving. Other modules add their own sorts with `ValueObject`.
 *
 * Invariant: a Set or object value is never null.
 */
class Value {
public:
    /// A Real value.
    static Value real(double v);
    /// A Bool value.
    static Value boolean(bool b);
    /** @brief A Set value. @throws std::invalid_argument if `s` is null. */
    static Value set(SetPtr s);
    /** @brief A Set value taking ownership of `s` (any concrete set, e.g. a `unique_ptr<IntervalSet>`). */
    template <class S>
    static Value set(std::unique_ptr<S> s) {
        return set(SetPtr(std::move(s)));
    }

    /** @brief A value of another sort. @throws std::invalid_argument if `o` is null. */
    static Value object(ObjectPtr o);

    /// Sort::Real(), Sort::Bool(), Sort::Set(), or the object's sort.
    Sort sort() const;
    /// Whether this is a Real.
    bool is_real() const { return v_.index() == 0; }
    /// Whether this is a Bool.
    bool is_bool() const { return v_.index() == 1; }
    /// Whether this is a Set.
    bool is_set() const { return v_.index() == 2; }

    /// Whether this is an object of another sort.
    bool is_object() const { return v_.index() == 3; }

    /** @brief The Real. @throws std::invalid_argument if this is not a Real. */
    double as_real() const;
    /** @brief The Bool. @throws std::invalid_argument if this is not a Bool. */
    bool as_bool() const;
    /** @brief The Set. @throws std::invalid_argument if this is not a Set. */
    const sets::Set& as_set() const;
    /** @brief The shared Set pointer (never null). @throws std::invalid_argument if this is not a Set. */
    SetPtr shared_set() const;

    /**
     * @brief The object, as a T (a ValueObject subclass).
     * @param wanted what to call a T in the error message.
     * @throws std::invalid_argument if this is not a T.
     */
    template <class T>
    const T& as_object(const char* wanted) const {
        const T* t = is_object() ? dynamic_cast<const T*>(std::get<3>(v_).get()) : nullptr;
        if (!t) fail(wanted);
        return *t;
    }

    /**
     * @brief Equality of values of the *same* sort (false across sorts).
     *
     * Sets compare with `sets::Set::equals`, which is structural: `{1}` and `[1, 1]` are different
     * kinds of set and compare unequal even though they contain the same numbers.
     */
    bool equals(const Value& other) const;

    /// Text for the value: `3`, `true`, `[0, 1)`, `{1, 2}`.
    std::string toString() const;

private:
    using Storage = std::variant<double, bool, SetPtr, ObjectPtr>;
    [[noreturn]] void fail(const char* wanted) const;
    explicit Value(Storage v) : v_(std::move(v)) {}
    Storage v_;
};

} // namespace core
} // namespace cppmath
