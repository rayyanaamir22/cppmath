#pragma once
#include "Expression.hpp"
#include <string>
#include <vector>
#include <vector>

namespace cppmath {
namespace core {

/**
 * @brief Convenience constructors for trees over Signature::standard().
 *
 * `add(x, num(1))` builds an Apply of the "add" operator. They live in their own namespace
 * so that names like `sin` stay apart from <cmath>'s. Every builder throws
 * `std::invalid_argument` if an argument is null or has the wrong sort, and the binder
 * builders also if the variable is invalid or a reserved word.
 */
namespace build {

/** @brief A number; negatives become neg(literal) so they round-trip through the parser. @throws std::invalid_argument if v is not finite. */
ExprPtr num(double v);
/** @brief A Real variable. @throws std::invalid_argument for invalid names or reserved words (`pi`, `e`, `sin`, `sum`, ...). */
ExprPtr var(const std::string& name);
/**
 * @brief A variable of the given sort, e.g. a Set variable `A`. Parse with the same declaration
 *        (`parse::SortDeclarations`) so the text reads back as the same tree.
 * @throws std::invalid_argument for invalid names or reserved words.
 */
ExprPtr var(const std::string& name, Sort sort);
/// The constant pi.
ExprPtr pi();
/// The imaginary unit i (i² = -1), the atom `i`.
ExprPtr imaginary();
/// The constant e (Euler's number).
ExprPtr euler();

/// (a + b)
ExprPtr add(ExprPtr a, ExprPtr b);
/// (a - b)
ExprPtr sub(ExprPtr a, ExprPtr b);
/// (a * b)
ExprPtr mul(ExprPtr a, ExprPtr b);
/// (a / b)
ExprPtr div(ExprPtr a, ExprPtr b);
/// (base ^ exponent)
ExprPtr pow(ExprPtr base, ExprPtr exponent);
/// (-a)
ExprPtr neg(ExprPtr a);

/// sin(a)
ExprPtr sin(ExprPtr a);
/// cos(a)
ExprPtr cos(ExprPtr a);
/// tan(a)
ExprPtr tan(ExprPtr a);
/**
 * @brief diff(y, x1, x2, ...): the derivative of the unknown function y with respect to x1, then x2, ...
 *        (`derivative("y", {"x", "x"})` is y''). @throws std::invalid_argument if `with_respect_to` is empty.
 */
ExprPtr derivative(const std::string& y, const std::vector<std::string>& with_respect_to);
/// sinh(a), the hyperbolic sine
ExprPtr sinh(ExprPtr a);
/// cosh(a), the hyperbolic cosine
ExprPtr cosh(ExprPtr a);
/// asin(a), the inverse sine (principal value in [-pi/2, pi/2])
ExprPtr asin(ExprPtr a);
/// acos(a), the inverse cosine (principal value in [0, pi])
ExprPtr acos(ExprPtr a);
/// atan(a), the inverse tangent (principal value in (-pi/2, pi/2))
ExprPtr atan(ExprPtr a);
/// exp(a)
ExprPtr exp(ExprPtr a);
/// log(a), the natural logarithm.
ExprPtr log(ExprPtr a);
/// sqrt(a)
ExprPtr sqrt(ExprPtr a);
/// abs(a)
ExprPtr abs(ExprPtr a);

/// The constants `true` and `false` (sort Bool).
ExprPtr boolean(bool value);
/// +infinity (the atom `inf`); `neg(infinity())` is -infinity.
ExprPtr infinity();

/// The empty set ∅ (sort Set).
ExprPtr empty_set();
/// The whole real line ℝ (sort Set).
ExprPtr reals();
/**
 * @brief The interval with endpoints `lo`, `hi`: `[lo, hi]`, `[lo, hi)`, `(lo, hi]` or `(lo, hi)`.
 * @param lo   lower endpoint.
 * @param hi   upper endpoint.
 * @param lo_closed whether `lo` belongs to the interval.
 * @param hi_closed whether `hi` belongs to the interval.
 */
ExprPtr interval(ExprPtr lo, ExprPtr hi, bool lo_closed, bool hi_closed);
/// The finite set `{e1, e2, ...}` of Real expressions (possibly empty).
ExprPtr finite_set(std::vector<ExprPtr> elements);
/// a U b
ExprPtr set_union(ExprPtr a, ExprPtr b);
/// a ∩ b
ExprPtr intersection(ExprPtr a, ExprPtr b);
/// complement(a)
ExprPtr complement(ExprPtr a);
/// `a \ b`: the elements of a that are not in b.
ExprPtr difference(ExprPtr a, ExprPtr b);
/// `a subset b` (every element of a is in b; sort Bool).
ExprPtr subset(ExprPtr a, ExprPtr b);
/// cardinality(a): the number of elements.
ExprPtr cardinality(ExprPtr a);
/// `x in set` (membership; sort Bool).
ExprPtr in(ExprPtr x, ExprPtr set);

/** @brief a = b, for two Reals, two Bools or two Sets. @throws std::invalid_argument if the sorts differ. */
ExprPtr eq(ExprPtr a, ExprPtr b);
/** @brief a != b, with the same rule as `eq`. @throws std::invalid_argument if the sorts differ. */
ExprPtr ne(ExprPtr a, ExprPtr b);
/// a < b
ExprPtr lt(ExprPtr a, ExprPtr b);
/// a <= b
ExprPtr le(ExprPtr a, ExprPtr b);
/// a > b
ExprPtr gt(ExprPtr a, ExprPtr b);
/// a >= b
ExprPtr ge(ExprPtr a, ExprPtr b);

/// a and b (Bool operands; b is evaluated only if a is true).
ExprPtr logical_and(ExprPtr a, ExprPtr b);
/// a or b
ExprPtr logical_or(ExprPtr a, ExprPtr b);
/// not a
ExprPtr logical_not(ExprPtr a);

/**
 * @brief sum(variable, lo, hi, body): the sum of `body` as `variable` runs over lo..hi.
 * @throws std::invalid_argument if `variable` is invalid or reserved, or an argument is null.
 */
ExprPtr sum(const std::string& variable, ExprPtr lo, ExprPtr hi, ExprPtr body);
/** @brief prod(variable, lo, hi, body): the product of `body` as `variable` runs over lo..hi. */
ExprPtr prod(const std::string& variable, ExprPtr lo, ExprPtr hi, ExprPtr body);

/// integral(variable, lo, hi, body): the definite integral.
ExprPtr integral(const std::string& variable, ExprPtr lo, ExprPtr hi, ExprPtr body);
/// forall(variable, domain, condition): the condition holds for every element of the set `domain`.
ExprPtr forall(const std::string& variable, ExprPtr domain, ExprPtr condition);
/// exists(variable, domain, condition): the condition holds for some element of the set `domain`.
ExprPtr exists(const std::string& variable, ExprPtr domain, ExprPtr condition);
/// {variable in domain | condition}
ExprPtr set_builder(const std::string& variable, ExprPtr domain, ExprPtr condition);
/// lambda(variable, body): a function value. The body's variable must be a Real.
ExprPtr lambda(const std::string& variable, ExprPtr body);
/// apply(f, argument): the value of the function f.
ExprPtr apply(ExprPtr f, ExprPtr argument);
/** @brief if(condition, a, b), where a and b are both Reals, Bools or Sets. @throws std::invalid_argument otherwise. */
ExprPtr conditional(ExprPtr condition, ExprPtr a, ExprPtr b);
/// n!
ExprPtr factorial(ExprPtr n);

} // namespace build
} // namespace core
} // namespace cppmath
