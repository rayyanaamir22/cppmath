#pragma once
#include "Expression.hpp"

namespace cppmath {
namespace core {

/**
 * @brief A named unknown, e.g. x.
 *
 * Names are identifiers (see `is_identifier`): a letter or '_' followed by letters, digits, '_'.
 * Letters may be Latin, Greek or Cyrillic, and subscript digits are allowed: `x₁`, `θ`.
 * A reserved word of the Signature in use (`pi`, `sin`, `in`, ...) would be read back as
 * something else, so `build::var` rejects those (see `Signature::is_reserved_word`).
 */
class Variable : public Expression {
public:
    /** @throws std::invalid_argument if `name` is not a valid identifier. */
    explicit Variable(std::string name, Sort sort = Sort::Real());

    /// The variable's name.
    const std::string& name() const { return name_; }

    Sort sort() const override { return sort_; }
    ExprPtr clone() const override;
    bool equals(const Expression& other) const override;
    std::size_t hash() const override;
    void accept(ExpressionVisitor& v) const override { v.visit(*this); }

private:
    std::string name_;
    Sort sort_;
};

} // namespace core
} // namespace cppmath
