#pragma once
#include <cstddef>
#include <string>

namespace cppmath {
namespace core {

/**
 * @brief Byte length of the identifier character at `s[i]`, or 0 if there is none.
 *
 * Identifiers use ASCII letters, `_`, and Latin, Greek and Cyrillic letters in UTF-8; after the
 * first character also digits and subscript digits (`x₁`). Mathematical symbols (∩, ℝ, ∑) are not
 * letters, so they can be operators without clashing with names.
 * @param s     the text.
 * @param i     byte position in `s`.
 * @param first whether this would be the identifier's first character.
 */
std::size_t identifier_char_length(const std::string& s, std::size_t i, bool first);

/** @brief Whether all of `s` is one identifier. */
bool is_identifier(const std::string& s);

} // namespace core
} // namespace cppmath
