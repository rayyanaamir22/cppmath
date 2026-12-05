#include "cppmath/core/Identifier.hpp"

namespace cppmath {
namespace core {

namespace {
bool is_letter(unsigned long c) {   // beyond ASCII
    if (c >= 0x00C0 && c <= 0x024F) return c != 0x00D7 && c != 0x00F7;              // Latin, except × and ÷
    if (c >= 0x0386 && c <= 0x03FF) return c != 0x0387 && c != 0x03F6;              // Greek, except · and ϶
    return (c >= 0x0400 && c <= 0x0481) || (c >= 0x048A && c <= 0x052F);            // Cyrillic
}
} // namespace

std::size_t identifier_char_length(const std::string& s, std::size_t i, bool first) {
    if (i >= s.size()) return 0;
    const unsigned char b0 = static_cast<unsigned char>(s[i]);
    if (b0 < 0x80) {
        if ((b0 >= 'a' && b0 <= 'z') || (b0 >= 'A' && b0 <= 'Z') || b0 == '_') return 1;
        // Digits, and primes (y', y'': the derivatives' names, which diffeq turns into diff nodes), never first.
        return !first && ((b0 >= '0' && b0 <= '9') || b0 == '\'') ? 1 : 0;
    }
    // UTF-8 continuation byte at offset k, or -1
    auto continuation = [&](std::size_t k) -> long {
        if (i + k >= s.size()) return -1;
        const unsigned char b = static_cast<unsigned char>(s[i + k]);
        return (b & 0xC0) == 0x80 ? b & 0x3F : -1;
    };
    if ((b0 & 0xE0) == 0xC0) {   // two bytes: U+0080..U+07FF
        const long b1 = continuation(1);
        if (b1 < 0) return 0;
        return is_letter(((b0 & 0x1Ful) << 6) | static_cast<unsigned long>(b1)) ? 2 : 0;
    }
    if ((b0 & 0xF0) == 0xE0 && !first) {   // three bytes: only subscript digits U+2080..U+2089
        const long b1 = continuation(1), b2 = continuation(2);
        if (b1 < 0 || b2 < 0) return 0;
        const unsigned long c = ((b0 & 0x0Ful) << 12) | (static_cast<unsigned long>(b1) << 6) | static_cast<unsigned long>(b2);
        return c >= 0x2080 && c <= 0x2089 ? 3 : 0;
    }
    return 0;
}

bool is_identifier(const std::string& s) {
    if (s.empty()) return false;
    for (std::size_t i = 0; i < s.size();) {
        const std::size_t n = identifier_char_length(s, i, i == 0);
        if (n == 0) return false;
        i += n;
    }
    return true;
}

} // namespace core
} // namespace cppmath
