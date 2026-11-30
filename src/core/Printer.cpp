#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Fold.hpp"
#include "cppmath/core/Identifier.hpp"
#include "cppmath/utils/format.hpp"

namespace cppmath {
namespace core {

std::string format_number(double v) { return utils::format_number(v); }

namespace {
// A word operator needs a space or it would fuse with its operand: "not x", not "notx".
std::string prefix_text(const Operator& op) {
    return op.symbol() + (identifier_char_length(op.symbol(), 0, true) > 0 ? " " : "");
}

std::string join(const std::vector<std::string>& items) {
    std::string out;
    for (std::size_t i = 0; i < items.size(); ++i) out += (i ? ", " : "") + items[i];
    return out;
}

// The notations that carry their own delimiters, so they never need parentheses.
std::string delimited(const Operator& op, const std::vector<std::string>& kids) {
    switch (op.notation()) {
        case Notation::FunctionCall: return op.symbol() + "(" + join(kids) + ")";
        case Notation::Bracket: return op.symbol()[0] + join(kids) + op.symbol()[1];   // the symbol is the two delimiters
        default: return op.symbol();
    }
}

std::string binder_text(const Bind& b, const std::vector<std::string>& kids) {
    const std::string& var = b.variable().name();
    if (b.op().notation() == Notation::SetBuilder) return "{" + var + " in " + kids[0] + " | " + kids[1] + "}";
    return b.op().symbol() + "(" + var + ", " + join(kids) + ")";   // sum(i, 1, 10, body)
}
} // namespace

std::string print(const Expression& expr) {
    return fold<std::string>(
        expr,
        [](const Constant& k) { return format_number(k.value()); },
        [](const Variable& x) { return x.name(); },
        [](const Operator& op, std::vector<std::string> kids) {
            switch (op.notation()) {
                case Notation::Prefix: return "(" + prefix_text(op) + kids[0] + ")";
                case Notation::Postfix: return "(" + kids[0] + op.symbol() + ")";
                case Notation::Infix: return "(" + kids[0] + " " + op.symbol() + " " + kids[1] + ")";
                default: return delimited(op, kids);
            }
        },
        [](const Bind& b, std::vector<std::string> kids) { return binder_text(b, kids); });
}

namespace {
struct Pretty {
    std::string text;
    const Operator* op;  // the outermost Infix/Prefix/Postfix operator, or nullptr if the text stands alone
};

std::string wrap_if(bool needed, const std::string& s) { return needed ? "(" + s + ")" : s; }

// Does `child` need parentheses as an operand of infix `op`?
bool needs_parens(const Pretty& child, const Operator& op, bool is_right) {
    if (!child.op) return false;
    const int c = child.op->precedence(), p = op.precedence();
    switch (child.op->notation()) {
        case Notation::Prefix:
            // A prefix operator's operand extends as far right as its precedence allows, so one
            // that binds no tighter than `op` would swallow what follows: (-x)^2, (not p) = q.
            return c <= p;
        case Notation::Postfix:
            return is_right && c < p;   // on the left it is absorbed before `op` is seen
        default:
            if (c != p) return c < p;
            if (is_right) return op.assoc() == Assoc::Left;
            return op.assoc() == Assoc::Right || child.op->assoc() == Assoc::Right;
    }
}
} // namespace

std::string pretty(const Expression& expr) {
    Pretty result = fold<Pretty>(
        expr,
        [](const Constant& k) { return Pretty{format_number(k.value()), nullptr}; },
        [](const Variable& x) { return Pretty{x.name(), nullptr}; },
        [](const Operator& op, std::vector<Pretty> kids) {
            switch (op.notation()) {
                case Notation::Infix:
                    return Pretty{wrap_if(needs_parens(kids[0], op, false), kids[0].text) + " " + op.symbol() + " " +
                                      wrap_if(needs_parens(kids[1], op, true), kids[1].text), &op};
                case Notation::Prefix: {
                    // Two prefix operators in a row could read as one longer symbol, so keep them apart.
                    const Operator* inner = kids[0].op;
                    const bool parens = inner && (inner->notation() == Notation::Prefix || inner->precedence() < op.precedence());
                    return Pretty{prefix_text(op) + wrap_if(parens, kids[0].text), &op};
                }
                case Notation::Postfix:
                    // Parentheses around any operator, so symbols can't run together (n!! or n! = 3).
                    return Pretty{wrap_if(kids[0].op != nullptr, kids[0].text) + op.symbol(), &op};
                default: {
                    std::vector<std::string> texts;
                    for (auto& k : kids) texts.push_back(std::move(k.text));
                    return Pretty{delimited(op, texts), nullptr};
                }
            }
        },
        [](const Bind& b, std::vector<Pretty> kids) {
            std::vector<std::string> texts;
            for (auto& k : kids) texts.push_back(std::move(k.text));
            return Pretty{binder_text(b, texts), nullptr};
        });
    return result.text;
}

std::string Expression::toString() const { return print(*this); }

} // namespace core
} // namespace cppmath
