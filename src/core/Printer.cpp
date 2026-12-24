#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Fold.hpp"
#include "cppmath/core/Identifier.hpp"
#include "cppmath/core/Signature.hpp"
#include <algorithm>
#include <map>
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

namespace {
// ---- LaTeX ------------------------------------------------------------------------------------------

struct Tex {
    std::string text;
    const Operator* op;   // the outermost operator that decides parentheses, as in Pretty, or nullptr
    bool number;          // a numeral, so a following letter can be juxtaposed: 2x
    bool big;             // \sum, \int: their body runs to the right, so as an operand they are always wrapped
    bool atomic_fraction; // \frac{..}{..}
    bool name = false;    // a variable, so it can be the function or a variable of a derivative
};

// diff(y, x, x) as d^{2}y/dx^{2}; with different variables it is a partial derivative, written with \partial.
std::string derivative_tex(const std::vector<Tex>& kids) {
    bool same = true;
    for (std::size_t i = 2; i < kids.size(); ++i) same = same && kids[i].text == kids[1].text;
    const std::string d = same ? "d" : "\\partial";
    const std::string gap = same ? "" : " ";   // \partial u, but du
    const std::size_t n = kids.size() - 1;
    std::string top = d + (n > 1 ? "^{" + std::to_string(n) + "}" : "") + gap + kids[0].text;
    std::string bottom;
    for (std::size_t i = 1; i < kids.size();) {   // runs of the same variable: \partial x^{2} \partial t
        std::size_t j = i;
        while (j < kids.size() && kids[j].text == kids[i].text) ++j;
        bottom += (i > 1 ? " " : "") + d + gap + kids[i].text + (j - i > 1 ? "^{" + std::to_string(j - i) + "}" : "");
        i = j;
    }
    return "\\frac{" + top + "}{" + bottom + "}";
}

std::string paren(const std::string& s) { return "\\left(" + s + "\\right)"; }

// Positional decimal text for a number, never with an exponent: 1e-05 -> 0.00001.
std::string decimal(double v) {
    std::string t = utils::format_number(v);
    const std::size_t e = t.find('e');
    if (e == std::string::npos) return t;
    const int exponent = std::stoi(t.substr(e + 1));
    std::string digits = t.substr(0, e);
    std::size_t point = digits.find('.');
    if (point == std::string::npos) point = digits.size();
    else digits.erase(point, 1);
    long long new_point = static_cast<long long>(point) + exponent;
    if (new_point <= 0) return "0." + std::string(static_cast<std::size_t>(-new_point), '0') + digits;
    if (static_cast<std::size_t>(new_point) >= digits.size()) return digits + std::string(static_cast<std::size_t>(new_point) - digits.size(), '0');
    return digits.substr(0, static_cast<std::size_t>(new_point)) + "." + digits.substr(static_cast<std::size_t>(new_point));
}

const std::map<std::string, std::string>& greek_commands() {   // the letter to its command
    static const std::map<std::string, std::string> m = {
        {"α", "alpha"}, {"β", "beta"}, {"γ", "gamma"}, {"δ", "delta"}, {"ε", "epsilon"}, {"ζ", "zeta"}, {"η", "eta"},
        {"θ", "theta"}, {"ι", "iota"}, {"κ", "kappa"}, {"μ", "mu"}, {"ν", "nu"}, {"ξ", "xi"}, {"ρ", "rho"},
        {"σ", "sigma"}, {"τ", "tau"}, {"υ", "upsilon"}, {"φ", "phi"}, {"χ", "chi"}, {"ψ", "psi"}, {"ω", "omega"},
        {"Γ", "Gamma"}, {"Δ", "Delta"}, {"Θ", "Theta"}, {"Λ", "Lambda"}, {"Ξ", "Xi"}, {"Π", "Pi"}, {"Σ", "Sigma"},
        {"Υ", "Upsilon"}, {"Φ", "Phi"}, {"Ψ", "Psi"}, {"Ω", "Omega"}};
    return m;
}

// A variable's name in LaTeX, so that LatexParser reads the same name back.
std::string tex_name(const std::string& name) {
    const std::size_t first = identifier_char_length(name, 0, true);
    const std::string base = name.substr(0, first), rest = name.substr(first);
    std::string head;   // the base letter in LaTeX, or "" if the name doesn't start with one
    if (first == 1 && std::isalpha(static_cast<unsigned char>(base[0]))) head = base;
    else if (greek_commands().count(base)) head = "\\" + greek_commands().at(base);
    if (!head.empty()) {
        if (rest.empty()) return head;
        // subscript digits ₀…₉ (three bytes each): x₁₂ -> x_{12}
        bool subscript = rest.size() % 3 == 0;
        std::string digits;
        for (std::size_t k = 0; subscript && k < rest.size(); k += 3) {
            const unsigned char last = static_cast<unsigned char>(rest[k + 2]);
            subscript = rest.compare(k, 2, "\xE2\x82") == 0 && last >= 0x80 && last <= 0x89;
            if (subscript) digits += static_cast<char>('0' + (last - 0x80));
        }
        if (subscript) return head + "_{" + digits + "}";
        // _letters: v_max -> v_{max}. Not digits only: x_{12} reads back as x₁₂, not x_12.
        const bool word = rest.size() > 1 && rest[0] == '_' &&
                          std::all_of(rest.begin() + 1, rest.end(), [](char c) { return std::isalnum(static_cast<unsigned char>(c)); }) &&
                          std::any_of(rest.begin() + 1, rest.end(), [](char c) { return std::isalpha(static_cast<unsigned char>(c)); });
        if (word) return head + "_{" + rest.substr(1) + "}";
    }
    std::string escaped;
    for (char c : name) escaped += c == '_' ? std::string("\\_") : std::string(1, c);
    return "\\operatorname{" + escaped + "}";
}

const std::map<std::string, std::string>& infix_tex() {   // the Signature's symbol to LaTeX
    static const std::map<std::string, std::string> m = {
        {"+", "+"}, {"-", "-"}, {"=", "="}, {"!=", "\\ne"}, {"<", "<"}, {"<=", "\\le"}, {">", ">"}, {">=", "\\ge"},
        {"and", "\\land"}, {"or", "\\lor"}, {"in", "\\in"}, {"U", "\\cup"}, {"∩", "\\cap"}, {"\\", "\\setminus"},
        {"subset", "\\subseteq"}};
    return m;
}

const std::map<std::string, std::string>& atom_tex() {
    static const std::map<std::string, std::string> m = {
        {"pi", "\\pi"}, {"e", "e"}, {"i", "i"}, {"inf", "\\infty"}, {"empty_set", "\\emptyset"}, {"universe", "\\mathbb{R}"},
        {"true", "\\top"}, {"false", "\\bot"}};
    return m;
}

// Parentheses for an operand: always around \sum and \int, else as pretty() decides.
bool wrap_operand(const Tex& child, const Operator& op, bool is_right) {
    if (child.big) return true;
    return needs_parens(Pretty{child.text, child.op}, op, is_right);
}

std::string join_tex(const std::vector<Tex>& kids) {
    std::string out;
    for (std::size_t i = 0; i < kids.size(); ++i) out += (i ? ", " : "") + kids[i].text;
    return out;
}
} // namespace

std::string latex(const Expression& expr) {
    const Operator* pow = Signature::standard().find_infix("^");
    Tex result = fold<Tex>(
        expr,
        [](const Constant& k) { return Tex{decimal(k.value()), nullptr, true, false, false}; },
        [](const Variable& x) { return Tex{tex_name(x.name()), nullptr, false, false, false, true}; },
        [pow](const Operator& op, std::vector<Tex> kids) -> Tex {
            const std::string& sym = op.symbol();
            switch (op.notation()) {
                case Notation::Atom: {
                    const auto it = atom_tex().find(op.name());
                    // others by symbol, which is how LatexParser finds an atom
                    return Tex{it != atom_tex().end() ? it->second : tex_name(op.symbol()), nullptr, false, false, false};
                }
                case Notation::Infix: {
                    if (sym == "/") return Tex{"\\frac{" + kids[0].text + "}{" + kids[1].text + "}", nullptr, false, false, true};
                    if (sym == "^") {
                        std::string base = kids[0].text;
                        if (base == "e" && !kids[0].op && !kids[0].number) base = "\\mathrm{e}";   // plain e^{x} would read as exp(x)
                        else if (kids[0].op || kids[0].big || kids[0].atomic_fraction) base = paren(base);
                        return Tex{base + "^{" + kids[1].text + "}", &op, false, false, false};
                    }
                    const std::string left = wrap_operand(kids[0], op, false) ? paren(kids[0].text) : kids[0].text;
                    const std::string right = wrap_operand(kids[1], op, true) ? paren(kids[1].text) : kids[1].text;
                    if (sym == "*") {
                        // 2x, 2\sqrt{x}: a numeral juxtaposed with what starts with a letter or a command; but not with a
                        // numeric fraction, since 3\frac{1}{2} reads as the mixed number 3½ (2\frac{x}{3} is fine)
                        const bool numeric_fraction = right.compare(0, 6, "\\frac{") == 0 && right.size() > 6 &&
                                                      std::isdigit(static_cast<unsigned char>(right[6]));
                        const bool juxtapose = kids[0].number && !wrap_operand(kids[0], op, false) &&
                                               (std::isalpha(static_cast<unsigned char>(right[0])) || right[0] == '\\') &&
                                               !numeric_fraction;
                        // ... and anything before the imaginary unit: 2i, \sqrt{3}i, \frac{\sqrt{3}}{2}i
                        // and i before a letter or command: i\sin\left(x\right), i y
                        const bool unit = (!kids[1].op && kids[1].text == "i" && !wrap_operand(kids[0], op, false)) ||
                                          (!kids[0].op && kids[0].text == "i" && !wrap_operand(kids[1], op, true) &&
                                           (std::isalpha(static_cast<unsigned char>(right[0])) || right[0] == '\\'));
                        return Tex{left + (juxtapose || unit ? "" : " \\cdot ") + right, &op, false, false, false};
                    }
                    const auto it = infix_tex().find(sym);
                    return Tex{left + " " + (it != infix_tex().end() ? it->second : sym) + " " + right, &op, false, false, false};
                }
                case Notation::Prefix: {
                    const bool parens = kids[0].big || (kids[0].op && (kids[0].op->notation() == Notation::Prefix ||
                                                                       kids[0].op->precedence() < op.precedence()));
                    const std::string head = op.name() == "not" ? "\\lnot " : sym;
                    return Tex{head + (parens ? paren(kids[0].text) : kids[0].text), &op, false, false, false};
                }
                case Notation::Postfix: {
                    const bool parens = kids[0].op || kids[0].big;
                    return Tex{(parens ? paren(kids[0].text) : kids[0].text) + sym, &op, false, false, false};
                }
                case Notation::FunctionCall: {
                    const std::string& n = op.name();
                    if (n == "sin" || n == "cos" || n == "tan" || n == "sinh" || n == "cosh") return Tex{"\\" + n + paren(kids[0].text), nullptr, false, false, false};
                    if (n == "asin" || n == "acos" || n == "atan")
                        return Tex{"\\arc" + n.substr(1) + paren(kids[0].text), nullptr, false, false, false};
                    if (n == "log") return Tex{"\\ln" + paren(kids[0].text), nullptr, false, false, false};
                    if (n == "diff" && std::all_of(kids.begin(), kids.end(), [](const Tex& k) { return k.name; }))
                        return Tex{derivative_tex(kids), nullptr, false, false, true};
                    if (n == "exp") return Tex{"e^{" + kids[0].text + "}", pow, false, false, false};
                    if (n == "sqrt") return Tex{"\\sqrt{" + kids[0].text + "}", nullptr, false, false, false};
                    if (n == "abs" || n == "cardinality") return Tex{"\\left|" + kids[0].text + "\\right|", nullptr, false, false, false};
                    if (n == "apply" && !kids[0].op && !kids[0].number && kids[0].text.rfind("\\operatorname{lambda}", 0) != 0)
                        return Tex{kids[0].text + paren(kids[1].text), nullptr, false, false, false};   // f(x)
                    return Tex{"\\operatorname{" + sym + "}" + paren(join_tex(kids)), nullptr, false, false, false};
                }
                case Notation::Bracket: {
                    if (sym == "{}") return Tex{"\\{" + join_tex(kids) + "\\}", nullptr, false, false, false};
                    if (sym.size() == 2 && (sym[0] == '[' || sym[0] == '('))
                        return Tex{"\\left" + std::string(1, sym[0]) + join_tex(kids) + "\\right" + sym[1], nullptr, false, false, false};
                    return Tex{sym.substr(0, 1) + join_tex(kids) + sym.substr(1), nullptr, false, false, false};
                }
                default:
                    return Tex{sym, nullptr, false, false, false};
            }
        },
        [](const Bind& b, std::vector<Tex> kids) -> Tex {
            const std::string var = tex_name(b.variable().name());
            const std::string& n = b.op().name();
            if (b.op().notation() == Notation::SetBuilder)
                return Tex{"\\{" + var + " \\in " + kids[0].text + " \\mid " + kids[1].text + "\\}", nullptr, false, false, false};
            if (n == "sum" || n == "prod") {
                // The body is read up to the next + or -, so wrap anything looser than *.
                const int product = Signature::standard().find_infix("*")->precedence();
                const bool wrap = kids[2].op && (kids[2].op->precedence() < product || kids[2].op->notation() == Notation::Prefix);
                return Tex{"\\" + n + "_{" + var + "=" + kids[0].text + "}^{" + kids[1].text + "} " +
                               (wrap ? paren(kids[2].text) : kids[2].text),
                           nullptr, false, true, false};
            }
            if (n == "integral")
                return Tex{"\\int_{" + kids[0].text + "}^{" + kids[1].text + "} " + kids[2].text + " \\, d" + var, nullptr, false, true, false};
            return Tex{"\\operatorname{" + b.op().symbol() + "}" + paren(var + ", " + join_tex(kids)), nullptr, false, false, false};
        });
    return result.text;
}

std::string Expression::toString() const { return print(*this); }

} // namespace core
} // namespace cppmath
