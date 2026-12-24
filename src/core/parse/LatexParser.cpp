/**
 * @file LatexParser.cpp
 * @brief A reader for LaTeX math that builds the same trees as Parser, from the same Signature.
 */
#include "cppmath/core/parse/LatexParser.hpp"
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Bind.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Identifier.hpp"
#include "cppmath/core/Variable.hpp"
#include "cppmath/core/parse/ParseError.hpp"
#include <algorithm>
#include <cstdlib>
#include <map>

namespace cppmath {
namespace core {
namespace parse {

namespace {

// ---- tokens ---------------------------------------------------------------------------------------

enum class Kind {
    Number,    // 2, 0.25
    Name,      // a variable or a word: x, θ, x₁, and the text of \operatorname{...} / \mathrm{...}
    Command,   // \frac, \sin, \sum, ... (without the backslash); also sin, cos, ... written without it
    Symbol,    // + - * / = < > ! ( ) [ ] , | ^ _ and Unicode operators (≤, ∈, ...)
    Open,      // {  (grouping)
    Close,     // }
    SetOpen,   // \{
    SetClose,  // \}
    End
};

struct Tok {
    Kind kind;
    std::string text;
    bool upright = false;   // from \mathrm{...} or \operatorname{...}: `\mathrm{e}` is the constant, not exp's base
    SourceSpan span;
};

// The Greek letters as commands, and the variable names they stand for. \pi is the constant and \lambda spells the
// lambda binder in the plain syntax, so neither is a variable.
const std::map<std::string, std::string>& greek() {
    static const std::map<std::string, std::string> letters = {
        {"alpha", "α"}, {"beta", "β"}, {"gamma", "γ"}, {"delta", "δ"}, {"epsilon", "ε"}, {"varepsilon", "ε"},
        {"zeta", "ζ"}, {"eta", "η"}, {"theta", "θ"}, {"iota", "ι"}, {"kappa", "κ"}, {"mu", "μ"}, {"nu", "ν"},
        {"xi", "ξ"}, {"rho", "ρ"}, {"sigma", "σ"}, {"tau", "τ"}, {"upsilon", "υ"}, {"phi", "φ"}, {"varphi", "φ"},
        {"chi", "χ"}, {"psi", "ψ"}, {"omega", "ω"}, {"Gamma", "Γ"}, {"Delta", "Δ"}, {"Theta", "Θ"},
        {"Lambda", "Λ"}, {"Xi", "Ξ"}, {"Pi", "Π"}, {"Sigma", "Σ"}, {"Upsilon", "Υ"}, {"Phi", "Φ"}, {"Psi", "Ψ"},
        {"Omega", "Ω"}};
    return letters;
}

// Function names, which Symbolab-style input may also write without the backslash.
const std::vector<std::string>& bare_functions() {
    static const std::vector<std::string> names = {"sqrt", "sinh", "cosh", "sin", "cos", "tan", "arcsin", "arccos", "arctan", "exp", "log", "ln", "pi"};
    return names;
}

class Lexer {
public:
    Lexer(const std::string& src, const Signature& sig) : src_(src) {
        for (const auto& s : sig.operator_symbols())
            if (!s.empty() && static_cast<unsigned char>(s[0]) >= 0x80) unicode_.push_back(s);
        std::sort(unicode_.begin(), unicode_.end(), [](const std::string& a, const std::string& b) { return a.size() > b.size(); });
    }

    std::vector<Tok> run() {
        std::vector<Tok> out;
        while (i_ < src_.size()) {
            const char c = src_[i_];
            const std::size_t start = i_;
            if (c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '$' || c == '&' || c == '~') { ++i_; continue; }
            if (c == '%') { while (i_ < src_.size() && src_[i_] != '\n') ++i_; continue; }   // a comment
            if ((c >= '0' && c <= '9') || (c == '.' && i_ + 1 < src_.size() && std::isdigit(static_cast<unsigned char>(src_[i_ + 1])))) {
                while (i_ < src_.size() && std::isdigit(static_cast<unsigned char>(src_[i_]))) ++i_;
                if (i_ < src_.size() && src_[i_] == '.') {
                    ++i_;
                    while (i_ < src_.size() && std::isdigit(static_cast<unsigned char>(src_[i_]))) ++i_;
                }
                out.push_back(make(Kind::Number, src_.substr(start, i_ - start), start));
                continue;
            }
            if (c == '\\') { command(out); continue; }
            if (c == '{') { ++i_; out.push_back(make(Kind::Open, "{", start)); continue; }
            if (c == '}') { ++i_; out.push_back(make(Kind::Close, "}", start)); continue; }
            if (std::string("+-*/=<>!()[],|^_:;'").find(c) != std::string::npos) {
                ++i_;
                out.push_back(make(Kind::Symbol, std::string(1, c), start));
                continue;
            }
            if (identifier_char_length(src_, i_, true) > 0) { name(out); continue; }
            bool matched = false;
            for (const auto& s : unicode_)
                if (src_.compare(i_, s.size(), s) == 0) {
                    i_ += s.size();
                    out.push_back(make(Kind::Symbol, s, start));
                    matched = true;
                    break;
                }
            if (!matched) fail("unexpected character", start, 1);
        }
        out.push_back(make(Kind::End, "", src_.size()));
        return out;
    }

    [[noreturn]] void fail(const std::string& message, std::size_t offset, std::size_t length) const {
        throw ParseError(message, span_at(src_, offset, length));
    }

    static SourceSpan span_at(const std::string& src, std::size_t offset, std::size_t length) {
        SourceSpan s;
        s.offset = offset;
        s.length = length;
        for (std::size_t k = 0; k < offset && k < src.size(); ++k) {
            if (src[k] == '\n') { ++s.line; s.column = 1; }
            else ++s.column;
        }
        return s;
    }

private:
    Tok make(Kind kind, std::string text, std::size_t start) const {
        return Tok{kind, std::move(text), false, span_at(src_, start, i_ > start ? i_ - start : 0)};
    }

    // A letter (with any subscript digits written in Unicode, x₁), or a function name spelled out (sin x).
    void name(std::vector<Tok>& out) {
        const std::size_t start = i_;
        if (src_[i_] >= 'a' && src_[i_] <= 'z')
            for (const auto& f : bare_functions())
                if (src_.compare(i_, f.size(), f) == 0) {
                    i_ += f.size();
                    out.push_back(make(Kind::Command, f, start));
                    return;
                }
        i_ += identifier_char_length(src_, i_, true);
        while (i_ < src_.size() && src_.compare(i_, 2, "\xE2\x82") == 0 && identifier_char_length(src_, i_, false) == 3)
            i_ += 3;   // subscript digits belong to the letter
        while (i_ < src_.size() && src_[i_] == '\'') ++i_;   // and so do primes: y', y''
        out.push_back(make(Kind::Name, src_.substr(start, i_ - start), start));
    }

    // Everything that starts with a backslash.
    void command(std::vector<Tok>& out) {
        const std::size_t start = i_++;
        if (i_ >= src_.size()) fail("a lone backslash", start, 1);
        const char c = src_[i_];
        if (!std::isalpha(static_cast<unsigned char>(c))) {   // a one-character command: \{ \} \, \; \! \  \\ \|
            ++i_;
            if (c == '{') out.push_back(make(Kind::SetOpen, "\\{", start));
            else if (c == '}') out.push_back(make(Kind::SetClose, "\\}", start));
            else if (c == '|') out.push_back(make(Kind::Symbol, "|", start));
            else if (c == '\\') fail("a line break; separate equations before parsing them", start, 2);
            // spacing, and the display delimiters \[ \] \( \), which are ignored like $
            else if (std::string(",;:! []()").find(c) == std::string::npos) fail(std::string("unknown command \\") + c, start, 2);
            return;   // spacing
        }
        while (i_ < src_.size() && std::isalpha(static_cast<unsigned char>(src_[i_]))) ++i_;
        const std::string word = src_.substr(start + 1, i_ - start - 1);
        if (word == "left" || word == "right" || word == "bigl" || word == "bigr" || word == "Bigl" || word == "Bigr") {
            skip_space();   // the delimiter that follows is the token
            if (i_ < src_.size() && src_[i_] == '.') { ++i_; return; }   // \left. is an invisible delimiter
            return;
        }
        if (word == "quad" || word == "qquad" || word == "displaystyle" || word == "limits") return;
        if (word == "operatorname" || word == "mathrm" || word == "text" || word == "mathit") {
            Tok t = make(Kind::Name, braced_text(start), start);
            t.upright = word != "mathit";
            out.push_back(std::move(t));
            return;
        }
        if (word == "mathbb") {
            const std::string letter = braced_text(start);
            if (letter != "R") fail("only \\mathbb{R} is known", start, i_ - start);
            out.push_back(make(Kind::Symbol, "ℝ", start));   // ℝ, the real line
            return;
        }
        if (word == "lvert" || word == "rvert" || word == "vert") { out.push_back(make(Kind::Symbol, "|", start)); return; }
        const auto g = greek().find(word);
        if (g != greek().end()) { out.push_back(make(Kind::Name, g->second, start)); return; }
        out.push_back(make(Kind::Command, word, start));
    }

    // The text of {…} after a command, with \_ as _.
    std::string braced_text(std::size_t command_start) {
        skip_space();
        if (i_ >= src_.size() || src_[i_] != '{') fail("expected '{'", command_start, i_ - command_start);
        std::string text;
        for (++i_; i_ < src_.size() && src_[i_] != '}'; ++i_) {
            if (src_[i_] == '\\' && i_ + 1 < src_.size() && src_[i_ + 1] == '_') ++i_;
            text += src_[i_];
        }
        if (i_ >= src_.size()) fail("unclosed '{'", command_start, i_ - command_start);
        ++i_;
        return text;
    }

    void skip_space() {
        while (i_ < src_.size() && (src_[i_] == ' ' || src_[i_] == '\t' || src_[i_] == '\n')) ++i_;
    }

    const std::string& src_;
    std::size_t i_ = 0;
    std::vector<std::string> unicode_;
};

// ---- the parser -------------------------------------------------------------------------------------

// Commands that are infix operators, as the Signature spells them.
const std::map<std::string, std::string>& infix_commands() {
    static const std::map<std::string, std::string> m = {
        {"cdot", "*"}, {"times", "*"}, {"div", "/"}, {"le", "<="}, {"leq", "<="}, {"ge", ">="}, {"geq", ">="},
        {"ne", "!="}, {"neq", "!="}, {"in", "in"}, {"cup", "U"}, {"cap", "∩"}, {"setminus", "\\"},
        {"subseteq", "subset"}, {"land", "and"}, {"wedge", "and"}, {"lor", "or"}, {"vee", "or"}};
    return m;
}

const std::map<std::string, std::string>& function_commands() {   // as the Signature names them
    static const std::map<std::string, std::string> m = {
        {"sin", "sin"}, {"cos", "cos"}, {"tan", "tan"}, {"sinh", "sinh"}, {"cosh", "cosh"}, {"arcsin", "asin"}, {"arccos", "acos"}, {"arctan", "atan"}, {"exp", "exp"}, {"ln", "log"}, {"log", "log"},
        // not in the Signature: parse_function writes them with sin, cos, sinh and cosh
        {"sec", "sec"}, {"csc", "csc"}, {"cot", "cot"}, {"tanh", "tanh"}};
    return m;
}

class Impl {
public:
    Impl(const Signature& sig, const std::string& src, const SortDeclarations& declared)
        : sig_(sig), toks_(Lexer(src, sig).run()), declared_(declared) {}

    ExprPtr parse_all() {
        ExprPtr e = parse_expr(0);
        if (peek().kind != Kind::End) fail("unexpected '" + peek().text + "'", peek());
        return e;
    }

private:
    // -- cursor
    const Tok& peek(std::size_t ahead = 0) const { return toks_[std::min(pos_ + ahead, toks_.size() - 1)]; }
    Tok next() {
        Tok t = peek();
        if (t.kind != Kind::End) ++pos_;
        return t;
    }
    bool at(Kind kind, const char* text = nullptr) const { return peek().kind == kind && (!text || peek().text == text); }
    [[noreturn]] static void fail(const std::string& message, const Tok& at) { throw ParseError(message, at.span); }
    void expect(Kind kind, const char* text, const std::string& what) {
        if (!at(kind, text)) fail("expected " + what, peek());
        next();
    }

    // -- building nodes, as Parser does
    static std::vector<Sort> sorts_of(const std::vector<ExprPtr>& args) {
        std::vector<Sort> sorts;
        for (const auto& a : args) sorts.push_back(a->sort());
        return sorts;
    }
    ExprPtr apply(Notation notation, const std::string& symbol, std::vector<ExprPtr> args, const Tok& where,
                  const Signature::OverloadFilter& filter = Signature::OverloadFilter()) const {
        try {
            return std::make_unique<Apply>(sig_.resolve(notation, symbol, sorts_of(args), filter), std::move(args));
        } catch (const std::invalid_argument& e) {
            fail(e.what(), where);
        }
    }
    ExprPtr apply(Notation notation, const std::string& symbol, ExprPtr a, const Tok& where) const {
        std::vector<ExprPtr> args;
        args.push_back(std::move(a));
        return apply(notation, symbol, std::move(args), where);
    }
    ExprPtr apply(Notation notation, const std::string& symbol, ExprPtr a, ExprPtr b, const Tok& where) const {
        std::vector<ExprPtr> args;
        args.push_back(std::move(a));
        args.push_back(std::move(b));
        return apply(notation, symbol, std::move(args), where);
    }
    ExprPtr atom(const std::string& symbol, const Tok& where) const {
        return apply(Notation::Atom, symbol, std::vector<ExprPtr>(), where);
    }
    ExprPtr bind(Notation notation, const std::string& symbol, const std::string& var, std::vector<ExprPtr> operands,
                 const Tok& where) const {
        try {
            return std::make_unique<Bind>(sig_.resolve(notation, symbol, sorts_of(operands)), var, std::move(operands));
        } catch (const std::invalid_argument& e) {
            fail(e.what(), where);
        }
    }
    bool in_scope(const std::string& name) const { return std::find(scope_.begin(), scope_.end(), name) != scope_.end(); }
    Sort variable_sort(const std::string& name) const {
        for (auto it = scope_.rbegin(); it != scope_.rend(); ++it)
            if (*it == name) return Sort::Real();
        const auto d = declared_.find(name);
        return d == declared_.end() ? Sort::Real() : d->second;
    }
    ExprPtr variable(const std::string& name, const Tok& where) const {
        if (!is_identifier(name)) fail("'" + name + "' is not a valid name", where);
        if (sig_.is_reserved_word(name) && !in_scope(name)) fail("'" + name + "' is a reserved word, not a variable", where);
        return std::make_unique<Variable>(name, variable_sort(name));
    }

    // -- expressions

    // The infix operator a token spells, as the Signature writes it, or "".
    std::string infix_symbol(const Tok& t) const {
        if (t.kind == Kind::Symbol && sig_.find_infix(t.text)) return t.text;
        if (t.kind == Kind::Command) {
            const auto it = infix_commands().find(t.text);
            if (it != infix_commands().end()) return it->second;
        }
        return "";
    }

    // Whether the next token begins an operand, so that juxtaposition means a product.
    bool starts_operand() const {
        const Tok& t = peek();
        switch (t.kind) {
            case Kind::Number: case Kind::Open: return true;
            case Kind::Name:
                // In an integral, "d x" closes the body: it is the differential, not d times x.
                return !(integral_depth_ > 0 && (t.text == "d") && peek(1).kind == Kind::Name);
            case Kind::Command:
                return t.text == "frac" || t.text == "dfrac" || t.text == "tfrac" || t.text == "sqrt" || t.text == "pi" ||
                       t.text == "infty" || t.text == "emptyset" || t.text == "varnothing" || t.text == "top" ||
                       t.text == "bot" || t.text == "sum" || t.text == "prod" || t.text == "int" ||
                       function_commands().count(t.text);
            case Kind::Symbol:
                return t.text == "(" || (t.text == "|" && abs_depth_ == 0) || (sig_.find_atom(t.text) != nullptr);
            default: return false;
        }
    }

    // Precedence climbing, as in Parser, with ^ read as a script and juxtaposition as a product.
    ExprPtr parse_expr(int min_prec) {
        ExprPtr lhs = parse_unary();
        bool just_raised = false;   // x^{2}^{3} is an error in LaTeX ("double superscript")
        for (;;) {
            const Tok t = peek();
            if (t.kind == Kind::Symbol && t.text == "^") {
                const Operator* pow = sig_.find_infix("^");
                if (!pow || pow->precedence() < min_prec) break;
                if (just_raised) fail("a double superscript: use braces, x^{2^{3}}", t);
                next();
                ExprPtr exponent = parse_script();
                if (lhs.get() == bare_e_) lhs = apply(Notation::FunctionCall, "exp", std::move(exponent), t);   // e^{x}
                else lhs = apply(Notation::Infix, "^", std::move(lhs), std::move(exponent), t);
                just_raised = true;
                continue;
            }
            just_raised = false;
            if (t.kind == Kind::Symbol && t.text == "_") fail("a subscript only follows a name, \\sum, \\prod, \\int or \\log", t);
            if (t.kind == Kind::Symbol) {
                const Operator* postfix = sig_.find_postfix(t.text);
                if (postfix && postfix->precedence() >= min_prec) {
                    next();
                    lhs = apply(Notation::Postfix, t.text, std::move(lhs), t);
                    continue;
                }
            }
            std::string symbol = infix_symbol(t);
            const bool implicit = symbol.empty() && starts_operand();
            if (implicit) symbol = "*";
            const Operator* op = symbol.empty() ? nullptr : sig_.find_infix(symbol);
            if (!op || op->precedence() < min_prec) break;
            if (!implicit) next();
            const int rhs_min = op->assoc() == Assoc::Right ? op->precedence() : op->precedence() + 1;
            ExprPtr rhs = parse_expr(rhs_min);
            lhs = apply(Notation::Infix, symbol, std::move(lhs), std::move(rhs), t);
        }
        return lhs;
    }

    ExprPtr parse_unary() {
        const Tok t = peek();
        if (t.kind == Kind::Symbol && t.text == "-") {
            next();
            const Operator* neg = sig_.find_prefix("-");
            return apply(Notation::Prefix, "-", parse_expr(neg->precedence()), t);
        }
        if (t.kind == Kind::Symbol && t.text == "+") { next(); return parse_unary(); }
        if ((t.kind == Kind::Command && (t.text == "lnot" || t.text == "neg")) || (t.kind == Kind::Symbol && sig_.find_prefix(t.text))) {
            next();
            const Operator* op = t.kind == Kind::Command ? sig_.find_prefix("not") : sig_.find_prefix(t.text);
            return apply(Notation::Prefix, op->symbol(), parse_expr(op->precedence()), t);
        }
        return parse_primary();
    }

    // A group {…}, or a single token: \frac12 is 1/2 and x^23 is x^2 · 3, as in LaTeX.
    ExprPtr parse_script() {
        if (at(Kind::Open)) {
            next();
            ExprPtr e = parse_expr(0);
            expect(Kind::Close, nullptr, "'}'");
            return e;
        }
        Tok& t = toks_[pos_];
        if (t.kind == Kind::Number && t.text.size() > 1) {   // one digit only
            ExprPtr digit = std::make_unique<Constant>(t.text[0] - '0');
            t.text.erase(0, 1);
            t.span.offset += 1;
            t.span.column += 1;
            return digit;
        }
        if (t.kind == Kind::Number || t.kind == Kind::Name || t.kind == Kind::Command || (t.kind == Kind::Symbol && sig_.find_atom(t.text)))
            return parse_primary();
        fail("expected a script: {…} or a single character", t);
    }

    ExprPtr parse_primary() {
        const Tok t = next();
        switch (t.kind) {
            case Kind::Number: return std::make_unique<Constant>(std::strtod(t.text.c_str(), nullptr));
            case Kind::Name: return parse_name(t);
            case Kind::Command: return parse_command(t);
            case Kind::Open: {
                ExprPtr e = parse_expr(0);
                expect(Kind::Close, nullptr, "'}'");
                return e;
            }
            case Kind::SetOpen: return parse_set(t);
            case Kind::Symbol:
                if (t.text == "(") {
                    ExprPtr first = parse_expr(0);
                    if (at(Kind::Symbol, ",")) return parse_interval(t, '(', std::move(first));
                    expect(Kind::Symbol, ")", "')'");
                    return first;
                }
                if (t.text == "[") {
                    ExprPtr first = parse_expr(0);
                    if (!at(Kind::Symbol, ",")) fail("expected ',': an interval needs two endpoints", peek());
                    return parse_interval(t, '[', std::move(first));
                }
                if (t.text == "|") {   // |x| is abs; |A| for a set is its cardinality
                    ++abs_depth_;
                    ExprPtr inner = parse_expr(0);
                    --abs_depth_;
                    expect(Kind::Symbol, "|", "a closing '|'");
                    const bool set = inner->sort() == Sort::Set();
                    return apply(Notation::FunctionCall, set ? "cardinality" : "abs", std::move(inner), t);
                }
                if (sig_.find_atom(t.text)) return atom(t.text, t);   // ∅, ℝ, π written in Unicode
                fail("'" + t.text + "' cannot start an expression", t);
            case Kind::End: fail("unexpected end of input", t);
            default: fail("unexpected '" + t.text + "'", t);
        }
    }

    // A letter or word: a variable, a constant, or (for \operatorname{…}) any operator by name.
    ExprPtr parse_name(const Tok& t) {
        std::string name = t.text;
        const bool single = identifier_char_length(name, 0, true) == name.size() ||
                            (name.size() > 1 && identifier_char_length(name, 0, true) > 0 &&
                             std::all_of(name.begin() + static_cast<long>(identifier_char_length(name, 0, true)), name.end(),
                                         [](char c) { return static_cast<unsigned char>(c) >= 0x80; }));   // x₁
        if (single && !t.upright && name != "e" && sig_.find_atom(name) && !in_scope(name)) return atom(name, t);   // π, i
        if (single && !t.upright && name == "e" && !at(Kind::Symbol, "_")) {
            ExprPtr e = atom("e", t);
            bare_e_ = e.get();   // so that e^{x} becomes exp(x)
            return e;
        }
        if (!t.upright && at(Kind::Symbol, "_")) {   // a subscript: x_1 is x₁, v_{max} is v_max
            next();
            std::string sub;
            if (at(Kind::Open)) {
                next();
                while (at(Kind::Name) || at(Kind::Number)) sub += next().text;
                expect(Kind::Close, nullptr, "'}' after the subscript");
            } else if (at(Kind::Name) || at(Kind::Number)) {
                Tok& s = toks_[pos_];
                sub = s.kind == Kind::Number ? s.text.substr(0, 1) : s.text;   // x_12 is x₁ · 2, as in LaTeX
                if (s.kind == Kind::Number && s.text.size() > 1) { s.text.erase(0, 1); s.span.offset += 1; s.span.column += 1; }
                else next();
            }
            if (sub.empty()) fail("expected a subscript", peek());
            if (std::all_of(sub.begin(), sub.end(), [](char c) { return c >= '0' && c <= '9'; })) {
                for (char c : sub) name += std::string("\xE2\x82") + static_cast<char>('\x80' + (c - '0'));   // ₀ … ₉
            } else {
                name += "_" + sub;
            }
            return finish_variable(name, t);
        }
        if (t.upright && !single) {
            if (sig_.find_atom(name)) return atom(name, t);
            if (const Operator* binder = sig_.find_binder(name)) return parse_binder_call(*binder, t);
            if (sig_.find_function(name)) return parse_call(name, t);
        }
        if (t.upright && (name == "e" || name == "i") && !in_scope(name)) return atom(name, t);   // \mathrm{e}, \mathrm{i}
        return finish_variable(name, t);
    }

    // A variable, or f(x) for a variable that holds a function.
    ExprPtr finish_variable(const std::string& name, const Tok& t) {
        if (variable_sort(name) == Sort::Function() && at(Kind::Symbol, "(") && sig_.find_function("apply")) {
            next();
            std::vector<ExprPtr> args;
            args.push_back(std::make_unique<Variable>(name, Sort::Function()));
            args.push_back(parse_expr(0));
            expect(Kind::Symbol, ")", "')'");
            return apply(Notation::FunctionCall, "apply", std::move(args), t);
        }
        return variable(name, t);
    }

    // name( a, b, … )
    ExprPtr parse_call(const std::string& name, const Tok& t) {
        expect(Kind::Symbol, "(", "'(' after the function's name");
        std::vector<ExprPtr> args;
        if (!at(Kind::Symbol, ")"))
            for (;;) {
                args.push_back(parse_expr(0));
                if (!at(Kind::Symbol, ",")) break;
                next();
            }
        expect(Kind::Symbol, ")", "')'");
        return apply(Notation::FunctionCall, name, std::move(args), t);
    }

    // binder( var, operands… ), the plain syntax, reached through \operatorname{forall} and the like.
    ExprPtr parse_binder_call(const Operator& binder, const Tok& t) {
        expect(Kind::Symbol, "(", "'('");
        const Tok var = next();
        if (var.kind != Kind::Name) fail("expected the name of the bound variable", var);
        expect(Kind::Symbol, ",", "',' after the bound variable");
        std::vector<ExprPtr> operands;
        for (;;) {
            const bool body = operands.size() + 1 == binder.arity().count;
            if (body) scope_.push_back(var.text);
            operands.push_back(parse_expr(0));
            if (body) scope_.pop_back();
            if (!at(Kind::Symbol, ",")) break;
            next();
        }
        expect(Kind::Symbol, ")", "')'");
        return bind(Notation::Binder, binder.symbol(), var.text, std::move(operands), t);
    }

    // \frac{dy}{dx}, \frac{d^{2}y}{dx^{2}}, \frac{\partial u}{\partial t}, \frac{\partial^{2} u}{\partial x \partial t}: the
    // derivative diff(y, x, ...). Nothing is consumed unless the whole pattern is there, so \frac{d}{2} is d/2.
    ExprPtr try_derivative(const Tok& frac) {
        const std::size_t saved = pos_;
        auto give_up = [&]() -> ExprPtr { pos_ = saved; return nullptr; };
        auto is_d = [&](const Tok& k) { return (k.kind == Kind::Name && k.text == "d") || (k.kind == Kind::Command && k.text == "partial"); };
        // An optional power: ^{2} or ^2.
        auto power = [&](long& n) {
            n = 1;
            if (!at(Kind::Symbol, "^")) return true;
            next();
            const bool braced = at(Kind::Open);
            if (braced) next();
            if (!at(Kind::Number)) return false;
            n = std::strtol(next().text.c_str(), nullptr, 10);
            if (braced) {
                if (!at(Kind::Close)) return false;
                next();
            }
            return n >= 1;
        };
        if (!at(Kind::Open)) return give_up();
        next();
        if (!is_d(peek())) return give_up();
        next();
        long order = 1;
        if (!power(order) || !at(Kind::Name)) return give_up();
        const Tok y = next();
        if (!at(Kind::Close)) return give_up();
        next();
        if (!at(Kind::Open)) return give_up();
        next();
        std::vector<std::string> vars;
        while (is_d(peek())) {
            next();
            if (!at(Kind::Name)) return give_up();
            const std::string v = next().text;
            long k = 1;
            if (!power(k)) return give_up();
            for (long i = 0; i < k; ++i) vars.push_back(v);
        }
        if (vars.empty() || !at(Kind::Close)) return give_up();
        next();
        if (static_cast<long>(vars.size()) != order)
            fail("the derivative's order (" + std::to_string(order) + ") doesn't match its variables (" +
                     std::to_string(vars.size()) + ")", frac);
        std::vector<ExprPtr> args;
        args.push_back(std::make_unique<Variable>(y.text));
        for (const auto& v : vars) args.push_back(std::make_unique<Variable>(v));
        return std::make_unique<Apply>(sig_.get("diff"), std::move(args));
    }

    ExprPtr parse_command(const Tok& t) {
        const std::string& c = t.text;
        if (c == "frac" || c == "dfrac" || c == "tfrac") {
            if (ExprPtr d = try_derivative(t)) return d;
            ExprPtr num = parse_script();
            ExprPtr den = parse_script();
            return apply(Notation::Infix, "/", std::move(num), std::move(den), t);
        }
        if (c == "sqrt") {
            ExprPtr index;
            if (at(Kind::Symbol, "[")) {
                next();
                index = parse_expr(0);
                expect(Kind::Symbol, "]", "']' after the root's index");
            }
            ExprPtr radicand = parse_script();
            if (!index) return apply(Notation::FunctionCall, "sqrt", std::move(radicand), t);
            ExprPtr power = apply(Notation::Infix, "/", std::make_unique<Constant>(1), std::move(index), t);   // x^(1/n)
            return apply(Notation::Infix, "^", std::move(radicand), std::move(power), t);
        }
        if (function_commands().count(c)) return parse_function(t);
        if (c == "pi") return atom("pi", t);
        if (c == "infty") return atom("inf", t);
        if (c == "emptyset" || c == "varnothing") return atom("∅", t);
        if (c == "top") return atom("true", t);
        if (c == "bot") return atom("false", t);
        if (c == "sum" || c == "prod") return parse_big_operator(t);
        if (c == "int") return parse_integral(t);
        if (c == "lambda") fail("\\lambda spells the lambda binder in the plain syntax, so it can't be a variable", t);
        fail("unknown command \\" + c, t);
    }

    // \sin x, \sin(x), \sin^2 x, \log_{b} x
    ExprPtr parse_function(const Tok& t) {
        std::string name = function_commands().at(t.text);
        ExprPtr power, base;
        if (t.text == "log" && at(Kind::Symbol, "_")) { next(); base = parse_script(); }
        if (at(Kind::Symbol, "^")) {
            const Tok caret = next();
            power = parse_script();
            if (auto* k = dynamic_cast<const Apply*>(power.get()))
                if (k->op().name() == "neg") {
                    // \sin^{-1} x is the inverse function (arcsin), as in most textbooks; other negative powers
                    // would be ambiguous, so they are refused.
                    const auto* one = dynamic_cast<const Constant*>(k->args()[0].get());
                    if (!one || one->value() != 1 || (name != "sin" && name != "cos" && name != "tan"))
                        fail("a negative power of a function is ambiguous; write (\\sin x)^{-2} or \\frac{1}{\\sin^{2} x}", caret);
                    name = "a" + name;
                    power.reset();
                }
        }
        ExprPtr arg;
        if (at(Kind::Symbol, "(")) {
            next();
            arg = parse_expr(0);
            expect(Kind::Symbol, ")", "')'");
        } else if (at(Kind::Open)) {
            arg = parse_script();
        } else {
            // Without parentheses the argument is the product of what follows, up to an operator or another
            // function: \sin 2x is sin(2x), and \sin x \cos x is sin(x) cos(x).
            if (!starts_operand()) fail("expected the function's argument", peek());
            arg = parse_factor();
            while (starts_operand() && !(peek().kind == Kind::Command && (function_commands().count(peek().text) ||
                                                                          peek().text == "sum" || peek().text == "prod" ||
                                                                          peek().text == "int")))
                arg = apply(Notation::Infix, "*", std::move(arg), parse_factor(), t);
        }
        auto call = [&](const char* f, const ExprPtr& x) { return apply(Notation::FunctionCall, f, x->clone(), t); };
        ExprPtr result;
        if (name == "sec" || name == "csc")   // 1 / cos, 1 / sin
            result = apply(Notation::Infix, "/", std::make_unique<Constant>(1), call(name == "sec" ? "cos" : "sin", arg), t);
        else if (name == "cot") result = apply(Notation::Infix, "/", call("cos", arg), call("sin", arg), t);
        else if (name == "tanh") result = apply(Notation::Infix, "/", call("sinh", arg), call("cosh", arg), t);
        else result = apply(Notation::FunctionCall, name, std::move(arg), t);
        if (base) result = apply(Notation::Infix, "/", std::move(result), apply(Notation::FunctionCall, "log", std::move(base), t), t);
        if (power) result = apply(Notation::Infix, "^", std::move(result), std::move(power), t);
        return result;
    }

    // One factor with its scripts and factorials: x, x^{2}, n!, 2.
    ExprPtr parse_factor() {
        ExprPtr f = parse_primary();
        for (;;) {
            if (at(Kind::Symbol, "^")) {
                const Tok caret = next();
                ExprPtr exponent = parse_script();
                f = f.get() == bare_e_ ? apply(Notation::FunctionCall, "exp", std::move(exponent), caret)
                                       : apply(Notation::Infix, "^", std::move(f), std::move(exponent), caret);
            } else if (at(Kind::Symbol, "!") && sig_.find_postfix("!")) {
                const Tok bang = next();
                f = apply(Notation::Postfix, "!", std::move(f), bang);
            } else {
                return f;
            }
        }
    }

    // \sum_{i=1}^{n} body: the body runs to the next + or - (the precedence of *).
    ExprPtr parse_big_operator(const Tok& t) {
        expect(Kind::Symbol, "_", "'_{i=1}' after \\" + t.text);
        expect(Kind::Open, nullptr, "'{' and the index, as in _{i=1}");
        const Tok var = next();
        if (var.kind != Kind::Name) fail("expected the index variable", var);
        expect(Kind::Symbol, "=", "'=' and the lower bound");
        ExprPtr lo = parse_expr(0);
        expect(Kind::Close, nullptr, "'}'");
        expect(Kind::Symbol, "^", "'^' and the upper bound");
        ExprPtr hi = parse_script();
        scope_.push_back(var.text);
        ExprPtr body = parse_expr(sig_.find_infix("*")->precedence());
        scope_.pop_back();
        std::vector<ExprPtr> operands;
        operands.push_back(std::move(lo));
        operands.push_back(std::move(hi));
        operands.push_back(std::move(body));
        return bind(Notation::Binder, t.text, var.text, std::move(operands), t);
    }

    // \int_{a}^{b} body \, dx
    ExprPtr parse_integral(const Tok& t) {
        if (!at(Kind::Symbol, "_")) fail("only definite integrals, \\int_{a}^{b} … dx, are supported", t);
        next();
        ExprPtr lo = parse_script();
        expect(Kind::Symbol, "^", "'^' and the upper limit");
        ExprPtr hi = parse_script();
        ++integral_depth_;
        ExprPtr body = parse_expr(0);
        --integral_depth_;
        const Tok d = next();
        if (d.kind != Kind::Name || d.text != "d") fail("expected the differential, as in dx", d);
        const Tok var = next();
        if (var.kind != Kind::Name) fail("expected the variable of integration after d", var);
        std::vector<ExprPtr> operands;
        operands.push_back(std::move(lo));
        operands.push_back(std::move(hi));
        operands.push_back(std::move(body));
        return bind(Notation::Binder, "integral", var.text, std::move(operands), t);
    }

    // (a, b] and [a, b): the closing delimiter decides.
    ExprPtr parse_interval(const Tok& open, char open_char, ExprPtr first) {
        next();   // ','
        ExprPtr second = parse_expr(0);
        const Tok close = next();
        if (close.kind != Kind::Symbol || (close.text != ")" && close.text != "]"))
            fail("expected ')' or ']' to close the interval", close);
        std::vector<ExprPtr> ends;
        ends.push_back(std::move(first));
        ends.push_back(std::move(second));
        return apply(Notation::Bracket, std::string{open_char, close.text[0]}, std::move(ends), open,
                     [](const Operator& op) { return !op.arity().variadic; });
    }

    // \{1, 2\} or \{x \in A \mid P\}
    ExprPtr parse_set(const Tok& open) {
        if (at(Kind::Name) && ((peek(1).kind == Kind::Command && peek(1).text == "in") || (peek(1).kind == Kind::Symbol && sig_.find_infix(peek(1).text) && sig_.find_infix(peek(1).text)->name() == "in"))) {
            const Tok var = next();
            next();   // \in
            std::vector<ExprPtr> operands;
            operands.push_back(parse_expr(0));
            if (!(at(Kind::Command, "mid") || at(Kind::Symbol, "|") || at(Kind::Symbol, ":")))
                fail("expected \\mid and a condition", peek());
            next();
            scope_.push_back(var.text);
            operands.push_back(parse_expr(0));
            scope_.pop_back();
            expect(Kind::SetClose, nullptr, "'\\}'");
            return bind(Notation::SetBuilder, "{|}", var.text, std::move(operands), open);
        }
        std::vector<ExprPtr> elements;
        if (!at(Kind::SetClose))
            for (;;) {
                elements.push_back(parse_expr(0));
                if (!at(Kind::Symbol, ",")) break;
                next();
            }
        expect(Kind::SetClose, nullptr, "'\\}'");
        return apply(Notation::Bracket, "{}", std::move(elements), open);
    }

    const Signature& sig_;
    std::vector<Tok> toks_;
    const SortDeclarations& declared_;
    std::vector<std::string> scope_;   // bound variables, innermost last (all Real)
    std::size_t pos_ = 0;
    int abs_depth_ = 0;                // inside |…|, a '|' closes rather than opens
    int integral_depth_ = 0;           // inside \int, "d x" ends the body
    const Expression* bare_e_ = nullptr;
};

} // namespace

LatexParser::LatexParser(const Signature& signature) : sig_(signature) {}

ExprPtr LatexParser::parse(const std::string& source) const { return parse(source, SortDeclarations()); }

ExprPtr LatexParser::parse(const std::string& source, const SortDeclarations& declared) const {
    return Impl(sig_, source, declared).parse_all();
}

bool looks_like_latex(const std::string& text) {
    for (std::size_t i = 0; i + 1 < text.size(); ++i) {
        if (text[i] == '\\' && text[i + 1] != ' ' && text[i + 1] != '\t') return true;
        if ((text[i] == '^' || text[i] == '_') && text[i + 1] == '{') return true;
    }
    return false;
}

} // namespace parse
} // namespace core
} // namespace cppmath
