#include "cppmath/core/parse/Parser.hpp"
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Bind.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Variable.hpp"
#include "cppmath/core/parse/Lexer.hpp"
#include "cppmath/core/parse/ParseError.hpp"
#include <algorithm>

namespace cppmath {
namespace core {
namespace parse {

namespace {

/** One parse of one string: holds the token stream and a cursor. */
class Impl {
public:
    Impl(const Signature& sig, std::vector<Token> tokens, const SortDeclarations& declared)
        : sig_(sig), toks_(std::move(tokens)), declared_(declared) {}

    ExprPtr parse_all() {
        ExprPtr e = parse_expr(0);
        if (peek().kind != TokenKind::End) fail("unexpected '" + peek().text + "'", peek().span);
        return e;
    }

private:
    const Token& peek() const { return toks_[pos_]; }
    Token next() {
        Token t = toks_[pos_];
        if (t.kind != TokenKind::End) ++pos_;  // never run past End
        return t;
    }
    [[noreturn]] static void fail(const std::string& msg, const SourceSpan& span) { throw ParseError(msg, span); }

    void expect(TokenKind kind, const char* what) {
        if (peek().kind != kind) fail(std::string("expected ") + what, peek().span);
        next();
    }

    static std::vector<Sort> sorts_of(const std::vector<ExprPtr>& args) {
        std::vector<Sort> sorts;
        for (const auto& a : args) sorts.push_back(a->sort());
        return sorts;
    }

    /** Choose the overload that fits the arguments and build the node. Sort and arity complaints become positioned ParseErrors. */
    ExprPtr make_apply(Notation notation, const std::string& symbol, std::vector<ExprPtr> args, const SourceSpan& span,
                       const Signature::OverloadFilter& filter = Signature::OverloadFilter()) const {
        try {
            const Operator& op = sig_.resolve(notation, symbol, sorts_of(args), filter);
            return std::make_unique<Apply>(op, std::move(args));
        } catch (const std::invalid_argument& e) {
            fail(e.what(), span);
        }
    }

    ExprPtr make_bind(Notation notation, const std::string& symbol, const std::string& var, std::vector<ExprPtr> operands,
                      const SourceSpan& span) const {
        try {
            const Operator& op = sig_.resolve(notation, symbol, sorts_of(operands));
            return std::make_unique<Bind>(op, var, std::move(operands));
        } catch (const std::invalid_argument& e) {
            fail(e.what(), span);
        }
    }

    /** The sort of a variable: the innermost binder's, else the declared one, else Real. */
    Sort variable_sort(const std::string& name) const {
        for (auto it = scope_.rbegin(); it != scope_.rend(); ++it)
            if (it->first == name) return it->second;
        auto declared = declared_.find(name);
        return declared == declared_.end() ? Sort::Real() : declared->second;
    }

    /** Whether `name` is bound by an enclosing binder. */
    bool in_scope(const std::string& name) const {
        for (const auto& entry : scope_)
            if (entry.first == name) return true;
        return false;
    }

    /** Parse an expression in which `var` is bound. */
    ExprPtr parse_in_scope(const std::string& var, const Sort& sort) {
        scope_.emplace_back(var, sort);
        ExprPtr body = parse_expr(0);
        scope_.pop_back();
        return body;
    }

    /** The infix operator spelled by the next token, if any: a symbol (`+`, `∩`) or a word (`U`, `and`, `in`). */
    const Operator* peek_infix() const {
        const Token& t = peek();
        if (t.kind == TokenKind::Operator || t.kind == TokenKind::Identifier) return sig_.find_infix(t.text);
        return nullptr;
    }

    /**
     * Whether a multiplication sign was left out here: the previous token is a number or a closing
     * parenthesis and a name or '(' follows it with no space, as in 2x, 2(x + 1) or (a)(b).
     */
    bool at_implicit_product() const {
        if (pos_ == 0) return false;
        const Token& before = toks_[pos_ - 1];
        const Token& after = peek();
        return (before.kind == TokenKind::Number || before.kind == TokenKind::RParen) &&
               (after.kind == TokenKind::Identifier || after.kind == TokenKind::LParen) &&
               before.span.offset + before.span.length == after.span.offset;
    }

    /**
     * Precedence climbing: parse a prefix expression, then keep absorbing postfix and infix
     * operators whose precedence is at least `min_prec`. For a left-associative
     * operator the right operand must bind strictly tighter (prec + 1), so
     * "a - b - c" groups as "(a - b) - c"; right-associative ones (^) reuse
     * their own precedence, so "a ^ b ^ c" groups as "a ^ (b ^ c)".
     */
    ExprPtr parse_expr(int min_prec) {
        ExprPtr lhs = parse_prefix();
        for (;;) {
            const Token token = peek();
            std::string symbol = token.text;
            const Operator* op = peek_infix();
            if (!op && (token.kind == TokenKind::Operator || token.kind == TokenKind::Identifier)) {
                const Operator* postfix = sig_.find_postfix(symbol);
                if (postfix && postfix->precedence() >= min_prec) {
                    next();
                    std::vector<ExprPtr> args;
                    args.push_back(std::move(lhs));
                    lhs = make_apply(Notation::Postfix, symbol, std::move(args), token.span);
                    continue;
                }
            }
            bool implicit = false;
            if (!op && at_implicit_product()) {   // binds exactly like an explicit *, so 1/2x is (1/2)*x
                symbol = "*";
                op = sig_.find_infix(symbol);
                implicit = true;
            }
            if (!op || op->precedence() < min_prec) break;
            if (!implicit) next();
            int rhs_min = op->assoc() == Assoc::Right ? op->precedence() : op->precedence() + 1;
            ExprPtr rhs = parse_expr(rhs_min);
            std::vector<ExprPtr> args;
            args.push_back(std::move(lhs));
            args.push_back(std::move(rhs));
            lhs = make_apply(Notation::Infix, symbol, std::move(args), token.span);
        }
        return lhs;
    }

    /** A prefix operator and its operand. The operand binds as tightly as the operator itself,
     *  so with neg at 30 and ^ at 40: -x^2 is -(x^2) but -x*y is (-x)*y. */
    ExprPtr parse_prefix_operator(const Operator& op, const Token& token) {
        std::vector<ExprPtr> args;
        args.push_back(parse_expr(op.precedence()));
        return make_apply(Notation::Prefix, token.text, std::move(args), token.span);
    }

    ExprPtr parse_prefix() {
        Token t = next();
        switch (t.kind) {
            case TokenKind::Number:
                return std::make_unique<Constant>(t.number);

            case TokenKind::LParen: {
                // '(' expr ')' is grouping, but '(' expr ',' expr (')' | ']') is an interval: (a, b) or (a, b].
                ExprPtr first = parse_expr(0);
                if (peek().kind == TokenKind::Comma) return parse_interval_rest(t, '(', std::move(first));
                expect(TokenKind::RParen, "')'");
                return first;
            }

            case TokenKind::LBracket: {
                if (peek().kind == TokenKind::LBracket) return parse_nested_literal(t);
                ExprPtr first = parse_expr(0);
                if (peek().kind != TokenKind::Comma) fail("expected ',': an interval needs two endpoints", peek().span);
                return parse_interval_rest(t, '[', std::move(first));
            }

            case TokenKind::LBrace:
                return at_set_builder() ? parse_set_builder(t) : parse_finite_set(t);

            case TokenKind::Operator: {
                if (const Operator* op = sig_.find_prefix(t.text)) return parse_prefix_operator(*op, t);
                // an atom written as a symbol, such as the empty set or the real line
                if (sig_.find_atom(t.text)) return make_apply(Notation::Atom, t.text, {}, t.span);
                // a binder written as a symbol, such as ∑ or ∀
                if (const Operator* binder = sig_.find_binder(t.text)) {
                    if (peek().kind != TokenKind::LParen) fail("'" + t.text + "' must be followed by '('", t.span);
                    return parse_binder(*binder, t);
                }
                fail("'" + t.text + "' cannot start an expression", t.span);
            }

            case TokenKind::Identifier:
                // a prefix operator written as a word, such as `not`
                if (const Operator* op = sig_.find_prefix(t.text)) return parse_prefix_operator(*op, t);
                return parse_identifier(t);

            default:
                fail(t.kind == TokenKind::End ? "unexpected end of input" : "expected an expression, got '" + t.text + "'",
                     t.span);
        }
    }

    /** After the first endpoint: ',' expr (')' | ']'). The closing delimiter picks open or closed. */
    ExprPtr parse_interval_rest(const Token& open_token, char open, ExprPtr first) {
        next();  // ','
        ExprPtr second = parse_expr(0);
        Token close = next();
        if (close.kind != TokenKind::RParen && close.kind != TokenKind::RBracket)
            fail("expected ')' or ']' to close the interval", close.span);
        char closer = close.kind == TokenKind::RParen ? ')' : ']';
        const std::string symbol{open, closer};
        if (!sig_.find_bracket(open, closer)) fail(std::string("this signature has no interval written ") + open + "..." + closer, open_token.span);
        std::vector<ExprPtr> ends;
        ends.push_back(std::move(first));
        ends.push_back(std::move(second));
        // "[]" may also be a (variadic) list literal, which is only read inside [[...]]
        return make_apply(Notation::Bracket, symbol, std::move(ends), open_token.span,
                          [](const Operator& op) { return !op.arity().variadic; });
    }

    /** expr {',' expr} up to (not including) the closing token; possibly empty. */
    std::vector<ExprPtr> parse_list(TokenKind close) {
        std::vector<ExprPtr> items;
        if (peek().kind == close) return items;
        for (;;) {
            items.push_back(parse_expr(0));
            if (peek().kind != TokenKind::Comma) return items;
            next();
        }
    }

    /**
     * '[' '[' ... ']' {',' '[' ... ']'} ']'  -- a list of lists, such as a matrix. The first '[' is already read.
     * An interval's endpoints are never intervals, so two brackets in a row can't start anything else.
     */
    ExprPtr parse_nested_literal(const Token& open_token) {
        auto is_list = [](const Operator& op) { return op.arity().variadic; };
        const auto all = sig_.overloads(Notation::Bracket, "[]");
        if (std::none_of(all.begin(), all.end(), [&](const Operator* op) { return is_list(*op); }))
            fail("this signature has no list literal [[...]]", open_token.span);
        std::vector<ExprPtr> rows;
        for (;;) {
            const Token row_open = peek();
            expect(TokenKind::LBracket, "'['");
            std::vector<ExprPtr> items = parse_list(TokenKind::RBracket);
            expect(TokenKind::RBracket, "']'");
            rows.push_back(make_apply(Notation::Bracket, "[]", std::move(items), row_open.span, is_list));
            if (peek().kind != TokenKind::Comma) break;
            next();
        }
        expect(TokenKind::RBracket, "']'");
        return make_apply(Notation::Bracket, "[]", std::move(rows), open_token.span, is_list);
    }

    /** After '{': is this {name in ...}? Elements of a finite set are Reals, never memberships, so it can only be a set-builder. */
    bool at_set_builder() const {
        if (!sig_.find_set_builder() || peek().kind != TokenKind::Identifier) return false;
        const Token& after = toks_[pos_ + 1];   // exists: the End token is last and an identifier precedes it
        if (after.kind != TokenKind::Identifier && after.kind != TokenKind::Operator) return false;
        const Operator* op = sig_.find_infix(after.text);
        return op && op->name() == "in";
    }

    /** '{' IDENT 'in' expr '|' expr '}' */
    ExprPtr parse_set_builder(const Token& open_token) {
        const Token var = next();
        if (!sig_.is_bindable(var.text)) fail("'" + var.text + "' is a reserved word and cannot be bound", var.span);
        next();  // 'in'
        std::vector<ExprPtr> operands;
        operands.push_back(parse_expr(0));
        expect(TokenKind::Pipe, "'|' and a condition");
        operands.push_back(parse_in_scope(var.text, sig_.find_set_builder()->bound_sort()));
        expect(TokenKind::RBrace, "'}'");
        return make_bind(Notation::SetBuilder, "{|}", var.text, std::move(operands), open_token.span);
    }

    /** '{' [expr {',' expr}] '}' */
    ExprPtr parse_finite_set(const Token& open_token) {
        if (!sig_.find_bracket('{', '}')) fail("this signature has no set literal {...}", open_token.span);
        std::vector<ExprPtr> elements = parse_list(TokenKind::RBrace);
        expect(TokenKind::RBrace, "'}'");
        return make_apply(Notation::Bracket, "{}", std::move(elements), open_token.span);
    }

    /** binder '(' IDENT ',' expr {',' expr} ')'  -- the identifier is the bound variable, not an expression. */
    ExprPtr parse_binder(const Operator& binder, const Token& id) {
        next();  // '('
        Token var = next();
        if (var.kind != TokenKind::Identifier) fail("expected the name of the bound variable", var.span);
        if (!sig_.is_bindable(var.text)) fail("'" + var.text + "' is a reserved word and cannot be bound", var.span);
        if (peek().kind != TokenKind::Comma) fail("expected ',' after the bound variable", peek().span);
        std::vector<ExprPtr> operands;
        while (peek().kind == TokenKind::Comma) {
            next();
            // Only the last operand, the body, is in the variable's scope.
            const bool is_body = operands.size() + 1 == binder.arity().count;
            operands.push_back(is_body ? parse_in_scope(var.text, binder.bound_sort()) : parse_expr(0));
        }
        expect(TokenKind::RParen, "')'");
        return make_bind(Notation::Binder, id.text, var.text, std::move(operands), id.span);
    }

    ExprPtr parse_identifier(const Token& id) {
        if (peek().kind == TokenKind::LParen) {
            if (const Operator* binder = sig_.find_binder(id.text)) return parse_binder(*binder, id);
            const bool known = sig_.find_function(id.text) != nullptr;
            // f(a) for a variable f that holds a function means apply(f, a)
            const bool call = !known && variable_sort(id.text) == Sort::Function() && sig_.find_function("apply");
            if (!known && !call) fail("unknown function '" + id.text + "'", id.span);
            next();  // '('
            std::vector<ExprPtr> args = parse_list(TokenKind::RParen);
            expect(TokenKind::RParen, "')'");
            if (call) args.insert(args.begin(), std::make_unique<Variable>(id.text, Sort::Function()));
            return make_apply(Notation::FunctionCall, call ? "apply" : id.text, std::move(args), id.span);
        }
        if (in_scope(id.text)) return std::make_unique<Variable>(id.text, variable_sort(id.text));   // a bound i
        if (sig_.find_atom(id.text)) return make_apply(Notation::Atom, id.text, {}, id.span);
        if (sig_.find_function(id.text) || sig_.find_binder(id.text))
            fail("'" + id.text + "' must be followed by '('", id.span);
        if (sig_.is_reserved_word(id.text))   // what is left is an infix word such as `and`, `in`, `U`
            fail("'" + id.text + "' is an operator and needs an operand on its left", id.span);
        return std::make_unique<Variable>(id.text, variable_sort(id.text));
    }

    const Signature& sig_;
    std::vector<Token> toks_;
    const SortDeclarations& declared_;
    std::vector<std::pair<std::string, Sort>> scope_;  // variables bound here, innermost last
    std::size_t pos_ = 0;
};

} // namespace

Parser::Parser(const Signature& signature) : sig_(signature) {}

ExprPtr Parser::parse(const std::string& source) const {
    return parse(source, SortDeclarations());
}

ExprPtr Parser::parse(const std::string& source, const SortDeclarations& declared) const {
    return Impl(sig_, Lexer(sig_).tokenize(source), declared).parse_all();
}

} // namespace parse
} // namespace core
} // namespace cppmath
