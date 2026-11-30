// Overloads, postfix operators, identifiers, implicit products, set-builder syntax, pretty-printing.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <random>
#include <stdexcept>
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Identifier.hpp"
#include "cppmath/core/Lambda.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/parse/ParseError.hpp"
#include "cppmath/core/parse/Parser.hpp"

using namespace cppmath::core;
using namespace cppmath::core::build;

namespace {
const parse::SortDeclarations D = {{"A", Sort::Set()}, {"B", Sort::Set()}, {"p", Sort::Bool()}, {"q", Sort::Bool()}, {"f", Sort::Function()}};
ExprPtr P(const std::string& s) { return parse::Parser().parse(s, D); }
std::string text(const std::string& s) { return P(s)->toString(); }
std::size_t column(const std::string& s) {
    try { P(s); } catch (const parse::ParseError& e) { return e.span().column; }
    return 0;
}
const Sort R = Sort::Real(), B = Sort::Bool(), St = Sort::Set(), Any = Sort::Any();
Operator fn(const char* name, const char* symbol, std::vector<Sort> in, Sort out) {
    const Arity arity = Arity::fixed(in.size());
    return Operator(name, symbol, arity, std::move(in), out, Notation::FunctionCall);
}
}

TEST_CASE("overloads are chosen by sort") {
    Signature s;
    s.add(fn("f_real", "f", {R}, R));
    s.add(fn("f_set", "f", {St}, B));
    s.add(fn("f_two", "f", {R, R}, R));
    s.add(fn("f_any", "f", {Any}, St));
    CHECK(s.overloads(Notation::FunctionCall, "f").size() == 4);
    CHECK(s.find_function("f")->name() == "f_real");
    CHECK(s.resolve(Notation::FunctionCall, "f", {R}).name() == "f_real");      // exact beats the wildcard
    CHECK(s.resolve(Notation::FunctionCall, "f", {St}).name() == "f_set");
    CHECK(s.resolve(Notation::FunctionCall, "f", {B}).name() == "f_any");
    CHECK(s.resolve(Notation::FunctionCall, "f", {R, R}).name() == "f_two");
    CHECK_THROWS_WITH(s.resolve(Notation::FunctionCall, "f", {R, St}), doctest::Contains("no meaning of 'f' accepts (Real, Set)"));
    CHECK_THROWS_WITH(s.resolve(Notation::FunctionCall, "g", {R}), doctest::Contains("unknown"));

    Signature amb;
    amb.add(fn("g1", "g", {Any, R}, R));
    amb.add(fn("g2", "g", {R, Any}, R));
    CHECK_THROWS_WITH(amb.resolve(Notation::FunctionCall, "g", {R, R}), doctest::Contains("ambiguous"));
    CHECK(amb.resolve(Notation::FunctionCall, "g", {St, R}).name() == "g1");

    parse::Parser parser(s);
    CHECK(parser.parse("f(1)")->sort() == R);
    CHECK(parser.parse("f(f(true_))", {{"true_", B}})->sort() == B);             // f(Bool) is a Set, f(Set) a Bool
}

TEST_CASE("overloads must agree on how they are written") {
    Signature s;
    s.add(Operator("a1", "+", Arity::fixed(2), {R, R}, R, Notation::Infix, 10));
    CHECK_THROWS_AS(s.add(Operator("a2", "+", Arity::fixed(2), {St, St}, St, Notation::Infix, 11)), std::invalid_argument);
    CHECK_THROWS_AS(s.add(Operator("a3", "+", Arity::fixed(2), {St, St}, St, Notation::Infix, 10, Assoc::Right)), std::invalid_argument);
    CHECK_THROWS_AS(s.add(Operator("a4", "+", Arity::fixed(2), {R, R}, St, Notation::Infix, 10)), std::invalid_argument);   // same arguments
    CHECK_NOTHROW(s.add(Operator("a5", "+", Arity::fixed(2), {St, St}, St, Notation::Infix, 10)));
    s.add_alias("plus", "a1");                                                    // an alias covers every overload
    CHECK(s.resolve(Notation::Infix, "plus", {St, St}).name() == "a5");
    CHECK_THROWS_AS(s.add(Operator("a6", "plus", Arity::fixed(2), {R, R}, R, Notation::Infix, 10)), std::invalid_argument);
    Signature copy;
    copy.extend(s);
    CHECK(copy.resolve(Notation::Infix, "plus", {St, St}).name() == "a5");

    s.add(Operator("b1", "b", Arity::fixed(2), {R, R}, R, Notation::Binder));
    CHECK_THROWS_AS(s.add(Operator("b2", "b", Arity::fixed(1), {R}, R, Notation::Binder)), std::invalid_argument);
    CHECK_THROWS_AS(s.add(Operator("b3", "b", Arity::fixed(2), {R, St}, R, Notation::Binder, 0, Assoc::Left, {}, B)), std::invalid_argument);
}

TEST_CASE("equality picks its meaning from the sorts") {
    auto name = [](const std::string& s) { return dynamic_cast<const Apply&>(*P(s)).op().name(); };
    CHECK(name("1 = 2") == "eq");
    CHECK(name("p = q") == "eq_bool");
    CHECK(name("A != B") == "ne_set");
    CHECK(text("A ≠ B") == "(A != B)");
    CHECK_THROWS_AS(P("A = 1"), parse::ParseError);
    CHECK(eq(var("A", St), empty_set())->equals(*P("A = ∅")));
}

TEST_CASE("a bound variable has its binder's sort inside the body only") {
    Signature s;
    s.extend(Signature::standard());
    s.add(Operator("any_bool", "anybool", Arity::fixed(1), {B}, B, Notation::Binder, 0, Assoc::Left, {}, B));
    parse::Parser parser(s);
    CHECK(parser.parse("anybool(x, x and not x)")->sort() == B);
    CHECK_THROWS_AS(parser.parse("anybool(x, x and true) and x"), parse::ParseError);   // outside, x is a Real
    CHECK(text("sum(A, 1, 3, A + 1)") == "sum(A, 1, 3, (A + 1))");                        // A, declared a Set, is a Real here
}

TEST_CASE("factorial: precedence and text") {
    CHECK(text("n!") == "(n!)");
    CHECK(text("-n!") == "(-(n!))");
    CHECK(text("2^n!") == "(2 ^ (n!))");
    CHECK(text("n!^2") == "((n!) ^ 2)");
    CHECK(text("n!!") == "((n!)!)");
    CHECK(text("(n + 1)! / 2") == "(((n + 1)!) / 2)");
    CHECK(text("n != 3") == "(n != 3)");
    CHECK(text("n!!=3") == "((n!) != 3)");                 // longest match: the first ! then !=
    CHECK(P("n!")->equals(*factorial(var("n"))));
    CHECK_THROWS_AS(P("!n"), parse::ParseError);
    CHECK_THROWS_AS(P("true!"), parse::ParseError);
}

TEST_CASE("implicit products") {
    CHECK(text("2x") == "(2 * x)");
    CHECK(text("2x^2 + 3x") == "((2 * (x ^ 2)) + (3 * x))");
    CHECK(text("2(x + 1)") == "(2 * (x + 1))");
    CHECK(text("(x + 1)(x - 1)") == "((x + 1) * (x - 1))");
    CHECK(text("2sin(x)") == "(2 * sin(x))");
    CHECK(text("sin(x)cos(x)") == "(sin(x) * cos(x))");
    CHECK(text("2pi") == "(2 * pi)");
    CHECK(text("2e") == "(2 * e)");                          // not an exponent: no digits follow
    CHECK(text("1/2x") == "((1 / 2) * x)");                  // binds like *
    CHECK(text("2^3x") == "((2 ^ 3) * x)");
    CHECK(text("-2x") == "((-2) * x)");
}

TEST_CASE("what is not a product stays an error") {
    for (const char* bad : {"2 x", "x y", "1 2", "x2 3", "(x) (y)", "x(y)", "2 (x)", "[1, 2) [3, 4)", "{1}{2}", "x!y"}) {
        INFO(bad);
        CHECK_THROWS_AS(P(bad), parse::ParseError);
    }
    CHECK(column("2true") == 2);                             // sorts are still checked, at the missing sign
    CHECK_THROWS_AS(P("(1, 2)x"), parse::ParseError);        // an interval can't be multiplied
}

TEST_CASE("identifiers beyond ASCII") {
    CHECK(text("θ + x₁") == "(θ + x₁)");
    CHECK(text("é * ж") == "(é * ж)");
    CHECK(P("θ")->equals(*var("θ")));
    CHECK(text("2π") == "(2 * pi)");                         // an alias, read as the constant
    CHECK(text("πx") == "πx");                               // one longer name
    CHECK_THROWS_AS(var("π"), std::invalid_argument);
    CHECK_THROWS_AS(var("λ"), std::invalid_argument);
    for (const char* good : {"x", "_", "αβγ", "x₁₂", "Ω2"}) CHECK(is_identifier(good));
    for (const char* bad : {"", "1x", "₁x", "x ", "∩", "ℝ", "×", "x∑", "\xCE", "\xFF", "\xC0\x80", "x\xE2\x82"}) CHECK_FALSE(is_identifier(bad));
    CHECK_THROWS_AS(P("x + \xFF"), parse::ParseError);
}

TEST_CASE("new binders parse, print and have unicode spellings") {
    CHECK(text("∑(i, 1, 3, i)") == "sum(i, 1, 3, i)");
    CHECK(text("∏(i, 1, 3, i)") == "prod(i, 1, 3, i)");
    CHECK(text("∫(x, 0, 1, x^2)") == "integral(x, 0, 1, (x ^ 2))");
    CHECK(text("∀(x, A, x > 0)") == "forall(x, A, (x > 0))");
    CHECK(text("∃(x, A, x > 0) and p") == "(exists(x, A, (x > 0)) and p)");
    CHECK(text("λ(x, x + 1)") == "lambda(x, (x + 1))");
    CHECK(text("f(2) + 1") == "(apply(f, 2) + 1)");
    CHECK(text("if(x < 0, -x, x)") == "if((x < 0), (-x), x)");
    CHECK(P("if(p, A, B)")->sort() == St);
    CHECK(P("if(p, q, true)")->sort() == B);
    CHECK_THROWS_AS(P("if(p, A, 1)"), parse::ParseError);
    CHECK(text("A \\ B ∩ A") == "(A \\ (B ∩ A))");
    CHECK(text("A ⊆ B ∖ A") == "(A subset (B \\ A))");
    CHECK(text("cardinality(A) < ∞") == "(cardinality(A) < inf)");
    CHECK_THROWS_AS(P("∑ + 1"), parse::ParseError);
}

TEST_CASE("set-builder notation") {
    CHECK(text("{x in A | x > 0}") == "{x in A | (x > 0)}");
    CHECK(text("{x ∈ [0, 1] U {5} | x < 1 and p} ∩ B") == "({x in ([0, 1] U {5}) | ((x < 1) and p)} ∩ B)");
    CHECK(P("{x in A | x > y}")->equals(*set_builder("x", var("A", St), gt(var("x"), var("y")))));
    CHECK(free_variables(*P("{x in A | x > y}")) == std::set<std::string>{"A", "y"});
    CHECK(text("{x, 1}") == "{x, 1}");                        // still a finite set
    CHECK(column("{x in A}") == 8);                           // missing condition
    CHECK(column("{x in A | x}") == 1);                       // the condition must be a Bool
    CHECK_THROWS_AS(P("{pi in A | true}"), parse::ParseError);
    CHECK_THROWS_AS(P("{x in A | true"), parse::ParseError);
    CHECK_THROWS_AS(P("1 | 2"), parse::ParseError);
}

TEST_CASE("nested lists need a signature that has them") {
    CHECK_THROWS_WITH(P("[[1, 2], [3, 4]]"), doctest::Contains("no list literal"));
    CHECK(text("[1, 2]") == "[1, 2]");
}

TEST_CASE("equality ignores bound names, and hashes agree") {
    auto same = [](const char* a, const char* b) { return P(a)->equals(*P(b)) && P(a)->hash() == P(b)->hash(); };
    CHECK(same("sum(i, 1, 3, sum(j, 1, i, i*j))", "sum(j, 1, 3, sum(i, 1, j, j*i))"));
    CHECK(same("{x in A | x > y}", "{t in A | t > y}"));
    CHECK(same("1 + sum(i, 1, 3, i)", "1 + sum(k, 1, 3, k)"));
    CHECK(same("apply(lambda(x, x + a), 1)", "apply(lambda(y, y + a), 1)"));
    CHECK_FALSE(P("sum(i, 1, 3, x)")->equals(*P("sum(x, 1, 3, x)")));
    CHECK_FALSE(P("sum(i, 1, i, i)")->equals(*P("sum(j, 1, j, j)")));
    CHECK_FALSE(P("sum(i, 1, 3, sum(j, 1, 3, i))")->equals(*P("sum(i, 1, 3, sum(j, 1, 3, j))")));
}

TEST_CASE("beta reduction avoids capture") {
    auto reduced = [](const char* s) { return beta_reduce(*P(s))->toString(); };
    CHECK(reduced("apply(lambda(x, x*x + 1), 3)") == "((3 * 3) + 1)");
    CHECK(reduced("apply(lambda(x, sum(i, 1, 3, i*x)), i)") == "sum(i_1, 1, 3, (i_1 * i))");
    CHECK(reduced("apply(lambda(x, apply(lambda(y, x - y), x + 1)), 2)") == "(2 - (2 + 1))");
    CHECK(reduced("f(2)") == "apply(f, 2)");
}

TEST_CASE("pretty: only the parentheses that are needed") {
    auto pretty_of = [](const char* s) { return pretty(*P(s)); };
    CHECK(pretty_of("((x + 1) + y) * 2") == "(x + 1 + y) * 2");
    CHECK(pretty_of("x - (y - z)") == "x - (y - z)");
    CHECK(pretty_of("(x - y) - z") == "x - y - z");
    CHECK(pretty_of("(2 ^ 3) ^ x") == "(2 ^ 3) ^ x");
    CHECK(pretty_of("2 ^ (3 ^ x)") == "2 ^ 3 ^ x");
    CHECK(pretty_of("-(x ^ 2)") == "-x ^ 2");
    CHECK(pretty_of("(-x) ^ 2") == "(-x) ^ 2");
    CHECK(pretty_of("2 ^ (-x)") == "2 ^ (-x)");
    CHECK(pretty_of("(-x) * y") == "-x * y");
    CHECK(pretty_of("-(x * y)") == "-(x * y)");
    CHECK(pretty_of("x * (-y)") == "x * -y");
    CHECK(pretty_of("--x") == "-(-x)");
    CHECK(pretty_of("(n + 1)! * n!") == "(n + 1)! * n!");
    CHECK(pretty_of("n!!") == "(n!)!");
    CHECK(pretty_of("(p and q) or not p") == "p and q or not p");
    CHECK(pretty_of("p = (not q) and p") == "p = (not q) and p");
    CHECK(pretty_of("x in (A U (B ∩ A))") == "x in A U B ∩ A");
    CHECK(pretty_of("sum(i, 1, n, (i + 1) * 2)") == "sum(i, 1, n, (i + 1) * 2)");
    CHECK(pretty_of("{x in A | x > 0 and p}") == "{x in A | x > 0 and p}");
}

// A random expression of the given sort.
ExprPtr random_expr(std::mt19937& rng, const Sort& sort, int depth) {
    auto sub = [&](const Sort& s) { return random_expr(rng, s, depth - 1); };
    auto pick = [&](unsigned n) { return static_cast<unsigned>(rng()) % n; };
    if (sort == R) {
        if (depth == 0) switch (pick(5)) {
            case 0: return num(static_cast<double>(pick(9)));
            case 1: return num(0.1 * pick(9));
            case 2: return pi();
            case 3: return var("θ");
            default: return var("x");
        }
        switch (pick(14)) {
            case 0: return add(sub(R), sub(R));
            case 1: return build::sub(sub(R), sub(R));
            case 2: return mul(sub(R), sub(R));
            case 3: return div(sub(R), sub(R));
            case 4: return pow(sub(R), sub(R));
            case 5: return neg(sub(R));
            case 6: return factorial(sub(R));
            case 7: return sin(sub(R));
            case 8: return sum("x", sub(R), sub(R), sub(R));
            case 9: return conditional(sub(B), sub(R), sub(R));
            case 10: return apply(sub(Sort::Function()), sub(R));
            case 11: return integral("t", sub(R), sub(R), sub(R));
            case 12: return cardinality(sub(St));
            default: return neg(pow(sub(R), sub(R)));
        }
    }
    if (sort == B) {
        if (depth == 0) return pick(2) ? var("p", B) : boolean(pick(2));
        switch (pick(10)) {
            case 0: return logical_and(sub(B), sub(B));
            case 1: return logical_or(sub(B), sub(B));
            case 2: return logical_not(sub(B));
            case 3: return lt(sub(R), sub(R));
            case 4: return eq(sub(R), sub(R));
            case 5: return ne(sub(B), sub(B));
            case 6: return eq(sub(St), sub(St));
            case 7: return in(sub(R), sub(St));
            case 8: return forall("x", sub(St), sub(B));
            default: return subset(sub(St), sub(St));
        }
    }
    if (sort == St) {
        if (depth == 0) return pick(2) ? var("A", St) : empty_set();
        switch (pick(6)) {
            case 0: return set_union(sub(St), sub(St));
            case 1: return intersection(sub(St), sub(St));
            case 2: return difference(sub(St), sub(St));
            case 3: return interval(sub(R), sub(R), pick(2), pick(2));
            case 4: return set_builder("x", sub(St), sub(B));
            default: { std::vector<ExprPtr> e; for (unsigned n = pick(3); n > 0; --n) e.push_back(sub(R)); return finite_set(std::move(e)); }
        }
    }
    return depth == 0 || pick(2) ? var("f", Sort::Function()) : lambda("x", sub(R));
}

TEST_CASE("round trip on random expressions, for both printers") {
    std::mt19937 rng(7);
    for (int i = 0; i < 4000; ++i) {
        const Sort sorts[] = {R, B, St, Sort::Function()};
        ExprPtr e = random_expr(rng, sorts[i % 4], 1 + i % 4);
        INFO("canonical: " << e->toString());
        INFO("pretty:    " << pretty(*e));
        ExprPtr from_text = P(e->toString());
        CHECK(from_text->equals(*e));
        CHECK(from_text->toString() == e->toString());
        ExprPtr from_pretty = P(pretty(*e));
        CHECK(from_pretty->toString() == e->toString());
        CHECK(e->clone()->hash() == e->hash());
    }
}
