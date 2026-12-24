#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <algorithm>
#include <stdexcept>
#include "cppmath/core/Signature.hpp"

using namespace cppmath::core;

TEST_CASE("Sort identity and wildcard") {
    CHECK(Sort::Real() == Sort("Real"));
    CHECK(Sort::Real() != Sort::Bool());
    CHECK(Sort::Real().accepts(Sort::Real()));
    CHECK_FALSE(Sort::Real().accepts(Sort::Bool()));
    CHECK(Sort::Any().accepts(Sort::Set()));
    CHECK(Sort::Real().accepts(Sort::Any()));
}

TEST_CASE("standard signature lookups") {
    const Signature& s = Signature::standard();

    CHECK(s.get("add").symbol() == "+");
    CHECK(s.find("nonsense") == nullptr);
    CHECK_THROWS_AS(s.get("nonsense"), std::out_of_range);

    // '-' is two operators, told apart by notation
    CHECK(s.find_infix("-")->name() == "sub");
    CHECK(s.find_prefix("-")->name() == "neg");
    CHECK(s.find_infix("sin") == nullptr);
    CHECK(s.find_function("sin")->name() == "sin");
    CHECK(s.find_atom("pi")->arity().count == 0);
}

TEST_CASE("standard operator metadata") {
    const Signature& s = Signature::standard();
    CHECK(s.get("mul").precedence() > s.get("add").precedence());
    CHECK(s.get("pow").precedence() > s.get("neg").precedence());
    CHECK(s.get("neg").precedence() > s.get("mul").precedence());
    CHECK(s.get("pow").assoc() == Assoc::Right);
    CHECK(s.get("add").properties().commutative);
    CHECK_FALSE(s.get("sub").properties().commutative);
    CHECK(s.get("sin").output_sort() == Sort::Real());
}

TEST_CASE("operator symbols for the lexer exclude word-like names") {
    auto syms = Signature::standard().operator_symbols();
    CHECK(std::find(syms.begin(), syms.end(), "+") != syms.end());
    CHECK(std::find(syms.begin(), syms.end(), "sin") == syms.end());
}

TEST_CASE("Operator validates its own shape") {
    const Sort R = Sort::Real();
    // infix must be binary, prefix unary, atom nullary
    CHECK_THROWS_AS(Operator("o", "o", Arity::fixed(1), {R}, R, Notation::Infix), std::invalid_argument);
    CHECK_THROWS_AS(Operator("o", "o", Arity::fixed(2), {R, R}, R, Notation::Prefix), std::invalid_argument);
    CHECK_THROWS_AS(Operator("o", "o", Arity::at_least(2), {R}, R, Notation::Infix), std::invalid_argument);
    // sort list must match arity
    CHECK_THROWS_AS(Operator("o", "o", Arity::fixed(2), {R}, R, Notation::FunctionCall), std::invalid_argument);
    CHECK_THROWS_AS(Operator("o", "o", Arity::at_least(1), {}, R, Notation::FunctionCall), std::invalid_argument);
    CHECK_THROWS_AS(Operator("", "o", Arity::fixed(0), {}, R, Notation::Atom), std::invalid_argument);
}

TEST_CASE("variadic operators reuse their last input sort") {
    const Sort R = Sort::Real();
    Operator mx("max", "max", Arity::at_least(2), {R}, R, Notation::FunctionCall);
    CHECK_FALSE(mx.accepts_count(1));
    CHECK(mx.accepts_count(2));
    CHECK(mx.accepts_count(7));
    CHECK(mx.input_sort(6) == R);
}

TEST_CASE("custom signatures: add, reject duplicates, extend") {
    const Sort R = Sort::Real();
    Signature sig;
    const Operator& f = sig.add(Operator("f", "f", Arity::fixed(1), {R}, R, Notation::FunctionCall));
    CHECK(sig.find("f") == &f);  // stable address handed back
    CHECK(sig.size() == 1);

    CHECK_THROWS_AS(sig.add(Operator("f", "g", Arity::fixed(1), {R}, R, Notation::FunctionCall)), std::invalid_argument);  // name
    CHECK_THROWS_AS(sig.add(Operator("h", "f", Arity::fixed(1), {R}, R, Notation::FunctionCall)), std::invalid_argument);  // symbol+notation
    sig.add(Operator("f_atom", "f", Arity::fixed(0), {}, R, Notation::Atom));  // same symbol, other notation: fine

    Signature ext;
    ext.extend(Signature::standard());
    ext.extend(sig);
    CHECK(ext.size() == Signature::standard().size() + sig.size());
    CHECK(ext.find("add") != Signature::standard().find("add"));  // copies, not shared
}

TEST_CASE("binder operators: shape validation and lookup") {
    const Sort R = Sort::Real();
    // a binder needs a fixed, non-zero operand list (the last operand is the body)
    CHECK_THROWS_AS(Operator("b", "b", Arity::fixed(0), {}, R, Notation::Binder), std::invalid_argument);
    CHECK_THROWS_AS(Operator("b", "b", Arity::at_least(1), {R}, R, Notation::Binder), std::invalid_argument);
    CHECK_THROWS_AS(Operator("b", "b", Arity::fixed(2), {R}, R, Notation::Binder), std::invalid_argument);   // sort count
    Operator ok("b", "b", Arity::fixed(1), {R}, R, Notation::Binder, 0, Assoc::Left, {}, Sort::Bool());
    CHECK(ok.bound_sort() == Sort::Bool());
    CHECK(Operator("f", "f", Arity::fixed(1), {R}, R, Notation::FunctionCall).bound_sort() == R);   // default

    const Signature& s = Signature::standard();
    CHECK(s.find_binder("sum")->name() == "sum");
    CHECK(s.find_binder("prod")->arity().count == 3);   // lo, hi, body
    CHECK(s.get("sum").notation() == Notation::Binder);
    CHECK(s.get("sum").bound_sort() == R);
    CHECK(s.find_binder("sin") == nullptr);
    CHECK(s.find_function("sum") == nullptr);           // binders and functions are separate namespaces of notation
}

TEST_CASE("reserved words: atoms, functions and binders, but not variables") {
    const Signature& s = Signature::standard();
    for (const char* w : {"pi", "e", "i", "sin", "sqrt", "sum", "prod"}) CHECK(s.is_reserved_word(w));
    for (const char* w : {"x", "j", "summ", "Sum", "p"}) CHECK_FALSE(s.is_reserved_word(w));
    CHECK(s.is_bindable("i"));                // the imaginary unit, which a sum may still use as its index
    CHECK(s.is_bindable("x"));
    CHECK_FALSE(s.is_bindable("pi"));
    CHECK_FALSE(s.is_reserved_word("+"));   // operator symbols are not words
}

TEST_CASE("binder symbols are not lexed as operators; extend keeps the bound sort") {
    auto syms = Signature::standard().operator_symbols();
    CHECK(std::find(syms.begin(), syms.end(), "sum") == syms.end());

    Signature copy;
    copy.extend(Signature::standard());
    CHECK(copy.get("sum").bound_sort() == Sort::Real());
    CHECK(copy.find_binder("prod") != Signature::standard().find_binder("prod"));   // a copy, not shared
}
