#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <random>
#include <stdexcept>
#include "cppmath/category/syntactic.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Rational.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/parse/Parser.hpp"

using namespace cppmath::category;
namespace core = cppmath::core;
using core::Sort;

namespace {
Context reals(std::initializer_list<const char*> names) {
    std::vector<Context::Entry> v;
    for (auto n : names) v.emplace_back(n, Sort::Real());
    return Context(v);
}
Morphism morphism(const Context& from, const Context& to, std::initializer_list<const char*> terms) {
    std::vector<core::ExprPtr> t;
    for (auto s : terms) t.push_back(core::parse::Parser().parse(s));
    return Morphism(from, to, std::move(t));
}
const Context X = reals({"x"}), XY = reals({"x", "y"}), UV = reals({"u", "v"}), ONE = Context();

// Random morphisms between contexts of one or two variables, some terms using binders.
Morphism random_morphism(std::mt19937& rng, const Context& from, const Context& to) {
    std::vector<core::ExprPtr> terms;
    for (std::size_t i = 0; i < to.size(); ++i) {
        auto v = [&] { return core::build::var(from.variables()[rng() % from.size()].first); };
        switch (rng() % 5) {
            case 0: terms.push_back(core::build::add(v(), core::build::num(static_cast<double>(rng() % 4)))); break;
            case 1: terms.push_back(core::build::mul(v(), v())); break;
            case 2: terms.push_back(v()); break;
            case 3: terms.push_back(core::build::sum("i", core::build::num(1), core::build::num(3), core::build::mul(core::build::var("i"), v()))); break;
            default: terms.push_back(core::build::sum("x", core::build::num(1), core::build::num(2), core::build::add(core::build::var("x"), v())));
        }
    }
    return Morphism(from, to, std::move(terms));
}
}

TEST_CASE("objects and morphisms are checked") {
    CHECK_THROWS_AS(Context({{"x", Sort::Real()}, {"x", Sort::Set()}}), std::invalid_argument);
    CHECK_THROWS_AS(Context({{"1x", Sort::Real()}}), std::invalid_argument);
    CHECK(XY == UV);                                             // names are labels
    CHECK(X != XY);
    CHECK(X != Context({{"x", Sort::Set()}}));
    CHECK_THROWS_AS(morphism(X, XY, {"x"}), std::invalid_argument);        // one term missing
    CHECK_THROWS_AS(morphism(X, X, {"y"}), std::invalid_argument);         // not in the source
    CHECK_THROWS_AS(morphism(X, X, {"x < 1"}), std::invalid_argument);     // wrong sort
    CHECK_THROWS_AS(compose(morphism(X, X, {"x"}), morphism(X, XY, {"x", "x"})), std::invalid_argument);
    CHECK(morphism(XY, UV, {"x + y", "x * y"}).toString() == "(x, y) -> ((x + y), (x * y))");
    CHECK(morphism(X, X, {"x + 1"}).equals(morphism(reals({"t"}), X, {"t + 1"})));
}

TEST_CASE("composition is simultaneous substitution") {
    Morphism swap = morphism(XY, XY, {"y", "x"});
    CHECK(compose(swap, swap).equals(Morphism::identity(XY)));
    Morphism f = morphism(X, UV, {"x + 1", "2 * x"}), g = morphism(UV, X, {"u * v"});
    CHECK(compose(g, f).toString() == "(x) -> (((x + 1) * (2 * x)))");
    // the incoming variable i must not be captured by the sum's own i
    Morphism s = morphism(X, X, {"sum(i, 1, 3, i * x)"}), t = morphism(reals({"i"}), X, {"i"});
    CHECK(compose(s, t).toString() == "(i) -> (sum(i_1, 1, 3, (i_1 * i)))");
}

TEST_CASE("category laws, and evaluation is a functor") {
    std::mt19937 rng(5);
    const std::vector<Context> objects{X, XY, reals({"i"}), reals({"y", "x"})};
    auto pick = [&]() -> const Context& { return objects[rng() % objects.size()]; };
    for (int k = 0; k < 300; ++k) {
        const Context &a = pick(), &b = pick(), &c = pick(), &d = pick();
        Morphism f = random_morphism(rng, a, b), g = random_morphism(rng, b, c), h = random_morphism(rng, c, d);
        INFO(f.toString() << "  then  " << g.toString() << "  then  " << h.toString());
        CHECK(compose(h, compose(g, f)).equals(compose(compose(h, g), f)));
        CHECK(compose(f, Morphism::identity(a)).equals(f));
        CHECK(compose(Morphism::identity(b), f).equals(f));

        std::vector<core::Rational> values;
        for (std::size_t i = 0; i < a.size(); ++i) values.emplace_back(static_cast<long long>(rng() % 5) - 2, 1 + static_cast<long long>(rng() % 3));
        const auto& I = core::rational_interpretation();         // exact, so equality is equality
        CHECK(evaluate(compose(g, f), I, values) == evaluate(g, I, evaluate(f, I, values)));
        CHECK(evaluate(Morphism::identity(a), I, values) == values);
    }
    CHECK_THROWS_AS(evaluate(Morphism::identity(XY), core::real_interpretation(), {1.0}), std::invalid_argument);
}

TEST_CASE("finite products") {
    CHECK(product(XY, reals({"y", "z"})).variables()[2].first == "y_1");
    CHECK(product(X, ONE) == X);
    std::mt19937 rng(6);
    for (int k = 0; k < 100; ++k) {
        Morphism f = random_morphism(rng, XY, X), g = random_morphism(rng, reals({"a", "b"}), UV);
        Morphism p = pair(f, g);
        CHECK(compose(first(X, UV), p).equals(f));
        CHECK(compose(second(X, UV), p).equals(g));
        CHECK(pair(compose(first(X, UV), p), compose(second(X, UV), p)).equals(p));   // uniqueness
    }
    CHECK(Morphism(XY, ONE, {}).equals(Morphism(UV, ONE, {})));   // one morphism into the empty context
    CHECK_THROWS_AS(pair(Morphism::identity(X), Morphism::identity(XY)), std::invalid_argument);
}
