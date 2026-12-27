#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/abstract_algebra/field/GaloisField.hpp"
#include "cppmath/abstract_algebra/field/NumberField.hpp"
#include "cppmath/abstract_algebra/ring/PolynomialRing.hpp"
#include <cmath>
#include <random>
#include <stdexcept>

using namespace cppmath::abstract_algebra;
using cppmath::number_theory::BigRational;
using Q = cppmath::algebra::RationalPolynomial;

namespace {
Q q(std::initializer_list<long long> c) {
    std::vector<BigRational> v;
    for (long long k : c) v.push_back(BigRational(k));
    return Q(v);
}
} // namespace

TEST_CASE("polynomial rings and their quotients") {
    const PolynomialRing<BigRational> r;
    const auto x = r.x();
    CHECK(r.multiplication_op().operate(x, x, r) == q({0, 0, 1}));
    CHECK(r.identity().is_zero());
    CHECK(r.one() == q({1}));
    CHECK_THROWS_AS(r.elements(), std::logic_error);

    // Q[x]/(x² − 1) is not a field: x − 1 and x + 1 are zero divisors
    const PolynomialQuotientRing<BigRational> qr(q({-1, 0, 1}));
    CHECK(qr.multiplication_op().operate(q({-1, 1}), q({1, 1}), qr).is_zero());
    CHECK_FALSE(qr.is_unit(q({-1, 1})));
    CHECK_THROWS_AS(qr.inverse(q({-1, 1})), std::domain_error);
    CHECK(qr.is_unit(q({2, 1})));                              // x + 2: gcd with x² − 1 is 1
    CHECK(qr.multiplication_op().operate(q({2, 1}), qr.inverse(q({2, 1})), qr) == q({1}));
    CHECK(qr.degree() == 2);
    CHECK_THROWS_AS(PolynomialQuotientRing<BigRational>(q({5})), std::invalid_argument);
}

TEST_CASE("number fields: exact arithmetic in Q(sqrt 2) and Q(cbrt 2)") {
    const NumberField k = NumberField::quadratic(2);
    const auto a = k.generator();                              // √2
    CHECK(k.multiplication_op().operate(a, a, k) == q({2}));
    const auto one_plus_a = k.element(q({1, 1}));
    CHECK(k.inverse(one_plus_a) == q({-1, 1}));                // 1/(1 + √2) = √2 − 1
    CHECK(k.norm(one_plus_a) == BigRational(-1));              // (1 + √2)(1 − √2)
    CHECK(k.trace(one_plus_a) == BigRational(2));
    CHECK(k.minimal_polynomial(one_plus_a) == q({-1, -2, 1})); // x² − 2x − 1
    CHECK(k.minimal_polynomial(k.rational(BigRational(3))) == q({-3, 1}));   // a rational: degree 1
    CHECK(k.toString(k.element(q({-3, 0, 0}))) == "-3");
    CHECK_THROWS_AS(NumberField::quadratic(4), std::invalid_argument);       // x² − 4 factors
    CHECK_THROWS_AS(k.inverse(Q()), std::domain_error);

    const NumberField c(q({-2, 0, 0, 1}));                     // ∛2
    CHECK(c.degree() == 3);
    CHECK(c.minimal_polynomial(c.pow(c.generator(), 2)) == q({-4, 0, 0, 1}));   // (∛2)² = ∛4
    CHECK(c.toString(c.element(Q({BigRational(-3), BigRational(0), BigRational(1, 2)}))) == "1 / 2 * a ^ 2 - 3");
    CHECK(c.pow(c.generator(), -1) == Q({BigRational(0), BigRational(0), BigRational(1, 2)}));   // 1/∛2 = ∛4/2
    CHECK_THROWS_AS(NumberField(q({-1, 0, 1})), std::invalid_argument);
}

TEST_CASE("number fields: the field laws, and norm, trace and minimal polynomials on random elements") {
    const NumberField k(q({-2, 0, 0, 1}));
    const auto roots = k.embeddings();
    REQUIRE(roots.size() == 3);
    std::mt19937 rng(43);
    auto random = [&]() {
        std::vector<BigRational> c;
        for (int i = 0; i < 3; ++i) c.push_back(BigRational(static_cast<long long>(rng() % 11) - 5, 1 + static_cast<long long>(rng() % 3)));
        return k.element(Q(c));
    };
    const auto& mul = k.multiplication_op();
    for (int t = 0; t < 30; ++t) {
        const Q x = random(), y = random();
        if (x.is_zero() || y.is_zero()) continue;
        CHECK(mul.operate(x, k.inverse(x), k) == q({1}));
        CHECK(k.norm(mul.operate(x, y, k)) == k.norm(x) * k.norm(y));       // N is multiplicative
        CHECK(k.trace(x + y) == k.trace(x) + k.trace(y));                   // Tr is additive
        const Q m = k.minimal_polynomial(x);
        CHECK(3 % m.degree() == 0);                                          // the degree divides [K : Q]
        Q value;                                                             // m(x) = 0 in K, by Horner
        for (std::size_t i = m.coefficients().size(); i-- > 0;) value = mul.operate(value, x, k) + Q::constant(m.coefficients()[i]);
        CHECK(k.element(value).is_zero());
        std::complex<double> product = 1;                                    // N(x) is the product of its images
        for (const auto& r : roots) product *= k.evaluate(x, r);
        CHECK(product.real() == doctest::Approx(k.norm(x).to_double()).epsilon(1e-9));
    }
}

TEST_CASE("cyclotomic fields") {
    const NumberField z5 = NumberField::cyclotomic(5);
    CHECK(z5.degree() == 4);                                    // φ(5)
    CHECK(z5.defining_polynomial() == q({1, 1, 1, 1, 1}));     // Φ₅ = x⁴ + x³ + x² + x + 1
    CHECK(z5.pow(z5.generator(), 5) == q({1}));                // ζ⁵ = 1
    CHECK(NumberField::cyclotomic(12).degree() == 4);           // φ(12)
    CHECK(NumberField::cyclotomic(12).defining_polynomial() == q({1, 0, -1, 0, 1}));   // x⁴ − x² + 1
    CHECK(NumberField::cyclotomic(7).degree() == 6);
    CHECK(NumberField::cyclotomic(1).degree() == 1);           // Φ₁ = x − 1: ℚ(1) is ℚ itself
    CHECK_THROWS_AS(NumberField::cyclotomic(0), std::invalid_argument);
}

TEST_CASE("finite fields GF(p^n): Frobenius and the Galois group") {
    const GaloisField f8(2, 3);
    CHECK(f8.size() == 8);
    CHECK(f8.degree() == 3);
    const auto all = f8.elements();
    REQUIRE(all.size() == 8);
    const auto one = f8.one();
    for (const auto& a : all) {
        if (a.is_zero()) continue;
        CHECK(f8.pow(a, 7) == one);                                         // Lagrange in the multiplicative group
        CHECK(f8.multiplication_op().operate(a, f8.inverse(a), f8) == one);
    }
    int fixed = 0;
    for (const auto& a : all) {
        for (const auto& b : all) {                                           // Frobenius is a field automorphism
            CHECK(f8.frobenius(a + b) == f8.frobenius(a) + f8.frobenius(b));
            CHECK(f8.frobenius(f8.multiplication_op().operate(a, b, f8)) ==
                  f8.multiplication_op().operate(f8.frobenius(a), f8.frobenius(b), f8));
        }
        if (f8.frobenius(a) == a) ++fixed;
    }
    CHECK(fixed == 2);                                                        // it fixes exactly F_2
    const auto g = f8.galois_group();
    CHECK(g.order() == 3);                                                    // cyclic of order n
    CHECK(g.is_abelian());
    CHECK(g.is_transitive());                                                 // on the roots of f, which is irreducible
    CHECK(f8.multiplicative_order(f8.primitive_element()) == 7);

    const GaloisField f9(3, 2);
    CHECK(f9.size() == 9);
    CHECK(f9.galois_group().order() == 2);
    CHECK(f9.multiplicative_order(f9.primitive_element()) == 8);
    CHECK(GaloisField(5, 1).galois_group().order() == 1);
    CHECK(GaloisField(2, 4).galois_group().order() == 4);

    // F_2[x]/(x² + x + 1) is GF(4)
    const example::FiniteFieldCoefficients f2(std::make_shared<example::FiniteField>(2));
    const GaloisField f4(example::FiniteFieldPolynomial({f2.one(), f2.one(), f2.one()}, f2));
    CHECK(f4.size() == 4);
    CHECK(f4.toString(f4.element({1, 1})) == "a + 1");
    CHECK_THROWS_AS(GaloisField(example::FiniteFieldPolynomial({f2.one(), f2.zero(), f2.one()}, f2)), std::invalid_argument);   // x² + 1 = (x + 1)²
    CHECK_THROWS_AS(GaloisField(4, 2), std::invalid_argument);   // 4 is not prime
    CHECK_THROWS_AS(GaloisField(2, 30), std::invalid_argument);  // too many elements
}
