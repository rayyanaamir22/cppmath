/**
 * @file GaloisGroup.cpp
 * @brief Galois groups over ℚ: discriminants and resolvents up to degree 5, Dedekind and Jordan beyond.
 */
#include "cppmath/abstract_algebra/galois/GaloisGroup.hpp"
#include "cppmath/abstract_algebra/field/FieldCoefficients.hpp"
#include "cppmath/abstract_algebra/field/FiniteField.hpp"
#include "cppmath/abstract_algebra/field/NumberField.hpp"
#include "cppmath/abstract_algebra/galois/SplittingAlgebra.hpp"
#include "cppmath/algebra/expression.hpp"
#include "cppmath/algebra/factor.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/algebra/resultant.hpp"
#include "cppmath/number_theory/prime.hpp"
#include <algorithm>
#include <memory>
#include <stdexcept>

namespace cppmath {
namespace abstract_algebra {

using algebra::RationalPolynomial;
using number_theory::BigInteger;
using number_theory::BigRational;

namespace {

BigInteger big_gcd(BigInteger a, BigInteger b) {
    a = a.abs();
    b = b.abs();
    while (!b.is_zero()) {
        BigInteger r = a % b;
        a = std::move(b);
        b = std::move(r);
    }
    return a;
}

// ⌊√n⌋ for n ≥ 0, by Newton's method from a power of 2 above the root.
BigInteger isqrt(const BigInteger& n) {
    if (n.sign() <= 0) return BigInteger(0);
    BigInteger x = BigInteger(2).pow(static_cast<unsigned>(n.bit_length() / 2 + 1));
    for (;;) {
        const BigInteger y = (x + n / x) / BigInteger(2);
        if (!(y < x)) return x;
        x = y;
    }
}

bool is_square(const BigInteger& n) {
    if (n.sign() < 0) return false;
    const BigInteger r = isqrt(n);
    return r * r == n;
}

bool is_square(const BigRational& q) { return is_square(q.numerator()) && is_square(q.denominator()); }

// f(x) monic with integer coefficients and the same roots up to a rational factor: d^n f(x/d)/lc(f), with d the lcm
// of the denominators of the monic f. The splitting field, and so the Galois group, are unchanged.
RationalPolynomial integer_monic(const RationalPolynomial& f) {
    const RationalPolynomial m = f.monic();
    BigInteger d(1);
    for (const BigRational& c : m.coefficients()) d = d * c.denominator() / big_gcd(d, c.denominator());
    const std::size_t n = static_cast<std::size_t>(m.degree());
    std::vector<BigRational> c(n + 1);
    for (std::size_t k = 0; k <= n; ++k) c[k] = m.coefficient(k) * BigRational(d.pow(static_cast<unsigned>(n - k)));
    return RationalPolynomial(std::move(c));
}

std::string text(const BigRational& q) { return q.toString(); }

std::string text(const RationalPolynomial& p, const std::string& var = "x") { return core::pretty(*algebra::to_expression(p, var)); }

PermutationGroup named(std::size_t n, std::vector<std::vector<std::vector<std::size_t>>> generators, const std::string& name) {
    std::vector<Permutation> g;
    for (const auto& cycles : generators) g.push_back(Permutation::from_cycles(n, cycles));
    return PermutationGroup(n, std::move(g), name);
}

PermutationGroup representative(const std::string& name) {
    if (name == "C1") return PermutationGroup(1, {}, "C1");
    if (name == "C2") return named(2, {{{0, 1}}}, "C2");
    if (name == "A3") return named(3, {{{0, 1, 2}}}, "A3");
    if (name == "S3") return named(3, {{{0, 1, 2}}, {{0, 1}}}, "S3");
    if (name == "C4") return named(4, {{{0, 1, 2, 3}}}, "C4");
    if (name == "V4") return named(4, {{{0, 1}, {2, 3}}, {{0, 2}, {1, 3}}}, "V4");
    if (name == "D4") return named(4, {{{0, 1, 2, 3}}, {{1, 3}}}, "D4");
    if (name == "A4") return named(4, {{{0, 1, 2}}, {{1, 2, 3}}}, "A4");
    if (name == "S4") return named(4, {{{0, 1, 2, 3}}, {{0, 1}}}, "S4");
    if (name == "C5") return named(5, {{{0, 1, 2, 3, 4}}}, "C5");
    if (name == "D5") return named(5, {{{0, 1, 2, 3, 4}}, {{1, 4}, {2, 3}}}, "D5");
    if (name == "F20") return named(5, {{{0, 1, 2, 3, 4}}, {{1, 2, 4, 3}}}, "F20");   // x ↦ x + 1 and x ↦ 2x mod 5
    if (name == "A5") return named(5, {{{0, 1, 2}}, {{0, 1, 2, 3, 4}}}, "A5");
    if (name == "S5") return named(5, {{{0, 1, 2, 3, 4}}, {{0, 1}}}, "S5");
    throw std::logic_error("galois_group: no representative for " + name);
}

void finish(GaloisGroup& g, const std::string& name) {
    g.name = name;
    g.group = representative(name);
    g.order = BigInteger(static_cast<long long>(g.group->elements().size()));
    g.proven = true;
    g.solvable = g.group->is_solvable();
}

// The rational roots of a polynomial over ℚ, from its linear factors.
std::vector<BigRational> rational_roots(const RationalPolynomial& p) {
    std::vector<BigRational> out;
    for (const auto& [factor, multiplicity] : algebra::factor_rational(p).factors)
        if (factor.degree() == 1) out.push_back(-factor.coefficient(0) / factor.coefficient(1));
    return out;
}

bool square_free(const RationalPolynomial& p) { return algebra::gcd(p, p.derivative()).degree() == 0; }

// Whether x² + bx + c splits over ℚ(√D): its discriminant δ is 0, a square, or a square times D.
bool splits_over(const BigRational& delta, const BigRational& D) {
    return delta.sign() == 0 || is_square(delta) || is_square(delta * D);
}

void degree_four(const RationalPolynomial& f, GaloisGroup& g, bool square) {
    const BigRational a = f.coefficient(3), b = f.coefficient(2), c = f.coefficient(1), d = f.coefficient(0);
    // The resolvent cubic, with roots θ₁ = r₁r₂ + r₃r₄, θ₂ = r₁r₃ + r₂r₄, θ₃ = r₁r₄ + r₂r₃ (it has the same discriminant
    // as f, so it is square-free).
    const RationalPolynomial cubic({-(a * a * d - BigRational(4) * b * d + c * c), a * c - BigRational(4) * d, -b, BigRational(1)});
    const auto roots = rational_roots(cubic);
    g.reasons.push_back("The resolvent cubic is " + text(cubic, "y") + ", with " + std::to_string(roots.size()) + " rational root" +
                        (roots.size() == 1 ? "" : "s") + ".");
    if (roots.empty()) {
        g.reasons.push_back(std::string("It is irreducible, so 3 divides |G| and G is A4 or S4; the discriminant ") +
                            (square ? "is a square, so G = A4." : "is not a square, so G = S4."));
        return finish(g, square ? "A4" : "S4");
    }
    if (roots.size() == 3) {
        g.reasons.push_back("It splits completely, so G fixes each of θ₁, θ₂, θ₃ and G = V4.");
        return finish(g, "V4");
    }
    const BigRational& theta = roots.front();
    const BigRational d1 = theta * theta - BigRational(4) * d, d2 = a * a - BigRational(4) * (b - theta);
    const bool c4 = splits_over(d1, g.discriminant) && splits_over(d2, g.discriminant);
    g.reasons.push_back("One rational root θ = " + text(theta) + ", so G is D4 or C4. Kappe–Warren: x² − θx + d and x² + ax + (b − θ) " +
                        (c4 ? "both split" : "do not both split") + " over ℚ(√D), so G = " + (c4 ? "C4." : "D4."));
    finish(g, c4 ? "C4" : "D4");
}

// θ = (x₀x₁ + x₁x₂ + x₂x₃ + x₃x₄ + x₄x₀ − x₀x₂ − x₂x₄ − x₄x₁ − x₁x₃ − x₃x₀)². The inner sum is fixed by i ↦ i + 1 and
// i ↦ −i, and changes sign under i ↦ 2i (which swaps neighbours with points two apart), so its square is fixed by
// F₂₀ = {i ↦ ai + b}, and its orbit under S₅ has 120/20 = 6 elements.
SplittingAlgebra::Element frobenius_invariant(const SplittingAlgebra& A) {
    SplittingAlgebra::Element phi;
    for (std::size_t i = 0; i < 5; ++i) {
        SplittingAlgebra::Monomial near(5, 0), far(5, 0);
        near[i] += 1;
        near[(i + 1) % 5] += 1;
        far[i] += 1;
        far[(i + 2) % 5] += 1;
        phi = A.add(phi, SplittingAlgebra::Element{{near, BigRational(1)}});
        phi = A.subtract(phi, SplittingAlgebra::Element{{far, BigRational(1)}});
    }
    // The square as a polynomial, not reduced in A: the orbit is taken over polynomials.
    SplittingAlgebra::Element square;
    for (const auto& [ma, ca] : phi)
        for (const auto& [mb, cb] : phi) {
            SplittingAlgebra::Monomial m(5);
            for (std::size_t i = 0; i < 5; ++i) m[i] = ma[i] + mb[i];
            square = A.add(square, SplittingAlgebra::Element{{m, ca * cb}});
        }
    return square;
}

// ∏_{i≠j} (y − αᵢ − 2αⱼ) for monic f, by interpolation through n(n − 1) + 1 values. At y = c,
// res(f(x), f((c − x)/2)) = ∏ᵢ ∏ⱼ ((c − αᵢ)/2 − αⱼ) = 2^(−n²) ∏_{i,j} (c − αᵢ − 2αⱼ), and the terms with i = j multiply to
// ∏ᵢ (c − 3αᵢ) = 3ⁿ f(c/3), which is not zero because an irreducible f of degree n ≥ 2 has no rational root.
RationalPolynomial pair_resolvent(const RationalPolynomial& f) {
    const std::size_t n = static_cast<std::size_t>(f.degree());
    const BigRational half(BigInteger(1), BigInteger(2));
    const BigRational scale = BigRational(BigInteger(2).pow(static_cast<unsigned>(n * n))) / BigRational(BigInteger(3).pow(static_cast<unsigned>(n)));
    std::vector<std::pair<BigRational, BigRational>> points;
    for (std::size_t k = 0; k <= n * (n - 1); ++k) {
        const BigRational c(static_cast<long long>(k));
        const RationalPolynomial shifted = f.compose(RationalPolynomial({c * half, -half}));
        const BigRational third = c / BigRational(3);
        points.emplace_back(c, scale * algebra::resultant(f, shifted) / f(third));
    }
    return algebra::interpolate(points, algebra::NumberRing<BigRational>());
}

// The polynomial whose roots are β(αᵢ) = αᵢ² + cαᵢ, if it has degree n (β generates ℚ(α)); otherwise nothing.
std::optional<RationalPolynomial> tschirnhaus(const RationalPolynomial& f, long long c) {
    const NumberField K(f);
    const RationalPolynomial beta({BigRational(0), BigRational(c), BigRational(1)});
    RationalPolynomial m = K.minimal_polynomial(K.element(beta));
    if (m.degree() != f.degree()) return std::nullopt;
    return integer_monic(m);
}

void degree_five(const RationalPolynomial& f, GaloisGroup& g, bool square) {
    RationalPolynomial h = f;
    for (long long attempt = 0; attempt < 20; ++attempt) {
        const std::size_t mark = g.reasons.size();   // a retry drops what this attempt said
        if (attempt > 0) {
            const auto changed = tschirnhaus(f, attempt);
            if (!changed) continue;
            h = *changed;
        }
        const SplittingAlgebra A(h);
        const RationalPolynomial sextic = A.resolvent(frobenius_invariant(A));
        if (!square_free(sextic)) continue;
        if (attempt > 0)
            g.reasons.push_back("The resolvents of f have repeated roots, so f is replaced by " + text(h) +
                                ", whose roots are αᵢ² + " + std::to_string(attempt) + "αᵢ (same splitting field).");
        const auto roots = rational_roots(sextic);
        g.reasons.push_back("The sextic resolvent of the F20-invariant θ is " + text(sextic, "y") + ", with " +
                            (roots.empty() ? "no rational root" : "the rational root " + text(roots.front())) + ".");
        if (roots.empty()) {
            g.reasons.push_back(std::string("So G is not in F20; the transitive groups left are A5 and S5, and the discriminant ") +
                                (square ? "is a square, so G = A5." : "is not a square, so G = S5."));
            return finish(g, square ? "A5" : "S5");
        }
        if (!square) {
            g.reasons.push_back("So G ⊆ F20, and the discriminant is not a square, so G = F20 (D5 and C5 lie in A5).");
            return finish(g, "F20");
        }
        const RationalPolynomial pairs = pair_resolvent(h);
        if (!square_free(pairs)) {
            g.reasons.resize(mark);
            continue;
        }
        std::vector<std::size_t> sizes;
        for (const auto& [factor, multiplicity] : algebra::factor_rational(pairs).factors)
            sizes.push_back(static_cast<std::size_t>(factor.degree()));
        const bool c5 = std::all_of(sizes.begin(), sizes.end(), [](std::size_t s) { return s == 5; });
        std::string list;
        for (std::size_t s : sizes) list += (list.empty() ? "" : ", ") + std::to_string(s);
        g.reasons.push_back("So G ⊆ F20 ∩ A5 = D5. The resolvent of x₀ + 2x₁ (degree 20) factors into degrees " + list +
                            ", the orbits of G on ordered pairs of roots, so G = " + (c5 ? "C5." : "D5."));
        return finish(g, c5 ? "C5" : "D5");
    }
    throw std::logic_error("galois_group: no Tschirnhaus transformation gave square-free resolvents");
}

// The element of G a cycle type gives by taking a power: a q-cycle, when exactly one cycle has length divisible by q
// and that length is q (q prime). Raising to the lcm of the other lengths, which is prime to q, leaves just that cycle.
bool gives_prime_cycle(const CycleType& type, std::size_t q) {
    std::size_t divisible = 0, exact = 0;
    for (std::size_t len : type) {
        if (len % q == 0) ++divisible;
        if (len == q) ++exact;
    }
    return divisible == 1 && exact == 1;
}

bool is_prime_number(std::size_t p) { return number_theory::is_prime(static_cast<unsigned long long>(p)); }

BigInteger factorial(std::size_t n) {
    BigInteger out(1);
    for (std::size_t k = 2; k <= n; ++k) out = out * BigInteger(static_cast<long long>(k));
    return out;
}

void large_degree(GaloisGroup& g, bool square) {
    const std::size_t n = g.degree;
    std::size_t total = 0, split = 0;
    for (const auto& [type, count] : g.cycle_types) {
        total += count;
        if (type.size() == n) split += count;
    }
    bool primitive = is_prime_number(n);
    std::string why_primitive = primitive ? "n = " + std::to_string(n) + " is prime" : "";
    bool transposition = false, small_cycle = false;
    std::size_t small_prime = 0;
    for (const auto& [type, count] : g.cycle_types) {
        for (std::size_t p = n / 2 + 1; p <= n && !primitive; ++p)
            if (is_prime_number(p) && gives_prime_cycle(type, p)) {
                primitive = true;
                why_primitive = "G contains a " + std::to_string(p) + "-cycle, and " + std::to_string(p) + " > n/2";
            }
        transposition = transposition || gives_prime_cycle(type, 2);
        for (std::size_t p = 3; p + 3 <= n && !small_cycle; ++p)
            if (is_prime_number(p) && gives_prime_cycle(type, p)) {
                small_cycle = true;
                small_prime = p;
            }
    }
    const std::string Sn = "S" + std::to_string(n), An = "A" + std::to_string(n);
    const auto settle = [&](const std::string& name, BigInteger order) {
        g.name = name;
        g.order = std::move(order);
        g.proven = true;
        g.solvable = false;   // Aₙ and Sₙ are not solvable for n ≥ 5
        if (n <= 9) g.group = name[0] == 'S' ? PermutationGroup::symmetric(n) : PermutationGroup::alternating(n);
    };
    if (primitive && transposition) {
        g.reasons.push_back("G is primitive (" + why_primitive + ") and contains a transposition, so G = " + Sn + " (Jordan).");
        return settle(Sn, factorial(n));
    }
    if (primitive && small_cycle) {
        g.reasons.push_back("G is primitive (" + why_primitive + ") and contains a " + std::to_string(small_prime) + "-cycle with " +
                            std::to_string(small_prime) + " ≤ n − 3, so G ⊇ " + An + " (Jordan); the discriminant " +
                            (square ? "is a square, so G = " + An + "." : "is not a square, so G = " + Sn + "."));
        return settle(square ? An : Sn, square ? factorial(n) / BigInteger(2) : factorial(n));
    }
    g.name = "unknown";
    g.order = BigInteger(0);
    g.proven = false;
    std::string estimate = split == 0 ? "f never split completely, so |G| is probably large"
                                      : "f split completely mod " + std::to_string(split) + " of " + std::to_string(total) +
                                            " primes, so |G| is probably about " + std::to_string((total + split / 2) / split);
    g.reasons.push_back("No cycle type proved that G contains " + An + ", so G is probably a smaller transitive group (" +
                        std::string(square ? "inside " + An : "not inside " + An) + "). By Chebotarev, " + estimate + ".");
}

} // namespace

std::map<CycleType, std::size_t> frobenius_cycle_types(const RationalPolynomial& f, std::size_t primes) {
    if (f.degree() < 1) throw std::invalid_argument("frobenius_cycle_types: the polynomial must have degree at least 1");
    const RationalPolynomial g = integer_monic(f);
    const BigRational D = algebra::discriminant(g);
    if (D.sign() == 0) throw std::invalid_argument("frobenius_cycle_types: the polynomial has a repeated root");
    const BigInteger disc = D.numerator();   // an integer, since g is monic with integer coefficients
    std::map<CycleType, std::size_t> out;
    std::size_t used = 0;
    for (unsigned long long p = 2; used < primes; p = number_theory::next_prime(p)) {
        const BigInteger P(static_cast<long long>(p));
        if ((disc % P).is_zero()) continue;   // p ramifies, or f mod p has a repeated factor
        const example::FiniteFieldCoefficients ring(std::make_shared<example::FiniteField>(static_cast<int>(p)));
        std::vector<example::FiniteFieldElement> c;
        for (const BigRational& a : g.coefficients()) {
            long long r = (a.numerator() % P).to_long_long();
            if (r < 0) r += static_cast<long long>(p);
            c.push_back(ring.integer(static_cast<int>(r)));
        }
        const example::FiniteFieldPolynomial fp(std::move(c), ring);
        CycleType type;
        for (const auto& [product, d] : algebra::distinct_degree_factors(fp))
            type.insert(type.end(), static_cast<std::size_t>(product.degree()) / d, d);
        std::sort(type.rbegin(), type.rend());
        ++out[type];
        ++used;
    }
    return out;
}

GaloisGroup galois_group(const RationalPolynomial& f) {
    if (f.degree() < 1 || !algebra::is_irreducible_rational(f))
        throw std::invalid_argument("galois_group: the polynomial must be irreducible over ℚ");
    GaloisGroup g;
    g.degree = static_cast<std::size_t>(f.degree());
    g.discriminant = algebra::discriminant(f);
    const RationalPolynomial h = integer_monic(f);
    const bool square = is_square(g.discriminant);
    if (g.degree >= 3)
        g.reasons.push_back("The discriminant is " + text(g.discriminant) + (square ? ", a square, so G ⊆ A" : ", not a square, so G ⊄ A") +
                            std::to_string(g.degree) + ".");
    g.cycle_types = frobenius_cycle_types(h, g.degree <= 5 ? 100 : 200);
    switch (g.degree) {
    case 1:
        g.reasons.push_back("A linear polynomial has its root in ℚ: G is trivial.");
        finish(g, "C1");
        break;
    case 2:
        g.reasons.push_back("An irreducible quadratic: ℚ(√D) has degree 2, so G = C2.");
        finish(g, "C2");
        break;
    case 3:
        g.reasons.push_back(std::string("G is a transitive subgroup of S3: ") + (square ? "A3." : "S3."));
        finish(g, square ? "A3" : "S3");
        break;
    case 4: degree_four(h, g, square); break;
    case 5: degree_five(h, g, square); break;
    default: large_degree(g, square); break;
    }
    return g;
}

GaloisGroup galois_group(const algebra::Polynomial<core::Rational>& f) { return galois_group(algebra::to_big_rational(f)); }

} // namespace abstract_algebra
} // namespace cppmath
