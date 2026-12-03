/**
 * @file factor_rational.cpp
 * @brief Factoring over ℚ: square-free parts, factoring modulo p, Hensel lifting, recombination (Zassenhaus).
 */
#include "cppmath/algebra/factor_rational.hpp"
#include "cppmath/algebra/factor.hpp"
#include "cppmath/algebra/roots.hpp"
#include <algorithm>
#include <stdexcept>

namespace cppmath {
namespace algebra {

namespace {
using number_theory::BigInteger;
using number_theory::BigRational;
using Q = RationalPolynomial;
using Z = std::vector<BigInteger>;   // an integer polynomial, lowest degree first

// ---- F_p as a coefficient ring ------------------------------------------------------------------

struct Residue {
    long long v;
    bool operator==(const Residue& o) const { return v == o.v; }
};

// p is below 2^31, so a product of two residues fits a long long.
struct ModP {
    long long p;
    Residue zero() const { return {0}; }
    Residue one() const { return {1}; }
    Residue integer(int n) const { return {((n % p) + p) % p}; }
    bool is_zero(const Residue& a) const { return a.v == 0; }
    bool equal(const Residue& a, const Residue& b) const { return a.v == b.v; }
    Residue add(const Residue& a, const Residue& b) const { return {(a.v + b.v) % p}; }
    Residue sub(const Residue& a, const Residue& b) const { return {(a.v - b.v + p) % p}; }
    Residue mul(const Residue& a, const Residue& b) const { return {a.v * b.v % p}; }
    Residue neg(const Residue& a) const { return {(p - a.v) % p}; }
    Residue div(const Residue& a, const Residue& b) const {
        if (b.v == 0) throw std::invalid_argument("ModP: division by zero");
        long long t = 0, nt = 1, r = p, nr = b.v;   // extended Euclid for 1/b
        while (nr != 0) {
            const long long q = r / nr;
            t -= q * nt; std::swap(t, nt);
            r -= q * nr; std::swap(r, nr);
        }
        return mul(a, {(t % p + p) % p});
    }
    void require(const Residue&) const {}
    bool operator==(const ModP& o) const { return p == o.p; }
    int characteristic() const { return static_cast<int>(p); }
    Residue pth_root(const Residue& a) const { return a; }
    unsigned long long size() const { return static_cast<unsigned long long>(p); }
    Residue element(unsigned long long k) const { return {static_cast<long long>(k % size())}; }
};
using F = Polynomial<Residue, ModP>;

// ---- integer helpers ------------------------------------------------------------------------------

BigInteger mod(const BigInteger& a, const BigInteger& m) {   // in [0, m)
    BigInteger r = a % m;
    return r.sign() < 0 ? r + m : r;
}

BigInteger symmetric(const BigInteger& a, const BigInteger& m) {   // in (-m/2, m/2]
    BigInteger r = mod(a, m);
    return r + r > m ? r - m : r;
}

// 1/a mod m, for a coprime to m, by the extended Euclidean algorithm.
BigInteger inverse_mod(const BigInteger& a, const BigInteger& m) {
    BigInteger t(0), nt(1), r = m, nr = mod(a, m);
    while (!nr.is_zero()) {
        const BigInteger q = r / nr;
        t = t - q * nt; std::swap(t, nt);
        r = r - q * nr; std::swap(r, nr);
    }
    if (r != BigInteger(1)) throw std::invalid_argument("inverse_mod: not invertible");
    return mod(t, m);
}

void trim(Z& f) {
    while (!f.empty() && f.back().is_zero()) f.pop_back();
}

Z multiply(const Z& a, const Z& b) {
    if (a.empty() || b.empty()) return {};
    Z r(a.size() + b.size() - 1, BigInteger(0));
    for (std::size_t i = 0; i < a.size(); ++i)
        for (std::size_t j = 0; j < b.size(); ++j) r[i + j] += a[i] * b[j];
    trim(r);
    return r;
}

Z reduce(Z f, const BigInteger& m) {
    for (BigInteger& c : f) c = mod(c, m);
    trim(f);
    return f;
}

F to_mod_p(const Z& f, const ModP& ring) {
    std::vector<Residue> c;
    for (const BigInteger& k : f) c.push_back({mod(k, BigInteger(ring.p)).to_long_long()});
    return F(c, ring);
}

Z from_mod_p(const F& f) {
    Z c;
    for (const Residue& r : f.coefficients()) c.push_back(BigInteger(r.v));
    return c;
}

// The integer polynomial with the same roots: scaled by the lcm of the denominators, divided by the gcd of the
// numerators, and with a positive leading coefficient.
Z primitive_integer(const Q& f) {
    BigInteger lcm(1);
    for (const BigRational& c : f.coefficients()) lcm = lcm / gcd(lcm, c.denominator()) * c.denominator();
    Z z;
    BigInteger content(0);
    for (const BigRational& c : f.coefficients()) {
        z.push_back(c.numerator() * (lcm / c.denominator()));
        content = gcd(content, z.back());
    }
    if (z.back().sign() < 0) content = -content;
    for (BigInteger& c : z) c = c / content;
    return z;
}

Z primitive_part(Z f) {
    BigInteger content(0);
    for (const BigInteger& c : f) content = gcd(content, c);
    if (f.back().sign() < 0) content = -content;
    for (BigInteger& c : f) c = c / content;
    return f;
}

Q to_rational(const Z& f) {
    std::vector<BigRational> c(f.begin(), f.end());
    return Q(c);
}

// ---- Hensel lifting -------------------------------------------------------------------------------

// s, t with s a + t b = 1 over F_p, for coprime a and b.
std::pair<F, F> bezout(const F& a, const F& b) {
    const ModP& ring = a.ring();
    F r0 = a, r1 = b, s0 = F::constant(ring.one(), ring), s1 = F::zero(ring), t0 = F::zero(ring),
      t1 = F::constant(ring.one(), ring);
    while (!r1.is_zero()) {
        auto qr = r0.divmod(r1);
        r0 = std::move(r1); r1 = std::move(qr.second);
        F s = s0 - qr.first * s1; s0 = std::move(s1); s1 = std::move(s);
        F t = t0 - qr.first * t1; t0 = std::move(t1); t1 = std::move(t);
    }
    const F inverse = F::constant(ring.div(ring.one(), r0.leading()), ring);   // r0 is a nonzero constant
    return {s0 * inverse, t0 * inverse};
}

// f ≡ g h (mod p), f and g monic, g and h coprime mod p: returns (G, H) with f ≡ G H (mod p^k), G ≡ g and H ≡ h
// (mod p), G and H monic. One p-adic digit at a time: if f - G H = p^j e, correcting G by p^j σ and H by p^j τ with
// σ h + τ g ≡ e (mod p) removes that digit. Taking σ = t e mod g keeps deg σ < deg g, so G stays monic.
std::pair<Z, Z> hensel_lift(const Z& f, const F& g, const F& h, const ModP& ring, unsigned k) {
    const auto st = bezout(g, h);   // s g + t h = 1
    Z G = from_mod_p(g), H = from_mod_p(h);
    BigInteger pj(ring.p);          // p^j
    for (unsigned j = 1; j < k; ++j) {
        Z d = f;                    // f - G H, which p^j divides
        const Z gh = multiply(G, H);
        d.resize(std::max(d.size(), gh.size()), BigInteger(0));
        for (std::size_t i = 0; i < gh.size(); ++i) d[i] -= gh[i];
        for (BigInteger& c : d) c = c / pj;
        trim(d);
        const F e = to_mod_p(d, ring);
        const auto qr = (st.second * e).divmod(g);
        const F sigma = qr.second;                   // t e mod g
        const F tau = st.first * e + qr.first * h;   // = (e - σ h) / g
        const Z ds = from_mod_p(sigma), dt = from_mod_p(tau);
        G.resize(std::max(G.size(), ds.size()), BigInteger(0));
        H.resize(std::max(H.size(), dt.size()), BigInteger(0));
        for (std::size_t i = 0; i < ds.size(); ++i) G[i] += pj * ds[i];
        for (std::size_t i = 0; i < dt.size(); ++i) H[i] += pj * dt[i];
        trim(G);
        trim(H);
        pj *= BigInteger(ring.p);
    }
    return {G, H};
}

// ---- Zassenhaus -----------------------------------------------------------------------------------

std::vector<long long> small_primes() {
    std::vector<long long> primes;
    for (long long n = 3; primes.size() < 200; n += 2) {
        bool prime = true;
        for (long long d = 3; d * d <= n && prime; d += 2) prime = n % d != 0;
        if (prime) primes.push_back(n);
    }
    return primes;
}

// Every combination of `size` indices out of 0..n-1, in lexicographic order, passed to `visit` until it returns true.
template <class Visit>
bool combinations(std::size_t n, std::size_t size, Visit visit) {
    std::vector<std::size_t> pick(size);
    for (std::size_t i = 0; i < size; ++i) pick[i] = i;
    for (;;) {
        if (visit(pick)) return true;
        std::size_t i = size;
        while (i > 0 && pick[i - 1] == n - size + i - 1) --i;
        if (i == 0) return false;
        ++pick[i - 1];
        for (std::size_t j = i; j < size; ++j) pick[j] = pick[j - 1] + 1;
    }
}

// The irreducible factors over ℤ of f: primitive, square-free, of degree at least 1.
std::vector<Z> factor_square_free(Z f) {
    const std::size_t n = f.size() - 1;
    if (n == 1) return {f};

    // A prime that keeps the degree and square-freeness; of the first few, the one with the fewest factors mod p,
    // since recombination costs grow with that number.
    ModP best{0};
    std::vector<std::pair<F, unsigned>> best_factors;
    int tried = 0;
    for (long long p : small_primes()) {
        const ModP ring{p};
        if (mod(f.back(), BigInteger(p)).is_zero()) continue;
        const F fp = to_mod_p(f, ring);
        if (gcd(fp, fp.derivative()).degree() > 0) continue;
        auto parts = factor(fp);
        if (best.p == 0 || parts.size() < best_factors.size()) {
            best = ring;
            best_factors = std::move(parts);
        }
        if (++tried == 5 || best_factors.size() == 1) break;
    }
    if (best.p == 0) throw std::logic_error("factor_rational: no suitable prime");   // can't happen for square-free f
    if (best_factors.size() == 1) return {f};

    // Mignotte: a factor of f over ℤ has coefficients at most 2^n |f|_1, and lc(f) times it at most |lc| 2^n |f|_1.
    BigInteger norm(0);
    for (const BigInteger& c : f) norm += c.abs();
    const BigInteger bound = f.back().abs() * BigInteger(2).pow(static_cast<unsigned>(n)) * norm;
    unsigned k = 1;
    BigInteger modulus(best.p);
    while (modulus <= bound + bound) {
        modulus *= BigInteger(best.p);
        ++k;
    }

    // Lift f/lc ≡ g_1 g_2 ... g_r (mod p), splitting off one factor at a time.
    const BigInteger lc_inverse = inverse_mod(f.back(), modulus);
    Z target = f;
    for (BigInteger& c : target) c = mod(c * lc_inverse, modulus);   // monic mod p^k
    std::vector<Z> lifted;
    for (std::size_t i = 0; i + 1 < best_factors.size(); ++i) {
        F rest = F::constant(best.one(), best);
        for (std::size_t j = i + 1; j < best_factors.size(); ++j) rest = rest * best_factors[j].first;
        auto gh = hensel_lift(target, best_factors[i].first, rest, best, k);
        lifted.push_back(reduce(gh.first, modulus));
        target = reduce(gh.second, modulus);
    }
    lifted.push_back(target);

    // Recombine: lc times a product of lifted factors, in symmetric representatives, is lc times a true factor
    // whenever the subset is the right one, because its coefficients lie below the bound.
    std::vector<Z> found;
    for (std::size_t size = 1; 2 * size <= lifted.size();) {
        const bool split = combinations(lifted.size(), size, [&](const std::vector<std::size_t>& pick) {
            Z candidate{f.back()};
            for (std::size_t i : pick) candidate = reduce(multiply(candidate, lifted[i]), modulus);
            for (BigInteger& c : candidate) c = symmetric(c, modulus);
            trim(candidate);
            const Z g = primitive_part(candidate);
            const auto qr = to_rational(f).divmod(to_rational(g));
            if (!qr.second.is_zero()) return false;
            for (const BigRational& c : qr.first.coefficients())
                if (!c.is_integer()) return false;
            found.push_back(g);
            f = primitive_integer(qr.first);
            std::vector<Z> rest;
            for (std::size_t i = 0; i < lifted.size(); ++i)
                if (std::find(pick.begin(), pick.end(), i) == pick.end()) rest.push_back(lifted[i]);
            lifted = std::move(rest);
            return true;
        });
        if (!split) ++size;   // otherwise try the same size again on what is left
    }
    if (f.size() > 1) found.push_back(f);
    return found;
}
} // namespace

RationalPolynomial to_big_rational(const Polynomial<core::Rational>& f) {
    std::vector<BigRational> c;
    for (const core::Rational& k : f.coefficients()) c.emplace_back(BigInteger(k.num()), BigInteger(k.den()));
    return RationalPolynomial(c);
}

RationalFactorization factor_rational(const RationalPolynomial& f) {
    if (f.is_zero()) throw std::invalid_argument("factor_rational: the zero polynomial has no factorisation");
    RationalFactorization out{f.leading(), {}};
    for (const auto& part : square_free_factors(f))
        for (Z& g : factor_square_free(primitive_integer(part.first))) {
            Q q = to_rational(g);
            // f's leading coefficient is the unit times the factors' leading coefficients, each to its multiplicity
            for (unsigned m = 0; m < part.second; ++m) out.unit = out.unit / q.leading();
            out.factors.emplace_back(std::move(q), part.second);
        }
    // A canonical order: by degree, then multiplicity, then coefficients from the constant term up.
    std::sort(out.factors.begin(), out.factors.end(), [](const auto& a, const auto& b) {
        if (a.first.degree() != b.first.degree()) return a.first.degree() < b.first.degree();
        if (a.second != b.second) return a.second < b.second;
        const auto& x = a.first.coefficients();
        const auto& y = b.first.coefficients();
        return std::lexicographical_compare(x.begin(), x.end(), y.begin(), y.end());
    });
    return out;
}

RationalFactorization factor_rational(const Polynomial<core::Rational>& f) { return factor_rational(to_big_rational(f)); }

bool is_irreducible_rational(const RationalPolynomial& f) {
    const auto result = factor_rational(f);
    return result.factors.size() == 1 && result.factors[0].second == 1;
}

} // namespace algebra
} // namespace cppmath
