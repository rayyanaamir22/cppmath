#include "cppmath/core/ComplexInterpretation.hpp"
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace cppmath {
namespace core {

namespace {
using C = std::complex<double>;
using Args = std::vector<C>;

C checked(C z, const char* what) {
    if (!std::isfinite(z.real()) || !std::isfinite(z.imag())) throw std::invalid_argument(std::string(what) + ": result is undefined");
    return z;
}

// -0 in either part made +0. Negation and products give -0 freely ((-1)(4 + 0i) is -4 - 0i), and on the branch
// cut along the negative reals its sign would choose the side: sqrt(-4 - 0i) is -2i. A real number is taken to
// have imaginary part +0, so that sqrt(-4) = 2i and log(-1) = πi, the principal values.
C unsigned_zero(C z) { return {z.real() + 0.0, z.imag() + 0.0}; }

// The value as a real number, or a throw if it has an imaginary part.
double real_part(C z, const char* what) {
    if (z.imag() != 0) throw std::invalid_argument(std::string(what) + ": needs a real number");
    return z.real();
}

// An integer exponent of modest size, if b is one: then the power is a product, exact for Gaussian integers.
bool small_integer(C b, long long& n) {
    if (b.imag() != 0 || b.real() != std::floor(b.real()) || std::fabs(b.real()) > 64) return false;
    n = static_cast<long long>(b.real());
    return true;
}

C power(C a, C b) {
    long long n = 0;
    if (small_integer(b, n)) {
        if (n < 0 && a == C(0)) throw std::invalid_argument("pow: 0 to a negative power");
        C result = 1, base = n < 0 ? C(1) / a : a;   // by squaring
        for (long long k = n < 0 ? -n : n; k > 0; k >>= 1) {
            if (k & 1) result *= base;
            base *= base;
        }
        return result;
    }
    if (a == C(0)) {
        if (b.real() > 0) return 0;
        throw std::invalid_argument("pow: 0 to a power whose real part isn't positive");
    }
    return checked(std::pow(unsigned_zero(a), b), "pow");
}

// The integer bounds of sum and prod, as over the reals.
std::pair<long long, long long> integer_bounds(const Args& bounds, const char* what) {
    long long lo = 0, hi = 0;
    for (int k = 0; k < 2; ++k) {
        const double v = real_part(bounds[k], what);
        if (v != std::floor(v) || std::fabs(v) > 1e15) throw std::invalid_argument(std::string(what) + ": bounds must be finite integers");
        (k == 0 ? lo : hi) = static_cast<long long>(v);
    }
    if (hi >= lo && hi - lo >= 10000000) throw std::invalid_argument(std::string(what) + ": more than 10000000 terms");
    return {lo, hi};
}

Interpretation<C> build_complex() {
    Interpretation<C> r([](double v) { return C(v); });
    r.define("add", [](const Args& a) { return a[0] + a[1]; });
    r.define("sub", [](const Args& a) { return a[0] - a[1]; });
    r.define("mul", [](const Args& a) { return a[0] * a[1]; });
    r.define("div", [](const Args& a) {
        if (a[1] == C(0)) throw std::invalid_argument("div: division by zero");
        return a[0] / a[1];
    });
    r.define("pow", [](const Args& a) { return power(a[0], a[1]); });
    r.define("neg", [](const Args& a) { return -a[0]; });
    r.define("sin", [](const Args& a) { return checked(std::sin(a[0]), "sin"); });
    r.define("cos", [](const Args& a) { return checked(std::cos(a[0]), "cos"); });
    r.define("tan", [](const Args& a) { return checked(std::tan(a[0]), "tan"); });
    r.define("asin", [](const Args& a) { return checked(std::asin(unsigned_zero(a[0])), "asin"); });
    r.define("acos", [](const Args& a) { return checked(std::acos(unsigned_zero(a[0])), "acos"); });
    r.define("atan", [](const Args& a) {
        if (a[0] == C(0, 1) || a[0] == C(0, -1)) throw std::invalid_argument("atan: undefined at ±i");
        return checked(std::atan(unsigned_zero(a[0])), "atan");
    });
    r.define("sinh", [](const Args& a) { return checked(std::sinh(a[0]), "sinh"); });
    r.define("cosh", [](const Args& a) { return checked(std::cosh(a[0]), "cosh"); });
    r.define("exp", [](const Args& a) { return checked(std::exp(a[0]), "exp"); });
    r.define("log", [](const Args& a) {
        if (a[0] == C(0)) throw std::invalid_argument("log: undefined at 0");
        return std::log(unsigned_zero(a[0]));
    });
    r.define("sqrt", [](const Args& a) { return std::sqrt(unsigned_zero(a[0])); });
    r.define("abs", [](const Args& a) { return C(std::abs(a[0])); });
    r.define("factorial", [](const Args& a) {
        const double n = real_part(a[0], "factorial");
        if (n < 0 || n != std::floor(n) || n > 170) throw std::invalid_argument("factorial: needs an integer from 0 to 170");
        double result = 1;
        for (double k = 2; k <= n; ++k) result *= k;
        return C(result);
    });
    r.define_binder("sum", [](const Args& bounds, const std::function<C(const C&)>& body) {
        const auto range = integer_bounds(bounds, "sum");
        C acc = 0;
        for (long long k = range.first; k <= range.second; ++k) acc += body(C(static_cast<double>(k)));
        return acc;
    });
    r.define_binder("prod", [](const Args& bounds, const std::function<C(const C&)>& body) {
        const auto range = integer_bounds(bounds, "prod");
        C acc = 1;
        for (long long k = range.first; k <= range.second; ++k) acc *= body(C(static_cast<double>(k)));
        return acc;
    });
    r.define("inf", [](const Args&) { return C(std::numeric_limits<double>::infinity()); });
    r.define("pi", [](const Args&) { return C(3.14159265358979323846); });
    r.define("e", [](const Args&) { return C(2.71828182845904523536); });
    r.define("i", [](const Args&) { return C(0, 1); });
    return r;
}
} // namespace

const Interpretation<C>& complex_interpretation() {
    static const Interpretation<C> interp = build_complex();
    return interp;
}

C evaluate_complex(const Expression& expr, const Environment<C>& env) { return evaluate<C>(expr, complex_interpretation(), env); }

} // namespace core
} // namespace cppmath
