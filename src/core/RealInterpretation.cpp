#include "cppmath/core/RealInterpretation.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace cppmath {
namespace core {

namespace {
using Args = std::vector<double>;

double checked(double result, const char* what) {
    if (std::isnan(result)) throw std::invalid_argument(std::string(what) + ": result is undefined");
    return result;
}

// Reads the integer bounds [lo, hi] of a sum/prod and guards against loops that would never finish.
constexpr long long MAX_TERMS = 10000000;

struct IntRange { long long lo, hi; };

IntRange integer_range(const std::vector<double>& bounds, const char* what) {
    for (double v : bounds)
        // NaN fails the first test, +-infinity and huge values the second.
        if (v != std::floor(v) || std::fabs(v) > 1e15)
            throw std::invalid_argument(std::string(what) + ": bounds must be finite integers");
    IntRange r{static_cast<long long>(bounds[0]), static_cast<long long>(bounds[1])};
    if (r.hi >= r.lo && r.hi - r.lo >= MAX_TERMS)
        throw std::invalid_argument(std::string(what) + ": more than " + std::to_string(MAX_TERMS) + " terms");
    return r;
}

// One Gauss-Kronrod step on [a, b]: the 15-point value, and its difference from the embedded 7-point
// Gauss rule as an (over-cautious) error estimate.
struct Panel {
    double a, b, value, error;
    bool operator<(const Panel& o) const { return error < o.error; }   // the worst panel is the heap's top
};

using RealBody = std::function<double(const double&)>;

Panel gauss_kronrod(const RealBody& f, double a, double b) {
    static const double nodes[] = {0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
                                   0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
                                   0.586087235467691130294144691693013, 0.405845151377397166906606412076961,
                                   0.207784955007898467600689403773245, 0.0};
    static const double kronrod[] = {0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
                                     0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
                                     0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
                                     0.204432940075298892414161999234649, 0.209482141084727828012999174891714};
    static const double gauss[] = {0, 0.129484966168869693270611432679082, 0, 0.279705391489276667901467771423780,
                                   0, 0.381830050505118944950369775488975, 0, 0.417959183673469387755102040816327};
    const double middle = 0.5 * (a + b), half = 0.5 * (b - a);
    double k = 0, g = 0;
    for (int i = 0; i < 8; ++i) {
        const double sum = nodes[i] == 0.0 ? f(middle) : f(middle - half * nodes[i]) + f(middle + half * nodes[i]);
        k += kronrod[i] * sum;
        g += gauss[i] * sum;
    }
    return {a, b, k * half, std::fabs((k - g) * half)};
}

// Adaptive quadrature: keep splitting the panel with the largest error estimate.
double integrate(const RealBody& f, double a, double b) {
    if (!std::isfinite(a) || !std::isfinite(b)) throw std::invalid_argument("integral: the bounds must be finite");
    if (a == b) return 0.0;
    if (a > b) return -integrate(f, b, a);
    const int initial = 8;
    const std::size_t max_panels = 2000;   // several to start with, so a narrow peak is less likely to be missed
    std::vector<Panel> panels;   // a heap, worst panel first
    for (int i = 0; i < initial; ++i)
        panels.push_back(gauss_kronrod(f, a + (b - a) * i / initial, a + (b - a) * (i + 1) / initial));
    std::make_heap(panels.begin(), panels.end());
    for (;;) {
        // Re-summed each time: updating running totals would accumulate cancellation error.
        double value = 0, error = 0;
        for (const Panel& p : panels) {
            value += p.value;
            error += p.error;
        }
        if (!std::isfinite(value)) throw std::invalid_argument("integral: the integrand is not finite");
        if (error <= 1e-10 * std::max(1.0, std::fabs(value))) return value;
        std::pop_heap(panels.begin(), panels.end());
        const Panel worst = panels.back();
        panels.pop_back();
        const double middle = 0.5 * (worst.a + worst.b);
        if (panels.size() >= max_panels || middle <= worst.a || middle >= worst.b)
            throw std::invalid_argument("integral: did not converge");
        for (const Panel& half : {gauss_kronrod(f, worst.a, middle), gauss_kronrod(f, middle, worst.b)}) {
            panels.push_back(half);
            std::push_heap(panels.begin(), panels.end());
        }
    }
}

double factorial(double n) {
    if (n < 0 || n != std::floor(n)) throw std::invalid_argument("factorial: needs a non-negative integer");
    if (n > 170) throw std::invalid_argument("factorial: too large for a double (the limit is 170!)");
    double result = 1;
    for (double i = 2; i <= n; ++i) result *= i;
    return result;
}

Interpretation<double> build_real() {
    Interpretation<double> r([](double v) { return v; });
    r.define("add", [](const Args& a) { return a[0] + a[1]; });
    r.define("sub", [](const Args& a) { return a[0] - a[1]; });
    r.define("mul", [](const Args& a) { return a[0] * a[1]; });
    r.define("div", [](const Args& a) {
        if (a[1] == 0.0) throw std::invalid_argument("div: division by zero");
        return a[0] / a[1];
    });
    r.define("pow", [](const Args& a) { return checked(std::pow(a[0], a[1]), "pow"); });
    r.define("neg", [](const Args& a) { return -a[0]; });
    r.define("sin", [](const Args& a) { return std::sin(a[0]); });
    r.define("cos", [](const Args& a) { return std::cos(a[0]); });
    r.define("tan", [](const Args& a) { return std::tan(a[0]); });
    // The inverse functions take their principal values: asin, atan into [-pi/2, pi/2], acos into [0, pi].
    r.define("asin", [](const Args& a) {
        if (a[0] < -1.0 || a[0] > 1.0) throw std::invalid_argument("asin: argument must be in [-1, 1]");
        return std::asin(a[0]);
    });
    r.define("acos", [](const Args& a) {
        if (a[0] < -1.0 || a[0] > 1.0) throw std::invalid_argument("acos: argument must be in [-1, 1]");
        return std::acos(a[0]);
    });
    r.define("atan", [](const Args& a) { return std::atan(a[0]); });
    r.define("sinh", [](const Args& a) { return checked(std::sinh(a[0]), "sinh"); });
    r.define("cosh", [](const Args& a) { return checked(std::cosh(a[0]), "cosh"); });
    r.define("diff", [](const Args&) -> double {
        throw std::invalid_argument("diff: the derivative of an unknown function has no value until the differential "
                                    "equation is solved (diffeq::solve_ode)");
    });
    r.define("exp", [](const Args& a) { return std::exp(a[0]); });
    r.define("log", [](const Args& a) {
        if (a[0] <= 0.0) throw std::invalid_argument("log: argument must be positive");
        return std::log(a[0]);
    });
    r.define("sqrt", [](const Args& a) {
        if (a[0] < 0.0) throw std::invalid_argument("sqrt: argument must be non-negative");
        return std::sqrt(a[0]);
    });
    r.define("abs", [](const Args& a) { return std::fabs(a[0]); });
    // sum(i, lo, hi, body) = body(lo) + ... + body(hi), 0 if hi < lo; prod is the same with * and 1.
    r.define_binder("sum", [](const Args& bounds, const std::function<double(const double&)>& body) {
        IntRange range = integer_range(bounds, "sum");
        double acc = 0.0;
        for (long long k = range.lo; k <= range.hi; ++k) acc += body(static_cast<double>(k));
        return acc;
    });
    r.define_binder("prod", [](const Args& bounds, const std::function<double(const double&)>& body) {
        IntRange range = integer_range(bounds, "prod");
        double acc = 1.0;
        for (long long k = range.lo; k <= range.hi; ++k) acc *= body(static_cast<double>(k));
        return acc;
    });
    r.define_binder("integral", [](const Args& bounds, const std::function<double(const double&)>& body) {
        return integrate(body, bounds[0], bounds[1]);
    });
    r.define("factorial", [](const Args& a) { return factorial(a[0]); });
    r.define("inf", [](const Args&) { return std::numeric_limits<double>::infinity(); });
    r.define("pi", [](const Args&) { return 3.14159265358979323846; });
    r.define("e", [](const Args&) { return 2.71828182845904523536; });
    r.define("i", [](const Args&) -> double {
        throw std::invalid_argument("i: the imaginary unit is not a real number (evaluate it with core::evaluate_complex)");
    });
    return r;
}
} // namespace

const Interpretation<double>& real_interpretation() {
    static const Interpretation<double> interp = build_real();
    return interp;
}

double evaluate_real(const Expression& expr, const Environment<double>& env) {
    return evaluate<double>(expr, real_interpretation(), env);
}

} // namespace core
} // namespace cppmath
