/**
 * @file root.cpp
 * @brief Numerical solver functions implementation.
 */
#include "cppmath/numerics/root.hpp"
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>

namespace cppmath {
namespace numerics {

double newton_sqrt(double x, double tolerance, int max_iterations) {
    if (x < 0) {
        // TODO: support complex numbers when added; it'll just be `\pm i * sqrt(x)`
        throw std::invalid_argument("Cannot compute square root of negative number");
    }
    if (x == 0) return 0;
    
    // Initial guess: x/2
    double guess = x / 2.0;
    
    // improve for max_iterations
    for (int i = 0; i < max_iterations; ++i) {
        double next_guess = 0.5 * (guess + x / guess);

        // if we enter the tolerance range, just return this
        if (std::abs(next_guess - guess) < tolerance) {
            return next_guess;
        }
        guess = next_guess;
    }
    
    // Return best approximation if max iterations reached (never reached tolerance)
    return guess;
}

double newton_cbrt(double x, double tolerance, int max_iterations) {
    if (x == 0) return 0;
    
    // Initial guess: x/3
    double guess = x / 3.0;
    
    for (int i = 0; i < max_iterations; ++i) {
        double next_guess = (2.0 * guess + x / (guess * guess)) / 3.0;
        if (std::abs(next_guess - guess) < tolerance) {
            return next_guess;
        }
        guess = next_guess;
    }
    
    return guess; // Return best approximation if max iterations reached
}

namespace {
void require_bracket(double fa, double fb, const char* what) {
    if (std::isnan(fa) || std::isnan(fb) || (fa > 0 && fb > 0) || (fa < 0 && fb < 0))
        throw std::invalid_argument(std::string(what) + ": f(a) and f(b) must differ in sign");
}
} // namespace

double bisect(const RealFunction& f, double a, double b, double tolerance) {
    if (!std::isfinite(a) || !std::isfinite(b)) throw std::invalid_argument("bisect: the interval must be finite");
    double fa = f(a);
    const double fb = f(b);
    require_bracket(fa, fb, "bisect");
    if (fa == 0) return a;
    if (fb == 0) return b;
    for (;;) {
        const double m = a + (b - a) / 2;
        if (std::fabs(b - a) <= tolerance * (1 + std::fabs(m)) || m == a || m == b) return m;
        const double fm = f(m);
        if (fm == 0) return m;
        if ((fm < 0) == (fa < 0)) { a = m; fa = fm; } else b = m;
    }
}

double brent(const RealFunction& f, double a, double b, double tolerance, int max_iterations) {
    double fa = f(a), fb = f(b);
    require_bracket(fa, fb, "brent");
    if (fa == 0) return a;
    if (fb == 0) return b;
    // b is the best guess so far, a the previous one, and c keeps the bracket: f(b) and f(c) differ in sign.
    // Brent (1973), as in Numerical Recipes' zbrent.
    double c = b, fc = fb, d = b - a, e = d;
    for (int iteration = 0; iteration < max_iterations; ++iteration) {
        if ((fb > 0 && fc > 0) || (fb < 0 && fc < 0)) { c = a; fc = fa; e = d = b - a; }
        if (std::fabs(fc) < std::fabs(fb)) {   // keep b the best of the bracket's ends
            a = b; b = c; c = a;
            fa = fb; fb = fc; fc = fa;
        }
        const double tol = 2 * std::numeric_limits<double>::epsilon() * std::fabs(b) + 0.5 * tolerance * (1 + std::fabs(b));
        const double half = 0.5 * (c - b);
        if (std::fabs(half) <= tol || fb == 0) return b;
        if (std::fabs(e) >= tol && std::fabs(fa) > std::fabs(fb)) {
            // interpolate: a secant through two points, or inverse quadratic interpolation through three
            double p, q;
            const double s = fb / fa;
            if (a == c) {
                p = 2 * half * s;
                q = 1 - s;
            } else {
                const double qq = fa / fc, r = fb / fc;
                p = s * (2 * half * qq * (qq - r) - (b - a) * (r - 1));
                q = (qq - 1) * (r - 1) * (s - 1);
            }
            if (p > 0) q = -q;
            p = std::fabs(p);
            // accept the step only if it stays well inside the bracket and shrinks faster than bisection would
            if (2 * p < std::min(3 * half * q - std::fabs(tol * q), std::fabs(e * q))) {
                e = d;
                d = p / q;
            } else {
                d = half;
                e = d;
            }
        } else {
            d = half;
            e = d;
        }
        a = b;
        fa = fb;
        b += std::fabs(d) > tol ? d : (half > 0 ? tol : -tol);
        fb = f(b);
    }
    throw std::invalid_argument("brent: no convergence after " + std::to_string(max_iterations) + " iterations");
}

double newton(const RealFunction& f, const RealFunction& derivative, double x0, double tolerance, int max_iterations) {
    double x = x0;
    for (int iteration = 0; iteration < max_iterations; ++iteration) {
        const double fx = f(x);
        if (fx == 0) return x;
        const double slope = derivative(x);
        if (slope == 0) throw std::invalid_argument("newton: the derivative is 0 at x = " + std::to_string(x));
        const double step = fx / slope;
        x -= step;
        if (!std::isfinite(x)) throw std::invalid_argument("newton: the iteration diverged");
        if (std::fabs(step) <= tolerance * (1 + std::fabs(x))) return x;
    }
    throw std::invalid_argument("newton: no convergence after " + std::to_string(max_iterations) + " iterations");
}

std::vector<std::pair<double, double>> sign_changes(const RealFunction& f, double a, double b, int samples) {
    if (!(a < b) || !std::isfinite(a) || !std::isfinite(b) || samples < 2)
        throw std::invalid_argument("sign_changes: needs a finite interval a < b and at least 2 samples");
    std::vector<std::pair<double, double>> out;
    double previous_x = a, previous = std::numeric_limits<double>::quiet_NaN();
    for (int i = 0; i < samples; ++i) {
        const double x = i + 1 == samples ? b : a + (b - a) * i / (samples - 1);
        double fx;
        try {
            fx = f(x);
        } catch (const std::exception&) {
            fx = std::numeric_limits<double>::quiet_NaN();   // undefined here (log of a negative, ...)
        }
        if (std::isnan(fx)) {
            previous = fx;
            continue;
        }
        if (fx == 0) out.emplace_back(x, x);
        else if (!std::isnan(previous) && previous != 0 && (previous < 0) != (fx < 0)) out.emplace_back(previous_x, x);
        previous_x = x;
        previous = fx;
    }
    return out;
}

} // namespace numerics
} // namespace cppmath
