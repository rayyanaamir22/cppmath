#include "cppmath/numerics/quadrature.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace cppmath {
namespace numerics {

namespace {
void require_finite(double a, double b, const char* who) {
    if (!std::isfinite(a) || !std::isfinite(b))
        throw std::invalid_argument(std::string(who) + ": the bounds must be finite (use integrate for infinite ones)");
}

double checked(const RealFunction& f, double x, const char* who) {
    const double v = f(x);
    if (!std::isfinite(v))
        throw std::invalid_argument(std::string(who) + ": the integrand is not finite at x = " + std::to_string(x));
    return v;
}
} // namespace

// ---- fixed rules ------------------------------------------------------------------------------------------------

double trapezoid(const RealFunction& f, double a, double b, std::size_t n) {
    require_finite(a, b, "trapezoid");
    if (n < 1) throw std::invalid_argument("trapezoid: needs at least one panel");
    const double h = (b - a) / static_cast<double>(n);
    double sum = 0.5 * (checked(f, a, "trapezoid") + checked(f, b, "trapezoid"));
    for (std::size_t i = 1; i < n; ++i) sum += checked(f, a + h * static_cast<double>(i), "trapezoid");
    return h * sum;
}

double simpson(const RealFunction& f, double a, double b, std::size_t n) {
    require_finite(a, b, "simpson");
    if (n == 0 || n % 2 != 0) throw std::invalid_argument("simpson: needs an even, positive number of panels");
    const double h = (b - a) / static_cast<double>(n);
    double sum = checked(f, a, "simpson") + checked(f, b, "simpson");
    for (std::size_t i = 1; i < n; ++i) sum += (i % 2 ? 4 : 2) * checked(f, a + h * static_cast<double>(i), "simpson");
    return h / 3 * sum;
}

QuadratureRule gauss_legendre_rule(std::size_t n) {
    if (n == 0 || n > 500) throw std::invalid_argument("gauss_legendre_rule: n must be between 1 and 500");
    const double pi = std::acos(-1.0);
    QuadratureRule rule;
    rule.nodes.assign(n, 0);
    rule.weights.assign(n, 0);
    // The roots are symmetric about 0, so only the positive half is found; Tricomi's estimate
    // cos(π(i + 3/4)/(n + 1/2)) is close enough that Newton converges in a few steps.
    for (std::size_t i = 0; i < (n + 1) / 2; ++i) {
        double x = std::cos(pi * (static_cast<double>(i) + 0.75) / (static_cast<double>(n) + 0.5));
        double derivative = 0;
        for (int it = 0; it < 100; ++it) {
            // P_n(x) by (k + 1) P_{k+1} = (2k + 1) x P_k − k P_{k−1}; then P_n′ = n (x P_n − P_{n−1}) / (x² − 1).
            double p0 = 1, p1 = x;
            for (std::size_t k = 1; k < n; ++k) {
                const double p2 = ((2.0 * k + 1) * x * p1 - static_cast<double>(k) * p0) / (static_cast<double>(k) + 1);
                p0 = p1;
                p1 = p2;
            }
            derivative = static_cast<double>(n) * (x * p1 - p0) / (x * x - 1);
            const double step = p1 / derivative;
            x -= step;
            if (std::abs(step) <= 1e-16) break;
        }
        const double w = 2 / ((1 - x * x) * derivative * derivative);
        rule.nodes[i] = -x;   // ascending: the negative root first
        rule.nodes[n - 1 - i] = x;
        rule.weights[i] = rule.weights[n - 1 - i] = w;
    }
    return rule;
}

double gauss_legendre(const RealFunction& f, double a, double b, std::size_t n) {
    require_finite(a, b, "gauss_legendre");
    const QuadratureRule rule = gauss_legendre_rule(n);
    const double middle = 0.5 * (a + b), half = 0.5 * (b - a);
    double sum = 0;
    for (std::size_t i = 0; i < n; ++i) sum += rule.weights[i] * checked(f, middle + half * rule.nodes[i], "gauss_legendre");
    return half * sum;
}

// ---- adaptive Simpson -------------------------------------------------------------------------------------------

namespace {
struct SimpsonState {
    const RealFunction& f;
    std::size_t evaluations = 0;
    double error = 0;
    int max_depth;
    double eval(double x) {
        ++evaluations;
        return checked(f, x, "adaptive_simpson");
    }
};

// Simpson on [a, b] is `whole`, with f(a), f(m), f(b) known. Each level adds two evaluations, at the quarter points.
double simpson_step(SimpsonState& s, double a, double b, double fa, double fm, double fb, double whole, double tolerance,
                    int depth) {
    const double m = 0.5 * (a + b), lm = 0.5 * (a + m), rm = 0.5 * (m + b);
    const double flm = s.eval(lm), frm = s.eval(rm);
    const double left = (m - a) / 6 * (fa + 4 * flm + fm), right = (b - m) / 6 * (fm + 4 * frm + fb);
    const double delta = left + right - whole;
    // The halves' error is about delta / 15 (Simpson's error falls by 2⁴ = 16 per halving).
    if (std::abs(delta) <= 15 * tolerance || depth >= s.max_depth) {
        if (std::abs(delta) > 15 * tolerance)
            throw std::invalid_argument("adaptive_simpson: did not reach the tolerance within the maximum depth");
        s.error += std::abs(delta) / 15;
        return left + right + delta / 15;
    }
    return simpson_step(s, a, m, fa, flm, fm, left, tolerance / 2, depth + 1) +
           simpson_step(s, m, b, fm, frm, fb, right, tolerance / 2, depth + 1);
}
} // namespace

QuadratureResult adaptive_simpson(const RealFunction& f, double a, double b, double tolerance, int max_depth) {
    require_finite(a, b, "adaptive_simpson");
    if (a == b) return {0, 0, 0};
    SimpsonState s{f, 0, 0, max_depth};
    const double fa = s.eval(a), fb = s.eval(b), m = 0.5 * (a + b), fm = s.eval(m);
    const double whole = (b - a) / 6 * (fa + 4 * fm + fb);
    const double value = simpson_step(s, a, b, fa, fm, fb, whole, tolerance, 0);
    return {value, s.error, s.evaluations};
}

// ---- adaptive Gauss–Kronrod -------------------------------------------------------------------------------------

namespace {
struct Panel {
    double a, b, value, error;
    bool operator<(const Panel& o) const { return error < o.error; }   // a max-heap on the error: the worst on top
};

// G7–K15 on [a, b]. The Kronrod nodes include the Gauss nodes (every other one), so both values come from the same
// 15 evaluations.
Panel kronrod_panel(const RealFunction& f, double a, double b, std::size_t& evaluations) {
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
        const double sum = nodes[i] == 0.0 ? checked(f, middle, "gauss_kronrod")
                                           : checked(f, middle - half * nodes[i], "gauss_kronrod") +
                                                 checked(f, middle + half * nodes[i], "gauss_kronrod");
        evaluations += nodes[i] == 0.0 ? 1 : 2;
        k += kronrod[i] * sum;
        g += gauss[i] * sum;
    }
    return {a, b, k * half, std::abs((k - g) * half)};
}
} // namespace

QuadratureResult gauss_kronrod(const RealFunction& f, double a, double b, double tolerance, std::size_t max_panels) {
    require_finite(a, b, "gauss_kronrod");
    if (a == b) return {0, 0, 0};
    if (a > b) {
        QuadratureResult r = gauss_kronrod(f, b, a, tolerance, max_panels);
        r.value = -r.value;
        return r;
    }
    std::size_t evaluations = 0;
    std::vector<Panel> panels;   // a heap
    // A few panels to start, so a narrow feature in the middle of a long interval is less likely to be missed.
    constexpr int initial = 4;
    for (int i = 0; i < initial; ++i)
        panels.push_back(kronrod_panel(f, a + (b - a) * i / initial, a + (b - a) * (i + 1) / initial, evaluations));
    std::make_heap(panels.begin(), panels.end());
    for (;;) {
        // Re-summed every time: running totals updated by subtraction would accumulate cancellation error.
        double value = 0, error = 0;
        for (const Panel& p : panels) value += p.value, error += p.error;
        if (error <= tolerance * std::max(1.0, std::abs(value))) return {value, error, evaluations};
        std::pop_heap(panels.begin(), panels.end());
        const Panel worst = panels.back();
        panels.pop_back();
        const double middle = 0.5 * (worst.a + worst.b);
        if (panels.size() + 2 > max_panels || middle <= worst.a || middle >= worst.b)
            throw std::invalid_argument("gauss_kronrod: did not converge (error estimate " + std::to_string(error) +
                                        "); is the integral divergent, or the integrand very rough?");
        for (const Panel& p : {kronrod_panel(f, worst.a, middle, evaluations), kronrod_panel(f, middle, worst.b, evaluations)}) {
            panels.push_back(p);
            std::push_heap(panels.begin(), panels.end());
        }
    }
}

QuadratureResult integrate(const RealFunction& f, double a, double b, double tolerance) {
    if (std::isnan(a) || std::isnan(b)) throw std::invalid_argument("integrate: a bound is NaN");
    if (a == b) return {0, 0, 0};
    if (a > b) {
        QuadratureResult r = integrate(f, b, a, tolerance);
        r.value = -r.value;
        return r;
    }
    if (std::isfinite(a) && std::isfinite(b)) return gauss_kronrod(f, a, b, tolerance);
    // Infinite bounds become finite by a change of variables; the Jacobian dx/dt goes into the integrand. The new
    // integrand's ends (t → ±1) are never sampled, since Kronrod nodes avoid the ends of a panel.
    if (std::isinf(a) && std::isinf(b)) {   // x = t / (1 − t²), dx = (1 + t²) / (1 − t²)² dt
        const RealFunction g = [&](double t) {
            const double s = 1 - t * t;
            return f(t / s) * (1 + t * t) / (s * s);
        };
        return gauss_kronrod(g, -1, 1, tolerance);
    }
    if (std::isinf(b)) {   // [a, ∞): x = a + t / (1 − t), dx = dt / (1 − t)²
        const RealFunction g = [&](double t) { return f(a + t / (1 - t)) / ((1 - t) * (1 - t)); };
        return gauss_kronrod(g, 0, 1, tolerance);
    }
    // (−∞, b]: x = b − t / (1 − t)
    const RealFunction g = [&](double t) { return f(b - t / (1 - t)) / ((1 - t) * (1 - t)); };
    return gauss_kronrod(g, 0, 1, tolerance);
}

QuadratureResult integrate2d(const std::function<double(double, double)>& f, double ax, double bx, double ay, double by,
                             double tolerance) {
    std::size_t evaluations = 0;
    double inner_error = 0;
    // The inner integrals are computed more tightly than the outer, so their errors don't swamp its estimate.
    const RealFunction outer = [&](double x) {
        const QuadratureResult inner = integrate([&](double y) { return f(x, y); }, ay, by, tolerance / 10);
        evaluations += inner.evaluations;
        inner_error = std::max(inner_error, inner.error);
        return inner.value;
    };
    QuadratureResult r = integrate(outer, ax, bx, tolerance);
    // Each inner error is multiplied by the outer weights, which sum to the length of the x interval.
    const double width = std::isfinite(bx - ax) ? std::abs(bx - ax) : 1;
    r.error += inner_error * width;
    r.evaluations = evaluations;
    return r;
}

} // namespace numerics
} // namespace cppmath
