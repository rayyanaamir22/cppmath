#include "cppmath/numerics/ode.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace cppmath {
namespace numerics {

using linalg::Vector;

Vector Trajectory::at(double t) const {
    const bool forward = times.size() < 2 || times.back() > times.front();
    const double lo = forward ? times.front() : times.back(), hi = forward ? times.back() : times.front();
    if (t < lo || t > hi) throw std::out_of_range("Trajectory::at: t is outside the integrated interval");
    if (times.size() == 1) return states[0];
    // The step [times[i], times[i+1]] containing t, by binary search in the direction of integration.
    std::size_t i;
    if (forward) i = static_cast<std::size_t>(std::upper_bound(times.begin(), times.end(), t) - times.begin());
    else i = static_cast<std::size_t>(std::upper_bound(times.begin(), times.end(), t, std::greater<double>()) - times.begin());
    i = std::min(std::max<std::size_t>(i, 1), times.size() - 1) - 1;
    const double h = times[i + 1] - times[i];
    const double s = (t - times[i]) / h;
    // Cubic Hermite basis on [0, 1]
    const double h00 = (1 + 2 * s) * (1 - s) * (1 - s), h10 = s * (1 - s) * (1 - s);
    const double h01 = s * s * (3 - 2 * s), h11 = s * s * (s - 1);
    return states[i] * h00 + derivatives[i] * (h10 * h) + states[i + 1] * h01 + derivatives[i + 1] * (h11 * h);
}

namespace {

void record(Trajectory& out, double t, const Vector& y, const Vector& dy) {
    out.times.push_back(t);
    out.states.push_back(y);
    out.derivatives.push_back(dy);
}

// Fixed steps of a one-step method; `step` advances (t, y, F(t, y)) by h and returns the new state.
template <class Step>
Trajectory fixed(const OdeFunction& f, double t0, const Vector& y0, double t1, std::size_t steps, Step step) {
    if (steps == 0) throw std::invalid_argument("ode: at least one step is needed");
    Trajectory out;
    const double h = (t1 - t0) / static_cast<double>(steps);
    Vector y = y0, dy = f(t0, y0);
    out.evaluations = 1;
    record(out, t0, y, dy);
    for (std::size_t n = 0; n < steps; ++n) {
        const double t = t0 + static_cast<double>(n) * h;
        y = step(t, y, dy, h, out.evaluations);
        const double tn = n + 1 == steps ? t1 : t0 + static_cast<double>(n + 1) * h;   // land exactly on t1
        dy = f(tn, y);
        ++out.evaluations;
        record(out, tn, y, dy);
    }
    return out;
}

} // namespace

Trajectory euler(const OdeFunction& f, double t0, const Vector& y0, double t1, std::size_t steps) {
    return fixed(f, t0, y0, t1, steps,
                 [](double, const Vector& y, const Vector& dy, double h, std::size_t&) { return y + dy * h; });
}

Trajectory rk4(const OdeFunction& f, double t0, const Vector& y0, double t1, std::size_t steps) {
    return fixed(f, t0, y0, t1, steps, [&f](double t, const Vector& y, const Vector& k1, double h, std::size_t& evals) {
        const Vector k2 = f(t + h / 2, y + k1 * (h / 2));
        const Vector k3 = f(t + h / 2, y + k2 * (h / 2));
        const Vector k4 = f(t + h, y + k3 * h);
        evals += 3;
        return y + (k1 + k2 * 2 + k3 * 2 + k4) * (h / 6);
    });
}

Trajectory dormand_prince(const OdeFunction& f, double t0, const Vector& y0, double t1, const AdaptiveOptions& options) {
    if (!(options.rtol > 0) || !(options.atol > 0)) throw std::invalid_argument("dormand_prince: tolerances must be positive");
    // The Butcher tableau of Dormand and Prince (1980).
    static const double c2 = 1.0 / 5, c3 = 3.0 / 10, c4 = 4.0 / 5, c5 = 8.0 / 9;
    static const double a21 = 1.0 / 5;
    static const double a31 = 3.0 / 40, a32 = 9.0 / 40;
    static const double a41 = 44.0 / 45, a42 = -56.0 / 15, a43 = 32.0 / 9;
    static const double a51 = 19372.0 / 6561, a52 = -25360.0 / 2187, a53 = 64448.0 / 6561, a54 = -212.0 / 729;
    static const double a61 = 9017.0 / 3168, a62 = -355.0 / 33, a63 = 46732.0 / 5247, a64 = 49.0 / 176, a65 = -5103.0 / 18656;
    static const double b1 = 35.0 / 384, b3 = 500.0 / 1113, b4 = 125.0 / 192, b5 = -2187.0 / 6784, b6 = 11.0 / 84;
    // b - b*, the difference from the embedded fourth-order weights: the error estimate's coefficients.
    static const double e1 = 71.0 / 57600, e3 = -71.0 / 16695, e4 = 71.0 / 1920, e5 = -17253.0 / 339200, e6 = 22.0 / 525,
                        e7 = -1.0 / 40;

    Trajectory out;
    const double direction = t1 >= t0 ? 1.0 : -1.0;
    Vector y = y0, k1 = f(t0, y0);
    out.evaluations = 1;
    record(out, t0, y, k1);
    if (t1 == t0) return out;

    // The RMS of the components of v, each measured against atol + rtol |y|.
    auto scaled_norm = [&](const Vector& v, const Vector& a, const Vector& b) {
        double sum = 0;
        for (std::size_t i = 0; i < v.size(); ++i) {
            const double scale = options.atol + options.rtol * std::max(std::fabs(a[i]), std::fabs(b[i]));
            sum += (v[i] / scale) * (v[i] / scale);
        }
        return v.size() ? std::sqrt(sum / static_cast<double>(v.size())) : 0.0;
    };

    double h = options.initial_step;
    if (h <= 0) {   // a step that changes Y by about 1% of its own scale
        const double d0 = scaled_norm(y, y, y), d1 = scaled_norm(k1, y, y);
        h = (d0 < 1e-5 || d1 < 1e-5) ? 1e-6 : 0.01 * d0 / d1;
    }
    h = std::min({h, options.max_step, std::fabs(t1 - t0)}) * direction;

    double t = t0;
    std::size_t accepted = 0;
    while ((t1 - t) * direction > 0) {
        if (accepted++ >= options.max_steps) throw std::runtime_error("dormand_prince: too many steps");
        if ((t + h - t1) * direction > 0) h = t1 - t;   // don't step past the end
        const Vector k2 = f(t + c2 * h, y + k1 * (h * a21));
        const Vector k3 = f(t + c3 * h, y + (k1 * a31 + k2 * a32) * h);
        const Vector k4 = f(t + c4 * h, y + (k1 * a41 + k2 * a42 + k3 * a43) * h);
        const Vector k5 = f(t + c5 * h, y + (k1 * a51 + k2 * a52 + k3 * a53 + k4 * a54) * h);
        const Vector k6 = f(t + h, y + (k1 * a61 + k2 * a62 + k3 * a63 + k4 * a64 + k5 * a65) * h);
        const Vector next = y + (k1 * b1 + k3 * b3 + k4 * b4 + k5 * b5 + k6 * b6) * h;
        const Vector k7 = f(t + h, next);   // first same as last: the next step's k1 if this one is accepted
        out.evaluations += 6;
        const Vector error = (k1 * e1 + k3 * e3 + k4 * e4 + k5 * e5 + k6 * e6 + k7 * e7) * h;
        const double err = scaled_norm(error, y, next);

        const double factor = err == 0 ? 5.0 : std::min(5.0, std::max(0.2, 0.9 * std::pow(err, -0.2)));
        if (err <= 1) {
            t = (t + h - t1) * direction >= 0 ? t1 : t + h;
            y = next;
            k1 = k7;
            record(out, t, y, k1);
        } else {
            ++out.rejected;
            --accepted;
        }
        h = direction * std::min(std::fabs(h) * factor, options.max_step);
        if (std::fabs(h) < 1e-14 * std::max(1.0, std::fabs(t)))
            throw std::runtime_error("dormand_prince: the step size underflowed near t = " + std::to_string(t) +
                                     " (a singularity, or a stiff equation)");
    }
    return out;
}

} // namespace numerics
} // namespace cppmath
