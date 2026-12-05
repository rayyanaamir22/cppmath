// Case tables: finding which case of an identity holds by a table lookup (locate each parameter's cell, then index
// the table, like reading a Cayley table) against evaluating every case's condition until one is true.
#include "cppmath/core/Environment.hpp"
#include "cppmath/core/ValueInterpretation.hpp"
#include "cppmath/solve/identities.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <random>
#include <vector>

using namespace cppmath;

namespace {
volatile std::size_t sink;  // results are written here so the work can't be optimised away

struct Timing { double min, median; };

template <typename F>
Timing time_it(F&& f) {
    std::vector<double> ms;
    for (int run = 0; run < 15; ++run) {
        auto start = std::chrono::steady_clock::now();
        sink = f();
        auto stop = std::chrono::steady_clock::now();
        ms.push_back(std::chrono::duration<double, std::milli>(stop - start).count());
    }
    std::sort(ms.begin(), ms.end());
    return {ms.front(), ms[ms.size() / 2]};
}

int sign(double v, long long bp) { return v < bp ? -1 : (v > bp ? 1 : 0); }
} // namespace

int main() {
    auto start = std::chrono::steady_clock::now();
    const auto& book = solve::identities();
    auto stop = std::chrono::steady_clock::now();
    std::size_t cells = 0;
    for (const auto& id : book.all()) cells += id.cell_count();
    std::printf("compiling %zu identities (%zu cells, every one checked): %.2f ms, once\n", book.all().size(), cells,
                std::chrono::duration<double, std::milli>(stop - start).count());

    const solve::Identity* id = nullptr;
    for (const auto& i : book.all())
        if (i.source().name == "power equals a constant") id = &i;
    const auto& axes = id->source().axes;

    // Parameter values, with the special points (-1, 0, 1) mixed in as often as they come up in practice.
    const std::size_t n = 20000;
    std::mt19937 rng(7);
    std::uniform_int_distribution<int> pick(-6, 6);
    std::vector<std::pair<double, double>> ab(n);
    for (auto& p : ab) p = {pick(rng) / 2.0, pick(rng) / 2.0};

    const auto lookup = [&] {
        std::size_t acc = 0;
        for (const auto& p : ab) {
            const std::size_t ca = axes[0].locate([&](long long bp) { return sign(p.first, bp); });
            const std::size_t cb = axes[1].locate([&](long long bp) { return sign(p.second, bp); });
            acc += id->case_at(id->cell({ca, cb}));
        }
        return acc;
    };
    const auto evaluate = [&] {
        std::size_t acc = 0;
        for (const auto& p : ab) {
            core::Environment<core::Value> env;
            env.bind("a", core::Value::real(p.first));
            env.bind("b", core::Value::real(p.second));
            for (std::size_t c = 0; c < id->case_count(); ++c)
                if (core::evaluate_value(*id->condition(c), env).as_bool()) {
                    acc += c;
                    break;
                }
        }
        return acc;
    };
    if (lookup() != evaluate()) {
        std::printf("the two methods disagree\n");
        return 1;
    }
    const Timing t = time_it(lookup), e = time_it(evaluate);
    std::printf("a^u = b, %zu parameter pairs, 15 runs, milliseconds (min / median)\n", n);
    std::printf("table lookup   %8.3f / %8.3f\n", t.min, t.median);
    std::printf("evaluate cases %8.3f / %8.3f   lookup is %.0fx faster\n", e.min, e.median, e.median / t.median);
    return 0;
}
