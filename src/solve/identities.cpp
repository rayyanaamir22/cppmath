#include "cppmath/solve/identities.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Environment.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/ValueInterpretation.hpp"
#include "cppmath/core/parse/LatexParser.hpp"
#include <cmath>
#include <set>
#include <stdexcept>

namespace cppmath {
namespace solve {

// ---- axes ---------------------------------------------------------------------------------------------------------

Axis Axis::real(std::string parameter, std::vector<long long> breakpoints) {
    for (std::size_t i = 1; i < breakpoints.size(); ++i)
        if (breakpoints[i - 1] >= breakpoints[i]) throw std::invalid_argument("Axis::real: breakpoints must increase");
    Axis a;
    a.parameter = std::move(parameter);
    a.type = Type::Real;
    a.breakpoints = std::move(breakpoints);
    return a;
}

Axis Axis::parity(std::string parameter) {
    Axis a;
    a.parameter = std::move(parameter);
    a.type = Type::Parity;
    return a;
}

std::size_t Axis::cells() const { return type == Type::Parity ? 2 : 2 * breakpoints.size() + 1; }

// Cell 2j is the open interval before breakpoint j (or after the last one), cell 2j + 1 is breakpoint j itself.
std::vector<double> Axis::samples(std::size_t cell) const {
    if (type == Type::Parity) return cell == 0 ? std::vector<double>{2, 4, 10} : std::vector<double>{1, 3, 7};
    if (cell % 2 == 1) return {static_cast<double>(breakpoints[cell / 2])};
    const std::size_t j = cell / 2;
    const bool has_lo = j > 0, has_hi = j < breakpoints.size();
    if (!has_lo && !has_hi) return {-7.5, 0.25, 3.5};
    if (!has_lo) {
        const double hi = static_cast<double>(breakpoints[j]);
        return {hi - 0.25, hi - 2.5, hi - 100};
    }
    if (!has_hi) {
        const double lo = static_cast<double>(breakpoints[j - 1]);
        return {lo + 0.25, lo + 2.5, lo + 100};
    }
    // Inside a bounded interval: near each end and in the middle, so a condition that changes inside it shows up.
    const double lo = static_cast<double>(breakpoints[j - 1]), hi = static_cast<double>(breakpoints[j]);
    return {lo + 0.1 * (hi - lo), lo + 0.5 * (hi - lo), lo + 0.9 * (hi - lo)};
}

std::size_t Axis::locate(const std::function<int(long long)>& compare) const {
    if (type != Type::Real) throw std::invalid_argument("Axis::locate: not a real axis");
    for (std::size_t j = 0; j < breakpoints.size(); ++j) {
        const int c = compare(breakpoints[j]);
        if (c < 0) return 2 * j;       // before breakpoint j
        if (c == 0) return 2 * j + 1;  // at it
    }
    return 2 * breakpoints.size();     // after the last
}

std::size_t Axis::locate_parity(long long n) const { return static_cast<std::size_t>(n < 0 ? -n : n) % 2; }

std::string Axis::describe(std::size_t cell) const {
    if (type == Type::Parity) return cell == 0 ? "even" : "odd";
    if (cell % 2 == 1) return "= " + std::to_string(breakpoints[cell / 2]);
    const std::size_t j = cell / 2;
    const std::string lo = j > 0 ? std::to_string(breakpoints[j - 1]) : "-inf";
    const std::string hi = j < breakpoints.size() ? std::to_string(breakpoints[j]) : "inf";
    return "in (" + lo + ", " + hi + ")";
}

// ---- outcomes -----------------------------------------------------------------------------------------------------

Outcome Outcome::solve(std::string equations, std::string require) {
    return Outcome{Kind::Solve, std::move(equations), std::move(require)};
}
Outcome Outcome::all(std::string require) { return Outcome{Kind::All, "", std::move(require)}; }
Outcome Outcome::none() { return Outcome{Kind::None, "", ""}; }
Outcome Outcome::where(std::string condition) { return Outcome{Kind::Where, std::move(condition), ""}; }
Outcome Outcome::unhandled(std::string reason) { return Outcome{Kind::Unhandled, std::move(reason), ""}; }

// ---- compiled identities ------------------------------------------------------------------------------------------

namespace {

core::ExprPtr parse_latex(const std::string& text) { return core::parse::LatexParser().parse(text); }

// Whether a case's condition holds when the parameters have the values in `env`.
bool holds(const core::Expression* condition, const core::Environment<core::Value>& env) {
    return !condition || core::evaluate_value(*condition, env).as_bool();
}

bool positive_integer_literal(const core::Expression& e) {
    auto* k = dynamic_cast<const core::Constant*>(&e);
    return k && k->value() >= 1 && k->value() == std::floor(k->value());
}

} // namespace

Identity::Identity(IdentitySource source) : source_(std::move(source)) {
    const std::string who = "identity '" + source_.name + "'";
    pattern_ = parse_latex(source_.pattern);
    auto* eq = dynamic_cast<const core::Apply*>(pattern_.get());
    if (!eq || eq->op().name().rfind("eq", 0) != 0 || eq->args().size() != 2)
        throw std::logic_error(who + ": the pattern must be an equation");
    lhs_ = eq->args()[0].get();
    rhs_ = eq->args()[1].get();

    for (const auto& c : source_.cases) {
        conditions_.push_back(c.condition.empty() ? nullptr : parse_latex(c.condition));
        const bool has_text = c.outcome.kind == Outcome::Kind::Solve || c.outcome.kind == Outcome::Kind::Where;
        outcomes_.push_back(has_text ? parse_latex(c.outcome.text) : nullptr);
        requirements_.push_back(c.outcome.require.empty() ? nullptr : parse_latex(c.outcome.require));
    }

    // The table: for every cell (a point of the product of the axes), the one case that holds at all its samples.
    std::size_t cells = 1;
    for (const auto& a : source_.axes) cells *= a.cells();
    table_.assign(cells, 0);
    for (std::size_t cell = 0; cell < cells; ++cell) {
        const auto coords = coordinates(cell);
        std::string where;
        for (std::size_t i = 0; i < source_.axes.size(); ++i)
            where += (where.empty() ? "" : ", ") + source_.axes[i].parameter + " " + source_.axes[i].describe(coords[i]);
        if (where.empty()) where = "everywhere";

        // Every combination of the axes' samples for this cell.
        std::vector<std::vector<double>> tuples = {{}};
        for (std::size_t i = 0; i < source_.axes.size(); ++i) {
            std::vector<std::vector<double>> next;
            for (const auto& t : tuples)
                for (double s : source_.axes[i].samples(coords[i])) {
                    next.push_back(t);
                    next.back().push_back(s);
                }
            tuples = std::move(next);
        }

        long found = -1;
        for (const auto& t : tuples) {
            core::Environment<core::Value> env;
            for (std::size_t i = 0; i < t.size(); ++i) env.bind(source_.axes[i].parameter, core::Value::real(t[i]));
            std::vector<std::size_t> holding;
            for (std::size_t c = 0; c < source_.cases.size(); ++c) {
                try {
                    if (holds(conditions_[c].get(), env)) holding.push_back(c);
                } catch (const std::exception& e) {
                    throw std::logic_error(who + ": the condition of case " + std::to_string(c + 1) +
                                           " can't be evaluated (" + e.what() + "); it may use a letter with no axis");
                }
            }
            if (holding.empty()) throw std::logic_error(who + ": no case holds where " + where);
            if (holding.size() > 1)
                throw std::logic_error(who + ": cases " + std::to_string(holding[0] + 1) + " and " +
                                       std::to_string(holding[1] + 1) + " both hold where " + where);
            if (found >= 0 && static_cast<std::size_t>(found) != holding[0])
                throw std::logic_error(who + ": the case changes inside the cell where " + where +
                                       " (a breakpoint is missing)");
            found = static_cast<long>(holding[0]);
        }
        table_[cell] = static_cast<std::size_t>(found);
    }
}

std::size_t Identity::cell(const std::vector<std::size_t>& coordinates) const {
    if (coordinates.size() != source_.axes.size()) throw std::out_of_range("Identity::cell: one coordinate per axis");
    std::size_t flat = 0;
    for (std::size_t i = 0; i < coordinates.size(); ++i) {
        if (coordinates[i] >= source_.axes[i].cells()) throw std::out_of_range("Identity::cell: coordinate out of range");
        flat = flat * source_.axes[i].cells() + coordinates[i];
    }
    return flat;
}

std::vector<std::size_t> Identity::coordinates(std::size_t cell) const {
    std::vector<std::size_t> out(source_.axes.size());
    for (std::size_t i = source_.axes.size(); i-- > 0;) {
        out[i] = cell % source_.axes[i].cells();
        cell /= source_.axes[i].cells();
    }
    return out;
}

std::optional<core::Bindings> Identity::match(const core::Expression& lhs, const core::Expression& rhs,
                                              const std::string& var) const {
    // The slot convention: u, v contain the unknown; n is a positive integer literal; the rest are free of it.
    const core::SlotTest slots = [&var](const std::string& name, const core::Expression& e) {
        const bool has = core::contains_variable(e, var);
        if (name == "u" || name == "v") return has;
        if (name == "n") return positive_integer_literal(e);
        return !has;
    };
    auto left = core::match(*lhs_, lhs, slots);
    if (!left) return std::nullopt;
    // The right side continues from the left side's bindings, so a repeated `a` must be the same tree.
    return core::match(*rhs_, rhs, std::move(*left), slots);
}

// ---- the rule book ----------------------------------------------------------------------------------------------------

namespace {
std::string head(const core::Expression& e) {
    auto* a = dynamic_cast<const core::Apply*>(&e);
    return a ? a->op().name() : "";
}
} // namespace

RuleBook::RuleBook(const std::vector<IdentitySource>& sources) {
    identities_.reserve(sources.size());
    for (const auto& s : sources) {
        identities_.emplace_back(s);
        by_head_[head(identities_.back().lhs())].push_back(identities_.size() - 1);
    }
}

std::vector<const Identity*> RuleBook::candidates(const core::Expression& lhs) const {
    std::vector<const Identity*> out;
    auto it = by_head_.find(head(lhs));
    if (it != by_head_.end())
        for (std::size_t i : it->second) out.push_back(&identities_[i]);
    return out;
}

const RuleBook& identities() {
    static const RuleBook book(standard_identities());
    return book;
}

} // namespace solve
} // namespace cppmath
