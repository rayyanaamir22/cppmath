#include "cppmath/core/Steps.hpp"
#include "cppmath/core/Printer.hpp"
#include <stdexcept>
#include <utility>

namespace cppmath {
namespace core {

void StepLog::add(std::string title, std::string latex, std::string detail) {
    open_.back()->push_back(Step{std::move(title), std::move(latex), std::move(detail), {}});
}

void StepLog::open(std::string title, std::string latex, std::string detail) {
    add(std::move(title), std::move(latex), std::move(detail));
    open_.push_back(&open_.back()->back().substeps);
}

void StepLog::close() {
    if (open_.size() <= 1) throw std::logic_error("StepLog::close: no step is open");
    open_.pop_back();
}

void StepLog::set_result(std::string latex) {
    if (open_.size() <= 1) throw std::logic_error("StepLog::set_result: no step is open");
    open_[open_.size() - 2]->back().latex = std::move(latex);
}

void StepLog::rollback(const Checkpoint& c) {
    if (c.depth == 0 || c.depth > open_.size()) throw std::logic_error("StepLog::rollback: not an earlier position");
    open_.resize(c.depth);   // close whatever was opened since
    std::vector<Step>& level = *open_.back();
    if (c.size > level.size()) throw std::logic_error("StepLog::rollback: not an earlier position");
    level.resize(c.size);
}

StepLog::Group::Group(StepLog* log, std::string title, std::string latex, std::string detail) : log_(log), depth_(0) {
    if (!log_) return;
    log_->open(std::move(title), std::move(latex), std::move(detail));
    depth_ = log_->open_.size();
}

StepLog::Group::~Group() {
    // Close down to this group's level. A rollback inside may already have closed it.
    if (log_ && log_->open_.size() >= depth_) log_->open_.resize(depth_ - 1);
}

void StepLog::Group::result(std::string latex) {
    if (log_ && log_->open_.size() >= depth_) (*log_->open_[depth_ - 2]).back().latex = std::move(latex);
}

std::string step_latex(const Expression& e) { return drop_negation_brackets(latex(e)); }

std::string drop_negation_brackets(std::string s) {
    const std::string open = "-\\left(", close = "\\right)";
    for (std::size_t at = s.find(open); at != std::string::npos; at = s.find(open, at + 1)) {
        const std::size_t end = s.find(close, at + open.size());
        if (end == std::string::npos) break;
        const std::string inside = s.substr(at + open.size(), end - at - open.size());
        // Only a plain product or quotient inside: a sum, or another bracket, must keep them.
        if (inside.find_first_of("+-()") != std::string::npos || inside.find("\\left") != std::string::npos) continue;
        s = s.substr(0, at) + "-" + inside + s.substr(end + close.size());
    }
    return s;
}

std::string to_text(const std::vector<Step>& steps, int indent) {
    std::string out;
    const std::string pad(static_cast<std::size_t>(indent) * 2, ' ');
    for (const Step& s : steps) {
        out += pad + s.title;
        if (!s.latex.empty()) out += (s.title.empty() ? "" : ": ") + s.latex;
        out += "\n";
        if (!s.detail.empty()) out += pad + "  (" + s.detail + ")\n";
        out += to_text(s.substeps, indent + 1);
    }
    return out;
}

} // namespace core
} // namespace cppmath
