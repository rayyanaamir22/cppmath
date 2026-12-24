#include "cppmath/calculus/diff.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Bind.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/core/Variable.hpp"
#include "cppmath/core/Printer.hpp"
#include <map>
#include <memory>
#include <algorithm>
#include <stdexcept>

namespace cppmath {
namespace calculus {

using core::ExprPtr;
namespace b = core::build;

DerivativeRules& DerivativeRules::define(const std::string& op_name, DerivativeRule rule) {
    rules_[op_name] = std::move(rule);
    return *this;
}

const DerivativeRule& DerivativeRules::get(const std::string& op_name) const {
    auto it = rules_.find(op_name);
    if (it == rules_.end())
        throw std::invalid_argument("differentiate: no derivative rule for operator '" + op_name + "'");
    return it->second;
}

namespace {

// Copies of the arguments, so a rule can build new nodes from them (the originals are const).
ExprPtr arg(const RuleContext& c, std::size_t i) { return c.node.args()[i]->clone(); }

DerivativeRules build_standard() {
    DerivativeRules r;
    r.define("add", [](const RuleContext& c) { return b::add(std::move(c.d[0]), std::move(c.d[1])); });
    r.define("sub", [](const RuleContext& c) { return b::sub(std::move(c.d[0]), std::move(c.d[1])); });
    r.define("neg", [](const RuleContext& c) { return b::neg(std::move(c.d[0])); });

    // (uv)' = u'v + uv'
    r.define("mul", [](const RuleContext& c) {
        return b::add(b::mul(std::move(c.d[0]), arg(c, 1)), b::mul(arg(c, 0), std::move(c.d[1])));
    });
    // (u/v)' = (u'v - uv') / v^2
    r.define("div", [](const RuleContext& c) {
        return b::div(b::sub(b::mul(std::move(c.d[0]), arg(c, 1)), b::mul(arg(c, 0), std::move(c.d[1]))),
                      b::pow(arg(c, 1), b::num(2)));
    });
    // Three cases for u^v, so the common ones stay simple: the exponent or the base may not depend on var.
    r.define("pow", [](const RuleContext& c) -> ExprPtr {
        bool base_depends = core::contains_variable(*c.node.args()[0], c.var);
        bool exp_depends = core::contains_variable(*c.node.args()[1], c.var);
        if (!base_depends && !exp_depends) return b::num(0);
        if (!exp_depends)   // (u^n)' = n u^(n-1) u'
            return b::mul(b::mul(arg(c, 1), b::pow(arg(c, 0), b::sub(arg(c, 1), b::num(1)))), std::move(c.d[0]));
        if (!base_depends)  // (a^v)' = a^v ln(a) v'
            return b::mul(b::mul(b::pow(arg(c, 0), arg(c, 1)), b::log(arg(c, 0))), std::move(c.d[1]));
        // (u^v)' = u^v (v' ln u + v u'/u)
        return b::mul(b::pow(arg(c, 0), arg(c, 1)),
                      b::add(b::mul(std::move(c.d[1]), b::log(arg(c, 0))),
                             b::div(b::mul(arg(c, 1), std::move(c.d[0])), arg(c, 0))));
    });

    r.define("sin", [](const RuleContext& c) { return b::mul(b::cos(arg(c, 0)), std::move(c.d[0])); });
    r.define("cos", [](const RuleContext& c) { return b::neg(b::mul(b::sin(arg(c, 0)), std::move(c.d[0]))); });
    r.define("tan", [](const RuleContext& c) { return b::div(std::move(c.d[0]), b::pow(b::cos(arg(c, 0)), b::num(2))); });
    // asin' = 1/sqrt(1 - u^2), acos' = -1/sqrt(1 - u^2), atan' = 1/(1 + u^2)
    r.define("asin", [](const RuleContext& c) {
        return b::div(std::move(c.d[0]), b::sqrt(b::sub(b::num(1), b::pow(arg(c, 0), b::num(2)))));
    });
    r.define("acos", [](const RuleContext& c) {
        return b::neg(b::div(std::move(c.d[0]), b::sqrt(b::sub(b::num(1), b::pow(arg(c, 0), b::num(2))))));
    });
    r.define("atan", [](const RuleContext& c) { return b::div(std::move(c.d[0]), b::add(b::num(1), b::pow(arg(c, 0), b::num(2)))); });
    r.define("sinh", [](const RuleContext& c) { return b::mul(b::cosh(arg(c, 0)), std::move(c.d[0])); });
    r.define("cosh", [](const RuleContext& c) { return b::mul(b::sinh(arg(c, 0)), std::move(c.d[0])); });
    r.define("exp", [](const RuleContext& c) { return b::mul(b::exp(arg(c, 0)), std::move(c.d[0])); });
    r.define("log", [](const RuleContext& c) { return b::div(std::move(c.d[0]), arg(c, 0)); });
    r.define("sqrt", [](const RuleContext& c) { return b::div(std::move(c.d[0]), b::mul(b::num(2), b::sqrt(arg(c, 0)))); });
    r.define("abs", [](const RuleContext& c) { return b::mul(b::div(arg(c, 0), b::abs(arg(c, 0))), std::move(c.d[0])); });

    // Constants of the signature do not depend on anything.
    r.define("pi", [](const RuleContext&) { return b::num(0); });
    r.define("e", [](const RuleContext&) { return b::num(0); });
    r.define("inf", [](const RuleContext&) { return b::num(0); });
    return r;
}

// ---- steps: what each rule is called, and its formula --------------------------------------------------------------

struct RuleText {
    std::string title, formula;
};

// The rule for an application, as a step: the chain rule is named when the argument isn't the variable itself.
RuleText rule_text(const core::Apply& a, const std::string& var) {
    const std::string& n = a.op().name();
    auto depends = [&](std::size_t i) { return core::contains_variable(*a.args()[i], var); };
    const bool plain_argument = a.args().size() == 1 && dynamic_cast<const core::Variable*>(a.args()[0].get()) &&
                                static_cast<const core::Variable&>(*a.args()[0]).name() == var;
    const std::string chain = plain_argument ? "" : ", with the chain rule";
    if (n == "add" || n == "sub") return {"Sum rule", "$(u \\pm v)' = u' \\pm v'$: differentiate term by term"};
    if (n == "neg") return {"Constant multiple rule", "$(-u)' = -u'$"};
    if (n == "mul") {
        if (!depends(0) || !depends(1)) return {"Constant multiple rule", "$(c\\,u)' = c\\,u'$"};
        return {"Product rule", "$(uv)' = u'v + uv'$"};
    }
    if (n == "div") {
        if (!depends(1)) return {"Constant multiple rule", "$\\left(\\frac{u}{c}\\right)' = \\frac{u'}{c}$"};
        return {"Quotient rule", "$\\left(\\frac{u}{v}\\right)' = \\frac{u'v - uv'}{v^{2}}$"};
    }
    if (n == "pow") {
        if (!depends(1)) return {"Power rule", "$(u^{n})' = n\\,u^{n-1}\\,u'$"};
        if (!depends(0)) return {"Exponential rule", "$(a^{v})' = a^{v} \\ln a \\; v'$"};
        return {"General power rule", "$(u^{v})' = u^{v} \\left(v' \\ln u + \\frac{v\\,u'}{u}\\right)$"};
    }
    static const std::map<std::string, std::string> functions = {
        {"sin", "$(\\sin u)' = \\cos u \\cdot u'$"},  {"cos", "$(\\cos u)' = -\\sin u \\cdot u'$"},
        {"tan", "$(\\tan u)' = \\frac{u'}{\\cos^{2} u}$"}, {"exp", "$(e^{u})' = e^{u} \\cdot u'$"},
        {"log", "$(\\ln u)' = \\frac{u'}{u}$"},         {"sqrt", "$(\\sqrt{u})' = \\frac{u'}{2\\sqrt{u}}$"},
        {"asin", "$(\\arcsin u)' = \\frac{u'}{\\sqrt{1 - u^{2}}}$"}, {"acos", "$(\\arccos u)' = -\\frac{u'}{\\sqrt{1 - u^{2}}}$"},
        {"atan", "$(\\arctan u)' = \\frac{u'}{1 + u^{2}}$"}, {"sinh", "$(\\sinh u)' = \\cosh u \\cdot u'$"},
        {"cosh", "$(\\cosh u)' = \\sinh u \\cdot u'$"},  {"abs", "$|u|' = \\frac{u}{|u|} \\cdot u'$"}};
    // How each function is written, which isn't always a command of the same name (\\atan doesn't exist).
    static const std::map<std::string, std::string> written = {
        {"exp", "e^{u}"}, {"log", "\\ln"}, {"sqrt", "\\sqrt{u}"}, {"abs", "|u|"},
        {"asin", "\\arcsin"}, {"acos", "\\arccos"}, {"atan", "\\arctan"}};
    auto it = functions.find(n);
    if (it != functions.end()) {
        auto w = written.find(n);
        return {"Derivative of $" + (w != written.end() ? w->second : "\\" + n) + "$" + chain, it->second};
    }
    return {"Differentiate " + n, ""};
}

class Differentiator : public core::ExpressionVisitor {
public:
    Differentiator(const std::string& var, const DerivativeRules& rules, const Dependencies* deps = nullptr,
                   core::StepLog* log = nullptr, bool in_sum = false)
        : var_(var), rules_(rules), deps_(deps), log_(log), in_sum_(in_sum) {}

    ExprPtr result;

    void visit(const core::Constant&) override { result = b::num(0); }

    void visit(const core::Variable& x) override {
        if (x.name() == var_) result = b::num(1);
        else if (depends(x.name(), {})) result = b::derivative(x.name(), {var_});   // y(x): dy/dx
        else result = b::num(0);
    }

    // Whether the unknown function y depends on var: as declared, or else if it is already differentiated by var.
    bool depends(const std::string& y, const std::vector<std::string>& by) const {
        if (deps_) {
            auto it = deps_->find(y);
            if (it != deps_->end()) return it->second.count(var_) > 0;
        }
        return std::find(by.begin(), by.end(), var_) != by.end();
    }

    // d/dvar diff(y, x, ...) = diff(y, x, ..., var), or 0 if y doesn't depend on var.
    ExprPtr differentiate_derivative(const core::Apply& a) const {
        std::vector<std::string> by;
        std::string y;
        for (std::size_t i = 0; i < a.args().size(); ++i) {
            auto* v = dynamic_cast<const core::Variable*>(a.args()[i].get());
            if (!v) throw std::invalid_argument("differentiate: diff(...) takes variables: a function, then what it is differentiated by");
            if (i == 0) y = v->name();
            else by.push_back(v->name());
        }
        if (!depends(y, by)) return b::num(0);
        by.push_back(var_);
        return b::derivative(y, by);
    }

    void visit(const core::Apply& a) override {
        if (a.op().name() == "if") {   // branch by branch; the condition is not differentiated
            std::vector<ExprPtr> args;
            args.push_back(a.args()[0]->clone());
            args.push_back(differentiate_child(*a.args()[1]));
            args.push_back(differentiate_child(*a.args()[2]));
            result = std::make_unique<core::Apply>(a.op(), std::move(args));
            return;
        }
        if (a.op().name() == "diff") {
            result = differentiate_derivative(a);
            return;
        }
        const DerivativeRule& rule = rules_.get(a.op().name());   // fail before doing any work
        // One step per node that depends on var, with its parts' steps nested under it. A sum of several terms is
        // one "Sum rule" step, not one per binary +, so terms of a sum don't open a group of their own.
        const bool sum = a.op().name() == "add" || a.op().name() == "sub";
        std::unique_ptr<core::StepLog::Group> group;
        if (log_ && core::contains_variable(a, var_) && !(sum && in_sum_)) {
            const RuleText text = rule_text(a, var_);
            group = std::make_unique<core::StepLog::Group>(log_, text.title, "", text.formula);
        }
        std::vector<ExprPtr> d;
        d.reserve(a.args().size());
        for (const auto& child : a.args()) d.push_back(differentiate_child(*child, sum));
        result = rule(RuleContext{a, d, var_});
        if (group)
            group->result("\\frac{d}{d" + var_ + "}\\left(" + core::step_latex(a) + "\\right) = " +
                          core::step_latex(*core::simplify(*result)));
    }

    void visit(const core::Bind& bind) override {
        if (bind.op().name() == "integral") {
            result = differentiate_integral(bind);
            return;
        }
        const std::string& kind = bind.op().name();
        if (kind != "sum" && kind != "prod")
            throw std::invalid_argument("differentiate: no derivative rule for binder '" + kind + "'");
        for (std::size_t i = 0; i + 1 < bind.operands().size(); ++i)
            if (core::contains_variable(*bind.operands()[i], var_))
                throw std::invalid_argument("differentiate: the bounds of a " + kind + " depend on '" + var_ + "'");
        if (bind.variable().name() == var_) {   // var is rebound inside: the binder does not depend on the outer one
            result = b::num(0);
            return;
        }
        if (kind == "prod") {
            // The logarithmic derivative: (Π f_i)' = (Π f_i) · Σ f_i' / f_i. The sum runs over the same index and
            // bounds; it divides by each factor, so the result can't be evaluated where a factor is 0.
            const auto& lo = *bind.operands()[0];
            const auto& hi = *bind.operands()[1];
            ExprPtr ratio = b::div(differentiate_child(bind.body()), bind.body().clone());
            result = b::mul(bind.clone(), b::sum(bind.variable().name(), lo.clone(), hi.clone(), std::move(ratio)));
            return;
        }
        // The sum is linear: differentiate under it. The bound variable keeps its name, and the
        // derivative only mentions variables the body already had, so nothing can be captured.
        std::vector<ExprPtr> operands;
        for (std::size_t i = 0; i + 1 < bind.operands().size(); ++i) operands.push_back(bind.operands()[i]->clone());
        operands.push_back(differentiate_child(bind.body()));
        result = std::make_unique<core::Bind>(bind.op(), bind.variable().name(), std::move(operands));
    }

private:
    // The fundamental theorem of calculus: if f is continuous, F(x) = ∫_a^x f(t) dt has F'(x) = f(x). With the chain
    // rule, an upper bound g(x) gives f(g(x)) g'(x), and a lower bound h(x) subtracts f(h(x)) h'(x) (split the integral
    // at a constant). When f itself depends on x this is Leibniz's rule, which adds the integral of ∂f/∂x.
    ExprPtr differentiate_integral(const core::Bind& bind) {
        const std::string& t = bind.variable().name();
        const core::Expression& lo = *bind.operands()[0];
        const core::Expression& hi = *bind.operands()[1];
        const bool body_free = t == var_ || !core::contains_variable(bind.body(), var_);
        const bool lo_moves = core::contains_variable(lo, var_), hi_moves = core::contains_variable(hi, var_);
        std::unique_ptr<core::StepLog::Group> group;
        if (log_ && (lo_moves || hi_moves || !body_free)) {
            auto* upper_is_var = dynamic_cast<const core::Variable*>(&hi);
            std::string title, detail;
            if (!body_free) {
                title = "Leibniz's integral rule";
                detail = "$\\frac{d}{dx}\\int_{a(x)}^{b(x)} f(x, t)\\,dt = f(x, b)\\,b' - f(x, a)\\,a' + \\int_{a}^{b} "
                         "\\frac{\\partial f}{\\partial x}\\,dt$";
            } else if (!lo_moves && upper_is_var && upper_is_var->name() == var_) {
                title = "Fundamental theorem of calculus";
                detail = "$\\frac{d}{dx}\\int_{a}^{x} f(t)\\,dt = f(x)$ wherever $f$ is continuous";
            } else if (!lo_moves) {
                title = "Fundamental theorem of calculus, with the chain rule";
                detail = "$\\frac{d}{dx}\\int_{a}^{g(x)} f(t)\\,dt = f(g(x))\\,g'(x)$ wherever $f$ is continuous";
            } else {
                title = "Fundamental theorem of calculus at both bounds";
                detail = "split at a constant $c$: $\\int_{h(x)}^{g(x)} f = \\int_{c}^{g(x)} f - \\int_{c}^{h(x)} f$, so the "
                         "derivative is $f(g(x))\\,g'(x) - f(h(x))\\,h'(x)$ wherever $f$ is continuous";
            }
            group = std::make_unique<core::StepLog::Group>(log_, title, "", detail);
        }
        auto body_at = [&](const core::Expression& point) {
            core::Substitution s;
            s.bind(t, point);
            return s.apply(bind.body());
        };
        // Terms for a fixed bound are left out rather than multiplied by 0, so the steps show only what applies.
        ExprPtr ends;
        if (hi_moves) ends = b::mul(body_at(hi), differentiate_child(hi));
        if (lo_moves) {
            ExprPtr term = b::mul(body_at(lo), differentiate_child(lo));
            ends = ends ? b::sub(std::move(ends), std::move(term)) : b::neg(std::move(term));
        }
        if (!ends) ends = b::num(0);
        ExprPtr out;
        if (body_free) {
            out = std::move(ends);
        } else {
            std::vector<ExprPtr> operands;
            operands.push_back(lo.clone());
            operands.push_back(hi.clone());
            operands.push_back(differentiate_child(bind.body()));
            out = b::add(std::move(ends), std::make_unique<core::Bind>(bind.op(), t, std::move(operands)));
        }
        if (group)
            group->result("\\frac{d}{d" + var_ + "}\\left(" + core::step_latex(bind) + "\\right) = " +
                          core::step_latex(*core::simplify(*out)));
        return out;
    }

    ExprPtr differentiate_child(const core::Expression& e, bool in_sum = false) {
        Differentiator sub(var_, rules_, deps_, log_, in_sum);
        e.accept(sub);
        return std::move(sub.result);
    }

    const std::string& var_;
    const DerivativeRules& rules_;
    const Dependencies* deps_;   // nullptr: no unknown functions declared
    core::StepLog* log_;          // nullptr: no steps recorded
    bool in_sum_;                 // a term of a sum whose step is already open
};

} // namespace

const DerivativeRules& DerivativeRules::standard() {
    static const DerivativeRules rules = build_standard();
    return rules;
}

ExprPtr differentiate(const core::Expression& expr, const std::string& var, const DerivativeRules& rules,
                      core::StepLog* steps) {
    if (steps) {   // rules are recorded at operators, so an expression that is a lone constant or variable says so here
        const std::string lhs = "\\frac{d}{d" + var + "}\\left(" + core::step_latex(expr) + "\\right) = ";
        if (!core::contains_variable(expr, var)) steps->add("Constant rule", lhs + "0", "it doesn't depend on $" + var + "$");
        else if (dynamic_cast<const core::Variable*>(&expr)) steps->add("Derivative of the variable", lhs + "1");
    }
    Differentiator d(var, rules, nullptr, steps);
    expr.accept(d);
    return core::simplify(*d.result);
}

ExprPtr differentiate(const core::Expression& expr, const std::string& var, const Dependencies& dependencies,
                      const DerivativeRules& rules) {
    Differentiator d(var, rules, &dependencies);
    expr.accept(d);
    return core::simplify(*d.result);
}

} // namespace calculus
} // namespace cppmath
