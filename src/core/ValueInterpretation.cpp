#include "cppmath/core/ValueInterpretation.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Signature.hpp"
#include "cppmath/sets/EmptySet.hpp"
#include "cppmath/sets/FiniteSet.hpp"
#include "cppmath/sets/IntervalSet.hpp"
#include "cppmath/sets/PredicateSet.hpp"
#include "cppmath/sets/UniversalSet.hpp"
#include "cppmath/sets/normal_form.hpp"
#include <functional>
#include <stdexcept>
#include <vector>

namespace cppmath {
namespace core {

namespace {
using Args = std::vector<Value>;

// Give `name` the meaning it has over the reals, applied to Real values.
void lift_real(Interpretation<Value>& out, const char* name) {
    const Operator& op = Signature::standard().get(name);   // only op.name() is used by apply
    out.define(name, [&op](const Args& args) {
        std::vector<double> reals;
        reals.reserve(args.size());
        for (const Value& a : args) reals.push_back(a.as_real());
        return Value::real(real_interpretation().apply(op, reals));
    });
}

void lift_real_binder(Interpretation<Value>& out, const char* name) {
    const Operator& op = Signature::standard().get(name);
    out.define_binder(name, [&op](const Args& bounds, const std::function<Value(const Value&)>& body) {
        std::vector<double> reals;
        for (const Value& b : bounds) reals.push_back(b.as_real());
        auto real_body = [&body](const double& i) { return body(Value::real(i)).as_real(); };
        return Value::real(real_interpretation().apply_binder(op, reals, real_body));
    });
}

// Every element of a set that can be listed, or an error saying why not.
std::vector<double> listed(const Value& set, const char* what) {
    auto elements = sets::finite_elements(set.as_set());
    if (!elements)
        throw std::invalid_argument(std::string(what) + ": can't be decided over the infinite set " + set.toString());
    return *elements;
}

bool same_sort_equal(const Value& a, const Value& b) {
    if (a.sort() != b.sort())
        throw std::invalid_argument("cannot compare a " + a.sort().name() + " with a " + b.sort().name());
    return a.equals(b);
}

template <class Compare>
void define_relation(Interpretation<Value>& out, const char* name, Compare cmp) {
    out.define(name, [cmp](const Args& a) { return Value::boolean(cmp(a[0].as_real(), a[1].as_real())); });
}

void define_interval(Interpretation<Value>& out, const char* name, bool lo_closed, bool hi_closed) {
    out.define(name, [lo_closed, hi_closed](const Args& a) {
        return Value::set(std::make_unique<sets::IntervalSet>(a[0].as_real(), a[1].as_real(), lo_closed, hi_closed));
    });
}

Interpretation<Value> build_value() {
    Interpretation<Value> v([](double x) { return Value::real(x); });

    for (const char* name : {"add", "sub", "mul", "div", "pow", "neg", "sin", "cos", "tan", "asin", "acos", "atan", "sinh", "cosh", "exp", "log", "sqrt",
                             "abs", "factorial", "pi", "e", "inf"})
        lift_real(v, name);
    lift_real_binder(v, "sum");
    lift_real_binder(v, "prod");
    lift_real_binder(v, "integral");

    define_relation(v, "lt", std::less<double>());
    define_relation(v, "le", std::less_equal<double>());
    define_relation(v, "gt", std::greater<double>());
    define_relation(v, "ge", std::greater_equal<double>());
    for (const char* suffix : {"", "_bool", "_set"}) {
        v.define(std::string("eq") + suffix, [](const Args& a) { return Value::boolean(same_sort_equal(a[0], a[1])); });
        v.define(std::string("ne") + suffix, [](const Args& a) { return Value::boolean(!same_sort_equal(a[0], a[1])); });
    }

    using Thunks = std::vector<Interpretation<Value>::Thunk>;
    v.define_lazy("and", [](const Thunks& a) { return a[0]().as_bool() ? Value::boolean(a[1]().as_bool()) : Value::boolean(false); });
    v.define_lazy("or", [](const Thunks& a) { return a[0]().as_bool() ? Value::boolean(true) : Value::boolean(a[1]().as_bool()); });
    for (const char* name : {"if", "if_bool", "if_set"})
        v.define_lazy(name, [](const Thunks& a) { return a[0]().as_bool() ? a[1]() : a[2](); });

    using Body = std::function<Value(const Value&)>;
    v.define_binder("forall", [](const Args& bounds, const Body& body) {
        for (double x : listed(bounds[0], "forall"))
            if (!body(Value::real(x)).as_bool()) return Value::boolean(false);
        return Value::boolean(true);
    });
    v.define_binder("exists", [](const Args& bounds, const Body& body) {
        for (double x : listed(bounds[0], "exists"))
            if (body(Value::real(x)).as_bool()) return Value::boolean(true);
        return Value::boolean(false);
    });
    v.define_closure("set_builder", [](const Bind& node, const Args& bounds, const Body& body) {
        if (auto elements = sets::finite_elements(bounds[0].as_set())) {
            std::vector<double> kept;
            for (double x : *elements)
                if (body(Value::real(x)).as_bool()) kept.push_back(x);
            return Value::set(std::make_unique<sets::FiniteSet>(kept));
        }
        // Infinitely many candidates: keep the condition and test points when asked.
        return Value::set(std::make_unique<sets::PredicateSet>(
            bounds[0].shared_set(), [body](double x) { return body(Value::real(x)).as_bool(); },
            "{" + node.variable().name() + " in " + bounds[0].toString() + " | " + node.body().toString() + "}"));
    });
    v.define_closure("lambda", [](const Bind& node, const Args&, const Body& body) {
        return Value::object(std::make_shared<FunctionValue>(
            [body](double x) { return body(Value::real(x)).as_real(); },
            "lambda(" + node.variable().name() + ", " + node.body().toString() + ")"));
    });
    v.define("apply", [](const Args& a) { return Value::real(a[0].as_object<FunctionValue>("Function")(a[1].as_real())); });

    v.define("difference", [](const Args& a) { return Value::set(sets::difference(a[0].as_set(), a[1].as_set())); });
    v.define("subset", [](const Args& a) { return Value::boolean(sets::is_subset(a[0].as_set(), a[1].as_set())); });
    v.define("cardinality", [](const Args& a) { return Value::real(sets::cardinality(a[0].as_set())); });
    v.define("not", [](const Args& a) { return Value::boolean(!a[0].as_bool()); });
    v.define("true", [](const Args&) { return Value::boolean(true); });
    v.define("false", [](const Args&) { return Value::boolean(false); });

    v.define("in", [](const Args& a) { return Value::boolean(a[1].as_set().contains(a[0].as_real())); });
    v.define("union", [](const Args& a) { return Value::set(a[0].as_set().set_union(a[1].as_set())); });
    v.define("intersection", [](const Args& a) { return Value::set(a[0].as_set().intersect(a[1].as_set())); });
    v.define("complement", [](const Args& a) { return Value::set(a[0].as_set().complement()); });
    v.define("empty_set", [](const Args&) { return Value::set(sets::EmptySet::instance().clone()); });
    v.define("universe", [](const Args&) { return Value::set(sets::UniversalSet::instance().clone()); });

    define_interval(v, "interval_cc", true, true);
    define_interval(v, "interval_co", true, false);
    define_interval(v, "interval_oc", false, true);
    define_interval(v, "interval_oo", false, false);
    v.define("finite_set", [](const Args& a) {
        std::vector<double> elements;
        for (const Value& x : a) elements.push_back(x.as_real());
        return Value::set(std::make_unique<sets::FiniteSet>(elements));
    });
    return v;
}
} // namespace

const Interpretation<Value>& value_interpretation() {
    static const Interpretation<Value> interp = build_value();
    return interp;
}

Value evaluate_value(const Expression& expr, const Environment<Value>& env) {
    return evaluate<Value>(expr, value_interpretation(), env);
}

} // namespace core
} // namespace cppmath
