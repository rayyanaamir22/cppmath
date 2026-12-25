#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/api/api.hpp"

using namespace cppmath;

TEST_CASE("every operation answers, with steps") {
    struct Case { const char* op; const char* input; const char* options; const char* answer; };
    const Case cases[] = {
        {"solve", "x^2 - 5x + 6 = 0", "{}", "x = 2 \\quad\\text{or}\\quad x = 3"},
        {"solve", "\\frac{x+1}{x-2} = 3", "", "x = \\frac{7}{2}"},
        {"simplify", "x + x + 0*y", "", "2x"},
        {"derivative", "x^2", "{\"var\": \"x\"}", "2x"},
        {"integral", "x^2", "{}", "\\frac{x^{3}}{3} + C"},
        {"integral", "x^2", "{\"lower\": \"0\", \"upper\": 1}", "\\frac{1}{3}"},
        {"limit", "\\frac{\\sin x}{x}", "{\"point\": \"0\"}", "1"},
        {"limit", "1/x", "{\"point\": 0, \"side\": \"right\"}", "\\infty"},
        {"taylor", "exp(x)", "{\"order\": 2}", "1 + x + \\frac{x^{2}}{2}"},
        {"ode", "y' = y; y(0) = 1", "{}", "y = e^{x}"},
    };
    for (const Case& c : cases) {
        INFO(c.op << ": " << c.input);
        const api::Response r = api::run(c.op, c.input, api::parse_options(c.options));
        CHECK(r.ok);
        CHECK(r.error.empty());
        CHECK(r.answer_latex == c.answer);
        CHECK_FALSE(r.input_latex.empty());
        CHECK_FALSE(r.steps.empty());
    }
}

TEST_CASE("failures come back as errors, never exceptions") {
    api::Response r = api::run("solve", "x^2 = ", {});
    CHECK_FALSE(r.ok);
    CHECK_FALSE(r.error.empty());
    CHECK_FALSE(api::run("frobnicate", "x", {}).ok);
    CHECK_FALSE(api::run("limit", "1/x", api::parse_options("{\"point\": \"0\"}")).ok);   // the sides differ
    CHECK(api::run("limit", "1/x", api::parse_options("{\"point\": \"0\"}")).error.find("one-sided") != std::string::npos);
    CHECK_FALSE(api::run("solve", "   ", {}).ok);
    CHECK(api::run_json("solve", "x = 1", "{not json").find("\"ok\":false") != std::string::npos);
}

TEST_CASE("JSON: strings are escaped") {
    CHECK(api::json_string("a\"b\\c\n") == "\"a\\\"b\\\\c\\n\"");
    CHECK(api::json_string(std::string("\x01", 1)) == "\"\\u0001\"");
    CHECK_THROWS_AS(api::parse_options("{\"x\": {\"y\": 1}}"), std::invalid_argument);   // nested objects aren't accepted
}

TEST_CASE("JSON options: flat values, unknown keys skipped, errors") {
    const api::Options o = api::parse_options("{\"var\": \"t\", \"order\": 7, \"assumptions\": [\"a > 0\", \"b \\u003e 1\"], \"extra\": [1, 2], \"flag\": true}");
    CHECK(o.var == "t");
    CHECK(o.order == 7);
    REQUIRE(o.assumptions.size() == 2);
    CHECK(o.assumptions[1] == "b > 1");
    CHECK(api::parse_options("").order == 5);
    CHECK_THROWS_AS(api::parse_options("{\"order\": -1}"), std::invalid_argument);
    CHECK_THROWS_AS(api::parse_options("[1]"), std::invalid_argument);
    CHECK_THROWS_AS(api::parse_options("{\"var\": \"x\"} extra"), std::invalid_argument);
}

TEST_CASE("the JSON response has every field, and nested steps") {
    const std::string json = api::run_json("solve", "x^3 - 6x^2 + 11x - 6 = 0", "{}");
    for (const char* field : {"\"ok\":true", "\"input_latex\":", "\"answer_latex\":", "\"complex_latex\":\"\"", "\"method\":", "\"notes\":[",
                              "\"steps\":[{\"title\":", "\"substeps\":[{", "\"error\":\"\""})
        CHECK(json.find(field) != std::string::npos);
    CHECK(api::operations().size() == 8);
}

TEST_CASE("factor: the prime factorisation of an integer, with a step per prime") {
    api::Response r = api::run("factor", "360");
    CHECK(r.ok);
    CHECK(r.answer_latex == "360 = 2^{3} \\cdot 3^{2} \\cdot 5");
    REQUIRE(r.steps.size() == 3);
    CHECK(r.steps[0].latex == "360 = 2^{3} \\cdot 45");
    CHECK(r.steps[2].title == "What is left is prime");
    r = api::run("factor", "97");
    CHECK(r.notes == std::vector<std::string>{"97 is prime"});
    CHECK(api::run("factor", "18446744073709551617").answer_latex == "18446744073709551617 = 274177 \\cdot 67280421310721");
    CHECK(api::run("factor", "-12").answer_latex == "-12 = -2^{2} \\cdot 3");
    CHECK(api::run("factor", "1\\,000").answer_latex == "1000 = 2^{3} \\cdot 5^{3}");
    CHECK_FALSE(api::run("factor", "x^2 - 1").ok);
    CHECK_FALSE(api::run("factor", "0").ok);
}

TEST_CASE("the syntax option decides how text without a command is read") {
    // Without a backslash or a braced script, text is taken for the plain syntax, where ax is one name.
    CHECK(api::run("simplify", "ax", {}).answer_latex == "\\operatorname{ax}");
    CHECK(api::run("simplify", "ax", api::parse_options("{\"syntax\": \"latex\"}")).answer_latex == "a \\cdot x");
    CHECK(api::run("ode", "y' = -2xy", api::parse_options("{\"syntax\": \"latex\"}")).answer_latex == "y = C_{1} \\cdot e^{-x^{2}}");
    CHECK_FALSE(api::run("simplify", "x", api::parse_options("{\"syntax\": \"html\"}")).ok);
}

TEST_CASE("long numerical answers are shortened, and errors lose the function's name") {
    const api::Response r = api::run("solve", "sin(x) = cos(x)", {});
    REQUIRE_FALSE(r.notes.empty());
    CHECK(r.notes[0].find("nearest 0") != std::string::npos);
    CHECK(r.answer_latex.size() < 600);
    CHECK(api::run("limit", "1/x", {}).error.rfind("the one-sided limits differ", 0) == 0);
}

TEST_CASE("solve reports the non-real roots of a polynomial in LaTeX") {
    const api::Response r = api::run("solve", "x^2 + 4 = 0");
    CHECK(r.ok);
    CHECK(r.answer_latex == "\\text{no solution}");
    CHECK(r.complex_latex == "x = -2i \\quad\\text{or}\\quad x = 2i");
    CHECK(api::run_json("solve", "x^2 + 4 = 0", "{}").find("\"complex_latex\":\"x = -2i") != std::string::npos);
    CHECK(api::run("solve", "x^2 - 1 = 0").complex_latex.empty());
}

TEST_CASE("solve over C with the domain option") {
    const api::Response r = api::run("solve", "x^2 + 4 = 0", api::parse_options("{\"domain\": \"complex\"}"));
    CHECK(r.ok);
    CHECK(r.answer_latex == "x = -2i \\quad\\text{or}\\quad x = 2i");
    CHECK(r.complex_latex.empty());
    CHECK_FALSE(api::run("solve", "x = 1", api::parse_options("{\"domain\": \"quaternion\"}")).ok);
}

TEST_CASE("simplify writes complex numbers as a + bi, with Euler's formula as a step") {
    api::Response r = api::run("simplify", "e^{i\\pi} + 1");
    CHECK(r.ok);
    CHECK(r.answer_latex == "0");
    REQUIRE(!r.steps.empty());
    CHECK(r.steps[0].title == "Use Euler's formula");
    r = api::run("simplify", "(1 + 2i)(3 - i)", api::parse_options("{\"syntax\": \"latex\"}"));
    CHECK(r.answer_latex == "5 + 5i");
    CHECK(api::run("simplify", "\\sin(i)").ok);   // no rectangular form: simplified as usual
}
