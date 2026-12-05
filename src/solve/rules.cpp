// The solver's identities, written in LaTeX. Each one is checked when the rule book is compiled: its cases must cover
// every cell of its axes exactly once (see Identity in identities.hpp).
//
// Slots: u and v contain the unknown; n is a positive integer literal; k is the integer of a periodic family;
// every other letter is free of the unknown.
//
// Conventions, as in simplify and std::pow: 0^0 = 1, and a negative base takes integer exponents only.
#include "cppmath/solve/identities.hpp"

namespace cppmath {
namespace solve {

const std::vector<IdentitySource>& standard_identities() {
    using O = Outcome;
    static const std::vector<IdentitySource> rules = {
        // ---- exponentials and logarithms ----------------------------------------------------------------------
        // a^u = a^v with the same base on both sides. a = 0: 0^u = 0^v when u = v, or both are positive (both 0).
        {"equal powers", "a^{u} = a^{v}", {Axis::real("a", {-1, 0, 1})},
         {{"a \\ne 0 \\land a \\ne 1 \\land a \\ne -1", O::solve("u = v")},
          {"a = 1", O::all()},
          {"a = 0", O::where("u = v \\lor (u > 0 \\land v > 0)")},
          {"a = -1", O::solve("u = v + 2k")}}},

        // a^u = 1. Every a except ±1 forces u = 0: for a > 0 by injectivity, for a = 0 because 0^0 = 1 and 0^u = 0
        // otherwise, for a < 0 because |a|^u = 1. a = 1 allows every u, and a = -1 every even u.
        {"power equals one", "a^{u} = 1", {Axis::real("a", {-1, 0, 1})},
         {{"a \\ne 1 \\land a \\ne -1", O::solve("u = 0")},
          {"a = 1", O::all()},
          {"a = -1", O::solve("u = 2k")}}},

        // a^u = b in general.
        {"power equals a constant", "a^{u} = b", {Axis::real("a", {-1, 0, 1}), Axis::real("b", {-1, 0, 1})},
         {{"a > 0 \\land a \\ne 1 \\land b > 0", O::solve("u = \\frac{\\ln b}{\\ln a}")},
          {"a > 0 \\land a \\ne 1 \\land b \\le 0", O::none()},
          {"a = 1 \\land b = 1", O::all()},
          {"a = 1 \\land b \\ne 1", O::none()},
          {"a = 0 \\land b = 1", O::solve("u = 0")},
          {"a = 0 \\land b = 0", O::where("u > 0")},
          {"a = 0 \\land b \\ne 0 \\land b \\ne 1", O::none()},
          {"a = -1 \\land b = 1", O::solve("u = 2k")},
          {"a = -1 \\land b = -1", O::solve("u = 2k + 1")},
          {"a = -1 \\land b \\ne 1 \\land b \\ne -1", O::none()},
          {"a < 0 \\land a \\ne -1 \\land b = 1", O::solve("u = 0")},
          {"a < 0 \\land a \\ne -1 \\land b \\ne 1",
           O::unhandled("a negative base other than -1 takes integer exponents only, which this rule doesn't search")}}},

        {"exponential equals a constant", "e^{u} = b", {Axis::real("b", {0})},
         {{"b > 0", O::solve("u = \\ln b")},
          {"b \\le 0", O::none()}}},

        {"equal logarithms", "\\ln u = \\ln v", {},
         {{"", O::solve("u = v", "u > 0")}}},

        {"logarithm equals a constant", "\\ln u = b", {},
         {{"", O::solve("u = e^{b}")}}},

        // log_a u = b is read as ln u / ln a = b.
        {"logarithm to a base", "\\log_{a} u = b", {Axis::real("a", {0, 1})},
         {{"a > 0 \\land a \\ne 1", O::solve("u = a^{b}")},
          {"a \\le 0 \\lor a = 1", O::none()}}},

        // ---- powers, roots and absolute values ---------------------------------------------------------------------
        {"square equals a constant", "u^{2} = b", {Axis::real("b", {0})},
         {{"b > 0", O::solve("u = \\sqrt{b} \\lor u = -\\sqrt{b}")},
          {"b = 0", O::solve("u = 0")},
          {"b < 0", O::none()}}},

        // n-th powers; the parity of n is tested as (-1)^n = ±1.
        {"power of the unknown", "u^{n} = b", {Axis::parity("n"), Axis::real("b", {0})},
         {{"(-1)^{n} = -1 \\land b \\ge 0", O::solve("u = b^{\\frac{1}{n}}")},
          {"(-1)^{n} = -1 \\land b < 0", O::solve("u = -\\left(-b\\right)^{\\frac{1}{n}}")},
          {"(-1)^{n} = 1 \\land b > 0", O::solve("u = b^{\\frac{1}{n}} \\lor u = -b^{\\frac{1}{n}}")},
          {"(-1)^{n} = 1 \\land b = 0", O::solve("u = 0")},
          {"(-1)^{n} = 1 \\land b < 0", O::none()}}},

        {"square root equals a constant", "\\sqrt{u} = b", {Axis::real("b", {0})},
         {{"b \\ge 0", O::solve("u = b^{2}")},
          {"b < 0", O::none()}}},

        {"equal absolute values", "\\left|u\\right| = \\left|v\\right|", {},
         {{"", O::solve("u = v \\lor u = -v")}}},

        {"absolute value equals a constant", "\\left|u\\right| = b", {Axis::real("b", {0})},
         {{"b > 0", O::solve("u = b \\lor u = -b")},
          {"b = 0", O::solve("u = 0")},
          {"b < 0", O::none()}}},

        // A product is 0 when a factor is; a solution where the other factor is undefined is dropped later.
        {"zero product", "u v = 0", {},
         {{"", O::solve("u = 0 \\lor v = 0")}}},

        // ---- trigonometry: periodic families, k an integer ---------------------------------------------------------
        {"sine equals a constant", "\\sin u = b", {Axis::real("b", {-1, 0, 1})},
         {{"b < -1 \\lor b > 1", O::none()},
          {"b = 1", O::solve("u = \\frac{\\pi}{2} + 2k\\pi")},
          {"b = -1", O::solve("u = -\\frac{\\pi}{2} + 2k\\pi")},
          {"b = 0", O::solve("u = k\\pi")},
          {"b > -1 \\land b < 1 \\land b \\ne 0", O::solve("u = \\arcsin b + 2k\\pi \\lor u = \\pi - \\arcsin b + 2k\\pi")}}},

        {"cosine equals a constant", "\\cos u = b", {Axis::real("b", {-1, 0, 1})},
         {{"b < -1 \\lor b > 1", O::none()},
          {"b = 1", O::solve("u = 2k\\pi")},
          {"b = -1", O::solve("u = \\pi + 2k\\pi")},
          {"b = 0", O::solve("u = \\frac{\\pi}{2} + k\\pi")},
          {"b > -1 \\land b < 1 \\land b \\ne 0", O::solve("u = \\arccos b + 2k\\pi \\lor u = -\\arccos b + 2k\\pi")}}},

        {"tangent equals a constant", "\\tan u = b", {},
         {{"", O::solve("u = \\arctan b + k\\pi")}}},

        // ---- isolation moves: undo one operation around the unknown ------------------------------------------------
        {"subtract a term", "u + c = b", {}, {{"", O::solve("u = b - c")}}},
        {"add a term", "u - c = b", {}, {{"", O::solve("u = b + c")}}},
        {"subtract from a constant", "c - u = b", {}, {{"", O::solve("u = c - b")}}},
        {"negate", "-u = b", {}, {{"", O::solve("u = -b")}}},
        {"divide by a factor", "c u = b", {Axis::real("c", {0}), Axis::real("b", {0})},
         {{"c \\ne 0", O::solve("u = \\frac{b}{c}")},
          {"c = 0 \\land b = 0", O::all()},
          {"c = 0 \\land b \\ne 0", O::none()}}},
        {"multiply by a divisor", "\\frac{u}{c} = b", {Axis::real("c", {0})},
         {{"c \\ne 0", O::solve("u = b c")},
          {"c = 0", O::none()}}},
        {"invert a quotient", "\\frac{c}{u} = b", {Axis::real("b", {0}), Axis::real("c", {0})},
         {{"b \\ne 0 \\land c \\ne 0", O::solve("u = \\frac{c}{b}")},
          {"b \\ne 0 \\land c = 0", O::none()},
          {"b = 0 \\land c = 0", O::all("u \\ne 0")},
          {"b = 0 \\land c \\ne 0", O::none()}}},
    };
    return rules;
}

} // namespace solve
} // namespace cppmath
