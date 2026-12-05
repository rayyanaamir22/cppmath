#pragma once
#include "cppmath/core/Expression.hpp"
#include "cppmath/core/Signature.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include <string>

namespace cppmath {
namespace core {
namespace parse {

/**
 * @brief Reads LaTeX math into the same expression trees as `Parser`: `\frac{1}{x} = 5`, `x^{2} - 3x + 1`.
 *
 * The two readers are interchangeable: everything downstream (simplify, differentiate, solve, the printers) sees only
 * trees. `latex()` (Printer.hpp) writes this syntax back, and `LatexParser().parse(latex(e))` equals `e`.
 *
 * What it reads, besides numbers and the usual `+ - * / = < > !`:
 *  - `\frac{a}{b}` (and `\dfrac`, `\tfrac`), `a^{b}` and `a^2`, `\sqrt{x}`, `\sqrt[n]{x}` (as x^(1/n)), `\cdot`, `\times`;
 *  - products by juxtaposition: `2x`, `xy`, `x(y+1)`, `2\sqrt{x}`;
 *  - functions `\sin \cos \tan \exp \ln \log`, with or without the backslash, with or without parentheses
 *    (`\sin x`, `\sin\left(x\right)`), and `\sin^2 x` for sin(x)^2; `\log` is the natural log, `\log_{b}` base b;
 *  - `e^{x}` is exp(x); `\pi`, `\infty`, `e`; `|x|` (or `\left| x \right|`) is abs, or the cardinality of a set;
 *  - `\le \ge \ne \in \cup \cap \setminus \subseteq \land \lor \lnot`, `\emptyset`, `\mathbb{R}`, `\top`, `\bot`;
 *  - `\{1, 2\}`, intervals `[a, b)`, `\{ x \in A \mid P \}`;
 *  - `\sum_{i=1}^{n} f` and `\prod` (the body runs to the next `+` or `-`), `\int_{a}^{b} f \, dx`;
 *  - `\left( \right)` and other delimiters, spacing (`\,` `\;` `\quad`), and `$ … $` delimiters, which are ignored.
 *
 * **Names.** As in LaTeX, a letter is a variable on its own: `xy` is x·y. Greek letters are written `\theta`; subscripts
 * make longer names, `x_1` (read as `x₁`) and `v_{max}` (as `v_max`); any name can be written `\operatorname{rate}`.
 * `\operatorname{name}(…)` also reaches every operator that has no LaTeX form of its own (`if`, `complement`, …).
 *
 * The Signature must outlive the parser and the trees it returns.
 */
class LatexParser {
public:
    /** @param signature operators to recognise; must outlive the parser and the trees it returns. */
    explicit LatexParser(const Signature& signature = Signature::standard());

    /** @brief Parse `source`; every variable is a Real. @throws ParseError with the position of the problem. */
    ExprPtr parse(const std::string& source) const;
    /**
     * @brief Parse `source`, giving the variables named in `declared` the sorts listed there.
     * @throws ParseError with the position of the problem (including an unknown command or a sort mismatch).
     */
    ExprPtr parse(const std::string& source, const SortDeclarations& declared) const;

private:
    const Signature& sig_;
};

/**
 * @brief Whether text looks like LaTeX rather than the plain syntax: it has a command (a backslash and a letter, or `\{`,
 *        `\,` …) or a braced script (`^{`, `_{`). Plain set difference, `A \ B`, has a backslash and a space, and is not.
 */
bool looks_like_latex(const std::string& text);

} // namespace parse
} // namespace core
} // namespace cppmath
