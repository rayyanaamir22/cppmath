#include "cppmath/abstract_algebra/lie/Heisenberg.hpp"
#include <cmath>
#include <stdexcept>

namespace cppmath {
namespace abstract_algebra {
namespace example {

HeisenbergAlgebra::HeisenbergAlgebra()
    : LieAlgebra("Heisenberg", 0),
      bracket_("HeisenbergBracket", [](const HeisenbergElement& a, const HeisenbergElement& b) {
          return HeisenbergElement{0, 0, a.x * b.y - a.y * b.x};   // only X and Y fail to commute
      }) {}

HeisenbergElement HeisenbergAlgebra::from_coordinates(const std::vector<double>& c) const {
    if (c.size() != 3) throw std::invalid_argument("Heisenberg algebra: needs 3 coordinates");
    return {c[0], c[1], c[2]};
}

HeisenbergGroup::HeisenbergGroup(double tolerance)
    : LieGroup("H_3", tolerance),
      product_("HeisenbergProduct",
               [](const HeisenbergGroupElement& a, const HeisenbergGroupElement& b) {
                   return HeisenbergGroupElement{a.x + b.x, a.y + b.y, a.z + b.z + a.x * b.y};   // the matrix product
               },
               HeisenbergGroupElement{0, 0, 0}, false) {}

HeisenbergGroupElement HeisenbergGroup::inverse(const HeisenbergGroupElement& g) const { return {-g.x, -g.y, -g.z + g.x * g.y}; }

HeisenbergGroupElement HeisenbergGroup::exp(const HeisenbergElement& x) const {
    // X² = [[0, 0, xy], 0, 0] and X³ = 0, so exp(X) = I + X + X²/2 exactly
    return {x.x, x.y, x.z + x.x * x.y / 2};
}

HeisenbergElement HeisenbergGroup::log(const HeisenbergGroupElement& g) const { return {g.x, g.y, g.z - g.x * g.y / 2}; }

double HeisenbergGroup::distance(const HeisenbergGroupElement& a, const HeisenbergGroupElement& b) const {
    return std::hypot(a.x - b.x, std::hypot(a.y - b.y, a.z - b.z));
}

HeisenbergElement HeisenbergGroup::adjoint(const HeisenbergGroupElement& g, const HeisenbergElement& x) const {
    return {x.x, x.y, x.z + g.x * x.y - g.y * x.x};   // g X g⁻¹ as matrices
}

bool HeisenbergGroup::contains(const HeisenbergGroupElement& g) const {
    return std::isfinite(g.x) && std::isfinite(g.y) && std::isfinite(g.z);
}

std::vector<HeisenbergGroupElement> HeisenbergGroup::elements() const {
    std::vector<HeisenbergGroupElement> out;
    for (int x = -1; x <= 1; ++x)
        for (int y = -1; y <= 1; ++y)
            for (int z = -1; z <= 1; ++z) out.push_back({double(x), double(y), double(z)});
    return out;
}

} // namespace example
} // namespace abstract_algebra
} // namespace cppmath
