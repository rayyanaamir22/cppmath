// Lie algebras, the exponential map, tangent vectors and integration.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <cmath>
#include <random>
#include <stdexcept>
#include "cppmath/abstract_algebra/group/GroupAlgorithms.hpp"
#include "cppmath/abstract_algebra/lie/DoubleCover.hpp"
#include "cppmath/abstract_algebra/lie/Heisenberg.hpp"
#include "cppmath/abstract_algebra/lie/LieAlgorithms.hpp"
#include "cppmath/abstract_algebra/lie/Rotation.hpp"
#include "cppmath/abstract_algebra/quaternion/Quaternions.hpp"

using namespace cppmath::abstract_algebra;
using namespace cppmath::abstract_algebra::example;
using cppmath::geometry::Matrix3;
using cppmath::linalg::Vector;
using Q = Quaternion;

namespace {
const double PI = 3.14159265358979323846;
std::mt19937 rng(2);
double uniform(double lo, double hi) { return std::uniform_real_distribution<double>(lo, hi)(rng); }
Vector random_vector(double size) { return {uniform(-size, size), uniform(-size, size), uniform(-size, size)}; }
template <class L>
std::vector<typename L::element_type> random_elements(const L& algebra, int count, double size) {
    std::vector<typename L::element_type> out;
    for (int n = 0; n < count; ++n) {
        std::vector<double> c(algebra.dimension());
        for (double& v : c) v = uniform(-size, size);
        out.push_back(algebra.from_coordinates(c));
    }
    return out;
}
}

TEST_CASE("Lie algebra axioms: so(2), so(3), su(2), Heisenberg") {
    CHECK(check_lie_axioms(SO2Algebra(), random_elements(SO2Algebra(), 5, 3)));
    const SO3Algebra so3;
    CHECK(check_lie_axioms(so3, random_elements(so3, 6, 3)));
    const SU2Algebra su2;
    CHECK(check_lie_axioms(su2, random_elements(su2, 6, 3)));
    const HeisenbergAlgebra h;
    CHECK(check_lie_axioms(h, random_elements(h, 6, 3)));
    // su(2) is so(3) with the bracket doubled
    for (const auto& v : random_elements(so3, 4, 2))
        for (const auto& w : random_elements(so3, 4, 2)) {
            const Q b = su2.bracket(Q::pure(v), Q::pure(w));
            const Vector c = so3.bracket(v, w);
            for (std::size_t i = 0; i < 3; ++i) CHECK(su2.coordinates(b)[i] == doctest::Approx(2 * c[i]));
        }
    CHECK(so3.basis().size() == 3);
    CHECK(so3.zero() == Vector{0, 0, 0});
    CHECK_THROWS_AS(so3.from_coordinates({1, 2}), std::invalid_argument);
    CHECK_FALSE(su2.contains(Q(1, 0, 0, 0)));
}

namespace {
// ℝ² with a "bracket" that is symmetric, so not a Lie algebra: the checker must say so.
struct Pair {
    double a, b;
};
class NotLie : public LieAlgebra<NotLie, Pair> {
public:
    NotLie() : LieAlgebra("not Lie", 0), bracket_("symmetric", [](const Pair& x, const Pair& y) { return Pair{x.a * y.a, 0}; }) {}
    const AlgebraicOperation<Pair, NotLie>& bracket_op() const override { return bracket_; }
    std::size_t dimension() const override { return 2; }
    std::vector<double> coordinates(const Pair& x) const override { return {x.a, x.b}; }
    Pair from_coordinates(const std::vector<double>& c) const override { return {c[0], c[1]}; }

private:
    LieBracket<Pair, NotLie> bracket_;
};
}

TEST_CASE("the axiom checker rejects a bracket that isn't antisymmetric") {
    const NotLie bad;
    CHECK_FALSE(check_lie_axioms(bad, {Pair{1, 2}, Pair{-3, 1}}));
}

TEST_CASE("exp and log") {
    SO3 so3;
    for (int n = 0; n < 200; ++n) {
        const Vector w = random_vector(1.8);                // |w| < π, where log is the inverse of exp
        const Matrix3 r = so3.exp(w);
        CHECK(so3.contains(r));
        const Vector back = so3.log(r);
        for (std::size_t i = 0; i < 3; ++i) CHECK(back[i] == doctest::Approx(w[i]).epsilon(1e-9));
        // exp(w) rotates by |w| about w, as the quaternion of the half angle does
        const Q q = Q::from_axis_angle(w, w.magnitude());
        CHECK(so3.distance(r, q.to_matrix()) <= 1e-12);
        // the double cover on the algebras: exp_SU(2)(v) gives the rotation exp_SO(3)(2v)
        UnitQuaternions su2;
        const Q v = Q::pure(w) * 0.5;
        CHECK(so3.distance(su2.exp(v).to_matrix(), so3.exp(w)) <= 1e-12);
        // one-parameter subgroups: exp(sX) exp(tX) = exp((s + t)X)
        const double s = uniform(-2, 2), t = uniform(-2, 2);
        CHECK(so3.equal(so3.compose(so3.exp(w * s), so3.exp(w * t)), so3.exp(w * (s + t))));
    }
    CHECK(so3.log(so3.identity()) == Vector{0, 0, 0});
    const Vector tiny{1e-9, -2e-9, 3e-9};                 // small angles use the series, without cancellation
    const Vector back = so3.log(so3.exp(tiny));
    for (std::size_t i = 0; i < 3; ++i) CHECK(back[i] == doctest::Approx(tiny[i]).epsilon(1e-6));
    const Vector half = so3.log(so3.exp(Vector{0, 0, PI}));   // a half turn: either sign of the axis is right
    CHECK(std::fabs(half[2]) == doctest::Approx(PI));
    CHECK(so3.log(so3.exp(Vector{0, 0, 3 * PI / 2}))[2] == doctest::Approx(-PI / 2));   // the principal value

    UnitQuaternions su2;
    for (int n = 0; n < 100; ++n) {
        const Q v = Q::pure(random_vector(1.7));
        CHECK(su2.log(su2.exp(v)).approx_equal(v, 1e-12));
    }
    CHECK(su2.log(Q(-1)).approx_equal(Q(0, PI, 0, 0), 1e-15));
    CHECK(su2.distance(Q(1), Q(-1)) == doctest::Approx(PI));   // distinct in SU(2), the same rotation in SO(3)
    CHECK(exp(log(Q(1, 2, -3, 0.5))).approx_equal(Q(1, 2, -3, 0.5), 1e-12));
    CHECK_THROWS_AS(log(Q(0)), std::invalid_argument);

    HeisenbergGroup h;
    for (int n = 0; n < 100; ++n) {
        const HeisenbergElement x{uniform(-5, 5), uniform(-5, 5), uniform(-5, 5)};
        const auto back2 = h.log(h.exp(x));
        CHECK(back2.x == x.x);
        CHECK(back2.z == doctest::Approx(x.z));
    }
    // exp(X) exp(Y) = exp(X + Y + [X, Y]/2) exactly, since all longer brackets vanish
    const HeisenbergAlgebra& a = h.algebra();
    const HeisenbergElement x{1.5, -2, 0.25}, y{0.5, 3, -1};
    CHECK(h.equal(h.compose(h.exp(x), h.exp(y)), h.exp(a.add(a.add(x, y), a.scale(0.5, a.bracket(x, y))))));

    SO2 so2;
    CHECK(so2.log(so2.exp(7.0)) == doctest::Approx(7.0 - 2 * PI));
    CHECK(so2.distance(PI - 0.1, -PI + 0.1) == doctest::Approx(0.2));
}

TEST_CASE("tangent vectors: the velocity of exp(tX) at every t is X") {
    SO3 so3;
    const Vector w{0.4, -0.9, 1.3};
    const std::function<Matrix3(double)> curve = [&](double t) { return so3.exp(w * t); };
    for (double t : {0.0, 0.7, 2.5}) {
        const Vector v = body_velocity(so3, curve, t);
        for (std::size_t i = 0; i < 3; ++i) CHECK(v[i] == doctest::Approx(w[i]).epsilon(1e-5));
    }
    HeisenbergGroup h;
    const HeisenbergElement x{1, 2, 3};
    const std::function<HeisenbergGroupElement(double)> path = [&](double t) { return h.exp(h.algebra().scale(t, x)); };
    const auto v = body_velocity(h, path, 1.3);
    CHECK(v.x == doctest::Approx(1));
    CHECK(v.z == doctest::Approx(3).epsilon(1e-5));
}

TEST_CASE("integrating a body-frame angular velocity") {
    SO3 so3;
    UnitQuaternions su2;
    const Vector w{0.3, -1.2, 0.8};
    // constant ω: the result is exp((t1 - t0) ω), whatever the number of steps
    const std::function<Vector(double)> constant = [&](double) { return w; };
    CHECK(so3.equal(integrate(so3, so3.identity(), constant, 0, 5, 7), so3.exp(w * 5)));
    // a varying ω: SO(3) and SU(2) agree, converge as the steps shrink, and stay in the group
    const std::function<Vector(double)> varying = [](double t) { return Vector{std::sin(t), 2 * std::cos(0.5 * t), 0.3 * t}; };
    const std::function<Q(double)> half = [&](double t) { return Q::pure(varying(t)) * 0.5; };
    const Matrix3 fine = integrate(so3, so3.identity(), varying, 0, 10, 20000);
    const Matrix3 coarse = integrate(so3, so3.identity(), varying, 0, 10, 200);
    const Q quaternion = integrate(su2, su2.identity(), half, 0, 10, 20000);
    CHECK(so3.distance(fine, quaternion.to_matrix()) <= 1e-9);
    CHECK(so3.distance(fine, coarse) <= 1e-3);
    CHECK(so3.contains(integrate(so3, so3.identity(), varying, 0, 100, 100000)));   // no drift off the group
    CHECK_THROWS_AS(integrate(so3, so3.identity(), varying, 0, 1, 0), std::invalid_argument);
}

namespace {
// The largest difference between two matrices of the same shape.
double max_diff(const cppmath::linalg::Matrix<double>& a, const cppmath::linalg::Matrix<double>& b) {
    double worst = 0;
    for (std::size_t i = 0; i < a.rows(); ++i)
        for (std::size_t j = 0; j < a.cols(); ++j) worst = std::max(worst, std::fabs(a(i, j) - b(i, j)));
    return worst;
}
template <class G>
double bch_error(const G& group, const typename G::algebra_element& x, const typename G::algebra_element& y, unsigned order) {
    const auto& a = group.algebra();
    return a.norm(a.subtract(group.log(group.compose(group.exp(x), group.exp(y))), bch(a, x, y, order)));
}
}

TEST_CASE("d. Baker-Campbell-Hausdorff") {
    HeisenbergGroup h;
    const HeisenbergAlgebra& a = h.algebra();
    for (int n = 0; n < 50; ++n) {                         // nilpotent: exact from order 2, however large X and Y are
        const HeisenbergElement x{uniform(-20, 20), uniform(-20, 20), uniform(-20, 20)}, y{uniform(-20, 20), uniform(-20, 20), 0};
        CHECK(bch_error(h, x, y, 1) > 1e-6);
        for (unsigned order : {2u, 3u, 4u}) CHECK(bch_error(h, x, y, order) <= 1e-9 * (1 + a.norm(x) * a.norm(y)));
    }
    // so(3) and su(2): halving X and Y divides the error of order n by about 2^(n+1)
    SO3 so3;
    UnitQuaternions su2;
    for (int n = 0; n < 20; ++n) {
        const Vector x = random_vector(1), y = random_vector(1);
        for (unsigned order = 1; order <= 4; ++order) {
            const double big = bch_error(so3, x * 0.04, y * 0.04, order), small = bch_error(so3, x * 0.02, y * 0.02, order);
            if (order > 1) CHECK(big < bch_error(so3, x * 0.04, y * 0.04, order - 1));   // each order improves
            CHECK(small <= big / std::pow(2.0, order + 1) * 1.6 + 1e-15);
        }
        const Q p = Q::pure(x) * 0.03, q = Q::pure(y) * 0.03;
        CHECK(bch_error(su2, p, q, 4) < bch_error(su2, p, q, 2));
        CHECK(bch_error(su2, p, q, 4) < 1e-8);
    }
    CHECK_THROWS_AS(bch(so3.algebra(), Vector{1, 0, 0}, Vector{0, 1, 0}, 5), std::invalid_argument);
}

TEST_CASE("e. adjoint representations and the Killing form") {
    const SO3Algebra so3a;
    const SU2Algebra su2a;
    const HeisenbergAlgebra ha;
    cppmath::linalg::Matrix<double> minus2(3, 3), minus8(3, 3), zero(3, 3);
    for (std::size_t i = 0; i < 3; ++i) { minus2(i, i) = -2; minus8(i, i) = -8; }
    CHECK(max_diff(killing_form(so3a), minus2) <= 1e-15);   // negative definite: SO(3) is compact
    CHECK(max_diff(killing_form(su2a), minus8) <= 1e-15);   // the same algebra with the bracket doubled
    CHECK(max_diff(killing_form(ha), zero) == 0);           // nilpotent
    CHECK(killing(SO2Algebra(), 1.0, 2.0) == 0);

    for (int n = 0; n < 30; ++n) {
        const Vector x = random_vector(2), y = random_vector(2), z = random_vector(2);
        // ad is a homomorphism into matrices, and the Killing form is invariant
        const auto lhs = ad_matrix(so3a, so3a.bracket(x, y));
        const auto rhs = ad_matrix(so3a, x) * ad_matrix(so3a, y);
        const auto rhs2 = ad_matrix(so3a, y) * ad_matrix(so3a, x);
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t j = 0; j < 3; ++j) CHECK(lhs(i, j) == doctest::Approx(rhs(i, j) - rhs2(i, j)));
        CHECK(killing(so3a, so3a.bracket(z, x), y) + killing(so3a, x, so3a.bracket(z, y)) == doctest::Approx(0).epsilon(1e-12).scale(100));
    }

    SO3 so3;
    UnitQuaternions su2;
    HeisenbergGroup h;
    for (int n = 0; n < 50; ++n) {
        const Matrix3 g = so3.exp(random_vector(2)), k = so3.exp(random_vector(2));
        const Vector x = random_vector(2), y = random_vector(2);
        // exact adjoint against its definition
        const Vector exact = so3.adjoint(g, x), numeric = numerical_adjoint(so3, g, x);
        for (std::size_t i = 0; i < 3; ++i) CHECK(exact[i] == doctest::Approx(numeric[i]).epsilon(1e-7));
        // Ad_g is an automorphism; Ad_{gk} = Ad_g Ad_k; g exp(X) g⁻¹ = exp(Ad_g X)
        const Vector b1 = so3.adjoint(g, so3.algebra().bracket(x, y)), b2 = so3.algebra().bracket(so3.adjoint(g, x), so3.adjoint(g, y));
        for (std::size_t i = 0; i < 3; ++i) CHECK(b1[i] == doctest::Approx(b2[i]));
        CHECK(max_diff(adjoint_matrix(so3, so3.compose(g, k)), adjoint_matrix(so3, g) * adjoint_matrix(so3, k)) <= 1e-12);
        CHECK(so3.equal(so3.compose(so3.compose(g, so3.exp(x)), so3.inverse(g)), so3.exp(so3.adjoint(g, x))));

        const Q q = su2.exp(Q::pure(random_vector(1.5))), v = Q::pure(random_vector(2));
        CHECK(su2.adjoint(q, v).approx_equal(numerical_adjoint(su2, q, v), 1e-8));
        const HeisenbergGroupElement hg{uniform(-3, 3), uniform(-3, 3), uniform(-3, 3)};
        const HeisenbergElement hx{uniform(-3, 3), uniform(-3, 3), uniform(-3, 3)};
        const auto he = h.adjoint(hg, hx), hn = numerical_adjoint(h, hg, hx);
        CHECK(he.z == doctest::Approx(hn.z).epsilon(1e-8));
    }
    // ad is the derivative of Ad: (Ad_exp(hY) X - X)/h tends to [Y, X]
    const Vector x{0.3, -1, 0.5}, y{1, 0.2, -0.4};
    const double step = 1e-6;
    const Vector difference = (so3.adjoint(so3.exp(y * step), x) - x) / step, bracket = so3.algebra().bracket(y, x);
    for (std::size_t i = 0; i < 3; ++i) CHECK(difference[i] == doctest::Approx(bracket[i]).epsilon(1e-5));
}

TEST_CASE("f. the double cover SU(2) -> SO(3)") {
    UnitQuaternions su2;
    SO3 so3;
    std::vector<Q> units;
    for (int n = 0; n < 10; ++n) units.push_back(su2.exp(Q::pure(random_vector(2))));
    units.push_back(Q(-1));
    CHECK(is_homomorphism(su2, so3, double_cover, units));
    CHECK(is_lie_algebra_homomorphism(su2.algebra(), so3.algebra(), double_cover_algebra, random_elements(su2.algebra(), 6, 2)));
    // q and -q: the kernel is {1, -1}
    for (const Q& q : units) CHECK(so3.equal(double_cover(q), double_cover(-q)));
    const auto in_kernel = kernel(su2, so3, double_cover);   // among the sample Q₈
    REQUIRE(in_kernel.size() == 2);
    CHECK(in_kernel[0] == Q(1));
    CHECK(in_kernel[1] == Q(-1));
    // the differential is v -> 2v, and the group map follows the algebra map: f(exp v) = exp(df v)
    for (const auto& v : random_elements(su2.algebra(), 10, 1.4)) {
        const Vector d = differential(su2, so3, double_cover, v), expected = double_cover_algebra(v);
        for (std::size_t i = 0; i < 3; ++i) CHECK(d[i] == doctest::Approx(expected[i]).epsilon(1e-8));
        CHECK(so3.equal(double_cover(su2.exp(v)), so3.exp(double_cover_algebra(v))));
    }
    // q -> the rotation of q²: it fixes the identity, but (pq)² differs from p²q², so it is not a homomorphism
    const auto not_hom = [](const Q& q) { return double_cover(q * q); };
    CHECK_FALSE(is_homomorphism(su2, so3, not_hom, units));
    // SO(2) -> SO(3), rotations about z, is a homomorphism
    SO2 so2;
    CHECK(is_homomorphism(so2, so3, [](double t) { return cppmath::geometry::rotation_z(t); }, so2.elements()));
}
