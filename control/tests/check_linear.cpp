// Checks of physis/control/linear.hpp: the double integrator's regulator in closed form; controllability of relative motion about a circular orbit; the cost a closed loop pays against x₀ᵀPx₀; sampling;
// the observer as the regulator's dual.

#include <calx/verification/check.hpp>
#include <physis/control/linear.hpp>
#include <physis/mechanics/relative_motion.hpp>

using namespace physis::control;
using calx::verification::relative;

int main() {
  calx::verification::Suite s;
  Matrix I2 = Matrix::identity(2), I1 = Matrix::identity(1);
  {
    Matrix A(2);
    A(0, 1) = 1;
    const auto B = Rectangular::from_rows({{0}, {1}});
    const auto r = lqr(A, B, I2, I1);
    s.check("the double integrator's gains 1 and √3", std::hypot(r.K(0, 0) - 1, r.K(0, 1) - std::sqrt(3.0)), 1e-12);
    const double h = 0.3;
    const auto d = sampled(A, B, h);
    s.check("  sampled: ½h² and h", std::hypot(d.B(0, 0) - h * h / 2, d.B(1, 0) - h, d.A(0, 1) - h), 1e-15);
    // Sampled finely, the discrete regulator is the continuous one.
    const double q = 1e-4;
    const auto f = sampled(A, B, q);
    const auto e = lqr_discrete(f.A, f.B, q * I2, q * I1);
    s.check("  the discrete regulator in the limit", std::hypot(e.K(0, 0) - 1, e.K(0, 1) - std::sqrt(3.0)), 2e-4);
    const auto o = steady_observer(A, Rectangular::from_rows({{1, 0}}), I2, I1);
    s.check("  the observer of the position, its dual", std::hypot(o.K(0, 0) - std::sqrt(3.0), o.K(1, 0) - 1), 1e-12);
  }
  {
    // Relative motion about a circular orbit, n = 1: x radial, y along, z across.
    Matrix A(6);
    for (int i = 0; i < 3; i++) A(i, i + 3) = 1;
    A(3, 0) = 3, A(3, 4) = 2, A(4, 3) = -2, A(5, 2) = -1;
    auto push = [](std::vector<int> axes) { Rectangular B(6, axes.size()); for (std::size_t j = 0; j < axes.size(); j++) B(3 + axes[j], j) = 1; return B; };
    s.require("relative motion: controllable by all three thrusters", controllable(A, push({0, 1, 2})));
    s.require("  in its plane by the one along the track", controllable_dimension(A, push({1})) == 4);
    s.require("  not by the radial one, which leaves the drift", controllable_dimension(A, push({0})) == 3);
    s.require("  not across without its own", controllable_dimension(A, push({0, 1})) == 4);
    s.require("  observable from ranges along the track", controllable_dimension(calx::linalg::transpose(A), transposed(Rectangular::from_rows({{0, 1, 0, 0, 0, 0}}))) == 4);
    const auto B = push({1, 2});
    const auto r = lqr(A, B, Matrix::identity(6), 4.0 * I2);
    const auto C = closed_loop(A, B, r.K);
    s.require("its regulator with two thrusters holds it", stable(C) && !stable(A));
    // The cost paid: ∫ xᵀ(Q + KᵀRK)x dt by steps of the exact exponential and Simpson's rule.
    const double h = 0.01;
    const auto E = calx::linalg::expm(h / 2 * C);
    std::vector<double> x{1, -2, 0.5, 0.1, 0, -0.3};
    const auto W = Matrix::identity(6) + 4.0 * square(transposed(r.K) * r.K);
    auto form = [](const Matrix& M, const std::vector<double>& v) { const auto w = calx::linalg::multiply(M, v); double q = 0; for (std::size_t i = 0; i < v.size(); i++) q += v[i] * w[i]; return q; };
    const double expected = form(r.P, x);
    double cost = 0;
    for (int k = 0; k < 12000; k++) {
      const auto m = calx::linalg::multiply(E, x), e = calx::linalg::multiply(E, m);
      cost += h / 6 * (form(W, x) + 4 * form(W, m) + form(W, e));
      x = e;
    }
    s.check("  the cost it pays is x₀ᵀPx₀", relative(cost, expected), 1e-8);
    // The sampled system is Clohessy and Wiltshire's transition.
    const auto d = sampled(A, B, 0.7);
    const auto phi = physis::mechanics::clohessy_wiltshire(1, 0.7);
    double worst = 0;
    for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) worst = std::max(worst, std::fabs(d.A(i, j) - phi[i][j]));
    s.check("  sampled, it is Clohessy and Wiltshire's transition", worst, 1e-13);
  }
  return s.done();
}
