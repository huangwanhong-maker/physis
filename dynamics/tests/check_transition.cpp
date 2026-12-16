// Checks of physis/dynamics/transition.hpp: a linear field's transition matrix against its matrix exponential;
// the pendulum's against central differences and its determinant 1; the derivative of the crossing of a surface
// against differences; states shown at given instants.

#include <calx/linalg/expm.hpp>
#include <calx/verification/check.hpp>
#include <physis/dynamics/transition.hpp>

using namespace physis::dynamics;

struct Pendulum {
  template <class T>
  std::array<T, 2> operator()(double t, const std::array<T, 2>& x) const {
    using std::sin;
    return {x[1], 0.2 * std::cos(t) - sin(x[0])};
  }
};
struct Linear {
  template <class T>
  std::array<T, 3> operator()(double, const std::array<T, 3>& x) const {
    return {x[1] - 0.1 * x[0], 2.0 * x[2] - x[0], 0.3 * x[0] - x[1] - 0.5 * x[2]};
  }
};

int main() {
  calx::verification::Suite s;
  {
    calx::linalg::Matrix A(3);
    const double a[9] = {-0.1, 1, 0, -1, 0, 2, 0.3, -1, -0.5};
    for (int i = 0; i < 9; i++) A.a[i] = a[i] * 2.5;
    const auto E = calx::linalg::expm(A);
    const auto r = transition<3>(Linear{}, 0, {1, 2, 3}, 2.5);
    double m = 0;
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) m = std::max(m, std::fabs(E(i, j) - r.phi[i][j]));
    s.check("a linear field: Φ is the exponential", m, 1e-11);
  }
  const std::array<double, 2> x0{0.4, 1.1};
  const auto r = transition<2>(Pendulum{}, 0.3, x0, 6);
  {
    double m = 0;
    for (int j = 0; j < 2; j++) {
      auto a = x0, b = x0;
      a[j] += 1e-5;
      b[j] -= 1e-5;
      const auto p = flow<2>(Pendulum{}, 0.3, a, 6), q = flow<2>(Pendulum{}, 0.3, b, 6);
      for (int i = 0; i < 2; i++) m = std::max(m, std::fabs((p.x[i] - q.x[i]) / 2e-5 - r.phi[i][j]));
    }
    s.check("the driven pendulum: Φ against differences", m, 1e-7);
    s.check("its flow keeps area: det Φ = 1", r.phi[0][0] * r.phi[1][1] - r.phi[0][1] * r.phi[1][0] - 1, 1e-11);
  }
  {
    auto top = [](double, const std::array<double, 2>& x) { return x[1]; };
    const auto c = transition_until<2>(Pendulum{}, 0.3, x0, 20, top, Crossing::falling);
    s.require("the pendulum turns", c.crossed);
    s.check("where its speed is zero", c.x[1], 1e-13);
    const auto D = at_crossing<2>(Pendulum{}, c, {0, 1});
    double m = 0;
    for (int j = 0; j < 2; j++) {
      auto a = x0, b = x0;
      a[j] += 1e-5;
      b[j] -= 1e-5;
      m = std::max(m, std::fabs((flow_until<2>(Pendulum{}, 0.3, a, 20, top, Crossing::falling).x[0] - flow_until<2>(Pendulum{}, 0.3, b, 20, top, Crossing::falling).x[0]) / 2e-5 - D[0][j]));
    }
    s.check("the derivative of the turning angle, against differences", m, 1e-7);
  }
  {
    double m = 0;
    int shown = 0;
    flow_through<2>(Pendulum{}, 0.3, x0, {0.3, 1, 2.2, 5.1, 6}, [&](std::size_t, double t, const std::array<double, 2>& x) {
      shown++;
      const auto d = flow<2>(Pendulum{}, 0.3, x0, t);
      m = std::max({m, std::fabs(d.x[0] - x[0]), std::fabs(d.x[1] - x[1])});
    });
    s.require("every instant shown", shown == 5);
    s.check("states shown within the steps", m, 1e-10);
  }
  return s.done();
}
