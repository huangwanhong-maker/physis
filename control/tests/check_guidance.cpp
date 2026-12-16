// Checks of physis/control/guidance.hpp: the zero-effort law arrives, at the cost of the optimum, at the time that a price on time asks; linear-tangent steering reaches its orbit, and every departure from it
// takes longer; a powered descent lands within its bounds, its relaxation exact, its thrust at one bound or the other.

#include <calx/verification/check.hpp>
#include <physis/control/guidance.hpp>
#include <physis/dynamics/transition.hpp>

using namespace physis::control;
namespace ge = physis::geometry;
namespace dy = physis::dynamics;
using calx::verification::relative;

int main() {
  calx::verification::Suite s;
  {
    const Vec3 r{1000, -400, 1500}, v{-50, 20, -60}, g{0, 0, -3.7}, o{0, 0, 0};
    const double T = 45;
    auto f = [&](double t, const std::array<double, 7>& x) {
      const Vec3 a = zem_zev({x[0], x[1], x[2]}, {x[3], x[4], x[5]}, o, o, g, T - t);
      return std::array<double, 7>{x[3], x[4], x[5], a[0] + g[0], a[1] + g[1], a[2] + g[2], 0.5 * ge::dot(a, a)};
    };
    const auto x = dy::flow<7>(f, 0, {r[0], r[1], r[2], v[0], v[1], v[2], 0}, T - 1e-3, {1e-11, 1e-11}).x;
    s.check("the zero-effort law arrives at rest", std::hypot(x[0], x[1], x[2]) + std::hypot(x[3], x[4], x[5]), 2e-2);
    // The optimum: with a = p + q t, ½∫a² in closed form.
    auto best = [&](double t) {
      const Vec3 Z = -1.0 * (r + t * v + 0.5 * t * t * g), W = -1.0 * (v + t * g);
      const Vec3 a0 = (6 / (t * t)) * Z - (2 / t) * W, a1 = (6 / t) * W - (12 / (t * t)) * Z;  // a(τ) = a0 + a1 τ/t
      return 0.5 * t * (ge::dot(a0, a0) + ge::dot(a0, a1) + ge::dot(a1, a1) / 3);
    };
    s.check("  at the optimum's cost", relative(x[6], best(T)), 1e-4);
    const double price = 5;
    const auto m = calx::optimisation::brent_minimise([&](double t) { return price * t + best(t); }, 1, 300, 1e-12);
    s.check("  its best time under a price", relative(time_to_go(r, v, 3.7, price), m.x), 1e-6);
  }
  {
    // To 200 km and 7.7 km/s with a thrust that grows as the mass falls.
    const double c = 4400, flow = 1.0 / 450;
    auto a = [&](double t) { return c * flow / (1 - flow * t); };
    const std::array<double, 3> guess{1.5, 0.004, 390};
    const auto A = linear_tangent_ascent(a, 9.0, 2e5, 7700, guess);
    s.require("linear-tangent ascent: found", A.converged, std::to_string(A.time) + " s");
    s.check("  at its height, level", std::hypot(A.end[1] - 2e5, A.end[3]), 1e-3, "m");
    double least = INFINITY, curve = 0;
    for (double e : {-0.2, -0.1, 0.1, 0.2})
      for (int k = 1; k <= 3; k++) {
        const auto B = linear_tangent_ascent(a, 9.0, 2e5, 7700, {A.tangent, A.slope, A.time}, [&](double x) { return e * std::sin(2 * std::numbers::pi * k * x); });
        if (B.converged) least = std::min(least, B.time - A.time);
        if (e == 0.2 && k == 1) curve = B.time - A.time;
        if (e == 0.1 && k == 1) curve /= 1;
      }
    const auto B1 = linear_tangent_ascent(a, 9.0, 2e5, 7700, {A.tangent, A.slope, A.time}, [&](double x) { return 0.1 * std::sin(2 * std::numbers::pi * x); });
    s.require("  every departure from it takes longer", least > 0, std::to_string(least) + " s at least");
    s.check("  by the square of the departure", curve / (B1.time - A.time) - 4, 0.6);
  }
  {
    // Mars: Açıkmeşe and Ploen's lander, 1905 kg, six engines between 0.3 and 0.8 of 3.1 kN canted by 27°.
    Lander L;
    L.mass = 1905, L.dry = 1505, L.exhaust = 225 * 9.807 * std::cos(27 * std::numbers::pi / 180);
    L.least_thrust = 6 * 0.3 * 3100 * std::cos(27 * std::numbers::pi / 180), L.most_thrust = 6 * 0.8 * 3100 * std::cos(27 * std::numbers::pi / 180);
    L.gravity = {0, 0, -3.7114};
    L.glide_slope = 4 * std::numbers::pi / 180;
    const Vec3 r{2000, 0, 1500}, v{100, 0, -75};
    const auto D = powered_descent(L, r, v, 40, 120, 48);
    s.require("a powered descent on Mars is found", D.found, std::to_string(D.propellant) + " kg in " + std::to_string(D.time) + " s");
    if (D.found) {
      s.check("  it lands at rest", ge::norm(D.r.back()) + ge::norm(D.v.back()), 1e-3, "m, m/s");
      s.check("  the relaxation is exact", D.slack, 1e-4);
      double low = INFINITY, high = 0, between = 0, under = 0;
      for (std::size_t k = 0; k < D.t.size(); k++) {
        low = std::min(low, D.thrust[k]), high = std::max(high, D.thrust[k]);
        between += D.thrust[k] > 1.03 * L.least_thrust && D.thrust[k] < 0.97 * L.most_thrust;
        under = std::max(under, std::hypot(D.r[k][0], D.r[k][1]) * std::tan(L.glide_slope) - D.r[k][2]);
      }
      s.require("  its thrust within the bounds", low > 0.999 * L.least_thrust && high < 1.001 * L.most_thrust, std::to_string(low) + " to " + std::to_string(high) + " N");
      s.require("  and at one of them, but for the switches", between <= 4, std::to_string(int(between)) + " nodes of 48 between");
      s.check("  above the cone", std::max(under, 0.0), 1e-3, "m");
      s.check("  about 400 kg of propellant", D.propellant - 400, 8, "kg");
      // Flown open loop, the mass flow by the thrust itself.
      auto f = [&](double t, const std::array<double, 7>& x) {
        const double h = D.t[1];
        const std::size_t k = std::min<std::size_t>(static_cast<std::size_t>(t / h), D.t.size() - 2);
        const double w = t / h - k;
        const Vec3 u = (1 - w) * D.acceleration[k] + w * D.acceleration[k + 1];
        return std::array<double, 7>{x[3], x[4], x[5], u[0] + L.gravity[0], u[1] + L.gravity[1], u[2] + L.gravity[2], -x[6] * ge::norm(u) / L.exhaust};
      };
      std::array<double, 7> x{r[0], r[1], r[2], v[0], v[1], v[2], L.mass};
      for (std::size_t k = 0; k + 1 < D.t.size(); k++) x = dy::flow<7>(f, D.t[k], x, D.t[k + 1] * (1 - 1e-15), {1e-9, 1e-10}).x;
      s.check("  flown open loop it lands", std::hypot(x[0], x[1], x[2]) + std::hypot(x[3], x[4], x[5]), 1e-2, "m, m/s");
      s.check("  with the mass it said", x[6] - D.mass.back(), 0.5, "kg");
    }
    Lander poor = L;
    poor.dry = 1700;
    s.require("with too little propellant none is", !powered_descent(poor, r, v, 70).found);
  }
  return s.done();
}
