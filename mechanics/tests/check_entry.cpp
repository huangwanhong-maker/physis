// Checks of physis/mechanics/entry.hpp: Allen and Eggers's closed forms against the motion integrated without gravity, and near it with; equilibrium glide's range; a
// gravity turn's losses.

#include <calx/verification/check.hpp>
#include <physis/dynamics/transition.hpp>
#include <physis/mechanics/entry.hpp>

#include <algorithm>
#include <vector>

using namespace physis::mechanics;
namespace dy = physis::dynamics;
using calx::verification::relative;
constexpr double deg = std::numbers::pi / 180;

int main() {
  calx::verification::Suite s;
  const double mu = 3.986004415e14, R = 6378136.3;
  const AllenEggers ae{7500, -60 * deg, 7200, 1.5, 5000};
  auto rho = [&](double h) { return ae.density(h); };
  {
    // Over a sphere so large and light that neither gravity nor curvature acts.
    const AtmosphericFlight flight{1e-9, 1e12, ae.ballistic};
    auto f = flight.field(rho);
    double worst = 0, most = 0, at = 0, hot = 0, where = 0;
    std::vector<double> t;
    for (int k = 0; k <= 20000; k++) t.push_back(20.0 * k / 20000);
    dy::flow_through<5>(f, 0, {7500, ae.angle, 1e12 + 1.2e5, 0, 0}, t, [&](std::size_t, double, const std::array<double, 5>& x) {
      const double h = x[2] - 1e12;
      worst = std::max(worst, std::fabs(x[0] / ae.speed(h) - 1));
      const double d = rho(h) * x[0] * x[0] / (2 * ae.ballistic), q = stagnation_heating(rho(h), x[0], 1);
      if (d > most) most = d, at = h;
      if (q > hot) hot = q, where = h;
    }, {1e-9, 1e-12});
    s.check("Allen and Eggers's speed against the motion", worst, 1e-5);
    s.check("  the greatest deceleration", relative(most, ae.greatest_deceleration()), 1e-5);
    s.check("  its altitude", at - ae.altitude_of_greatest_deceleration(), 10, "m");
    s.check("  that of the greatest heating", where - ae.altitude_of_greatest_heating(), 10, "m");
    s.require("  it heats first", where > at);
  }
  {
    const AtmosphericFlight flight{mu, R, 500};
    double most = 0;
    std::vector<double> t;
    for (int k = 0; k <= 4000; k++) t.push_back(22.0 * k / 4000);
    dy::flow_through<5>(flight.field(rho), 0, {7500, ae.angle, R + 1.2e5, 0, 0}, t, [&](std::size_t, double, const std::array<double, 5>& x) { most = std::max(most, rho(x[2] - R) * x[0] * x[0] / 1000); }, {1e-6, 1e-10});
    s.check("with the Earth's gravity, the deceleration within 5%, whatever the body", relative(most, ae.greatest_deceleration()), 0.05);
  }
  {
    // A glider of L/D = 2 started in equilibrium.
    const double LD = 2, beta = 1000, v0 = 7000, v1 = 2000;
    const AtmosphericFlight flight{mu, R, beta, LD};
    const double H = 7200, h0 = -H * std::log(equilibrium_glide_density(v0, LD, beta, mu, R + 6e4) / 1.5);
    // Its angle in equilibrium: sin γ = −(H/v)·(dρ/ρ)/dt, small.
    const double g = mu / (R * R), angle = -2 * g * H / (LD * v0 * v0);
    auto f = flight.field(rho);
    const auto e = dy::flow_until<5>(f, 0, {v0, angle, R + h0, 0, 0}, 1e5, [&](double, const std::array<double, 5>& x) { return x[0] - v1; }, calx::integrators::Crossing::either, 0, {1e-6, 1e-10});
    const double r = R + 5e4, range = equilibrium_glide_range(v0, LD, mu, r) - equilibrium_glide_range(v1, LD, mu, r);
    s.require("a glide from 7 to 2 km/s", e.crossed, std::to_string(e.x[3] * R / 1e3) + " km");
    s.check("  its range near equilibrium glide's", relative(e.x[3] * r, range), 0.03);
  }
  {
    // A gravity turn without air: the energy gained is the thrust's work; speed lost to gravity.
    const double m0 = 1e5, c = 3400, T = 2.2e6;
    const GravityTurn g{mu, R, T, c, 0};
    const double burn = 100;
    auto none = [](double) { return 0.0; };
    // The work ∫Tv dt − ½v²dm/dt… per unit mass: d(½v² − μ/r)/dt = Tv/m.
    auto f = [&](double t, const std::array<double, 6>& x) {
      const auto d = g.field(none)(t, {x[0], x[1], x[2], x[3], x[4]});
      return std::array<double, 6>{d[0], d[1], d[2], d[3], d[4], T * x[0] / x[4]};
    };
    const auto e = dy::flow<6>(f, 0, {100, 85 * deg, R, 0, m0, 0}, burn, {1e-9, 1e-12}).x;
    s.check("a gravity turn's energy is the thrust's work", relative(0.5 * e[0] * e[0] - mu / e[2] - 5000 + mu / R, e[5]), 1e-9);
    const double ideal = c * std::log(m0 / e[4]), lost = 100 + ideal - e[0];
    s.require("  it bends by itself, and loses speed to gravity", e[1] < 85 * deg && lost > 0 && lost < g.mu / (R * R) * burn, std::to_string(e[1] / deg) + "°, " + std::to_string(lost) + " m/s");
  }
  return s.done();
}
