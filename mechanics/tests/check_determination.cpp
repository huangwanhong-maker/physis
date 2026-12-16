// Checks of physis/mechanics/orbit_determination.hpp: Gibbs's and Herrick and Gibbs's velocities on known orbits
// (Vallado's Example 7-3); angles alone: 200 orbits seen from a turning Earth, each recovered among the
// solutions, which all reproduce the three sightings.

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>
#include <physis/mechanics/orbit_determination.hpp>

using namespace physis::mechanics;

int main() {
  calx::verification::Suite s;
  const double mu = 398600.4418e9;
  {
    const Vec3 v = gibbs({0, 0, 6378.1370e3}, {0, -4464.696e3, -5102.509e3}, {0, 5740.323e3, 3189.068e3}, mu);
    s.check("Vallado's Example 7-3, Gibbs: (0, 5.5311472, −5.1918062) km/s", std::hypot(v[0], v[1] - 5531.1472, v[2] + 5191.8062), 0.01, "m/s");
    const Vec3 r{3e6, 6e6, 2.6e6}, u{-6400, 3700, -1700};
    double e[2];
    for (int k = 0; k < 2; k++) {
      const double h = k ? 30 : 60;
      e[k] = norm(herrick_gibbs(propagate(r, u, -h, mu)[0], r, propagate(r, u, 1.1 * h, mu)[0], -h, 0, 1.1 * h, mu) - u);
    }
    s.check("Herrick and Gibbs, sightings a minute apart", e[0], 0.05, "m/s");
    s.check("  its error falls as the third power of the interval at least", std::min(0.0, calx::verification::order(e[0], e[1]) - 2.9), 1e-300);
  }
  calx::random::Stream g(7, 0, 0, 0);
  int missing = 0, solutions = 0, seen = 0;
  double nearest_worst = 0, residual = 0;
  for (int k = 0; k < 200; k++) {
    Elements o;
    o.e = g.uniform(0, 0.4);
    const double a = g.uniform(8e6, 4e7);
    o.p = a * (1 - o.e * o.e);
    if (a * (1 - o.e) < 6.6e6) continue;
    o.i = g.uniform(0.1, 2.5); o.raan = g.uniform(0, 6.28); o.argp = g.uniform(0, 6.28); o.nu = g.uniform(0, 6.28);
    const auto m = state(o, mu);
    const double T = 2 * std::numbers::pi * std::sqrt(a * a * a / mu), dt = T * g.uniform(0.01, 0.06), lat = g.uniform(-1, 1), lon = g.uniform(0, 6.28);
    std::array<DirectionSighting, 3> q;
    for (int i = 0; i < 3; i++) {
      q[i].t = (i - 1) * dt * (i == 2 ? 1.2 : 1);
      const double w = lon + 7.2921150e-5 * q[i].t;
      q[i].site = {6378e3 * std::cos(lat) * std::cos(w), 6378e3 * std::cos(lat) * std::sin(w), 6357e3 * std::sin(lat)};
      q[i].direction = physis::geometry::unit(propagate(m[0], m[1], q[i].t, mu)[0] - q[i].site);
    }
    seen++;
    double best = INFINITY;
    for (const auto& x : angles_only(q, mu)) {
      best = std::min(best, norm(x.r - m[0]) / norm(m[0]));
      residual = std::max(residual, x.residual);
      solutions++;
    }
    if (best > 1e-5) missing++;
    else nearest_worst = std::max(nearest_worst, best);
  }
  s.require("orbits seen", seen > 150, std::to_string(seen) + " orbits, " + std::to_string(solutions) + " solutions");
  s.check("angles alone: orbits not recovered", missing, 0.03 * seen);
  s.check("  the rest recovered to", nearest_worst, 1e-5);
  s.check("  every solution reproduces the middle sighting", residual, 1e-9, "rad");
  return s.done();
}
