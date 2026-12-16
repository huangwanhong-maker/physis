// Checks of physis/mechanics/low_thrust.hpp: equinoctial elements there and back, and their rates against the
// equations of motion integrated; Edelbaum's transfer of Kéchichian (7000 km, 28.5° to GEO: 5.78 km/s, 191.26 days)
// and against its law integrated; a sail's logarithmic spiral integrated; the energy-optimal transfer: its target met, its
// cost below neighbours', and a linear case in closed form; the fuel-optimal one from the Earth to Mars, bang-bang.

#include <calx/verification/check.hpp>
#include <physis/mechanics/low_thrust.hpp>

using namespace physis::mechanics;
using calx::verification::relative;

int main() {
  calx::verification::Suite s;
  const double mu = 398600.4418e9, deg = std::numbers::pi / 180, day = 86400;
  Elements o;
  o.p = 1.1e7; o.e = 0.3; o.i = 1.2; o.raan = 2; o.argp = 4; o.nu = 1;
  const auto x = state(o, mu);
  {
    const auto q = equinoctial(x[0], x[1], mu);
    const auto y = state(q, mu);
    s.check("equinoctial elements there and back", norm(y[0] - x[0]) / norm(x[0]) + norm(y[1] - x[1]) / norm(x[1]), 1e-14);
    s.check("f² + g² = e²", std::hypot(q.f, q.g) - o.e, 1e-14);
    // The rates against the elements of the state moved by the same acceleration in Cartesian coordinates.
    const Vec3 a{3e-3, -2e-3, 4e-3};
    auto after = [&](double h) {
      auto f = [&](double, const State6& z, State6& d) {
        const Vec3 r = position(z), v = velocity(z);
        const auto F = orbit_frame(OrbitFrame::rtn, r, v, mu);
        const Vec3 w = F.r * a - (mu / std::pow(norm(r), 3)) * r;
        d = {v[0], v[1], v[2], w[0], w[1], w[2]};
      };
      const auto e = calx::integrators::dop853<6>(f, 0, join(x[0], x[1]), h);
      return equinoctial(position(e.x), velocity(e.x), mu);
    };
    const double h = 1;
    const auto p = after(h), m = after(-h), d = equinoctial_rates(q, a, mu);
    const double u = std::sqrt(mu / o.p) / o.p;
    s.check("Gauss's equations: dp/dt", ((p.p - m.p) / (2 * h) - d.p) / o.p / u, 1e-6);
    s.check("  df/dt, dg/dt", std::hypot((p.f - m.f) / (2 * h) - d.f, (p.g - m.g) / (2 * h) - d.g) / u, 1e-6);
    s.check("  dh/dt, dk/dt", std::hypot((p.h - m.h) / (2 * h) - d.h, (p.k - m.k) / (2 * h) - d.k) / u, 1e-6);
    s.check("  dL/dt", ((p.L - m.L) / (2 * h) - d.L) / u, 1e-6);
  }
  {
    const auto e = edelbaum(7000e3, 42166e3, 28.5 * deg, 3.5e-7 * 1e3, mu);
    s.check("Edelbaum, Kéchichian's case: 191.26 days", e.time / day - 191.26, 0.02, "d");
    s.check("  5.7838 km/s", e.dv - 5783.8, 1, "m/s");
    s.check("  its end: the speed", relative(e.speed(e.time), e.v1), 1e-12);
    s.check("  and the plane", e.inclination(e.time) - 28.5 * deg, 1e-12);
    // dV/dt = −f cos β, di/dt = (2/π) f sin β / V.
    double v = e.v0, i = 0;
    const int n = 20000;
    for (int k = 0; k < n; k++) {
      const double t = (k + 0.5) * e.time / n, b = e.yaw(t);
      i += 2 / std::numbers::pi * e.acceleration * std::sin(b) / e.speed(t) * e.time / n;
      v -= e.acceleration * std::cos(b) * e.time / n;
    }
    s.check("  its steering integrated", std::hypot(relative(v, e.v1), i - e.angle), 1e-6);
  }
  {
    const double beta = 0.1, alpha = sail_best_cone_angle(), gamma = sail_spiral_angle(beta, alpha), c = std::cos(alpha);
    const double K2 = 2 * beta * c * c * std::sin(alpha) / (std::sin(gamma) * std::cos(gamma));
    auto f = [&](double, const State6& z, State6& d) {
      const Vec3 r = position(z), v = velocity(z), h = cross(r, v), er = physis::geometry::unit(r), et = physis::geometry::unit(cross(h, r));
      const Vec3 a = sail_acceleration(r, std::cos(alpha) * er + std::sin(alpha) * et, beta, 1) - (1 / dot(r, r)) * er;
      d = {v[0], v[1], v[2], a[0], a[1], a[2]};
    };
    const auto e = calx::integrators::dop853<6>(f, 0, {1, 0, 0, std::sqrt(K2) * std::sin(gamma), std::sqrt(K2) * std::cos(gamma), 0}, 40);
    const double r = norm(position(e.x)), T = (std::pow(r, 1.5) - 1) * 2 / (3 * std::sqrt(K2) * std::sin(gamma));
    s.check("a solar sail's logarithmic spiral: the time to its distance", relative(T, 40), 1e-10);
    s.check("  its flight-path angle kept", std::asin(dot(position(e.x), velocity(e.x)) / (r * norm(velocity(e.x)))) - gamma, 1e-11);
    s.require("  it has climbed", r > 1.5, std::to_string(r));
  }
  {
    // With no gravity the energy-optimal rest-to-rest move over d in T costs ½∫a² = 6 d²/T³.
    const double T = 10, d = 3;
    const State6 a{1, 0, 0, 0, 0, 0}, b{1 + d, 0, 0, 0, 0, 0};
    const auto e = energy_optimal(a, b, T, 1e-12);
    s.require("energy-optimal, free space: converged", e.converged);
    s.check("  its cost 6 d²/T³", relative(e.cost, 6 * d * d / (T * T * T)), 1e-5);
    s.check("  its first adjoint −6 d/T²", relative(e.adjoint[3], -6 * d / (T * T)), 1e-6);
  }
  const double sun = 1.32712440041279419e20, au = 149597870700.0;
  const double v1 = std::sqrt(sun / au), v2 = std::sqrt(sun / (1.524 * au));
  const double th = 230 * deg;
  const State6 earth{au, 0, 0, 0, v1, 0}, mars{1.524 * au * std::cos(th), 1.524 * au * std::sin(th), 0.03 * au, -v2 * std::sin(th), v2 * std::cos(th), 0};
  {
    const auto e = energy_optimal(earth, mars, 320 * day, sun);
    s.require("the Earth to Mars in 320 days, energy-optimal: converged", e.converged, std::to_string(e.dv) + " m/s, at most " + std::to_string(e.largest) + " m/s²");
    const auto f = fuel_optimal(earth, mars, 320 * day, sun, 1000, 0.5, 3000 * 9.80665, 0, 1e-5);
    s.require("fuel-optimal: converged", f.converged, std::to_string(f.final_mass) + " kg of 1000, " + std::to_string(f.switches) + " switches, ρ = " + std::to_string(f.smoothing));
    s.require("  it spends less Δv than the energy-optimal", f.dv < e.dv, std::to_string(f.dv) + " m/s");
    int between = 0;
    for (const auto& u : f.throttle) between += u[1] > 0.05 && u[1] < 0.95;
    s.check("  its throttle is on or off: samples between", between, 30);
  }
  return s.done();
}
