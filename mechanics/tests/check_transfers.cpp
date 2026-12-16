// Checks of the two-body toolbox: kepler_transition, lambert, impulses, relative_motion and encounters.
//
// Kepler's transition matrix against differences, on an ellipse, a hyperbola and a parabola; symplectic; its inverse
// the transition backwards. Lambert's problem: Vallado's Example 7-5; 600 random problems, with up to four turns,
// every solution carried by propagate() to its target, and the true orbit among them; near the parabola; refusals.
// Impulses: Vallado's Examples 6-1 and 6-2; the ratio 11.94 at which a bi-elliptic transfer by infinity equals
// Hohmann's; staging against its stationarity; Lawden's primer, within 1 on a Hohmann transfer, and above 1 exactly where a
// third impulse is cheaper. Relative motion: the general transition matrix against Clohessy and
// Wiltshire's about a circle, and against Kepler's motion itself, its error of second order. Encounters: the flyby's
// turn against the hyperbola flown; the B-plane against its definition; Tisserand's parameter kept.

#include <calx/optimisation/nelder_mead.hpp>
#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>
#include <physis/mechanics/encounters.hpp>
#include <physis/mechanics/impulses.hpp>
#include <physis/mechanics/lambert.hpp>
#include <physis/mechanics/relative_motion.hpp>

using namespace physis::mechanics;
using calx::verification::relative;

int main() {
  calx::verification::Suite s;
  const double mu = 398600.4418e9, deg = std::numbers::pi / 180;
  calx::random::Stream g(20261217, 0, 0, 0);

  // ---- Kepler's transition matrix
  const Vec3 r0{7.0e6, 1.2e6, -0.4e6};
  const double ve = std::sqrt(2 * mu / norm(r0));
  const std::array<std::pair<const char*, double>, 3> kinds{{{"an ellipse", 0.8}, {"a parabola", 1.0}, {"a hyperbola", 1.3}}};
  for (const auto& [name, f] : kinds) {
    const Vec3 u = physis::geometry::unit(Vec3{-0.2, 1, 0.5}), v0 = (f * ve) * u;
    const double dt = 9000;
    const auto k = propagate_with_transition(r0, v0, dt, mu);
    double diff = 0, sympl = 0, inverse = 0, most = 0;
    const double L = 1e7, V = 6e3;
    auto unit_of = [&](int i) { return i < 3 ? L : V; };
    for (int j = 0; j < 6; j++) {
      Vec3 ra = r0, rb = r0, va = v0, vb = v0;
      const double h = 1e-6 * unit_of(j);
      (j < 3 ? ra[j] : va[j - 3]) += h;
      (j < 3 ? rb[j] : vb[j - 3]) -= h;
      const auto a = propagate(ra, va, dt, mu), b = propagate(rb, vb, dt, mu);
      for (int i = 0; i < 6; i++) {
        const double d = ((i < 3 ? a[0][i] : a[1][i - 3]) - (i < 3 ? b[0][i] : b[1][i - 3])) / (2 * h);
        diff = std::max(diff, std::fabs(d - k.phi[i][j]) * unit_of(j) / unit_of(i));
        most = std::max(most, std::fabs(k.phi[i][j]) * unit_of(j) / unit_of(i));
      }
    }
    const auto back = propagate_with_transition(k.r, k.v, -dt, mu);
    for (int i = 0; i < 6; i++)
      for (int j = 0; j < 6; j++) {
        double w = 0, p = 0;
        for (int l = 0; l < 3; l++) w += k.phi[l][i] * k.phi[3 + l][j] - k.phi[3 + l][i] * k.phi[l][j];
        for (int l = 0; l < 6; l++) p += back.phi[i][l] * k.phi[l][j];
        const double J = j == i + 3 ? 1 : i == j + 3 ? -1 : 0;
        const double scale = (i < 3 ? L : V) * (j < 3 ? L : V) / (L * V);
        sympl = std::max(sympl, std::fabs(w - J) * scale);
        inverse = std::max(inverse, std::fabs(p - (i == j)) * unit_of(j) / unit_of(i));
      }
    s.check(std::string("Kepler's transition on ") + name + ", against differences (of its greatest entry)", diff / most, 1e-8);
    s.check(std::string("  symplectic"), sympl, 1e-12);
    s.check(std::string("  its inverse the transition backwards"), inverse / (most * most), 1e-14);
  }

  // ---- Lambert
  {
    const auto l = lambert({15945.34e3, 0, 0}, {12214.83899e3, 10249.46731e3, 0}, 76 * 60, mu);
    s.check("Vallado's Example 7-5: v₁ (2.058913, 2.915965) km/s", std::hypot(l.v1[0] - 2058.913, l.v1[1] - 2915.965), 1e-3 * 2, "m/s");
    s.check("Vallado's Example 7-5: v₂ (−3.451565, 0.910315) km/s", std::hypot(l.v2[0] + 3451.565, l.v2[1] - 910.315), 1e-3 * 2, "m/s");
  }
  {
    double worst = 0, found = 0;
    int solutions = 0, iterations = 0, missing = 0;
    for (int k = 0; k < 600; k++) {
      Elements o;
      o.e = k % 3 == 2 ? g.uniform(1.05, 3) : g.uniform(0, 0.9);
      o.p = 1e7 * g.uniform(0.7, 3);
      o.i = g.uniform(0.02, 3.1);
      o.raan = g.uniform(0, 6.28);
      o.argp = g.uniform(0, 6.28);
      const double most = o.e > 1 ? 0.8 * std::acos(-1 / o.e) : 3;
      o.nu = g.uniform(-most, most);
      const auto a = state(o, mu);
      const double period = o.e < 1 ? orbital_period(o.a(), mu) : 0;
      const double dt = o.e < 1 ? g.uniform(0.05, 4.5) * period : g.uniform(0.05, 2) * std::sqrt(std::pow(std::fabs(o.a()), 3) / mu);
      const auto b = propagate(a[0], a[1], dt, mu);
      const int turns = o.e < 1 ? static_cast<int>(dt / period) : 0;
      const Vec3 h = cross(a[0], a[1]);
      const auto all = lambert_all(a[0], b[0], dt, mu, turns + 1, h[2] > 0 ? Sense::prograde : Sense::retrograde);
      double nearest = INFINITY;
      for (const auto& l : all) {
        const auto e = propagate(a[0], l.v1, dt, mu);
        // The arrival is as sharp as a whole turn's phase allows: its error is read against the path flown.
        const double flown = norm(b[0]) + norm(l.v2) * dt;
        worst = std::max(worst, norm(e[0] - b[0]) / flown);
        nearest = std::min(nearest, norm(l.v1 - a[1]) / norm(a[1]));
        iterations = std::max(iterations, l.iterations);
        solutions++;
      }
      if (nearest > 1e-6) missing++;
      else found = std::max(found, nearest);
    }
    s.require("600 random problems have more than 1200 solutions", solutions > 1200, std::to_string(solutions));
    s.check("every solution flown arrives", worst, 1e-11);
    s.check("the orbit each problem was made from is among them: missing", missing, 0);
    s.check("and matched to", found, 1e-8);
    s.check("the most iterations", iterations, 12);
  }
  {
    // Across the parabola: the time of the parabola, and 10⁻⁷ either side.
    const Vec3 a{1e7, 0, 0}, b{0, 2e7, 1e6};
    const double c = norm(b - a), sp = 0.5 * (norm(a) + norm(b) + c), l3 = std::pow(1 - c / sp, 1.5), tp = std::sqrt(2 * sp * sp * sp / mu) / 3 * (1 - l3);
    double m = 0;
    for (double f : {1 - 1e-7, 1.0, 1 + 1e-7, 1.02}) {
      const auto l = lambert(a, b, tp * f, mu);
      m = std::max(m, norm(propagate(a, l.v1, tp * f, mu)[0] - b) / norm(b));
    }
    s.check("through the parabola", m, 1e-11);
    bool refused = false;
    try { lambert({1e7, 0, 0}, {-2e7, 0, 0}, 5000, mu); } catch (const std::invalid_argument&) { refused = true; }
    s.require("opposite positions are refused", refused);
  }

  // ---- impulses
  {
    const double R = 6378.137e3, a = R + 191.34411e3, b = R + 35781.34857e3;
    const auto h = hohmann(a, b, mu);
    s.check("Vallado's Example 6-1, Hohmann to GEO: 3.935224 km/s", h.dv - 3935.224, 0.01, "m/s");
    s.check("  in 315.403 min", h.time / 60 - 315.403, 1e-3, "min");
    const auto e = bielliptic(a, R + 376310e3, R + 503873e3, mu);
    s.check("Vallado's Example 6-2, bi-elliptic: 3.904057 km/s", e.dv - 3904.057, 0.02, "m/s");
    s.check("  in 593.919803 h", e.time / 3600 - 593.919803, 2e-3, "h");
    auto excess = [&](double k) { return bielliptic(1e7, k * 1e7, 1e16, mu).dv - hohmann(1e7, k * 1e7, mu).dv; };
    s.check("a bi-elliptic transfer by infinity equals Hohmann's at r₂/r₁ = 11.94", calx::solvers::brent(excess, 5, 14, 1e-10).x - 11.94, 5e-3);
    const auto p = hohmann_with_plane_change(a, 42164e3, 28.5 * deg, mu);
    s.require("a plane change is cheapest mostly at the far impulse (about 2.2° at the first)", p.first_turn / deg > 1.5 && p.first_turn / deg < 3, std::to_string(p.first_turn / deg));
    const auto f = phasing(42164e3, 10 * deg, 3, mu);
    s.check("phasing: the meeting point turns the rest of the way", f.time * std::sqrt(mu / std::pow(42164e3, 3)) - (6 * std::numbers::pi - 10 * deg), 1e-12);
  }
  {
    const std::vector<Stage> stages{{2750, 0.1}, {3400, 0.12}, {4400, 0.14}};
    const auto o = optimal_staging(stages, 9500, 1000);
    double dv = 0;
    for (int k = 0; k < 3; k++) dv += stages[k].exhaust_velocity * std::log(o.mass_ratio[k]);
    s.check("staging gives the Δv asked", dv - 9500, 1e-8, "m/s");
    // Any other division of the same Δv weighs more.
    auto mass = [&](double a, double b) {
      const double v[3] = {stages[0].exhaust_velocity * std::log(o.mass_ratio[0]) + a, stages[1].exhaust_velocity * std::log(o.mass_ratio[1]) + b, 0};
      double m = 1000, rest = 9500 - v[0] - v[1];
      for (int k = 2; k >= 0; k--) { const double n = std::exp((k == 2 ? rest : v[k]) / stages[k].exhaust_velocity); m += m * (n - 1) / (1 - n * stages[k].structure); }
      return m;
    };
    s.check("its mass recomputed", relative(mass(0, 0), o.initial_mass), 1e-12);
    s.require("and least among its neighbours", mass(50, 0) > mass(0, 0) && mass(-50, 0) > mass(0, 0) && mass(0, 50) > mass(0, 0) && mass(0, -50) > mass(0, 0) && mass(50, -50) > mass(0, 0));
  }
  {
    const double a = 1e7, b = 4 * a;
    const auto h = hohmann(a, b, mu);
    const auto p = primer({a, 0, 0}, {0, circular_speed(a, mu) + h.impulses[0], 0}, h.time, {0, h.impulses[0], 0}, {0, -h.impulses[1], 0}, mu);
    s.require("Lawden's primer on a Hohmann transfer stays within 1", p.optimal(), std::to_string(p.largest));
    // Between circles in fixed times: where the primer rises above 1 a third impulse at its height, sought by the simplex
    // method over the place it is given, saves; where it does not, none near the path does.
    int agree = 0, above = 0;
    const double cases[6][2] = {{1.0, 170}, {1.6, 170}, {2.5, 170}, {0.5, 100}, {2.0, 250}, {1.05, 185}};
    for (const auto& c : cases) {
      const double T = c[0] * h.time, w = c[1] * deg;
      const Vec3 r1{a, 0, 0}, r2{b * std::cos(w), b * std::sin(w), 0}, u1{0, circular_speed(a, mu), 0}, u2 = circular_speed(b, mu) * Vec3{-std::sin(w), std::cos(w), 0};
      const auto l = lambert(r1, r2, T, mu);
      const double two = norm(l.v1 - u1) + norm(u2 - l.v2);
      const auto q = primer(r1, l.v1, T, l.v1 - u1, u2 - l.v2, mu);
      const double tm = std::min(0.95 * T, std::max(0.05 * T, q.at));
      const Vec3 rm = propagate(r1, l.v1, tm, mu)[0];
      auto three = [&](std::span<const double> x) {
        const Vec3 m = rm + 1e5 * Vec3{x[0], x[1], 0};
        const auto A = lambert(r1, m, tm, mu), B = lambert(m, r2, T - tm, mu);
        return norm(A.v1 - u1) + norm(B.v1 - A.v2) + norm(u2 - B.v2);
      };
      const double saved = two - calx::optimisation::nelder_mead(three, {0.0, 0.0}).value;
      above += !q.optimal();
      agree += q.optimal() ? saved < 1e-3 : saved > 1e-3;
    }
    s.require("a primer above 1 is a third impulse that saves, and below 1 none does: six transfers", agree == 6 && above > 1 && above < 6, std::to_string(agree) + " agree, " + std::to_string(above) + " above 1");
  }

  // ---- relative motion
  {
    const double a = 6778e3, n = std::sqrt(mu / (a * a * a)), dt = 4000;
    const Vec3 r{a, 0, 0}, v{0, a * n * std::cos(0.9), a * n * std::sin(0.9)};
    const Mat6 A = clohessy_wiltshire(n, dt), B = relative_transition(r, v, dt, mu);
    double m = 0;
    for (int i = 0; i < 6; i++)
      for (int j = 0; j < 6; j++) m = std::max(m, std::fabs(A[i][j] - B[i][j]) * (j < 3 ? 1 : n) / (i < 3 ? 1 : n));
    s.check("the general relative transition is Clohessy and Wiltshire's about a circle", m, 1e-11);
    const RelativeState far{{-200, -5000, 100}, {0.1, 0.2, -0.05}};
    const auto z = two_impulse_rendezvous(A, far);
    const auto arrived = carry(A, {far.rho, far.rho_dot + z.dv0});
    s.check("a two-impulse rendezvous arrives", norm(arrived.rho), 1e-8, "m");
    s.check("  and stops", norm(arrived.rho_dot + z.dv1), 1e-12, "m/s");
  }
  {
    Elements o;
    o.e = 0.7; o.p = 1.2e7; o.i = 0.8; o.raan = 1; o.argp = 2; o.nu = 0.5;
    const auto c = state(o, mu);
    const double dt = 15000;
    const auto c1 = propagate(c[0], c[1], dt, mu);
    const Mat6 M = relative_transition(c[0], c[1], dt, mu);
    double e[2];
    for (int k = 0; k < 2; k++) {
      const double q = k ? 100 : 1000;
      const RelativeState d{{q, -2 * q, q}, {1e-4 * q, 2e-4 * q, -1e-4 * q}};
      const auto i = inertial_state(c[0], c[1], d, mu);
      const auto back = relative_state(c[0], c[1], i[0], i[1], mu);
      if (!k) s.check("relative and inertial states are inverse", norm(back.rho - d.rho) + norm(back.rho_dot - d.rho_dot), 1e-8);
      const auto f = propagate(i[0], i[1], dt, mu);
      e[k] = norm(relative_state(c1[0], c1[1], f[0], f[1], mu).rho - carry(M, d).rho);
    }
    s.check("about e = 0.7 its error is of second order in the separation", calx::verification::order(e[0], e[1], 10) - 2, 0.03);
  }

  // ---- encounters
  {
    const double muj = 126712764.1e9, rp = 4e8, vi = 9000;
    const Vec3 in{vi * 0.6, vi * 0.8 * 0.6, vi * 0.8 * 0.8};
    const double theta = 1.1;
    const Vec3 out = flyby(in, rp, theta, muj);
    s.check("a flyby keeps the speed", norm(out) - vi, 1e-9, "m/s");
    // Flown: the hyperbola of this periapsis and B, from its periapsis backwards and forwards; its asymptotes read from the
    // states an hour and three days off (the outgoing one from the motion reversed).
    const Vec3 S = (1 / vi) * in, T = physis::geometry::unit(cross(S, Vec3{0, 0, 1})), R = cross(S, T), Bh = std::cos(theta) * T + std::sin(theta) * R;
    const double e = 1 + rp * vi * vi / muj, cb = 1 / e, sb = std::sqrt(1 - cb * cb), b = impact_parameter(rp, vi, muj);
    const Vec3 P = sb * Bh + cb * S, Q = sb * S - cb * Bh;
    const Vec3 r = rp * P, v = std::sqrt(vi * vi + 2 * muj / rp) * Q;
    const auto before = propagate(r, v, -3600.0 * 72, muj), after = propagate(r, v, 3600, muj);
    const auto k = b_plane(before[0], before[1], muj), l = b_plane(after[0], -after[1], muj);
    s.check("the B-plane finds the incoming velocity", norm(k.v_infinity * k.S - in) / vi, 1e-12);
    s.check("  |B|", relative(k.B, b), 1e-12);
    s.check("  its direction", std::atan2(k.BR, k.BT) - theta, 1e-12);
    s.check("  the periapsis", relative(k.periapsis, rp), 1e-12);
    s.check("  and the time to it", k.time_to_periapsis - 3600.0 * 72, 1e-6, "s");
    s.check("the passage flown leaves along the velocity predicted", norm(-l.v_infinity * l.S - out) / vi, 1e-12);
    s.check("periapsis from |B|", relative(periapsis_for_impact_parameter(b, vi, muj), rp), 1e-13);
    s.check("periapsis from the turn", relative(periapsis_for_turn(turn_angle(rp, vi, muj), vi, muj), rp), 1e-13);
    const auto p = powered_flyby(in, out, muj);
    s.check("a powered flyby that needs no power", p.dv, 1e-6, "m/s");
    s.check("  at the same periapsis", relative(p.periapsis, rp), 1e-9);
  }
  {
    // A planet on a unit circle about μ = 1; a comet crossing it is turned at random.
    const Vec3 rp{1, 0, 0}, vp{0, 1, 0};
    double drift = 0, speed = 0;
    for (int k = 0; k < 50; k++) {
      const double V = g.uniform(0.2, 1.2), z = g.uniform(-1, 1), q = g.uniform(0, 6.28);
      const double y = g.uniform(-1, 1), w = g.uniform(0, 6.28);
      const Vec3 a{V * std::sqrt(1 - z * z) * std::cos(q), V * std::sqrt(1 - z * z) * std::sin(q), V * z}, b{V * std::sqrt(1 - y * y) * std::cos(w), V * std::sqrt(1 - y * y) * std::sin(w), V * y};
      auto T = [&](const Vec3& u) { const auto o = elements(rp, vp + u, 1); return tisserand(o.a(), o.e, o.i, 1); };
      drift = std::max(drift, std::fabs(T(a) - T(b)));
      speed = std::max(speed, std::fabs(3 - T(a) - V * V));
    }
    s.check("Tisserand's parameter is kept by a flyby", drift, 1e-12);
    s.check("  and v∞² = 3 − T", speed, 1e-12);
    s.check("the Earth's sphere of influence, 924,600 km", relative(sphere_of_influence(149597870.7, 1 / 332946.05), 924600), 1e-3);
  }
  return s.done();
}
