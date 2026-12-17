// Checks of homogeneous universes (universe.hpp).
//
// - Closed forms: matter alone (distance 2c/H₀(1 − 1/√(1+z)), age 2/(3H₀)); Mattig's formula with curvature of
//   either sign; matter with light (conformal time, age); a cosmological constant (age by the inverse hyperbolic
//   sine; the event horizon of de Sitter's universe); Milne's empty universe, its volume too;
// - five universes against astropy.cosmology at redshifts from 0.05 to 1089 (tests/make_universe_fixtures.py):
//   with light, curvature of either sign and a changing w;
// - the parts held to each other: d ln E/d ln a by differences; lookback and age add to the age of today; D_M from
//   the distance between two redshifts in a curved space (Peebles' addition formula); dV/dz = D_M² dχ/dz;
// - inversions, the drift of a redshift, refusals.

#include <cmath>
#include <numbers>
#include <vector>

#include <calx/verification/check.hpp>
#include <physis/gravitation/universe.hpp>

namespace pg = physis::gravitation;

int main() {
  calx::verification::Suite s;
  const double c = 299792458.0, pi = std::numbers::pi, H = pg::hubble_rate(70), Gyr = 365.25 * 86400e9, Mpc = pg::megaparsec;
  const auto off = [](double a, double b) { return std::fabs(a / b - 1); };
  s.check("the megaparsec, 3.0856775814913673 × 10²² m (relative)", off(Mpc, 3.0856775814913673e22), 1e-15);
  {
    const pg::Universe u(H, {pg::matter(1)});
    double d = 0;
    for (double z : {1e-4, 0.3, 5.0, 2000.0}) d = std::max(d, off(u.comoving_distance(z), -2 * c / H * std::expm1(-0.5 * std::log1p(z))));
    s.check("matter alone: χ = 2c/H₀ (1 − 1/√(1+z)) (relative)", d, 1e-12);
    s.check("its age 2/(3H₀), its horizon 2c/H₀, q = ½ (relative)", std::max({off(u.age(), 2 / (3 * H)), off(u.particle_horizon(), 2 * c / H), off(u.deceleration(0.3), 0.5)}), 1e-12);
    s.check("no event horizon without acceleration (0 if infinite)", std::isinf(u.event_horizon()) ? 0 : 1, 0);
  }
  {
    double d = 0, v = 0;
    for (double o : {0.2, 0.9, 1.7, 3.0}) {
      const pg::Universe u(H, {pg::matter(o)});
      for (double z : {0.1, 1.0, 10.0}) {
        d = std::max(d, off(u.luminosity_distance(z), 2 * c / (H * o * o) * (o * z + (o - 2) * (std::sqrt(1 + o * z) - 1))));
        const double h = 1e-4, dm = u.transverse_distance(z);
        v = std::max(v, off((u.volume(z + h) - u.volume(z - h)) / (2 * h), 4 * pi * dm * dm * c / u.hubble(1 / (1 + z))));
      }
    }
    s.check("matter with curvature: Mattig's luminosity distance, Ω from 0.2 to 3 (relative)", d, 1e-11);
    s.check("dV/dz = 4π D_M² c/H, by differences, also beyond the equator of a closed space (relative)", v, 1e-6);
    const pg::Universe milne(H, {});
    s.check("empty space: D_L = c/H₀ (z + z²/2), age 1/H₀ (relative)", std::max(off(milne.luminosity_distance(2), c / H * 4), off(milne.age(), 1 / H)), 1e-12);
  }
  {
    const double om = 0.31;
    const pg::Universe u(H, {pg::matter(om), pg::radiation(1 - om)});  // light and matter alone, flat
    const double e = (1 - om) / om;
    s.check("matter with light: the conformal time 2(√(a + a_eq) − √a_eq)/√Ω_m (relative)", off(u.particle_horizon(0.2), c / H * 2 / std::sqrt(om) * (std::sqrt(0.2 + e) - std::sqrt(e))), 1e-12);
    s.check("and the age (2/3√Ω_m)[(a − 2a_eq)√(a + a_eq) + 2a_eq^{3/2}] (relative)", off(u.age(0.2) * H, 2 / (3 * std::sqrt(om)) * ((0.2 - 2 * e) * std::sqrt(0.2 + e) + 2 * std::pow(e, 1.5))), 1e-11);
    const pg::Universe l(H, {pg::matter(0.3), pg::cosmological_constant(0.7)});
    s.check("with a cosmological constant the age is 2/(3H₀√Ω_Λ) asinh √(Ω_Λ/Ω_m) (relative)", off(l.age(), 2 / (3 * H * std::sqrt(0.7)) * std::asinh(std::sqrt(0.7 / 0.3))), 1e-12);
    const pg::Universe ds(H, {pg::cosmological_constant(1)});
    s.check("de Sitter's event horizon is c/(aH) (relative)", std::max(off(ds.event_horizon(), c / H), off(ds.event_horizon(4), c / H / 4)), 1e-12);
    const pg::Universe slow(H, {{.omega = 1, .w0 = -0.4}});  // E = a^{−0.9}: ∫₁^∞ da/(a²E) = 10
    s.check("the event horizon of w = −0.4 is 10 c/H₀, though its integral closes slowly (relative)", off(slow.event_horizon(), 10 * c / H), 1e-9);
    s.check("the critical density of H₀ = 100 km/s/Mpc, 1.87834 × 10⁻²⁶ kg/m³ (relative)", off(pg::Universe(pg::hubble_rate(100), {pg::matter(1)}).critical_density(), 1.87834e-26), 1e-5);
  }
  {
    struct Row { double z, dc, dm, dl, between, back, age, volume; };
    struct Case { double h0, om, orad, ode, w0, wa; std::vector<Row> rows; };
    std::vector<Case> cases;
#define U(h0, om, orad, ode, w0, wa) cases.push_back({h0, om, orad, ode, w0, wa, {}});
#define Z(z, dc, dm, dl, b, t, a, v) cases.back().rows.push_back({z, dc, dm, dl, b, t, a, v});
#define G(om, a, d, f)
#include "fixtures/universe-reference.inc"
#undef U
#undef Z
#undef G
    double dist = 0, time = 0, vol = 0;
    int n = 0;
    for (const auto& k : cases) {
      const pg::Universe u(pg::hubble_rate(k.h0), {pg::matter(k.om), pg::radiation(k.orad), pg::CosmicFluid{.omega = k.ode, .w0 = k.w0, .wa = k.wa}});
      for (const auto& r : k.rows) {
        dist = std::max({dist, off(u.comoving_distance(r.z) / Mpc, r.dc), off(u.transverse_distance(r.z) / Mpc, r.dm), off(u.luminosity_distance(r.z) / Mpc, r.dl), off(u.angular_diameter_distance(r.z / 2, r.z) / Mpc, r.between)});
        // astropy closes its integrals to 10⁻⁸ of a Hubble time, which is 10⁻⁶ of the age at z = 1089
        time = std::max({time, off(u.lookback_time(r.z) / Gyr, r.back), std::fabs(u.age(1 / (1 + r.z)) / Gyr - r.age) / (u.age() / Gyr)});
        // astropy's formula holds within a quarter of the way round a closed space; dV/dz above goes beyond
        if (std::sqrt(std::max(0.0, -u.omega_curvature())) * u.comoving_distance(r.z) / u.hubble_distance() < pi / 2) vol = std::max(vol, off(u.volume(r.z) / (Mpc * Mpc * Mpc * 1e9), r.volume));
        n++;
      }
    }
    s.check("five universes against astropy at four redshifts each (missing)", 20 - n, 0);
    s.check("the distances, to z = 1089 (relative)", dist, 1e-9);
    s.check("lookback times (relative), and ages (over the age today)", time, 1e-9);
    s.check("comoving volumes, within a quarter of the way round a closed space (relative)", vol, 1e-7);
  }
  {
    const pg::Universe u(pg::hubble_rate(68), {pg::matter(0.3), pg::radiation(9e-5), {.omega = 0.8, .w0 = -0.9, .wa = -0.4}});
    double slope = 0, sum = 0, add = 0;
    for (double a : {1e-5, 1e-3, 0.2, 1.0, 1.8}) {
      const double h = 1e-5;
      slope = std::max(slope, std::fabs((std::log(u.expansion(a * std::exp(h))) - std::log(u.expansion(a * std::exp(-h)))) / (2 * h) - u.expansion_slope(a)));
    }
    for (double z : {0.5, 3.0, 1100.0}) {
      sum = std::max(sum, off(u.lookback_time(z) + u.age(1 / (1 + z)), u.age()));
      // in a curved space D_M(z₁,z₂) = D₂√(1 + Ω_k D₁²) − D₁√(1 + Ω_k D₂²) (closed here, within its equator)
      const double z1 = z / 3, k = u.omega_curvature(), D = c / u.hubble_today(), d1 = u.transverse_distance(z1) / D, d2 = u.transverse_distance(z) / D;
      const double sign = std::sqrt(-k) * u.comoving_distance(z) / D > pi / 2 ? -1 : 1;
      add = std::max(add, off(u.angular_diameter_distance(z1, z) * (1 + z) / D, d2 * std::sqrt(1 + k * d1 * d1) - d1 * sign * std::sqrt(1 + k * d2 * d2)));
    }
    s.check("d ln E/d ln a by differences", slope, 1e-8);
    s.check("lookback time and age then make the age now (relative)", sum, 1e-11);
    s.check("the distance between two redshifts by the addition formula of a closed space (relative)", add, 1e-11);
    s.check("the scale factor at an age and the redshift at a distance, back again (relative)", std::max(off(u.scale_at_age(u.age(0.37)), 0.37), off(u.redshift_at_distance(u.comoving_distance(7)), 7)), 1e-11);
    // ż against the change of z when both ends are moved by dt: (1 + z) = a_o/a_e
    const double z = 2, a = 1 / (1 + z), dt = 1e-6 / u.hubble_today();
    const double later = u.scale_at_age(u.age() + dt) / u.scale_at_age(u.age(a) + dt * a);
    s.check("the drift of a redshift, by moving both ends of a ray (relative)", off((later - 1 - z) / dt, u.redshift_drift(z)), 1e-4);
    // a fluid given by functions is the same fluid
    const pg::Universe f(pg::hubble_rate(68), {pg::matter(0.3), {.omega = 9e-5, .ratio = [](double b) { return std::pow(b, -4); }, .state = [](double) { return 1.0 / 3; }}, {.omega = 0.8, .w0 = -0.9, .wa = -0.4}});
    s.check("a fluid given by its functions is the fluid (relative)", off(f.comoving_distance(1100), u.comoving_distance(1100)), 1e-14);
  }
  int refused = 0;
  const auto refuses = [&](auto&& f) { try { f(); } catch (const std::exception&) { refused++; } };
  refuses([] { pg::Universe(-1, {}); });
  refuses([] { pg::Universe(1e-18, {pg::matter(0.1), pg::cosmological_constant(3)}).comoving_distance(10); });  // it bounced: no z = 10
  refuses([] { pg::Universe(1e-18, {pg::matter(1)}).redshift_at_distance(1e30); });
  refuses([] { pg::Universe(1e-18, {pg::matter(1)}).age(0); });
  s.check("a negative rate, a universe that bounced, a distance beyond the horizon and a = 0 are refused (failures)", 4 - refused, 0);
  return s.done();
}
