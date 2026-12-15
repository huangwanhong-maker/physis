// Checks of orbits and light about a Kerr black hole (kerr.hpp), M = 1 m.
//
// Circular orbits:
// - Schwarzschild: the photon orbit 3M, the marginally bound 4M, the innermost stable 6M with E = (8/9)^{1/2} and
//   L = 2√3 M, Kepler's Ω = M^{1/2} r^{−3/2}, the efficiency 5.72%;
// - for spins from 0.1 to 0.99, both senses: E = 1 at the marginally bound orbit, E least over r at the innermost
//   stable one (dE/dr = 0 by central differences) with E_ms = (1 − 2M/(3r_ms))^{1/2}; D = 0 at the photon orbit,
//   where η of the spherical orbits (5) also vanishes, two formulas of different origin;
// - each orbit a geodesic of the metric: the radial acceleration −Γ^r_bc u^b u^c of u = u^t (1, 0, 0, Ω) vanishes
//   and −p_t, p_φ are E and L, by physis's Christoffel symbols (geometry, by automatic differentiation);
// - the efficiency approaching 1 − 3^{−1/2} as a → M prograde.
// Photon orbits:
// - every spherical orbit (5) a double root of the radial potential (4), R = R′ = 0;
// - at the equatorial orbits ξ = L/E of the circular orbits as they approach the photon orbit.
// The shadow:
// - a = 0: a circle of area 27πM²; a = 10⁻⁶ M: its mean radius √27 M within 10⁻⁶;
// - the area by quadrature (8) against the shoelace area of the sampled edge;
// - an equatorial observer: the extent in α is −ξ at the two equatorial orbits, and the height 2√27 M at every
//   spin (η stationary at r = 3M with η = 27M²);
// - near the axis (θ_o = 10⁻³): a circle of radius (η + a²)^{1/2} at the orbit with ξ = 0;
// - as a → M, an equatorial observer's prograde edge going to α = −2M, and the shadow seen near the axis going to
//   4(1 + √2) M across;
// - rays traced from an observer at 1000 M through physis's geodesic equation: photons with the constants of
//   three points of the edge, their η lowered by 10⁻³, fall into the hole; raised by 10⁻³, they escape.
// Refusals.

#include <physis/gravitation/kerr.hpp>
#include <physis/geometry/geodesic.hpp>
#include <physis/geometry/metric.hpp>

#include <calx/verification/check.hpp>

#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>

namespace pg = physis::gravitation;
namespace geo = physis::geometry;
using physis::spacetime::Kerr;

namespace {

// Traces a photon of constants (ξ, η) inward from r₀ = 1000 M at colatitude θ_o: +1 if it escapes past r₀,
// −1 if it falls within 0.1 M of the outer horizon, 0 if neither within the steps allowed.
int fate(const Kerr& k, double theta_o, double xi, double eta) {
  const double r0 = 1000 * k.M, a = k.a;
  const double c = std::cos(theta_o), s = std::sin(theta_o);
  const double Theta = eta + a * a * c * c - xi * xi * c * c / (s * s);
  const double delta = r0 * r0 - 2 * k.M * r0 + a * a;
  const geo::Point<4> x{0, r0, theta_o, 0};
  const geo::Point<4> p{-1, -std::sqrt(pg::radial_potential(k, r0, xi, eta)) / delta, std::sqrt(Theta), xi};
  const auto ginv = geo::inverse(k(x));
  geo::Point<4> u{};
  for (std::size_t i = 0; i < 4; i++)
    for (std::size_t j = 0; j < 4; j++) u[i] += ginv[i][j] * p[j];
  auto y = geo::phase<4>(x, u);
  int result = 0;
  const double horizon = k.outer_horizon() + 0.1 * k.M;
  geo::integrate_geodesic(k, y, 0.5 * k.M, 20000, [&](double, const geo::Phase<4>& z) {
    if (z[1] < horizon) return result = -1, false;
    if (z[1] > r0 * 1.0001) return result = 1, false;
    return true;
  }, geo::Stepper::dopri5, {1e-11, 1e-11});
  return result;
}

}  // namespace

int main() {
  calx::verification::Suite s;
  const double pi = std::numbers::pi;
  using pg::Sense;

  {  // Schwarzschild.
    const Kerr h{1, 0};
    const pg::CircularOrbit o = pg::circular_orbit(h, 6, Sense::prograde);
    double kepler = 0;
    for (double r : {4.0, 10.0, 100.0}) kepler = std::max(kepler, std::fabs(pg::circular_orbit(h, r, Sense::prograde).angular_velocity * std::pow(r, 1.5) - 1));
    s.check("a = 0: photon orbit 3M, marginally bound 4M, innermost stable 6M",
            std::fabs(pg::equatorial_photon_orbit(h, Sense::prograde) - 3) + std::fabs(pg::marginally_bound_orbit(h, Sense::retrograde) - 4) + std::fabs(pg::innermost_stable_orbit(h, Sense::prograde) - 6), 1e-14);
    s.check("a = 0: at 6M, E = (8/9)^{1/2} and L = 2√3 M", std::fabs(o.energy - std::sqrt(8.0 / 9)) + std::fabs(o.angular_momentum - 2 * std::sqrt(3.0)), 1e-14);
    s.check("a = 0: Ω = M^{1/2} r^{−3/2}, Kepler's law in Schwarzschild's time (relative)", kepler, 1e-14);
    s.check("a = 0: the efficiency of a thin disc 1 − (8/9)^{1/2} = 0.0572", pg::radiative_efficiency(h, Sense::prograde) - (1 - std::sqrt(8.0 / 9)), 1e-15);
  }

  {  // Spinning holes, both senses.
    double bound = 0, least = 0, ems = 0, photon = 0, geodesic = 0, constants = 0;
    for (double a : {0.1, 0.5, 0.9, 0.99}) {
      const Kerr h{1, a};
      for (Sense sense : {Sense::prograde, Sense::retrograde}) {
        const double rmb = pg::marginally_bound_orbit(h, sense), rms = pg::innermost_stable_orbit(h, sense), rph = pg::equatorial_photon_orbit(h, sense);
        bound = std::max(bound, std::fabs(pg::circular_orbit(h, rmb, sense).energy - 1));
        const double d = 1e-5 * rms;
        least = std::max(least, std::fabs((pg::circular_orbit(h, rms + d, sense).energy - pg::circular_orbit(h, rms - d, sense).energy) / (2 * d)));
        ems = std::max(ems, std::fabs(pg::circular_orbit(h, rms, sense).energy - std::sqrt(1 - 2.0 / (3 * rms))));
        photon = std::max(photon, std::fabs(pg::spherical_photon_orbit(h, rph).eta));
        for (double f : {1.0, 1.3, 3.0}) {  // a circular orbit is a geodesic, with E and L its constants
          const pg::CircularOrbit o = pg::circular_orbit(h, f * rms, sense);
          const geo::Point<4> x{0, o.radius, pi / 2, 0};
          const double ut = 1 / std::sqrt(-geo::contract(h(x), geo::Point<4>{1, 0, 0, o.angular_velocity}, geo::Point<4>{1, 0, 0, o.angular_velocity}));
          const auto y = geo::phase<4>(x, geo::Point<4>{ut, 0, 0, ut * o.angular_velocity});
          geo::Phase<4> dy;
          geo::geodesic_field(h, y, dy);
          geodesic = std::max(geodesic, std::fabs(dy[5]) * o.radius * o.radius);
          constants = std::max(constants, std::fabs(-geo::momentum(h, y, 0) - o.energy) + std::fabs(geo::momentum(h, y, 3) - o.angular_momentum) / o.radius);
        }
      }
    }
    s.check("E = 1 at the marginally bound orbit, a = 0.1 to 0.99, both senses", bound, 1e-13);
    s.check("dE/dr = 0 at the innermost stable orbit (central differences)", least, 1e-9);
    s.check("E_ms = (1 − 2M/(3r_ms))^{1/2}", ems, 1e-14);
    s.check("η = 0 at the equatorial photon orbit: (2) and (5) agree", photon, 1e-12);
    s.check("circular orbits are geodesics: the radial acceleration vanishes (× r², per M)", geodesic, 1e-13);
    s.check("circular orbits: −p_t = E and p_φ = L (p_φ per r)", constants, 1e-13);
  }

  {  // As a → M prograde, the efficiency → 1 − 3^{−1/2}.
    const double e1 = pg::radiative_efficiency(Kerr{1, 1 - 1e-6}, Sense::prograde), e2 = pg::radiative_efficiency(Kerr{1, 1 - 1e-12}, Sense::prograde);
    const double limit = 1 - 1 / std::sqrt(3.0);
    s.require("efficiency rises toward 1 − 3^{−1/2} = 0.4226 as a → M", e1 < e2 && e2 < limit);
    s.check("efficiency at a = (1 − 10⁻¹²) M within 10⁻³ of 1 − 3^{−1/2}", e2 - limit, 1e-3);
  }

  {  // Spherical photon orbits are double roots of R; ξ at the equator is L/E of the circular orbits.
    double roots = 0, ratio = 0;
    for (double a : {0.3, 0.9, 0.999}) {
      const Kerr h{1, a};
      const double r1 = pg::equatorial_photon_orbit(h, Sense::prograde), r2 = pg::equatorial_photon_orbit(h, Sense::retrograde);
      for (int i = 0; i <= 10; i++) {
        const double r = r1 + (r2 - r1) * i / 10.0;
        const pg::PhotonOrbit o = pg::spherical_photon_orbit(h, r);
        const double scale = std::pow(r, 4);
        roots = std::max({roots, std::fabs(pg::radial_potential(h, r, o.xi, o.eta)) / scale, std::fabs(pg::radial_potential_derivative(h, r, o.xi, o.eta)) * r / scale});
      }
      for (Sense sense : {Sense::prograde, Sense::retrograde}) {
        const double rph = pg::equatorial_photon_orbit(h, sense);
        const pg::CircularOrbit o = pg::circular_orbit(h, rph * (1 + 1e-10), sense);
        ratio = std::max(ratio, std::fabs(o.angular_momentum / o.energy - pg::spherical_photon_orbit(h, rph).xi));
      }
    }
    s.check("spherical photon orbits: R = R′ = 0 (relative to r⁴)", roots, 1e-13);
    s.check("equatorial photon orbits: ξ = L/E of the circular orbits at r_ph (1 + 10⁻¹⁰)", ratio, 1e-8);
  }

  {  // The shadow.
    const pg::Shadow round = pg::shadow(Kerr{1, 0}, pi / 3);
    s.check("a = 0: the shadow's area is 27πM² (relative)", round.area / (27 * pi) - 1, 1e-15);
    s.check("a = 10⁻⁶ M, θ_o = 60°: the mean radius √27 M (relative)", pg::shadow(Kerr{1, 1e-6}, pi / 3).mean_radius / std::sqrt(27.0) - 1, 1e-6);

    double shoelace = 0;
    for (double a : {0.5, 0.9, 0.998})
      for (double th : {pi / 2, pi / 3, pi / 12}) {
        const pg::Shadow sh = pg::shadow(Kerr{1, a}, th, 4000);
        double area = 0;
        for (std::size_t i = 0; i < sh.boundary.size(); i++) {
          const auto& p = sh.boundary[i];
          const auto& q = sh.boundary[(i + 1) % sh.boundary.size()];
          area += p.alpha * q.beta - q.alpha * p.beta;
        }
        shoelace = std::max(shoelace, std::fabs(area / 2 / sh.area - 1));  // signed: the edge runs counter-clockwise
      }
    s.check("the area by quadrature (8) against the shoelace area of 7998 points of the edge (relative)", shoelace, 1e-6);

    const Kerr h{1, 0.9};
    const pg::Shadow eq = pg::shadow(h, pi / 2);
    s.check("equatorial observer: α spans −ξ at the two equatorial photon orbits",
            std::fabs(eq.alpha_min + pg::spherical_photon_orbit(h, pg::equatorial_photon_orbit(h, Sense::prograde)).xi) +
                std::fabs(eq.alpha_max + pg::spherical_photon_orbit(h, pg::equatorial_photon_orbit(h, Sense::retrograde)).xi), 1e-10);

    double height = 0;
    for (double a : {0.3, 0.9, 0.998}) height = std::max(height, std::fabs(pg::shadow(Kerr{1, a}, pi / 2).half_height - std::sqrt(27.0)));
    s.check("equatorial observer: the height is 2√27 M at a = 0.3, 0.9 and 0.998", height, 1e-12);

    {  // Near the axis: a circle of radius (η + a²)^{1/2} at the orbit with ξ = 0.
      const double r0 = calx::solvers::brent([&](double r) { return pg::spherical_photon_orbit(h, r).xi; }, pg::equatorial_photon_orbit(h, Sense::prograde),
                                             pg::equatorial_photon_orbit(h, Sense::retrograde), 1e-15).x;
      const double R = std::sqrt(pg::spherical_photon_orbit(h, r0).eta + 0.81);
      const pg::Shadow polar = pg::shadow(h, 1e-3);
      s.check("θ_o = 10⁻³: the mean radius is (η + a²)^{1/2} at ξ = 0 (relative)", polar.mean_radius / R - 1, 1e-5);
      s.check("θ_o = 10⁻³: the edge is a circle, (r_max − r_min)/R", (polar.radius_max - polar.radius_min) / R, 1e-5);
    }
    s.check("a = (1 − 10⁻⁸) M, equatorial: the prograde edge tends to α = −2M", pg::shadow(Kerr{1, 1 - 1e-8}, pi / 2).alpha_min + 2, 1e-3);
    s.check("a = (1 − 10⁻⁸) M, θ_o = 10⁻³: the diameter tends to 4(1 + √2) M", 2 * pg::shadow(Kerr{1, 1 - 1e-8}, 1e-3).mean_radius - 4 * (1 + std::sqrt(2.0)), 1e-5);

    // Rays traced through the metric from three points of an edge (a = 0.9, θ_o = 60°).
    bool falls = true, escapes = true;
    for (double f : {0.25, 0.5, 0.75}) {
      const double r1 = pg::equatorial_photon_orbit(h, Sense::prograde), r2 = pg::equatorial_photon_orbit(h, Sense::retrograde);
      // An orbit seen by the observer: β² > 0 there for these fractions of the interval.
      const pg::PhotonOrbit o = pg::spherical_photon_orbit(h, r1 + f * (r2 - r1));
      falls = falls && fate(h, pi / 3, o.xi, o.eta * (1 - 1e-3)) == -1;
      escapes = escapes && fate(h, pi / 3, o.xi, o.eta * (1 + 1e-3)) == 1;
    }
    s.require("rays traced through the metric: η lowered by 10⁻³ at the edge, the photon falls in", falls);
    s.require("rays traced through the metric: η raised by 10⁻³ at the edge, the photon escapes", escapes);
  }

  {  // Refusals.
    int refused = 0;
    auto expect = [&](auto&& f) {
      try {
        f();
      } catch (const std::invalid_argument&) {
        refused++;
      } catch (const std::domain_error&) {
        refused++;
      }
    };
    expect([] { (void)pg::shadow(Kerr{1, 1}, 1.0); });
    expect([] { (void)pg::shadow(Kerr{1, -0.1}, 1.0); });
    expect([] { (void)pg::shadow(Kerr{1, 0.5}, 0.0); });
    expect([] { (void)pg::circular_orbit(Kerr{1, 0.5}, 2.0, pg::Sense::retrograde); });
    expect([] { (void)pg::spherical_photon_orbit(Kerr{1, 0}, 3.0); });
    s.require("refused: a = M, a < 0, an observer on the axis, an orbit inside the photon orbit, (5) at a = 0", refused == 5);
  }
  return s.done();
}
