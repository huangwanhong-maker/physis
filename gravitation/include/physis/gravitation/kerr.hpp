// Orbits and light about a Kerr black hole: equatorial circular orbits, spherical photon orbits, and the
// shadow the hole casts on a distant observer's sky.
//
// The hole is physis's spacetime::Kerr: its mass M and spin a = J/(Mc) as lengths (M the gravitational length
// GM/c²), 0 ≤ a < M, in Boyer–Lindquist coordinates (ct, r, θ, φ). A Sense says whether an orbit turns with
// the hole (prograde) or against it. Lengths are metres; an energy is per unit rest energy, an angular
// momentum per unit mass and per c (a length), an angular velocity dφ/d(ct) (m⁻¹).
//
// Equatorial circular orbits (Bardeen, Press and Teukolsky 1972, ApJ 178, 347, §2), with s = +1 prograde and
// −1 retrograde, at radius r:
//
//   E = (r^{3/2} − 2M r^{1/2} + s a M^{1/2}) / (r^{3/4} D^{1/2}),
//   L = s M^{1/2} (r² − 2 s a M^{1/2} r^{1/2} + a²) / (r^{3/4} D^{1/2}),
//   Ω = s M^{1/2} / (r^{3/2} + s a M^{1/2}),   D = r^{3/2} − 3M r^{1/2} + 2 s a M^{1/2}.               (1)
//
// They exist where D > 0, outside the circular photon orbit, which is D's root,
//
//   r_ph = 2M (1 + cos((2/3) arccos(−s a/M))).                                                         (2)
//
// They are bound (E < 1) outside the marginally bound orbit r_mb = 2M − s a + 2 M^{1/2} (M − s a)^{1/2}, and
// stable outside the innermost stable one r_ms (spacetime::Kerr::isco), where E is least over r, and there
//
//   E_ms = (1 − 2M / (3 r_ms))^{1/2}.                                                                    (3)
//
// 1 − E_ms is the energy a particle radiates in sinking through circular orbits to the innermost and falling
// in: the efficiency of a thin disc, 1 − (8/9)^{1/2} = 5.72% for a = 0 and 1 − 3^{−1/2} = 42.3% as a → M
// prograde (Bardeen, Press and Teukolsky 1972; Novikov and Thorne 1973).
//
// Spherical photon orbits (Bardeen 1973, in Black Holes, Les Houches, ed. DeWitt and DeWitt, 215; Teo 2003,
// Gen. Rel. Grav. 35, 1909). A photon of energy E, axial angular momentum L and Carter constant Q has
// constants ξ = L/E (m) and η = Q/E² (m²), and moves radially in the potential
//
//   R(r) = (r² + a² − a ξ)² − Δ (η + (ξ − a)²),   Δ = r² − 2Mr + a².                                 (4)
//
// It stays on a sphere of radius r where R = R′ = 0, which for a > 0 gives
//
//   ξ = −(r³ − 3M r² + a² r + a² M) / (a (r − M)),   η = r³ (4a² M − r (r − 3M)²) / (a² (r − M)²),       (5)
//
// for r between the equatorial orbits (2), prograde and retrograde, where η ≥ 0. Every such orbit is unstable.
//
// The shadow. An observer at rest far away, at colatitude θ_o from the spin axis, sees a photon of constants
// (ξ, η) arrive at celestial coordinates (Bardeen 1973)
//
//   α = −ξ / sin θ_o,   β = ±(η + a² cos² θ_o − ξ² cot² θ_o)^{1/2},                                    (6)
//
// α perpendicular to the projected spin axis, β along it, both lengths: divided by the observer's distance
// they are angles. Light from far behind reaches the observer from every direction except a dark region whose
// edge is made of the photons that approach a spherical orbit asymptotically: the curve (6) of the orbits (5).
// For a = 0 it is a circle of radius √27 M at every θ_o. From (5),
//
//   dξ/dr = −2 ((r − M)³ + M (M² − a²)) / (a (r − M)²) < 0   for r > M,                                (7)
//
// so α increases along the orbits from the prograde edge to the retrograde one, and the shadow's area is
//
//   A = (2 / sin θ_o) ∫ β(r) (−dξ/dr) dr,                                                                (8)
//
// over the radii where β² ≥ 0, taken here by quadrature (calx's Gauss–Kronrod) in a variable that removes the
// square-root ends; so is its centroid's α.
//
// An equatorial observer (θ_o = π/2) sees β² = η, and η = 4M r³/(r − M)² − r⁴ (r − 3M)²/(a² (r − M)²) is
// stationary at r = 3M, where η = 27M² whatever a: the first term's derivative is 4M r² (r − 3M)/(r − M)³ and
// the second has a double zero there. So the shadow's height seen from the equator is 2√27 M at every spin;
// the spin narrows it and shifts it toward the retrograde side. On the axis (θ_o → 0) the shadow is a circle of radius
// (η + a²)^{1/2} at the orbit with ξ = 0; the axis itself is not accepted, the chart being singular there. As
// a → M that orbit is r³ − 3Mr² + M²r + M³ = (r − M)(r² − 2Mr − M²) = 0 at r = (1 + √2) M, where η + a² =
// 4(3 + 2√2) M², so the shadow seen from the axis of an extreme hole is 4(1 + √2) M = 9.657 M across against
// Schwarzschild's 2√27 M = 10.392 M. Over spins and inclinations the mean diameter (A/π)^{1/2}·2 lies between
// the two (found on a grid; not proved here).
//
// a = M, the extreme hole, is not accepted. As a → M the prograde orbits of (5) crowd onto r = M, where ξ → 2M
// and η → 3M² + O(r − M) (a limit of 0/0), so that an equatorial observer's shadow ends in the segment α = −2M,
// |β| ≤ √3 M rather than at a point. Take a < M close to it.

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include <calx/optimisation/minimise.hpp>
#include <calx/quadrature/gauss_kronrod.hpp>
#include <calx/solvers/roots.hpp>
#include <physis/spacetime/models.hpp>

namespace physis::gravitation {

enum class Sense { prograde, retrograde };

namespace detail {
inline double sign(Sense s) { return s == Sense::prograde ? 1.0 : -1.0; }
inline void require_hole(const spacetime::Kerr& k, const char* who) {
  if (!(k.M > 0) || !(k.a >= 0) || !(k.a < k.M)) throw std::invalid_argument(std::string("physis::gravitation::") + who + ": a hole with M > 0 and 0 ≤ a < M");
}
}  // namespace detail

// The circular photon orbit in the equatorial plane, (2).
inline double equatorial_photon_orbit(const spacetime::Kerr& k, Sense s) {
  detail::require_hole(k, "equatorial_photon_orbit");
  return 2 * k.M * (1 + std::cos(2.0 / 3 * std::acos(-detail::sign(s) * k.a / k.M)));
}

// The marginally bound circular orbit, where E = 1.
inline double marginally_bound_orbit(const spacetime::Kerr& k, Sense s) {
  detail::require_hole(k, "marginally_bound_orbit");
  const double sa = detail::sign(s) * k.a;
  return 2 * k.M - sa + 2 * std::sqrt(k.M) * std::sqrt(k.M - sa);
}

// The innermost stable circular orbit (spacetime::Kerr::isco, Bardeen, Press and Teukolsky 1972).
inline double innermost_stable_orbit(const spacetime::Kerr& k, Sense s) {
  detail::require_hole(k, "innermost_stable_orbit");
  return k.isco(s == Sense::prograde);
}

struct CircularOrbit {
  double radius = 0;            // m
  double energy = 0;            // E per unit rest energy
  double angular_momentum = 0;  // L per unit mass and per c, m (negative when retrograde about a > 0)
  double angular_velocity = 0;  // Ω = dφ/d(ct), m⁻¹
};

// The equatorial circular orbit of radius r, (1); refused at or inside the photon orbit.
inline CircularOrbit circular_orbit(const spacetime::Kerr& k, double r, Sense s) {
  detail::require_hole(k, "circular_orbit");
  const double sg = detail::sign(s), rm = std::sqrt(k.M), rr = std::sqrt(r);
  const double D = r * rr - 3 * k.M * rr + 2 * sg * k.a * rm;
  if (!(r > 0) || !(D > 0)) throw std::domain_error("physis::gravitation::circular_orbit: no circular orbit at or inside the photon orbit");
  const double q = std::pow(r, 0.75) * std::sqrt(D);
  return {r, (r * rr - 2 * k.M * rr + sg * k.a * rm) / q, sg * rm * (r * r - 2 * sg * k.a * rm * rr + k.a * k.a) / q,
          sg * rm / (r * rr + sg * k.a * rm)};
}

// The efficiency of a thin disc, 1 − E_ms, by (3).
inline double radiative_efficiency(const spacetime::Kerr& k, Sense s) {
  return 1 - std::sqrt(1 - 2 * k.M / (3 * innermost_stable_orbit(k, s)));
}

struct PhotonOrbit {
  double radius = 0;  // m
  double xi = 0;      // ξ = L/E, m
  double eta = 0;     // η = Q/E², m²
};

// The spherical photon orbit of radius r, (5); needs a > 0 and r > M.
inline PhotonOrbit spherical_photon_orbit(const spacetime::Kerr& k, double r) {
  detail::require_hole(k, "spherical_photon_orbit");
  if (!(k.a > 0) || !(r > k.M)) throw std::invalid_argument("physis::gravitation::spherical_photon_orbit: a > 0 and r > M (for a = 0 every photon orbit is at 3M, ξ² + η = 27M²)");
  const double a = k.a, M = k.M, d = r - M;
  return {r, -(r * r * r - 3 * M * r * r + a * a * r + a * a * M) / (a * d), r * r * r * (4 * a * a * M - r * (r - 3 * M) * (r - 3 * M)) / (a * a * d * d)};
}

// The radial potential (4) of a photon of constants (ξ, η), and its derivative in r.
inline double radial_potential(const spacetime::Kerr& k, double r, double xi, double eta) {
  const double w = r * r + k.a * k.a - k.a * xi, delta = r * r - 2 * k.M * r + k.a * k.a;
  return w * w - delta * (eta + (xi - k.a) * (xi - k.a));
}
inline double radial_potential_derivative(const spacetime::Kerr& k, double r, double xi, double eta) {
  const double w = r * r + k.a * k.a - k.a * xi;
  return 4 * r * w - (2 * r - 2 * k.M) * (eta + (xi - k.a) * (xi - k.a));
}

struct SkyPoint {
  double alpha = 0, beta = 0;  // m; divided by the distance, radians
};

struct Shadow {
  double inclination = 0;          // θ_o, rad
  std::vector<SkyPoint> boundary;  // the edge, counter-clockwise from its prograde end (α least)
  double area = 0;                 // m²
  double mean_radius = 0;          // (A/π)^{1/2}, m
  double centroid = 0;             // the centroid's α (its β is 0), m
  double alpha_min = 0, alpha_max = 0, half_height = 0;  // the extent in α, and the greatest β, m
  double radius_min = 0, radius_max = 0;                  // the least and greatest distance of the edge from the centroid, m
};

// The shadow on the sky of an observer at colatitude 0 < θ_o < π, its edge sampled at 2n − 2 points.
inline Shadow shadow(const spacetime::Kerr& k, double inclination, std::size_t n = 1000) {
  detail::require_hole(k, "shadow");
  if (!(inclination > 0 && inclination < std::numbers::pi)) throw std::invalid_argument("physis::gravitation::shadow: an inclination 0 < θ_o < π (the axis is singular in the chart)");
  if (n < 8) throw std::invalid_argument("physis::gravitation::shadow: at least 8 samples");
  Shadow sh;
  sh.inclination = inclination;
  const double M = k.M, pi = std::numbers::pi;
  if (k.a == 0) {  // a circle of radius √27 M
    const double R = std::sqrt(27.0) * M;
    for (std::size_t i = 0; i + 1 < 2 * n - 1; i++) {
      const double t = pi + 2 * pi * double(i) / double(2 * n - 2);
      sh.boundary.push_back({R * std::cos(t), R * std::sin(t)});
    }
    sh.area = pi * R * R;
    sh.mean_radius = sh.radius_min = sh.radius_max = sh.half_height = R;
    sh.alpha_min = -R, sh.alpha_max = R;
    return sh;
  }
  const double so = std::sin(inclination), co = std::cos(inclination), a = k.a;
  auto beta2 = [&](double r) {
    const PhotonOrbit o = spherical_photon_orbit(k, r);
    return o.eta + a * a * co * co - o.xi * o.xi * co * co / (so * so);
  };
  auto dxi = [&](double r) {
    const double d = r - M;
    return -2 * (d * d * d + M * (M * M - a * a)) / (a * d * d);
  };
  const double r1 = equatorial_photon_orbit(k, Sense::prograde), r2 = equatorial_photon_orbit(k, Sense::retrograde);

  // The radii where β² ≥ 0: the whole interval for an equatorial observer, else between the roots of β².
  double lo = r1, hi = r2;
  if (std::fabs(co) > 1e-14) {
    const std::size_t m = 4096;
    std::size_t first = m, last = 0;
    for (std::size_t i = 1; i < m; i++) {
      const double r = r1 + (r2 - r1) * double(i) / double(m);
      if (beta2(r) >= 0) first = std::min(first, i), last = i;
    }
    if (first == m) throw std::domain_error("physis::gravitation::shadow: no spherical photon orbit reaches the observer");
    auto at = [&](std::size_t i) { return r1 + (r2 - r1) * double(i) / double(m); };
    lo = calx::solvers::brent(beta2, at(first - 1), at(first), 1e-15 * M).x;
    hi = calx::solvers::brent(beta2, at(last), at(last + 1), 1e-15 * M).x;
  }
  // r = lo + (hi − lo)(1 − cos t)/2, t in [0, π]: β ∝ sin(t/2) near each end, smooth in t.
  auto radius = [&](double t) { return lo + (hi - lo) * (1 - std::cos(t)) / 2; };
  auto alpha = [&](double r) { return -spherical_photon_orbit(k, r).xi / so; };
  auto beta = [&](double r) { return std::sqrt(std::max(0.0, beta2(r))); };
  auto weight = [&](double t, double f) {  // the integrand of (8) in t, times f
    const double r = radius(t);
    return 2 / so * beta(r) * (-dxi(r)) * (hi - lo) * std::sin(t) / 2 * f;
  };
  sh.area = calx::quadrature::integrate([&](double t) { return weight(t, 1.0); }, 0, pi, 0, 1e-13).value;
  sh.centroid = calx::quadrature::integrate([&](double t) { return weight(t, alpha(radius(t))); }, 0, pi, 0, 1e-13).value / sh.area;
  sh.mean_radius = std::sqrt(sh.area / pi);
  sh.alpha_min = alpha(lo), sh.alpha_max = alpha(hi);
  sh.half_height = std::sqrt(calx::optimisation::brent_maximise(beta2, lo, hi, 1e-12 * M).f);

  for (std::size_t i = 0; i < n; i++) {  // the lower half from the prograde end, then the upper back
    const double r = radius(pi * double(i) / double(n - 1));
    sh.boundary.push_back({alpha(r), -beta(r)});
  }
  for (std::size_t i = n - 2; i >= 1; i--) {
    const double r = radius(pi * double(i) / double(n - 1));
    sh.boundary.push_back({alpha(r), beta(r)});
  }
  sh.radius_min = INFINITY, sh.radius_max = 0;
  for (const SkyPoint& p : sh.boundary) {
    const double d = std::hypot(p.alpha - sh.centroid, p.beta);
    sh.radius_min = std::min(sh.radius_min, d), sh.radius_max = std::max(sh.radius_max, d);
  }
  return sh;
}

}  // namespace physis::gravitation
