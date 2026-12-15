// Spherical stars in hydrostatic equilibrium: a cold barotrope (physis/thermodynamics/barotropes.hpp) held by
// its own gravity, Newtonian or general relativistic.
//
// Newtonian: dm/dr = 4π r² ρ, dP/dr = −G m ρ / r². General relativistic, in Schwarzschild's coordinates, the
// equations of Tolman (1939) and Oppenheimer and Volkoff (1939):
//
//   dm/dr = 4π r² ε / c²,   dP/dr = −G (ε + P)(m + 4π r³ P / c²) / (c² r² (1 − 2Gm / (r c²))),         (1)
//
// with the rest (baryon) mass dm₀/dr = 4π r² ρ (1 − 2Gm/(rc²))^{-1/2} (Misner, Thorne and Wheeler 1973,
// Gravitation, ch. 23).
//
// Both are integrated in the barotrope's enthalpy H (dP = ρ c² dH) from its central value H_c to 0, after
// Lindblom (1992, ApJ 398, 569, §2): the surface is then the end of a fixed interval and needs no search.
// In geometric variables (lengths in metres: μ = G m / c², p̃ = G P / c⁴, ε̃ = G ε / c⁴, ρ̃ = G ρ / c²) and
// with δ = H_c − H increasing,
//
//   Newtonian:     dr/dδ = r² / μ,
//   relativistic:  dr/dδ = r (r − 2μ) / ((1 + H)(μ + 4π r³ p̃)),                                         (2)
//
// and in both dμ/dδ = 4π e r² dr/dδ with e = ρ̃ (Newtonian) or ε̃ (relativistic), dμ₀/dδ = 4π ρ̃ r² (dr/dδ) /
// √(1 − 2μ/r) (relativistic; μ₀ = μ when Newtonian). Near the centre r ∝ δ^{1/2} and μ ∝ δ^{3/2}: the state
// y = r², z = μ^{2/3}, z₀ = μ₀^{2/3} is analytic there (dy/dδ → 3 / (2π ρ̃_c) Newtonian, 3 / (2π (1 + H_c)
// (ε̃_c + 3 p̃_c)) relativistic; z → (4π e_c / 3)^{2/3} y), so the integration starts at δ₀ = 10⁻¹⁰ H_c from
// these leading terms and runs by calx's Dormand–Prince pair, stopping at each break of the barotrope's law.
// At the surface (H = 0) the derivatives stay finite. The Newtonian equations are the relativistic ones with
// p̃ ≪ ε̃, μ ≪ r and ε̃ → ρ̃; for a polytrope they are the Lane–Emden equation (lane_emden.hpp).
//
// Units: SI at the interface; G is CODATA 2018's (physis/spacetime/models.hpp).

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/integrators/runge_kutta.hpp>
#include <calx/optimisation/minimise.hpp>
#include <calx/solvers/roots.hpp>
#include <physis/spacetime/models.hpp>
#include <physis/thermodynamics/barotropes.hpp>

namespace physis::gravitation {

enum class Gravity { newtonian, relativistic };

struct Shell {
  double radius = 0;          // r, m
  double mass = 0;            // m(r), kg (gravitational)
  double rest_mass = 0;       // m₀(r), kg
  double enthalpy = 0;        // H
  double pressure = 0;        // Pa
  double rest_density = 0;    // kg/m³
  double energy_density = 0;  // J/m³
};

struct Star {
  Gravity gravity = Gravity::newtonian;
  double radius = 0;     // R, m (in Schwarzschild's coordinates when relativistic: the circumferential radius)
  double mass = 0;       // M, kg (gravitational)
  double rest_mass = 0;  // M₀, kg (equal to M when Newtonian)
  Shell centre;
  std::vector<Shell> profile;  // from the centre to the surface

  // G M / (R c²).
  double compactness() const {
    const double c = spacetime::speed_of_light;
    return spacetime::gravitational_constant * mass / (radius * c * c);
  }
  // The redshift of light from the surface to infinity, (1 − 2GM/(Rc²))^{-1/2} − 1.
  double surface_redshift() const { return 1 / std::sqrt(1 - 2 * compactness()) - 1; }
};

struct EquilibriumOptions {
  double tolerance = 1e-12;  // relative, per step
  int samples = 100;         // shells of the profile, evenly spaced in H
};

namespace detail {

inline constexpr double G = spacetime::gravitational_constant;
inline constexpr double c = spacetime::speed_of_light;

template <thermodynamics::Barotrope B>
Shell shell(const B& eos, double h, double y, double z, double z0) {
  const double mu = std::pow(z, 1.5), mu0 = std::pow(z0, 1.5);
  return {std::sqrt(y), mu * c * c / G, mu0 * c * c / G, h, eos.pressure(h), eos.rest_density(h), eos.energy_density(h)};
}

}  // namespace detail

// The equilibrium of `eos` with central enthalpy H_c > 0.
template <thermodynamics::Barotrope B>
Star equilibrium(const B& eos, double central_enthalpy, Gravity gravity, const EquilibriumOptions& opt = {}) {
  using detail::c;
  using detail::G;
  const double hc = central_enthalpy;
  if (!(hc > 0) || !std::isfinite(hc)) throw std::invalid_argument("physis::gravitation::equilibrium: a central enthalpy H_c > 0");
  if (opt.samples < 1 || !(opt.tolerance > 0)) throw std::invalid_argument("physis::gravitation::equilibrium: samples ≥ 1 and a tolerance > 0");
  const bool gr = gravity == Gravity::relativistic;
  const double kp = G / (c * c * c * c), kr = G / (c * c);  // p̃ = kp P, ε̃ = kp ε, ρ̃ = kr ρ
  constexpr double pi = std::numbers::pi;

  // State: δ, y = r², z = μ^{2/3}, z₀ = μ₀^{2/3}.
  using V = calx::integrators::Vec<4>;
  auto f = [&](const V& s, V& d) {
    const double h = std::max(0.0, hc - s[0]);
    const double y = s[1], r = std::sqrt(y), z = s[2], z0 = s[3];
    const double mu = std::pow(z, 1.5);
    const double rho = kr * eos.rest_density(h);
    double q, e, lapse = 1;
    if (gr) {
      const double p = kp * eos.pressure(h);
      e = kp * eos.energy_density(h);
      const double gap = r - 2 * mu;
      if (!(gap > 0)) {  // only a trial stage can get here: its step is rejected and shortened
        d.fill(std::numeric_limits<double>::quiet_NaN());
        return;
      }
      q = r * gap / ((1 + h) * (mu + 4 * pi * r * r * r * p));
      lapse = std::sqrt(gap / r);
    } else {
      e = rho;
      q = r * r / mu;
    }
    d[0] = 1;
    d[1] = 2 * r * q;
    d[2] = (2.0 / 3) / std::sqrt(z) * 4 * pi * e * r * r * q;
    d[3] = (2.0 / 3) / std::sqrt(z0) * 4 * pi * rho * r * r * q / lapse;
  };

  Star star;
  star.gravity = gravity;
  {
    const double rho_c = kr * eos.rest_density(hc);
    const double e_c = gr ? kp * eos.energy_density(hc) : rho_c;
    const double p_c = gr ? kp * eos.pressure(hc) : 0;
    const double slope = gr ? 3 / (2 * pi * (1 + hc) * (e_c + 3 * p_c)) : 3 / (2 * pi * rho_c);
    if (!(slope > 0) || !std::isfinite(slope)) throw std::domain_error("physis::gravitation::equilibrium: no matter at the centre");
    star.centre = {0, 0, 0, hc, eos.pressure(hc), eos.rest_density(hc), eos.energy_density(hc)};
    const double d0 = 1e-10 * hc, y0 = slope * d0;
    V s{d0, y0, std::pow(4 * pi * e_c / 3, 2.0 / 3) * y0, std::pow(4 * pi * rho_c / 3, 2.0 / 3) * y0};

    // Stops: the samples, and the breaks of the law.
    std::vector<std::pair<double, bool>> stops;  // δ, whether a sample
    for (int k = 1; k <= opt.samples; k++) stops.push_back({hc * k / opt.samples, true});
    for (double b : eos.breaks())
      if (b > 0 && b < hc) stops.push_back({hc - b, false});
    std::sort(stops.begin(), stops.end());

    const calx::integrators::Tolerance tol{0, opt.tolerance};
    const std::array<double, 4> scale{1, 1, 1, 1};
    double sub = 1e-4 * hc;  // the first substep; the integrator lengthens it as the solution allows
    star.profile.push_back(star.centre);
    for (const auto& [target, sample] : stops) {
      if (target > s[0]) {
        calx::integrators::dopri5(f, s, target - s[0], scale, tol, sub);
        s[0] = target;
      }
      if (sample) star.profile.push_back(detail::shell(eos, std::max(0.0, hc - target), s[1], s[2], s[3]));
    }
    if (!std::isfinite(s[1]) || !std::isfinite(s[2]) || !std::isfinite(s[3]))
      throw std::domain_error("physis::gravitation::equilibrium: the integration left the domain r > 2Gm/c²");
    const Shell& surface = star.profile.back();
    star.radius = surface.radius;
    star.mass = surface.mass;
    star.rest_mass = gr ? surface.rest_mass : surface.mass;
  }
  return star;
}

// The heaviest equilibrium with H_lo ≤ H_c ≤ H_hi, by Brent's method on ln H_c. `interior` says whether the
// maximum lies inside the interval (a turning point, where the stable branch ends) or at an end.
struct HeaviestStar {
  Star star;
  bool interior = false;
};

template <thermodynamics::Barotrope B>
HeaviestStar maximum_mass(const B& eos, Gravity gravity, double h_lo, double h_hi, const EquilibriumOptions& opt = {}) {
  if (!(h_lo > 0 && h_hi > h_lo)) throw std::invalid_argument("physis::gravitation::maximum_mass: 0 < H_lo < H_hi");
  EquilibriumOptions quick = opt;
  quick.samples = 1;
  auto mass = [&](double t) { return equilibrium(eos, std::exp(t), gravity, quick).mass; };
  const double a = std::log(h_lo), b = std::log(h_hi);
  const calx::optimisation::Minimum m = calx::optimisation::brent_maximise(mass, a, b, 1e-9);
  HeaviestStar out;
  out.star = equilibrium(eos, std::exp(m.x), gravity, opt);
  const double span = b - a;
  out.interior = (m.x - a) > 1e-6 * span && (b - m.x) > 1e-6 * span;
  return out;
}

// The equilibrium of a given mass (kg) with H_lo ≤ H_c ≤ H_hi, where M(H_c) − mass changes sign once, by
// Brent's method on ln H_c.
template <thermodynamics::Barotrope B>
Star star_of_mass(const B& eos, Gravity gravity, double mass, double h_lo, double h_hi, const EquilibriumOptions& opt = {}) {
  if (!(h_lo > 0 && h_hi > h_lo)) throw std::invalid_argument("physis::gravitation::star_of_mass: 0 < H_lo < H_hi");
  EquilibriumOptions quick = opt;
  quick.samples = 1;
  auto g = [&](double t) { return equilibrium(eos, std::exp(t), gravity, quick).mass / mass - 1; };
  const double a = std::log(h_lo), b = std::log(h_hi);
  if (g(a) * g(b) > 0) throw std::domain_error("physis::gravitation::star_of_mass: the mass is not bracketed by H_lo and H_hi");
  const calx::solvers::Root r = calx::solvers::brent(g, a, b, 1e-13);
  return equilibrium(eos, std::exp(r.x), gravity, opt);
}

}  // namespace physis::gravitation
