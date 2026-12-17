// Homogeneous and isotropic universes of any contents: their expansion, ages, distances and horizons
// (Friedmann 1922, 1924; Weinberg 2008, Cosmology, ch. 1; Hogg 1999, astro-ph/9905116, for the distances).
//
// Space is of constant curvature and expands by the factor a(t), one today; light from a = 1/(1 + z) arrives
// redshifted by z. Each fluid filling space has its density today Ω in units of the critical density
// ρ_c = 3H₀²/(8πG) and its equation of state w = P/(ρc²), and
//
//   E²(a) ≡ (H/H₀)² = Σ_i Ω_i ρ_i(a)/ρ_i(1) + Ω_k a⁻²,   Ω_k = 1 − Σ_i Ω_i,                          (1)
//   d ln ρ_i/d ln a = −3(1 + w_i).                                                                    (2)
//
// A fluid is given either by w = w₀ + w_a (1 − a) (Chevallier and Polarski 2001; Linder 2003), for which
// ρ ∝ a^{−3(1 + w₀ + w_a)} e^{−3 w_a (1 − a)} (matter w = 0, light 1/3, a cosmological constant −1), or by two
// functions of a, as relics whose mass overtakes their temperature need.
//
// With D_H = c/H₀ and χ = ∫ c dt/a = D_H ∫_a^1 da/(a²E) the comoving distance along the line of sight:
//
//   D_M = (D_H/√Ω_k) sinh(√Ω_k χ/D_H), χ, or (D_H/√|Ω_k|) sin(√|Ω_k| χ/D_H)   across it,
//   D_A = D_M/(1 + z),  D_L = (1 + z) D_M,  μ = 5 log₁₀(D_L/10 pc),
//   dV = D_M² dχ dΩ per steradian (comoving),
//   t = H₀⁻¹ ∫₀^a da/(aE) the age,  cη = D_H ∫₀^a da/(a²E) the particle horizon,
//   D_H ∫_a^∞ da/(a²E) the event horizon (comoving; finite when expansion accelerates for ever).
//
// The integrals are taken in √a (from the beginning) or ln a, where the integrands are smooth in every era.
// Two distances to one source, D_A(z₁, z₂), are what a lens needs.
//
// Units: SI (H₀ in 1/s, lengths in metres), with helpers for km/s/Mpc. a and z are pure numbers.
//
// Checks: tests/check_universe.cpp.

#pragma once

#include <cmath>
#include <functional>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include <calx/quadrature/gauss_kronrod.hpp>
#include <calx/solvers/roots.hpp>
#include <physis/spacetime/models.hpp>
#include <physis/units/constants.hpp>

namespace physis::gravitation {

// A megaparsec, and H₀ from km/s/Mpc (the parsec is (648000/π) au: IAU 2012, 2015).
inline constexpr double megaparsec = 648000 / std::numbers::pi * 149597870700.0 * 1e6;  // m
constexpr double hubble_rate(double km_s_mpc) { return km_s_mpc * 1e3 / megaparsec; }    // 1/s

// A fluid that fills space evenly.
struct CosmicFluid {
  double omega = 0;       // its density today over the critical density
  double w0 = 0, wa = 0;  // w = w₀ + w_a (1 − a)
  std::function<double(double)> ratio = nullptr;  // ρ(a)/ρ(1), where w₀ and w_a do not say it
  std::function<double(double)> state = nullptr;  // w(a), with it

  double w(double a) const { return state ? state(a) : w0 + wa * (1 - a); }
  // ρ(a) over the critical density of today.
  double density(double a) const {
    if (ratio) return omega * ratio(a);
    if (wa == 0) {
      if (w0 == 0) return omega / (a * a * a);
      if (w0 == -1) return omega;
    }
    return omega * std::exp(-3 * (1 + w0 + wa) * std::log(a) - 3 * wa * (1 - a));
  }
};

inline CosmicFluid matter(double omega) { return {.omega = omega}; }
inline CosmicFluid radiation(double omega) { return {.omega = omega, .w0 = 1.0 / 3}; }
inline CosmicFluid cosmological_constant(double omega) { return {.omega = omega, .w0 = -1}; }

class Universe {
 public:
  Universe(double hubble, std::vector<CosmicFluid> fluids) : hubble_(hubble), fluids_(std::move(fluids)) {
    if (!(hubble > 0)) throw std::invalid_argument("Universe: the expansion rate of today is positive");
    curvature_ = 1;
    for (const auto& f : fluids_) curvature_ -= f.omega;
    if (std::fabs(curvature_) < 1e-13) curvature_ = 0;  // a sum meant to be one
  }

  double hubble_today() const { return hubble_; }
  const std::vector<CosmicFluid>& fluids() const { return fluids_; }
  double omega_curvature() const { return curvature_; }
  double hubble_distance() const { return units::si::speed_of_light / hubble_; }
  double hubble_time() const { return 1 / hubble_; }

  // E² = (H/H₀)² of (1), and d ln E/d ln a.
  double expansion_squared(double a) const {
    double e = curvature_ / (a * a);
    for (const auto& f : fluids_) e += f.density(a);
    return e;
  }
  double expansion(double a) const {
    const double e = expansion_squared(a);
    if (!(e > 0)) throw std::domain_error("Universe: there is no expansion at this scale factor");
    return std::sqrt(e);
  }
  double expansion_slope(double a) const {
    double e = curvature_ / (a * a), d = -2 * e;
    for (const auto& f : fluids_) { const double r = f.density(a); e += r; d -= 3 * (1 + f.w(a)) * r; }
    return d / (2 * e);
  }
  double hubble(double a) const { return hubble_ * expansion(a); }
  // q = −ä a/ȧ² = −1 − d ln H/d ln a.
  double deceleration(double a) const { return -1 - expansion_slope(a); }
  // Ω_i at a: a fluid's share of the critical density then.
  double share(std::size_t i, double a) const { return fluids_.at(i).density(a) / expansion_squared(a); }
  // 3H²/(8πG), kg/m³.
  double critical_density(double a = 1) const {
    const double h = hubble(a);
    return 3 * h * h / (8 * std::numbers::pi * spacetime::gravitational_constant);
  }

  // χ between two scale factors, a₁ < a₂ (comoving, m).
  double comoving_between(double a1, double a2) const { return hubble_distance() * log_integral(a1, a2, [](double a) { return 1 / a; }); }
  double comoving_distance(double z) const { return hubble_distance() * logarithmic(-std::log1p(z), 0, [](double a) { return 1 / a; }); }
  double transverse(double chi) const {
    const double d = hubble_distance();
    if (curvature_ == 0) return chi;
    const double k = std::sqrt(std::fabs(curvature_)), x = k * chi / d;
    return d / k * (curvature_ > 0 ? std::sinh(x) : std::sin(x));
  }
  double transverse_distance(double z) const { return transverse(comoving_distance(z)); }
  double luminosity_distance(double z) const { return (1 + z) * transverse_distance(z); }
  double angular_diameter_distance(double z) const { return transverse_distance(z) / (1 + z); }
  // From a lens at z₁ to a source at z₂ > z₁.
  double angular_diameter_distance(double z1, double z2) const { return transverse(comoving_between(1 / (1 + z2), 1 / (1 + z1))) / (1 + z2); }
  double distance_modulus(double z) const { return 5 * std::log10(luminosity_distance(z) / (1e-5 * megaparsec)); }
  // The comoving volume within z over the whole sky, m³.
  double volume(double z) const {
    const double d = hubble_distance(), m = transverse_distance(z);
    if (curvature_ == 0) return 4 * std::numbers::pi / 3 * m * m * m;
    const double k = std::sqrt(std::fabs(curvature_)), x = m / d, y = k * comoving_distance(z) / d;
    const double v = std::sqrt(1 + curvature_ * x * x) * (curvature_ < 0 && y > std::numbers::pi / 2 ? -1 : 1);
    return 4 * std::numbers::pi * d * d * d / (2 * curvature_) * (x * v - y / k);
  }

  // The age at a, s.
  double age(double a = 1) const { return beginning([&](double s) { return 2 / (s * expansion(s * s)); }, a) / hubble_; }
  double lookback_time(double z) const { return logarithmic(-std::log1p(z), 0, [](double) { return 1.0; }) / hubble_; }
  // cη, how far light has come since the beginning (comoving, m).
  double particle_horizon(double a = 1) const { return hubble_distance() * beginning([&](double s) { return 2 / (s * s * s * expansion(s * s)); }, a); }
  // How far light leaving now will ever reach (comoving, m); infinite where the expansion does not accelerate
  // for ever. The fluids' laws must hold in the future.
  double event_horizon(double a = 1) const {
    double sum = 0, lo = a, last = 0, piece = 0;
    for (int i = 0; i < 150; i++) {
      last = piece;
      piece = log_integral(lo, 2 * lo, [](double b) { return 1 / b; });
      sum += piece;
      lo *= 2;
      if (piece < 1e-16 * sum) return hubble_distance() * sum;
    }
    // by now one fluid is left, and the pieces are a geometric series
    const double r = piece / last;
    return r < 1 - 1e-9 ? hubble_distance() * (sum + piece * r / (1 - r)) : std::numeric_limits<double>::infinity();
  }

  // ż of a source at z watched from today (Sandage 1962; Loeb 1998): (1 + z)H₀ − H(z), 1/s.
  double redshift_drift(double z) const { return (1 + z) * hubble_ - hubble(1 / (1 + z)); }

  // The scale factor at an age (s), and the redshift at a comoving distance (m).
  double scale_at_age(double t) const {
    if (!(t > 0)) throw std::domain_error("Universe: an age is positive");
    double lo = 1, hi = 1;
    while (age(lo) > t) lo /= 4;
    while (age(hi) < t) hi *= 2;
    return lo == hi ? lo : std::exp(calx::solvers::brent([&](double l) { return age(std::exp(l)) / t - 1; }, std::log(lo), std::log(hi), 1e-14).x);
  }
  double redshift_at_distance(double chi) const {
    if (!(chi >= 0) || chi >= particle_horizon()) throw std::domain_error("Universe: a distance lies within the horizon");
    if (chi == 0) return 0;
    double hi = 1;
    while (comoving_distance(hi) < chi) hi *= 4;
    return calx::solvers::brent([&](double z) { return comoving_distance(z) - chi; }, 0, hi, 1e-14).x;
  }

  // ∫ g(a) d ln a/E between two scale factors.
  template <class G>
  double log_integral(double a1, double a2, G&& g, double relative = 1e-13) const {
    if (!(a1 > 0) || !(a2 > 0)) throw std::domain_error("Universe: a scale factor is positive");
    return logarithmic(std::log(a1), std::log(a2), g, relative);
  }

 private:
  double hubble_ = 0, curvature_ = 0;
  std::vector<CosmicFluid> fluids_;

  template <class G>
  double logarithmic(double l1, double l2, G&& g, double relative = 1e-13) const {
    const int n = std::max(1, static_cast<int>(std::ceil(std::fabs(l2 - l1) / 3)));
    double sum = 0;
    for (int i = 0; i < n; i++)
      sum += calx::quadrature::integrate([&](double l) { const double a = std::exp(l); return g(a) / expansion(a); }, l1 + (l2 - l1) * i / n, l1 + (l2 - l1) * (i + 1) / n, 0, relative).value;
    return sum;
  }

  // ∫₀^√a f(s) ds in pieces that shrink toward the beginning.
  template <class F>
  double beginning(F&& f, double a) const {
    if (!(a > 0)) throw std::domain_error("Universe: a scale factor is positive");
    double hi = std::sqrt(a), sum = 0;
    for (int i = 0; i < 200; i++) {
      const double lo = hi / 8, piece = calx::quadrature::integrate(f, lo, hi, 0, 1e-13).value;
      sum += piece;
      hi = lo;
      if (piece < 1e-15 * sum) return sum;
    }
    throw std::domain_error("Universe: the integral to the beginning does not converge");
  }
};

}  // namespace physis::gravitation
