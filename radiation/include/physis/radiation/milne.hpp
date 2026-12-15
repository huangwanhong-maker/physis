// Milne's problem: the grey atmosphere in radiative equilibrium.
//
// A plane-parallel atmosphere, semi-infinite, whose opacity does not depend on frequency (grey), in local
// thermodynamic equilibrium and in radiative equilibrium: it absorbs what it emits, so that the net flux through it
// is the same at every depth, 𝓕 = σT_eff⁴, which defines its effective temperature. At optical depth τ, measured
// inward from the surface, its source function is the black body's B = σT⁴/π, and radiative equilibrium makes it
// the mean intensity, S = Λ[S], with Schwarzschild's operator Λ[f](τ) = ½ ∫₀^∞ E₁(|t − τ|) f(t) dt. Its solution
// carrying the flux 𝓕 is
//   T⁴(τ) = ¾ T_eff⁴ (τ + q(τ)),                                                              (1)
// with Hopf's function q, bounded, the solution of q = Λ[q] + ½E₃ (Hopf 1934; Chandrasekhar 1960, Radiative
// Transfer). Exact results, each a consequence of Wiener and Hopf's solution of that equation:
//
// - The light leaving the surface at μ = cos θ from the normal,
//     I(0, μ) = (√3 / 4π) σT_eff⁴ H(μ),                                                         (2)
//   with H the H-function of conservative scattering (h_function.hpp at ϖ₀ = 1); the limb darkens as H(μ)/H(1)
//   (Chandrasekhar 1960).
// - At the surface q(0) = 1/√3, so that T(0) = (√3/4)^{1/4} T_eff = 0.8112 T_eff.                (3)
// - Deep inside q(∞) = α₂/α₁ = 0.71044 60895 97…, Hopf's constant, with α_n the moments of H.     (4)
//   An integral that does not use H, q(∞) = 6/π² + (1/π) ∫₀^{π/2} (3/θ² − 1/(1 − θ cot θ)) dθ, is attributed to
//   Placzek (Placzek and Seidel 1947 give the Wiener–Hopf solution); the checks hold the two equal.
// - At every depth
//     q(τ) = q(∞) − (1/(2√3)) ∫₀¹ e^{−τ/μ} R(μ) dμ,
//     R(μ) = 1 / ( H(μ) [ (1 − (μ/2) ln((1 + μ)/(1 − μ)))² + (πμ/2)² ] ).                         (5)
//   This classical form is not taken on trust here (its source was not checked): its constant gives q(0) = 1/√3,
//   and the light that (1) sends out of the surface, ∫₀^∞ B(t) e^{−t/μ} dt/μ, is (2) at every μ if and only if
//   μ + q(∞) − (1/(2√3)) ∫₀¹ R(ν) ν/(μ + ν) dν = H(μ)/√3. The checks hold both.
//
// Eddington's approximation, the second moment of the intensity taken as a third of its mean, K = J/3 (Chandrasekhar
// 1960), puts q = 2/3 at every depth, T(0) = 2^{−1/4} T_eff = 0.8409 T_eff, and
//   I(0, μ)/I(0, 1) = (2 + 3μ)/5.                                                               (6)
//
// A quadratic law of limb darkening, 1 − u₁(1 − μ) − u₂(1 − μ)², is fitted to H(μ)/H(1) by least squares over the
// disc's area (weight μ dμ, since the disc's radius r has r dr = −μ dμ). With x = 1 − μ and the moments of
// ∫₀¹ xᵏ μ dμ = 1/((k + 1)(k + 2)), the normal equations close on the moments of H:
//   b₁ = 1/6 − (α₁ − α₂)/H(1),   b₂ = 1/12 − (α₁ − 2α₂ + α₃)/H(1),
//   u₁ = 120 b₁ − 180 b₂,        u₂ = 300 b₂ − 180 b₁.                                           (7)
//
// Grey is a model: a real star's opacity depends strongly on frequency, so (1) to (7) describe its light summed over
// frequency at best, and its limb in a band of the spectrum not at all.
//
// Accuracy: q(τ) and the quadratic law about 10⁻¹⁴ against mpmath at 25 digits (tests/make_fixtures.py). A value
// of q(τ) costs some hundreds of values of H, a few milliseconds; q(∞) is computed once.
#pragma once

#include <cmath>
#include <numbers>
#include <stdexcept>

#include <calx/quadrature/gauss_kronrod.hpp>
#include <physis/radiation/black_body.hpp>
#include <physis/radiation/h_function.hpp>

namespace physis::radiation {

namespace detail {

// R(μ) of (5) for 0 ≤ μ ≤ 1: R(0) = 1, R(1) = 0.
inline double hopf_weight(double mu) {
  if (mu <= 0) return 1.0;
  if (mu >= 1) return 0.0;
  const double l = 1 - mu * std::atanh(mu);  // (μ/2) ln((1 + μ)/(1 − μ)) = μ artanh μ
  const double p = std::numbers::pi * mu / 2;
  return 1 / (h_function(mu, 1.0) * (l * l + p * p));
}

inline void require_depth(double tau) {
  if (!(tau >= 0)) throw std::domain_error("physis::radiation: the optical depth must not be negative");
}

inline void require_cosine(double mu) {
  if (!(mu >= 0 && mu <= 1)) throw std::domain_error("physis::radiation: the direction cosine must lie in [0, 1]");
}

inline void require_temperature(double t) {
  if (!(t > 0) || !std::isfinite(t)) throw std::domain_error("physis::radiation: the effective temperature must be positive and finite");
}

}  // namespace detail

// Hopf's constant q(∞) = α₂/α₁, by (4).
inline double hopf_constant() {
  static const double q = h_moment(2, 1.0) / h_moment(1, 1.0);
  return q;
}

// Hopf's function q(τ), by (5); τ ≥ 0.
inline double hopf_function(double tau) {
  detail::require_depth(tau);
  const auto f = [&](double mu) { return mu > 0 ? detail::hopf_weight(mu) * std::exp(-tau / mu) : 0.0; };
  // R falls to 0 at μ = 1 only as 1/ln²(1 − μ); on [9/10, 1] in μ = 1 − e^{−s} it is smooth and falls as e^{−s}/s², so
  // that s ≤ 40 leaves out less than 10⁻¹⁹.
  const auto g = [&](double s) { const double e = std::exp(-s); return f(1 - e) * e; };
  const auto on = [](const auto& h, double from, double to) {
    return calx::quadrature::integrate(h, from, to, detail::absolute_tolerance, detail::relative_tolerance, 2000).value;
  };
  const double a = on(f, 0, 0.1) + on(f, 0.1, 0.9) + on(g, std::log(10.0), 40);
  return hopf_constant() - a / (2 * std::numbers::sqrt3);
}

// The temperature at optical depth τ, by (1); T_eff in K.
inline double grey_temperature(double tau, double effective_temperature) {
  detail::require_temperature(effective_temperature);
  return effective_temperature * std::pow(0.75 * (tau + hopf_function(tau)), 0.25);
}

// The same in Eddington's approximation, q = 2/3.
inline double eddington_temperature(double tau, double effective_temperature) {
  detail::require_depth(tau);
  detail::require_temperature(effective_temperature);
  return effective_temperature * std::pow(0.75 * (tau + 2.0 / 3.0), 0.25);
}

// The intensity leaving the surface at μ, by (2), W m⁻² sr⁻¹; T_eff in K.
inline double grey_emergent_intensity(double mu, double effective_temperature) {
  detail::require_cosine(mu);
  detail::require_temperature(effective_temperature);
  const double t2 = effective_temperature * effective_temperature;
  return std::numbers::sqrt3 / (4 * std::numbers::pi) * stefan_boltzmann * t2 * t2 * h_function(mu, 1.0);
}

// The darkening of the limb, I(0, μ)/I(0, 1) = H(μ)/H(1).
inline double grey_limb_darkening(double mu) {
  detail::require_cosine(mu);
  return h_function(mu, 1.0) / h_function(1.0, 1.0);
}

// The same in Eddington's approximation, (6).
inline double eddington_limb_darkening(double mu) {
  detail::require_cosine(mu);
  return (2 + 3 * mu) / 5;
}

struct QuadraticLimbLaw {
  double u1 = 0, u2 = 0;
  double operator()(double mu) const { return 1 - (1 - mu) * (u1 + u2 * (1 - mu)); }
};

// The quadratic law that fits H(μ)/H(1) by least squares over the disc's area, by (7).
inline QuadraticLimbLaw grey_quadratic_limb_law() {
  const double a1 = h_moment(1, 1.0), a2 = h_moment(2, 1.0), a3 = h_moment(3, 1.0), h1 = h_function(1.0, 1.0);
  const double b1 = 1.0 / 6 - (a1 - a2) / h1, b2 = 1.0 / 12 - (a1 - 2 * a2 + a3) / h1;
  return {120 * b1 - 180 * b2, 300 * b2 - 180 * b1};
}

}  // namespace physis::radiation
