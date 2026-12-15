// Chandrasekhar's H-function for isotropic scattering.
//
// In a semi-infinite plane-parallel medium that scatters isotropically, a fraction ϖ₀ of the light it removes
// (the single-scattering albedo, 0 < ϖ₀ ≤ 1), the light it reflects and the light it sends out of its own
// sources are written with one function of the direction cosine μ, the solution bounded on [0, 1] of
//   H(μ) = 1 + μ H(μ) ∫₀¹ Ψ H(μ′) dμ′ / (μ + μ′),    Ψ = ϖ₀/2                                  (1)
// (Chandrasekhar 1960, Radiative Transfer). It is also, for every μ ≥ 0,
//   ln H(μ) = −(μ/π) ∫₀^∞ ln T(x) dx / (1 + μ²x²),    T(x) = 1 − ϖ₀ arctan(x)/x                 (2)
// (ibid.), where T(x) = 1 − 2∫₀¹ Ψ dμ/(1 + x²μ²) is the characteristic function's transform. H(0) = 1, H rises with
// μ, and H(μ) − 1 = O(μ ln μ) as μ → 0, so H is not smooth at 0.
//
// The moments α_n = ∫₀¹ H(μ) μⁿ dμ obey
//   α₀ = (2/ϖ₀)(1 − √(1 − ϖ₀)),    and, when ϖ₀ = 1,  α₁ = 2/√3                               (3)
// (ibid.; the first follows on integrating (1) against Ψ and symmetrising in μ and μ′).
//
// This header evaluates (2), by calx's adaptive Gauss–Kronrod quadrature on [0, 1] in x = t² (where, at ϖ₀ = 1,
// ln T(x) ~ ln(x²/3) becomes t ln t) and on [1, ∞) in x = 1/u. 1 − arctan(x)/x is summed as its series below
// x = 1/2, so that nothing cancels. Equation (1) is not used: the checks hold the values of (2) to it, and to (3).
//
// Accuracy: about 2 × 10⁻¹⁴ relative for 0 ≤ μ ≤ 10 and 0 < ϖ₀ ≤ 1, against mpmath's tanh-sinh quadrature of (2)
// at 25 digits (tests/make_fixtures.py). A value costs a few hundred evaluations of a logarithm, some 10 μs.
#pragma once

#include <cmath>
#include <numbers>
#include <stdexcept>

#include <calx/quadrature/gauss_kronrod.hpp>

namespace physis::radiation {

namespace detail {

// The tolerances asked of calx's Gauss–Kronrod quadrature. Its estimate |K15 − G7| is that of the seven-point rule,
// while the value is the fifteen-point rule's, far closer for these integrands: asked for 10⁻¹², the values agree with
// mpmath to about 10⁻¹⁴ (the checks), at a seventh of the cost of asking for that.
inline constexpr double absolute_tolerance = 1e-15, relative_tolerance = 1e-12;

// 1 − arctan(x)/x for x ≥ 0: x²/3 − x⁴/5 + x⁶/7 − …, summed below x = 1/2 (each term a quarter of the last or less).
inline double one_minus_arctan_ratio(double x) {
  if (x >= 0.5) return (x - std::atan(x)) / x;
  const double x2 = x * x;
  double term = x2, sum = 0;
  for (int k = 1; k < 60; ++k) {
    const double add = term / (2 * k + 1);
    sum += (k % 2 == 1) ? add : -add;
    if (add < 1e-18 * sum) break;
    term *= x2;
  }
  return sum;
}

// T(x) = 1 − ϖ₀ arctan(x)/x = (1 − ϖ₀) + ϖ₀ (1 − arctan(x)/x), without cancellation near x = 0.
inline double characteristic_transform(double x, double albedo) { return (1 - albedo) + albedo * one_minus_arctan_ratio(x); }

inline void require_albedo(double albedo) {
  if (!(albedo > 0 && albedo <= 1)) throw std::domain_error("physis::radiation: the single-scattering albedo must lie in (0, 1]");
}

}  // namespace detail

// H(μ) for isotropic scattering with single-scattering albedo ϖ₀, by (2); μ ≥ 0.
inline double h_function(double mu, double albedo = 1.0) {
  detail::require_albedo(albedo);
  if (!(mu >= 0) || !std::isfinite(mu)) throw std::domain_error("physis::radiation::h_function: μ must be finite and not negative");
  if (mu == 0) return 1.0;
  const double m2 = mu * mu;
  // x = t² on [0, 1]: dx = 2t dt.
  const auto inner = [&](double t) {
    if (t <= 0) return 0.0;
    const double x = t * t;
    return std::log(detail::characteristic_transform(x, albedo)) * 2 * t / (1 + m2 * x * x);
  };
  // x = 1/u on [1, ∞): dx/(1 + μ²x²) = du/(u² + μ²).
  const auto outer = [&](double u) {
    if (u <= 0) return 0.0;
    return std::log(detail::characteristic_transform(1 / u, albedo)) / (u * u + m2);
  };
  const double a = calx::quadrature::integrate(inner, 0, 1, detail::absolute_tolerance, detail::relative_tolerance, 2000).value;
  double b;
  if (mu < 1) {  // the peak of 1/(u² + μ²), of width μ, is met by a panel's edge
    b = calx::quadrature::integrate(outer, 0, mu, detail::absolute_tolerance, detail::relative_tolerance, 2000).value + calx::quadrature::integrate(outer, mu, 1, detail::absolute_tolerance, detail::relative_tolerance, 2000).value;
  } else {
    b = calx::quadrature::integrate(outer, 0, 1, detail::absolute_tolerance, detail::relative_tolerance, 2000).value;
  }
  return std::exp(-mu / std::numbers::pi * (a + b));
}

// α_n = ∫₀¹ H(μ) μⁿ dμ, n ≥ 0.
inline double h_moment(int n, double albedo = 1.0) {
  detail::require_albedo(albedo);
  if (n < 0) throw std::domain_error("physis::radiation::h_moment: the order must not be negative");
  const auto f = [&](double mu) { return h_function(mu, albedo) * std::pow(mu, n); };
  // H − 1 = O(μ ln μ) at 0: a panel's edge at 1/10 keeps the bisections near 0 apart from the rest.
  return calx::quadrature::integrate(f, 0, 0.1, detail::absolute_tolerance, detail::relative_tolerance, 2000).value + calx::quadrature::integrate(f, 0.1, 1, detail::absolute_tolerance, detail::relative_tolerance, 2000).value;
}

}  // namespace physis::radiation
