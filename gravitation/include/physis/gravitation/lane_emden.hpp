// The Lane–Emden equation: the Newtonian equilibrium of a self-gravitating polytrope P = K ρ^{1+1/n}.
//
// With ρ = ρ_c θⁿ and r = α ξ, α² = (n + 1) K ρ_c^{1/n − 1} / (4πG), hydrostatic equilibrium becomes
//
//   ξ^{-2} (ξ² θ′)′ = −θⁿ,   θ(0) = 1,   θ′(0) = 0                                                     (1)
//
// (Chandrasekhar 1939, An Introduction to the Study of Stellar Structure, ch. IV; Horedt 2004,
// Polytropes, ch. 2). For n < 5 the solution vanishes at a first zero ξ₁, the surface; there ω₁ = −ξ₁² θ′(ξ₁),
// and the star's radius and mass are
//
//   R = α ξ₁,   M = 4π α³ ρ_c ω₁,   ρ_c / ρ̄ = ξ₁³ / (3 ω₁)                                            (2)
//
// (Chandrasekhar 1939, ch. IV). Closed forms exist for n = 0 (θ = 1 − ξ²/6, ξ₁ = √6), n = 1
// (θ = sin ξ / ξ, ξ₁ = π) and n = 5 (θ = (1 + ξ²/3)^{-1/2}, no zero).
//
// The integration takes θ itself as the independent variable, decreasing from 1 to 0, so that the surface is
// the end of a fixed interval and no zero is searched for. With δ = 1 − θ, w = −ξ² θ′, y = ξ² and z = w^{2/3},
//
//   dy/dδ = 2 y^{3/2} / z^{3/2},    dz/dδ = (2/3) y² θⁿ / z²,                                             (3)
//
// both finite at the centre (y ≈ 6δ, z ≈ 3^{-2/3} y): the substitutions y = ξ², z = w^{2/3} remove the
// centre's square-root singularity, which would otherwise cost the integrator its order. It starts at δ₀ = 10⁻⁶
// from the series θ = 1 − ξ²/6 + n ξ⁴/120 + O(ξ⁶) (Chandrasekhar 1939, ch. IV), whose neglected terms
// are of order δ₀³ there, and runs by calx's Dormand–Prince pair. For n ≥ 5, or when asked, it stops short of
// θ = 0 at a given θ_end.

#pragma once

#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/integrators/runge_kutta.hpp>

namespace physis::gravitation {

struct LaneEmdenPoint {
  double xi = 0, theta = 0, derivative = 0;  // ξ, θ, θ′
};

struct LaneEmden {
  double n = 0;
  double xi1 = 0;     // ξ₁ (the last ξ reached when stopped short)
  double omega1 = 0;  // ω₁ = −ξ₁² θ′(ξ₁)
  std::vector<LaneEmdenPoint> profile;

  // ρ_c / ρ̄.
  double central_condensation() const { return xi1 * xi1 * xi1 / (3 * omega1); }
};

struct LaneEmdenOptions {
  double tolerance = 1e-13;  // relative, per step
  int samples = 200;         // points of the profile, evenly spaced in θ
  double theta_end = 0;      // θ at which to stop; must be > 0 for n ≥ 5
};

// The solution of (1) for 0 ≤ n, from the centre to θ = θ_end.
inline LaneEmden lane_emden(double n, const LaneEmdenOptions& opt = {}) {
  if (!(n >= 0) || !std::isfinite(n)) throw std::invalid_argument("physis::gravitation::lane_emden: an index n ≥ 0");
  if (n >= 5 && !(opt.theta_end > 0)) throw std::invalid_argument("physis::gravitation::lane_emden: n ≥ 5 has no surface; give θ_end > 0");
  if (!(opt.theta_end >= 0 && opt.theta_end < 1) || opt.samples < 1) throw std::invalid_argument("physis::gravitation::lane_emden: 0 ≤ θ_end < 1 and samples ≥ 1");

  // State: δ, y = ξ², z = w^{2/3}.
  using V = calx::integrators::Vec<3>;
  auto f = [n](const V& s, V& d) {
    const double theta = std::max(0.0, 1 - s[0]);
    const double y = s[1], z = s[2];
    d[0] = 1;
    d[1] = 2 * std::pow(y / z, 1.5);
    d[2] = (2.0 / 3) * y * y * std::pow(theta, n) / (z * z);
  };
  const double d0 = 1e-6;
  // Invert δ = ξ²/6 − n ξ⁴/120 to second order; w = (ξ³/3)(1 − n ξ²/10).
  const double y0 = 6 * d0 + 1.8 * n * d0 * d0;
  const double z0 = y0 * std::pow(3.0, -2.0 / 3) * (1 - n * y0 / 15);
  V s{d0, y0, z0};

  LaneEmden out;
  out.n = n;
  const double end = 1 - opt.theta_end;
  const calx::integrators::Tolerance tol{0, opt.tolerance};
  const std::array<double, 3> scale{1, 1, 1};
  double sub = 1e-4;  // the first substep; the integrator lengthens it as the solution allows
  auto record = [&](const V& v) {
    const double xi = std::sqrt(v[1]), w = std::pow(v[2], 1.5);
    out.profile.push_back({xi, 1 - v[0], -w / (xi * xi)});
  };
  out.profile.push_back({0, 1, 0});
  for (int k = 1; k <= opt.samples; k++) {
    const double target = end * k / opt.samples;
    if (target <= s[0]) continue;
    calx::integrators::dopri5(f, s, target - s[0], scale, tol, sub);
    s[0] = target;
    record(s);
  }
  out.xi1 = std::sqrt(s[1]);
  out.omega1 = std::pow(s[2], 1.5);
  return out;
}

// The closed forms of (1), where they exist (n = 0, 1, 5), at ξ.
inline LaneEmdenPoint lane_emden_closed_form(double n, double xi) {
  if (n == 0) return {xi, 1 - xi * xi / 6, -xi / 3};
  if (n == 1) {
    if (xi == 0) return {0, 1, 0};
    return {xi, std::sin(xi) / xi, (xi * std::cos(xi) - std::sin(xi)) / (xi * xi)};
  }
  if (n == 5) {
    const double u = 1 + xi * xi / 3;
    return {xi, 1 / std::sqrt(u), -xi / (3 * u * std::sqrt(u))};
  }
  throw std::invalid_argument("physis::gravitation::lane_emden_closed_form: n = 0, 1 or 5");
}

// The radius (m) and mass (kg) of the Newtonian polytrope P = K ρ^{1+1/n} (SI) of central density ρ_c, by (2),
// with G in m³ kg⁻¹ s⁻².
struct PolytropicStar {
  double radius = 0, mass = 0;
};
inline PolytropicStar polytropic_star(const LaneEmden& le, double K, double rho_c, double G) {
  const double n = le.n;
  if (!(n > 0)) throw std::invalid_argument("physis::gravitation::polytropic_star: an index n > 0 (n = 0 is incompressible, of any ρ)");
  const double alpha = std::sqrt((n + 1) * K * std::pow(rho_c, 1 / n - 1) / (4 * std::numbers::pi * G));
  return {alpha * le.xi1, 4 * std::numbers::pi * alpha * alpha * alpha * rho_c * le.omega1};
}

}  // namespace physis::gravitation
