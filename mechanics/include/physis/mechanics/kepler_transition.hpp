// The derivative of Kepler's flow: the state transition matrix of the two-body problem on any conic, in closed
// form (decision 0034).
//
// propagate() (two_body.hpp) gives (r, v) after Δt through the universal anomaly χ, the root of
// F(χ; r₀, v₀, Δt) = 0. The derivative is taken through the root: with χ found, one further Newton step in jets of
// the initial state, χ̃ = χ − F(χ; r̃₀, ṽ₀)/F'(χ), has χ's value and, by the implicit function theorem, its exact
// gradient; the Lagrange coefficients in jets then give the six rows of Φ. Stumpff's functions are carried by
// dc₂/dψ = (1 − ψ c₃ − 2 c₂)/(2ψ) and dc₃/dψ = (c₂ − 3 c₃)/(2ψ), by series near ψ = 0.
//
// Φ is symplectic, Φᵀ J Φ = J, and Φ(Δt)⁻¹ = Φ(−Δt) (Battin 1999, §9.4–9.7). Over an ellipse its entries grow
// linearly with time: neighbouring orbits have different periods.
//
// Checks: tests/check_transfers.cpp.

#pragma once

#include <array>
#include <cmath>

#include <calx/differentiation/jet.hpp>
#include <physis/mechanics/two_body.hpp>

namespace physis::mechanics {

using Mat6 = std::array<std::array<double, 6>, 6>;

struct KeplerTransition {
  Vec3 r{}, v{};
  Mat6 phi{};  // ∂(r, v)/∂(r₀, v₀)
};

namespace detail {
using Dual6 = calx::differentiation::Dual<6>;

inline void stumpff_jets(const Dual6& psi, Dual6& c2, Dual6& c3) {
  using calx::differentiation::chain;
  double a = 0, b = 0, da = 0, db = 0;
  stumpff(psi.v, a, b);
  if (std::fabs(psi.v) <= 1) {
    // Σ_{k≥1} (−1)ᵏ k ψᵏ⁻¹/(2k + 2)! and /(2k + 3)!.
    double f = 1.0 / 24, p = 1;  // 1/(2k + 2)!, ψᵏ⁻¹ with its sign
    for (int k = 1; k < 12; k++) {
      da -= p * k * f;
      db -= p * k * f / (2 * k + 3);
      p *= -psi.v;
      f /= (2 * k + 3) * (2 * k + 4);
    }
  } else {
    da = (1 - psi.v * b - 2 * a) / (2 * psi.v);
    db = (a - 3 * b) / (2 * psi.v);
  }
  c2 = chain(psi, a, da, 0);
  c3 = chain(psi, b, db, 0);
}
}  // namespace detail

// The state (r₀, v₀) carried over dt about μ, with its derivative.
inline KeplerTransition propagate_with_transition(const Vec3& r0, const Vec3& v0, double dt, double mu) {
  using J = detail::Dual6;
  const auto [r1, v1] = propagate(r0, v0, dt, mu);
  KeplerTransition out;
  out.r = r1;
  out.v = v1;
  // χ from the states at both ends: √μ Δt = a-part + …, or directly χ = [(r·v) − (r₀·v₀)]/√μ + √μ α Δt.
  const double sm = std::sqrt(mu), alpha0 = 2 / norm(r0) - dot(v0, v0) / mu;
  double chi = (dot(r1, v1) - dot(r0, v0)) / sm + sm * alpha0 * dt;
  const auto z = calx::differentiation::variables<6, 1>({r0[0], r0[1], r0[2], v0[0], v0[1], v0[2]});
  const J rn = sqrt(z[0] * z[0] + z[1] * z[1] + z[2] * z[2]), rv = (z[0] * z[3] + z[1] * z[4] + z[2] * z[5]) / sm;
  const J alpha = 2.0 / rn - (z[3] * z[3] + z[4] * z[4] + z[5] * z[5]) / mu;
  J x(chi), c2, c3, r;
  for (int k = 0; k < 3; k++) {  // the first steps polish the value, the last carries the gradient
    const J psi = x * x * alpha;
    detail::stumpff_jets(psi, c2, c3);
    r = x * x * c2 + rv * x * (1.0 - psi * c3) + rn * (1.0 - psi * c2);
    const J F = x * x * x * c3 + rv * x * x * c2 + rn * x * (1.0 - psi * c3) - sm * dt;
    x = x - F / r.v;
  }
  const J psi = x * x * alpha;
  detail::stumpff_jets(psi, c2, c3);
  r = x * x * c2 + rv * x * (1.0 - psi * c3) + rn * (1.0 - psi * c2);
  const J f = 1.0 - x * x / rn * c2, g = dt - x * x * x / sm * c3;
  const J gd = 1.0 - x * x / r * c2, fd = sm / (r * rn) * x * (psi * c3 - 1.0);
  for (std::size_t i = 0; i < 3; i++) {
    out.phi[i] = (f * z[i] + g * z[3 + i]).d;
    out.phi[3 + i] = (fd * z[i] + gd * z[3 + i]).d;
  }
  return out;
}

}  // namespace physis::mechanics
