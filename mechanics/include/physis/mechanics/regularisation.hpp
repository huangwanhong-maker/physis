// Motion through near-collisions, regularised (decision 0034).
//
// Kustaanheimo and Stiefel's transformation (1965, J. reine angew. Math. 218, 204) writes r = L(u)u with u ∈ ℝ⁴, |u|² = r, and takes a time s with
// dt = r ds. With the energy E = ½v² − μ/r carried along, the motion under μ and a further acceleration P is that of an oscillator,
//   u'' = ½E u + ½ r Lᵀ(u)P,   E' = 2 u'·Lᵀ(u)P,   t' = r,
// regular at r = 0, so that a step does not shrink at a close passage and even a fall to the centre goes through it. The fibre of the map is a
// circle, fixed by the bilinear relation u₁u₄' − u₂u₃' + u₃u₂' − u₄u₁' = 0, which the motion keeps. In a plane it is Levi-Civita's u² = x + iy (1920).
// Stiefel and Scheifele 1971, Linear and Regular Celestial Mechanics.
//
// Checks: tests/check_perturbations.cpp.

#pragma once

#include <array>
#include <cmath>

#include <physis/mechanics/two_body.hpp>

namespace physis::mechanics {

using KsState = std::array<double, 10>;  // u, u', E, t

namespace ks {
template <class T>
inline std::array<T, 3> position(const std::array<T, 4>& u) {
  return {u[0] * u[0] - u[1] * u[1] - u[2] * u[2] + u[3] * u[3], 2.0 * (u[0] * u[1] - u[2] * u[3]), 2.0 * (u[0] * u[2] + u[1] * u[3])};
}
// Lᵀ(u) P, with r = L(u)u.
template <class T>
inline std::array<T, 4> pull(const std::array<T, 4>& u, const std::array<T, 3>& p) {
  return {u[0] * p[0] + u[1] * p[1] + u[2] * p[2], -u[1] * p[0] + u[0] * p[1] + u[3] * p[2], -u[2] * p[0] - u[3] * p[1] + u[0] * p[2], u[3] * p[0] - u[2] * p[1] + u[1] * p[2]};
}
}  // namespace ks

inline KsState to_ks(const Vec3& r, const Vec3& v, double mu, double t = 0) {
  const double n = norm(r);
  std::array<double, 4> u;
  if (r[0] >= 0) {
    const double a = std::sqrt(0.5 * (n + r[0]));
    u = {a, r[1] / (2 * a), r[2] / (2 * a), 0};
  } else {
    const double b = std::sqrt(0.5 * (n - r[0]));
    u = {r[1] / (2 * b), b, 0, r[2] / (2 * b)};
  }
  const auto w = ks::pull(u, v);
  return {u[0], u[1], u[2], u[3], 0.5 * w[0], 0.5 * w[1], 0.5 * w[2], 0.5 * w[3], 0.5 * dot(v, v) - mu / n, t};
}
struct Cartesian { Vec3 r{}, v{}; double t = 0; };
inline Cartesian from_ks(const KsState& s) {
  const std::array<double, 4> u{s[0], s[1], s[2], s[3]}, w{s[4], s[5], s[6], s[7]};
  Cartesian c;
  c.r = ks::position(u);
  const double n = norm(c.r);
  c.v = {2 / n * (u[0] * w[0] - u[1] * w[1] - u[2] * w[2] + u[3] * w[3]), 2 / n * (u[1] * w[0] + u[0] * w[1] - u[3] * w[2] - u[2] * w[3]),
         2 / n * (u[2] * w[0] + u[3] * w[1] + u[0] * w[2] + u[1] * w[3])};
  c.t = s[9];
  return c;
}
inline double ks_bilinear(const KsState& s) { return s[0] * s[7] - s[1] * s[6] + s[2] * s[5] - s[3] * s[4]; }

// The field in s: perturbation(t, r, v) gives P. v is asked for only away from the centre.
template <class Perturbation>
inline auto ks_field(Perturbation perturbation) {
  return [perturbation](double, const KsState& s) {
    const std::array<double, 4> u{s[0], s[1], s[2], s[3]};
    const double r = u[0] * u[0] + u[1] * u[1] + u[2] * u[2] + u[3] * u[3];
    std::array<double, 4> q{};
    if (r > 0) {
      const auto c = from_ks(s);
      q = ks::pull(u, perturbation(s[9], c.r, c.v));
    }
    KsState d{};
    for (std::size_t k = 0; k < 4; k++) {
      d[k] = s[k + 4];
      d[k + 4] = 0.5 * s[8] * u[k] + 0.5 * r * q[k];
      d[8] += 2 * s[k + 4] * q[k];
    }
    d[9] = r;
    return d;
  };
}

}  // namespace physis::mechanics
