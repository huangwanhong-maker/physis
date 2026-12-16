// What disturbs an orbit, and what the disturbances add up to (decision 0034).
//
// Accelerations, generic in the number type so that jets differentiate them. Zonal harmonics: with U = −(μ/r)[1 − Σ J_n (R/r)ⁿ P_n(s)],
// s = z/r, the disturbing part is (μ/r²) Σ J_n (R/r)ⁿ [P'_{n+1}(s) r̂ − P'_n(s) ẑ]. A third body at s: −μ₃[(r − s)/|r − s|³ + s/|s|³], by
// Battin's function f(q) without the loss of figures of the difference (Battin 1999, §8.4). Drag −½ρB|v|v, B = C_D A/m, v relative to
// the air. Radiation pressure, with the part of the Sun's disc a spherical body leaves in sight (Montenbruck and Gill 2000,
// Satellite Orbits, §3.4.2).
//
// Secular rates, to the first order. Of J₂ (Kaula 1966): with k = (3/2) n J₂ (R/p)², Ω̇ = −k cos i, ω̇ = ½k(5 cos² i − 1),
// Ṁ − n = ½k√(1 − e²)(3 cos² i − 1); so ω̇ = 0 at cos² i = 1/5, the critical inclination, a node can be made to keep pace with the Sun, and with
// J₃ an orbit of ω = 90° is frozen at e ≈ −J₃R sin i/(2J₂a) (Cook 1966). Of drag in an atmosphere at rest, per revolution, for any law of density
// of the radius (King-Hele 1987): Δa = −B a² ∫ρ (1 + e cos E)^{3/2}(1 − e cos E)^{−1/2} dE,
// Δe = −B a (1 − e²) ∫ρ cos E ((1 + e cos E)/(1 − e cos E))^{1/2} dE. (With B = C_D A/m the factor ½ of drag cancels the 2 of da/dt = 2a²v·a/μ.)
//
// A distant third body, averaged over both orbits to the quadrupole (Lidov 1962; Kozai 1962), in the vectors j = √(1 − e²)ŵ and e of the inner orbit
// and n̂ of the outer (Tremaine, Touma and Namouni 2009, Astron. J. 137, 3706):
//   j' = (κ/4)[3(j·n̂) j×n̂ − 15(e·n̂) e×n̂],   e' = (κ/4)[3(j·n̂) e×n̂ + 6 j×e − 15(e·n̂) j×n̂],   κ = n (μ₃/μ)(a/a₃)³(1 − e₃²)^{−3/2}.
// j·n̂ is conserved; a circular orbit inclined by i₀ with cos² i₀ < 3/5 is unstable and reaches e = √(1 − (5/3)cos² i₀).
//
// Checks: tests/check_perturbations.cpp.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>

#include <physis/mechanics/two_body.hpp>

namespace physis::mechanics {

template <class T>
using Vec3T = std::array<T, 3>;

// ---- accelerations --------------------------------------------------------------------------------------------

template <class T>
inline Vec3T<T> central_acceleration(const Vec3T<T>& r, double mu) {
  using std::sqrt;
  const T r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2], k = -mu / (r2 * sqrt(r2));
  return {k * r[0], k * r[1], k * r[2]};
}

// J = {J₂, J₃, …}; r in the axes of the body, z its axis of symmetry. The disturbing part alone.
template <class T>
inline Vec3T<T> zonal_acceleration(const Vec3T<T>& r, double mu, double R, std::span<const double> J) {
  using std::sqrt;
  const T r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2], rn = sqrt(r2), s = r[2] / rn, x = R / rn;
  // Derivatives d_n = P'_n by (n)P'_{n+1} = (2n + 1) s P'_n − (n + 1) P'_{n−1}.
  T before = 1.0 + 0.0 * s, now = 3.0 * s, power = x, along = 0.0 * s, axial = 0.0 * s;  // P'₁, P'₂
  for (std::size_t k = 0; k < J.size(); k++) {
    const double n = static_cast<double>(k) + 2;
    power = power * x;
    const T next = ((2 * n + 1) * s * now - (n + 1) * before) / n;
    along = along + J[k] * power * next;
    axial = axial - J[k] * power * now;
    before = now;
    now = next;
  }
  const T g = mu / r2;
  return {g * along * r[0] / rn, g * along * r[1] / rn, g * (along * s + axial)};
}

// The tide of a body of constant μ₃ at s, both positions from the central body.
template <class T>
inline Vec3T<T> third_body_acceleration(const Vec3T<T>& r, const Vec3& s, double mu3) {
  using std::sqrt;
  const double s2 = dot(s, s);
  const T q = (r[0] * (r[0] - 2 * s[0]) + r[1] * (r[1] - 2 * s[1]) + r[2] * (r[2] - 2 * s[2])) / s2;
  const T w = 1.0 + q, w3 = w * sqrt(w), f = q * (3.0 + 3.0 * q + q * q) / (1.0 + w3);
  const T k = -mu3 / (s2 * std::sqrt(s2) * w3);
  return {k * (r[0] + f * s[0]), k * (r[1] + f * s[1]), k * (r[2] + f * s[2])};
}

// v relative to the air; ballistic = C_D A/m.
template <class T>
inline Vec3T<T> drag_acceleration(const Vec3T<T>& v, const T& density, double ballistic) {
  using std::sqrt;
  const T k = -0.5 * ballistic * density * sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
  return {k * v[0], k * v[1], k * v[2]};
}

// The fraction of the Sun's disc in sight from r, the body of radius R at the origin.
inline double sunlight(const Vec3& r, const Vec3& sun, double R, double sun_radius) {
  const Vec3 d{sun[0] - r[0], sun[1] - r[1], sun[2] - r[2]};
  const double dn = norm(d), rn = norm(r);
  if (rn <= R) return dot(r, d) > 0 ? 1 : 0;
  const double a = std::asin(std::min(1.0, sun_radius / dn)), b = std::asin(R / rn), c = std::atan2(norm(cross(r, d)), -dot(r, d));
  if (c >= a + b) return 1;
  if (c <= b - a) return 0;
  if (c <= a - b) return 1 - (b * b) / (a * a);
  const double x = (c * c + a * a - b * b) / (2 * c), y = std::sqrt(std::max(0.0, a * a - x * x));
  const double A = a * a * std::acos(std::clamp(x / a, -1.0, 1.0)) + b * b * std::acos(std::clamp((c - x) / b, -1.0, 1.0)) - c * y;
  return 1 - A / (std::numbers::pi * a * a);
}
// pressure: that of sunlight absorbed at the distance `at` (4.56e-6 Pa at 1 au); area_to_mass times the coefficient C_R.
inline Vec3 radiation_acceleration(const Vec3& r, const Vec3& sun, double pressure, double at, double coefficient_area_to_mass) {
  const Vec3 d{r[0] - sun[0], r[1] - sun[1], r[2] - sun[2]};
  const double n = norm(d), k = pressure * at * at * coefficient_area_to_mass / (n * n * n);
  return {k * d[0], k * d[1], k * d[2]};
}

// ---- secular rates -----------------------------------------------------------------------------------------------------

struct SecularRates { double node = 0, periapsis = 0, mean_anomaly = 0; };  // rad/s; the last beyond n
inline SecularRates j2_rates(double a, double e, double i, double mu, double R, double J2) {
  const double n = std::sqrt(mu / a) / a, p = a * (1 - e * e), k = 1.5 * n * J2 * (R / p) * (R / p), c = std::cos(i);
  return {-k * c, 0.5 * k * (5 * c * c - 1), 0.5 * k * std::sqrt(1 - e * e) * (3 * c * c - 1)};
}
// The inclination at which the node turns at a given rate (the Sun's mean motion for a sun-synchronous orbit); nothing if none does.
inline std::optional<double> inclination_for_node_rate(double a, double e, double rate, double mu, double R, double J2) {
  const double c = rate / j2_rates(a, e, 0, mu, R, J2).node;
  if (std::fabs(c) > 1) return std::nullopt;
  return std::acos(c);
}
inline double critical_inclination() { return std::acos(std::sqrt(0.2)); }
inline double frozen_eccentricity(double a, double i, double R, double J2, double J3) { return -J3 * R * std::sin(i) / (2 * J2 * a); }  // at ω = 90°
// The time from node to node: the draconic period.
inline double nodal_period(double a, double e, double i, double mu, double R, double J2) {
  const auto r = j2_rates(a, e, i, mu, R, J2);
  return 2 * std::numbers::pi / (std::sqrt(mu / a) / a + r.mean_anomaly + r.periapsis);
}

struct DragPerRevolution { double semi_major_axis = 0, eccentricity = 0; };
template <class Density>
inline DragPerRevolution drag_per_revolution(double a, double e, double ballistic, const Density& density, int nodes = 256) {
  DragPerRevolution d;
  for (int k = 0; k < nodes; k++) {  // the trapezoidal rule, exponentially accurate on a period
    const double c = std::cos(2 * std::numbers::pi * k / nodes), p = 1 + e * c, m = 1 - e * c, w = density(a * m) * 2 * std::numbers::pi / nodes;
    d.semi_major_axis -= ballistic * a * a * w * p * std::sqrt(p / m);
    d.eccentricity -= ballistic * a * (1 - e * e) * w * c * std::sqrt(p / m);
  }
  return d;
}

// ---- Lidov and Kozai ------------------------------------------------------------------------------------------------

struct LidovKozai {
  double kappa;
  Vec3 n{0, 0, 1};  // the outer orbit's axis
  template <class T>
  std::array<T, 6> operator()(double, const std::array<T, 6>& s) const {  // (j, e)
    const Vec3T<T> j{s[0], s[1], s[2]}, e{s[3], s[4], s[5]};
    auto d = [&](const Vec3T<T>& a) { return a[0] * n[0] + a[1] * n[1] + a[2] * n[2]; };
    auto xn = [&](const Vec3T<T>& a) { return Vec3T<T>{a[1] * n[2] - a[2] * n[1], a[2] * n[0] - a[0] * n[2], a[0] * n[1] - a[1] * n[0]}; };
    const T jn = d(j), en = d(e);
    const auto jx = xn(j), ex = xn(e);
    const Vec3T<T> je{j[1] * e[2] - j[2] * e[1], j[2] * e[0] - j[0] * e[2], j[0] * e[1] - j[1] * e[0]};
    std::array<T, 6> o;
    for (std::size_t k = 0; k < 3; k++) {
      o[k] = 0.25 * kappa * (3.0 * jn * jx[k] - 15.0 * en * ex[k]);
      o[k + 3] = 0.25 * kappa * (3.0 * jn * ex[k] + 6.0 * je[k] - 15.0 * en * jx[k]);
    }
    return o;
  }
};
inline double lidov_kozai_rate(double a, double mu, double mu3, double a3, double e3) {
  return std::sqrt(mu / a) / a * (mu3 / mu) * std::pow(a / a3, 3) * std::pow(1 - e3 * e3, -1.5);
}
inline double lidov_kozai_greatest_eccentricity(double i0) { return std::sqrt(std::max(0.0, 1 - 5.0 / 3 * std::cos(i0) * std::cos(i0))); }

}  // namespace physis::mechanics
