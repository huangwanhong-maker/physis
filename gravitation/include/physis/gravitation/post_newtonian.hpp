// What general relativity adds to the motion of bodies and of light, to the first order in 1/c² (decision 0034).
//
// Accelerations, in harmonic coordinates: of a test body about a mass, μ/(c²r³)[(4μ/r − v²)r + 4(r·v)v]; of its spin (Lense and Thirring 1918),
// (2μ/(c²r³))[(3/r²)(r×v)(r·j) + v×j], j the angular momentum per mass; of N bodies, the equations of Einstein, Infeld and Hoffmann (1938, Ann. Math. 39, 65),
// which planetary ephemerides integrate (Will 2018, Theory and Experiment in Gravitational Physics).
//
// What they add up to: the periapsis turns by 6πμ/(c²p) a revolution; the node by 2μj/(c²a³(1 − e²)^{3/2}) a second; a gyroscope's axis by (3/2)(μ/r)^{3/2}/(c²r) on a circle
// (de Sitter); light bends by 4μ/(c²b) and is late by (2μ/c³) ln((r₁ + r₂ + d)/(r₁ + r₂ − d)) (Shapiro 1964). A clock on an orbit runs against one far away by −3μ/(2ac²)
// on the mean and by a term −2√(μa) e sin E/c² that comes and goes.
//
// Gravitational waves take away energy (Peters 1964, Phys. Rev. 136, B1224), averaged over an orbit of masses Gm₁, Gm₂, M = m₁ + m₂:
//   ȧ = −(64/5) m₁m₂M/(c⁵a³(1 − e²)^{7/2}) (1 + 73e²/24 + 37e⁴/96),  ė = −(304/15) e m₁m₂M/(c⁵a⁴(1 − e²)^{5/2}) (1 + 121e²/304).
//
// Checks: tests/check_post_newtonian.cpp.

#pragma once

#include <array>
#include <cmath>
#include <numbers>

#include <calx/quadrature/gauss_kronrod.hpp>
#include <physis/gravitation/n_body.hpp>

namespace physis::gravitation {

inline constexpr double light_speed = 299792458.0;

template <class T>
inline std::array<T, 3> relativistic_acceleration(const std::array<T, 3>& r, const std::array<T, 3>& v, double mu, double c = light_speed) {
  using std::sqrt;
  const T r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2], rn = sqrt(r2), v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2], rv = r[0] * v[0] + r[1] * v[1] + r[2] * v[2];
  const T k = mu / (c * c * r2 * rn), a = k * (4.0 * mu / rn - v2), b = 4.0 * k * rv;
  return {a * r[0] + b * v[0], a * r[1] + b * v[1], a * r[2] + b * v[2]};
}
// j: the body's angular momentum per unit of mass, m²/s (9.8e8 about the pole for the Earth).
inline Vec3 frame_dragging_acceleration(const Vec3& r, const Vec3& v, double mu, const Vec3& j, double c = light_speed) {
  const double r2 = dot(r, r), k = 2 * mu / (c * c * r2 * std::sqrt(r2)), w = 3 * dot(r, j) / r2;
  const Vec3 h = cross(r, v), u = cross(v, j);
  return {k * (w * h[0] + u[0]), k * (w * h[1] + u[1]), k * (w * h[2] + u[2])};
}
inline double periapsis_advance(double a, double e, double mu, double c = light_speed) { return 6 * std::numbers::pi * mu / (c * c * a * (1 - e * e)); }  // rad a revolution
inline double lense_thirring_node_rate(double a, double e, double mu, double j, double c = light_speed) { return 2 * mu * j / (c * c * a * a * a * std::pow(1 - e * e, 1.5)); }
inline double geodetic_precession_rate(double r, double mu, double c = light_speed) { return 1.5 * std::pow(mu / r, 1.5) / (c * c * r); }
inline double light_deflection(double impact, double mu, double c = light_speed) { return 4 * mu / (c * c * impact); }
inline double shapiro_delay(double r1, double r2, double distance, double mu, double c = light_speed) { return 2 * mu / (c * c * c) * std::log((r1 + r2 + distance) / (r1 + r2 - distance)); }
// Of proper time against coordinate time far away: the mean rate, and the part that comes and goes with the eccentric anomaly.
inline double orbital_clock_rate(double a, double mu, double c = light_speed) { return -1.5 * mu / (a * c * c); }
inline double orbital_clock_periodic(double a, double e, double E, double mu, double c = light_speed) { return -2 * std::sqrt(mu * a) * e * std::sin(E) / (c * c); }

// The whole acceleration of each body, Newton's included, at the first post-Newtonian order.
inline std::vector<Vec3> einstein_infeld_hoffmann(const System& s, double c = light_speed) {
  const std::size_t n = s.size();
  const auto N = accelerations(s);
  std::vector<double> U(n, 0.0);
  std::vector<Vec3> a = N;
  auto minus = [](const Vec3& x, const Vec3& y) { return Vec3{x[0] - y[0], x[1] - y[1], x[2] - y[2]}; };
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++)
      if (i != j) U[i] += s[j].gm / norm(minus(s[i].r, s[j].r));
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) {
      if (i == j) continue;
      const Vec3 d = minus(s[i].r, s[j].r);  // from j to i
      const double r = norm(d), k = s[j].gm / (c * c * r * r * r), w = dot(d, s[j].v) / r;
      const double p = -4 * U[i] - U[j] + dot(s[i].v, s[i].v) + 2 * dot(s[j].v, s[j].v) - 4 * dot(s[i].v, s[j].v) - 1.5 * w * w - 0.5 * dot(d, N[j]);
      double q = 0;
      for (std::size_t l = 0; l < 3; l++) q += d[l] * (4 * s[i].v[l] - 3 * s[j].v[l]);
      for (std::size_t l = 0; l < 3; l++) a[i][l] += -k * p * d[l] + k * q * (s[i].v[l] - s[j].v[l]) + 3.5 * s[j].gm / (c * c * r) * N[j][l];
    }
  return a;
}

// ---- decay by gravitational waves ------------------------------------------------------------------------------------

struct OrbitDecay { double a = 0, e = 0; };  // per second
inline OrbitDecay radiation_decay(double a, double e, double gm1, double gm2, double c = light_speed) {
  const double c5 = std::pow(c, 5), P = gm1 * gm2 * (gm1 + gm2), q = 1 - e * e, e2 = e * e;
  return {-64.0 / 5 * P / (c5 * a * a * a * std::pow(q, 3.5)) * (1 + 73.0 / 24 * e2 + 37.0 / 96 * e2 * e2), -304.0 / 15 * e * P / (c5 * a * a * a * a * std::pow(q, 2.5)) * (1 + 121.0 / 304 * e2)};
}
inline double period_decay(double a, double e, double gm1, double gm2, double c = light_speed) {  // dP/dt, a pure number
  const double P = 2 * std::numbers::pi * std::sqrt(a * a * a / (gm1 + gm2));
  return 1.5 * P / a * radiation_decay(a, e, gm1, gm2, c).a;
}
// The time left before the two meet.
inline double merger_time(double a, double e, double gm1, double gm2, double c = light_speed) {
  const double beta = 64.0 / 5 * gm1 * gm2 * (gm1 + gm2) / std::pow(c, 5), circular = a * a * a * a / (4 * beta);
  if (e < 1e-8) return circular;
  auto g = [](double x) { return std::pow(x, 12.0 / 19) / (1 - x * x) * std::pow(1 + 121.0 / 304 * x * x, 870.0 / 2299); };
  const double c0 = a / g(e);
  // In x = y^{19/48}, the integrand e^{29/19} is smooth at 0.
  auto f = [&](double y) {
    const double x = std::pow(y, 19.0 / 48);
    return 19.0 / 48 * std::pow(1 + 121.0 / 304 * x * x, 1181.0 / 2299) / std::pow(1 - x * x, 1.5);
  };
  return 12.0 / 19 * std::pow(c0, 4) / beta * calx::quadrature::integrate(f, 0, std::pow(e, 48.0 / 19), 0, 1e-11).value;
}

}  // namespace physis::gravitation
