// Encounters: hyperbolic passages, the B-plane, gravity assists and patched conics (decision 0034).
//
// A body meeting an attractor with hyperbolic excess velocity v∞ and periapsis r_p passes on a hyperbola of
// eccentricity e = 1 + r_p v∞²/μ and leaves with the same speed, turned by δ = 2 arcsin(1/e): all that an unpowered
// gravity assist does. In the attractor's own motion the turn changes the heliocentric energy by V·Δv∞.
//
// The B-plane (Öpik's target plane) is normal to the incoming asymptote Ŝ; T̂ = Ŝ × N̂ for a reference pole N, R̂ = Ŝ × T̂;
// B runs from the centre to where the asymptote pierces it, |B| = r_p √(1 + 2μ/(r_p v∞²)) (Kizner 1961, Planet. Space
// Sci. 7, 125). Its components answer a velocity error almost linearly, so that aims are stated in it.
//
// The sphere of influence of a body of mass m at distance a from one of mass M: a (m/M)^{2/5} (Laplace); Hill's radius
// a (m/3M)^{1/3}. Tisserand's parameter T = a_p/a + 2 √(a(1 − e²)/a_p) cos i is the Jacobi constant of the restricted
// problem read from osculating elements: a flyby changes a, e and i and keeps T, and v∞² = (3 − T) in units of the
// planet's circular speed.
//
// Checks: tests/check_transfers.cpp.

#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <calx/solvers/roots.hpp>
#include <physis/mechanics/two_body.hpp>

namespace physis::mechanics {

inline double turn_angle(double periapsis, double v_infinity, double mu) { return 2 * std::asin(1 / (1 + periapsis * v_infinity * v_infinity / mu)); }
inline double periapsis_for_turn(double angle, double v_infinity, double mu) { return mu / (v_infinity * v_infinity) * (1 / std::sin(angle / 2) - 1); }
inline double impact_parameter(double periapsis, double v_infinity, double mu) { return periapsis * std::sqrt(1 + 2 * mu / (periapsis * v_infinity * v_infinity)); }
inline double periapsis_for_impact_parameter(double b, double v_infinity, double mu) {
  const double k = mu / (v_infinity * v_infinity);
  return b * b / (std::hypot(k, b) + k);
}

inline double sphere_of_influence(double a, double mass_ratio) { return a * std::pow(mass_ratio, 0.4); }  // m/M
inline double hill_radius(double a, double mass_ratio) { return a * std::cbrt(mass_ratio / 3); }
inline double tisserand(double a, double e, double i, double a_planet) { return a_planet / a + 2 * std::sqrt(a * (1 - e * e) / a_planet) * std::cos(i); }

struct BPlane {
  Vec3 S{}, T{}, R{};  // the incoming asymptote and the plane's axes
  double BT = 0, BR = 0, B = 0;
  double periapsis = 0, v_infinity = 0;
  double time_to_periapsis = 0;  // s, from the state given (negative after it)
};

inline BPlane b_plane(const Vec3& r, const Vec3& v, double mu, const Vec3& pole = {0, 0, 1}) {
  const double rn = norm(r), v2 = dot(v, v) - 2 * mu / rn;
  if (!(v2 > 0)) throw std::domain_error("physis::mechanics::b_plane: the state is not on a hyperbola");
  BPlane b;
  b.v_infinity = std::sqrt(v2);
  const Vec3 h = cross(r, v), ev = (1 / mu) * ((dot(v, v) - mu / rn) * r - dot(r, v) * v);
  const double e = norm(ev), a = mu / v2;
  const Vec3 P = (1 / e) * ev, W = (1 / norm(h)) * h, Q = cross(W, P);
  // The incoming asymptote: cos β = 1/e before periapsis.
  const double cb = 1 / e, sb = std::sqrt(1 - cb * cb);
  b.S = cb * P + sb * Q;
  b.T = geometry::unit(cross(b.S, pole));
  b.R = cross(b.S, b.T);
  b.B = a * std::sqrt(e * e - 1);
  const Vec3 B = b.B * (sb * P - cb * Q);
  b.BT = dot(B, b.T);
  b.BR = dot(B, b.R);
  b.periapsis = a * (e - 1);
  const double H = std::asinh(dot(r, v) / (e * std::sqrt(mu * a)));
  b.time_to_periapsis = -std::sqrt(a * a * a / mu) * (e * std::sinh(H) - H);
  return b;
}

// The velocity after an unpowered flyby: v∞ turned by the angle the periapsis gives, in the plane set by the angle θ of
// B in the B-plane (from T̂ toward R̂).
inline Vec3 flyby(const Vec3& v_infinity_in, double periapsis, double theta, double mu, const Vec3& pole = {0, 0, 1}) {
  const double v = norm(v_infinity_in), d = turn_angle(periapsis, v, mu);
  const Vec3 S = (1 / v) * v_infinity_in, T = geometry::unit(cross(S, pole)), R = cross(S, T);
  return v * (std::cos(d) * S - std::sin(d) * (std::cos(theta) * T + std::sin(theta) * R));
}

// The least impulse at a common periapsis that joins an arrival v∞⁻ to a departure v∞⁺, the periapsis found from the turn:
// δ = arcsin 1/e⁻ + arcsin 1/e⁺.
struct PoweredFlyby {
  double periapsis = 0, dv = 0, turn = 0;
  bool above_surface = true;  // the periapsis lies above the least allowed
};
inline PoweredFlyby powered_flyby(const Vec3& in, const Vec3& out, double mu, double least_periapsis = 0) {
  const double a = norm(in), b = norm(out);
  PoweredFlyby f;
  f.turn = std::atan2(norm(cross(in, out)), dot(in, out));
  auto bend = [&](double rp) { return std::asin(1 / (1 + rp * a * a / mu)) + std::asin(1 / (1 + rp * b * b / mu)) - f.turn; };
  const double scale = mu / (a * b);
  double lo = 1e-12 * scale, hi = scale;
  if (bend(lo) <= 0) f.periapsis = 0;  // a turn of π: through the centre
  else {
    while (bend(hi) > 0 && hi < 1e15 * scale) hi *= 8;
    f.periapsis = bend(hi) > 0 ? hi : calx::solvers::brent(bend, lo, hi, 1e-13 * hi).x;
  }
  f.above_surface = f.periapsis >= least_periapsis;
  const double rp = std::max(f.periapsis, 1e-12 * scale);
  f.dv = std::fabs(std::sqrt(a * a + 2 * mu / rp) - std::sqrt(b * b + 2 * mu / rp));
  return f;
}

// Arrival: the impulse at periapsis that captures into an ellipse of that periapsis and apoapsis.
inline double capture_dv(double v_infinity, double periapsis, double apoapsis, double mu) {
  return std::sqrt(v_infinity * v_infinity + 2 * mu / periapsis) - std::sqrt(2 * mu * apoapsis / (periapsis * (periapsis + apoapsis)));
}

}  // namespace physis::mechanics
