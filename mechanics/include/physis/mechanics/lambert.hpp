// Lambert's problem: the conic about μ that joins two positions in a given time (decision 0034).
//
// Izzo's method (2015, Celest. Mech. Dyn. Astron. 121, 1–15). With the chord c = |r₂ − r₁|, the semi-perimeter
// s = (r₁ + r₂ + c)/2 and λ = ±√(1 − c/s) (negative for a transfer angle above π), the time of flight
// T = √(2μ/s³) Δt is a function of one variable x ∈ (−1, ∞) and of λ alone (Lancaster and Blanchard 1969): x < 1
// an ellipse, x = 1 the parabola, x > 1 a hyperbola. It is inverted by Householder's third-order iteration from a
// closed-form start. With N whole revolutions there are two solutions for every time above a least one, which
// Halley's iteration finds, and none below it.
//
// The plane is that of r₁ and r₂; the sense in it is prograde when the motion turns positively about the reference
// normal (ẑ by default). Positions on one line leave the plane undefined, and are refused.
//
// Checks: tests/check_transfers.cpp.

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <physis/mechanics/two_body.hpp>

namespace physis::mechanics {

enum class Sense { prograde, retrograde };

struct LambertSolution {
  Vec3 v1{}, v2{};     // the velocities at departure and arrival
  int revolutions = 0;
  bool short_period = true;  // of the two with N ≥ 1 revolutions, the one of the smaller semi-major axis
  double x = 0;        // Izzo's variable: a = s/(2(1 − x²))
  int iterations = 0;
};

namespace detail {
// The series of F(3, 1; 5/2; z).
inline double lambert_hypergeometric(double z) {
  double s = 1, c = 1;
  for (int j = 0; j < 200; j++) {
    c *= (3.0 + j) * (1.0 + j) / (2.5 + j) * z / (j + 1.0);
    s += c;
    if (std::fabs(c) < 1e-17 * std::fabs(s)) break;
  }
  return s;
}

// T(x) with N revolutions.
inline double lambert_time(double x, int N, double lambda) {
  const double l2 = lambda * lambda, E = x * x - 1, rho = std::fabs(E), z = std::sqrt(1 + l2 * E);
  const double turns = N * std::numbers::pi;
  if (std::fabs(x - 1) < 0.01) {  // Battin's series about the parabola
    const double eta = z - lambda * x, S1 = 0.5 * (1 - lambda - x * eta), Q = 4.0 / 3 * lambert_hypergeometric(S1);
    return 0.5 * (eta * eta * eta * Q + 4 * lambda * eta) + (N ? turns / std::pow(rho, 1.5) : 0);
  }
  const double y = std::sqrt(rho), g = x * z - lambda * E;
  // Lancaster and Blanchard's form, its angle by atan2 so that it keeps its digits near 0 and π.
  const double f = y * (z - lambda * x);
  const double d = E < 0 ? turns + std::atan2(f, g) : std::log(f + g);
  return (x - lambda * z - d / y) / E;
}

// T', T'' and T''' at x, T known.
inline void lambert_derivatives(double x, double T, double lambda, double& d1, double& d2, double& d3) {
  const double l2 = lambda * lambda, l3 = l2 * lambda, u = 1 - x * x, y = std::sqrt(1 - l2 * u), y2 = y * y, y3 = y2 * y;
  d1 = (3 * T * x - 2 + 2 * l3 * x / y) / u;
  d2 = (3 * T + 5 * x * d1 + 2 * (1 - l2) * l3 / y3) / u;
  d3 = (7 * x * d2 + 8 * d1 - 6 * (1 - l2) * l2 * l3 * x / (y3 * y2)) / u;
}

inline double lambert_root(double T, double x, int N, double lambda, double tolerance, int& iterations) {
  for (iterations = 0; iterations < 25;) {
    const double t = lambert_time(x, N, lambda);
    double d1, d2, d3;
    lambert_derivatives(x, t, lambda, d1, d2, d3);
    const double d = t - T, q = d1 * d1;
    const double step = d * (q - d * d2 / 2) / (d1 * (q - d * d2) + d3 * d * d / 6);
    iterations++;
    if (!std::isfinite(step)) break;  // x = 1 exactly: the derivatives' form is 0/0 there
    x -= step;
    if (std::fabs(step) < tolerance) break;
  }
  return x;
}
}  // namespace detail

// Every transfer from r₁ to r₂ in dt seconds with up to `revolutions` whole turns: the one with none first, then the
// pairs with N = 1, 2, … that the time admits.
inline std::vector<LambertSolution> lambert_all(const Vec3& r1, const Vec3& r2, double dt, double mu, int revolutions = 0, Sense sense = Sense::prograde,
                                                const Vec3& normal = {0, 0, 1}) {
  if (!(dt > 0) || !(mu > 0)) throw std::invalid_argument("physis::mechanics::lambert: a positive time and a positive μ");
  const double R1 = norm(r1), R2 = norm(r2), c = norm(r2 - r1), s = 0.5 * (R1 + R2 + c);
  const Vec3 ir1 = (1 / R1) * r1, ir2 = (1 / R2) * r2, h = cross(ir1, ir2);
  const double hn = norm(h);
  if (hn < 1e-12) throw std::invalid_argument("physis::mechanics::lambert: positions on one line leave the plane of the transfer undefined");
  Vec3 ih = (1 / hn) * h;
  double lambda = std::sqrt(std::max(0.0, 1 - c / s));
  if ((dot(ih, normal) < 0) != (sense == Sense::retrograde)) { lambda = -lambda; ih = -ih; }
  const Vec3 it1 = cross(ih, ir1), it2 = cross(ih, ir2);
  const double T = std::sqrt(2 * mu / (s * s * s)) * dt, l3 = lambda * lambda * lambda;

  const double pi = std::numbers::pi, T00 = std::acos(lambda) + lambda * std::sqrt(1 - lambda * lambda), T1 = 2.0 / 3 * (1 - l3);
  int most = std::min(revolutions, static_cast<int>(T / pi));
  if (most > 0 && T < T00 + most * pi) {  // is the least time with `most` turns below T?
    double x = 0, t = T00 + most * pi;
    for (int k = 0; k < 20; k++) {
      double d1, d2, d3;
      detail::lambert_derivatives(x, t, lambda, d1, d2, d3);
      const double next = x - d1 * d2 / (d2 * d2 - d1 * d3 / 2);
      const bool done = std::fabs(next - x) < 1e-13;
      x = next;
      t = detail::lambert_time(x, most, lambda);
      if (done) break;
    }
    if (t > T) most--;
  }

  std::vector<LambertSolution> out;
  const double gamma = std::sqrt(mu * s / 2), rho = (R1 - R2) / c, sigma = std::sqrt(std::max(0.0, 1 - rho * rho));
  auto finish = [&](double x0, int N, bool small) {
    LambertSolution q;
    q.revolutions = N;
    q.x = detail::lambert_root(T, x0, N, lambda, N ? 1e-13 : 1e-14, q.iterations);
    const double y = std::sqrt(1 - lambda * lambda * (1 - q.x * q.x));
    const double vr1 = gamma * ((lambda * y - q.x) - rho * (lambda * y + q.x)) / R1, vr2 = -gamma * ((lambda * y - q.x) + rho * (lambda * y + q.x)) / R2;
    const double vt = gamma * sigma * (y + lambda * q.x);
    q.v1 = vr1 * ir1 + (vt / R1) * it1;
    q.v2 = vr2 * ir2 + (vt / R2) * it2;
    q.short_period = small;
    out.push_back(q);
  };
  double x0;
  if (T >= T00) x0 = -(T - T00) / (T - T00 + 4);
  else if (T <= T1) x0 = 1 + 2.5 * T1 * (T1 - T) / (T * (1 - l3 * lambda * lambda));
  else x0 = std::pow(T / T00, std::numbers::ln2 / std::log(T1 / T00)) - 1;
  finish(x0, 0, true);
  for (int N = 1; N <= most; N++) {
    const double a = std::pow((N + 1) * pi / (8 * T), 2.0 / 3), b = std::pow(8 * T / (N * pi), 2.0 / 3);
    finish((a - 1) / (a + 1), N, false);
    finish((b - 1) / (b + 1), N, false);
    auto& p = out[out.size() - 2];
    auto& q = out.back();
    (std::fabs(p.x) < std::fabs(q.x) ? p : q).short_period = true;
  }
  return out;
}

// The transfer with no whole turn.
inline LambertSolution lambert(const Vec3& r1, const Vec3& r2, double dt, double mu, Sense sense = Sense::prograde, const Vec3& normal = {0, 0, 1}) {
  return lambert_all(r1, r2, dt, mu, 0, sense, normal).front();
}

}  // namespace physis::mechanics
