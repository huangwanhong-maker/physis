// Guidance: what thrust to give now so as to arrive where and as one should (decision 0034).
//
// Zero-effort miss and velocity. In a uniform gravity, with a time-to-go t, the acceleration that reaches r_f, v_f and makes ½∫a²dt least is a = 6 Z/t² − 2 W/t, where Z and W are what would
// be missed, in place and in velocity, if nothing were done (Battin's and D'Souza's law; Guo, Hawkins and Wie 2013, J. Guid. Control Dyn. 36, 810). With a price Γ on time, t is the positive root of
// (Γ + ½g²)t⁴ − 2v²t² − 12 v·r t − 18 r² = 0 for a target at rest at the origin (D'Souza 1997, AIAA 97-3709).
//
// Linear-tangent steering: in a uniform gravity without air, the steering that brings a thrust of any history to a height and a velocity in the least time has tan θ linear in time
// (Lawden 1963; Bryson and Ho 1975, §2.4) when the distance downrange is free.
//
// Powered descent: a landing with the least propellant under a thrust bounded above and below, ρ₁ ≤ T ≤ ρ₂, outside a cone above the ground. The lower bound is not convex; with a slack σ ≥ |T|/m
// that takes |T|/m's place in the flow of mass and the bounds, the problem is a second-order cone program whose optimum has σ = |T|/m, so that nothing is lost (Açıkmeşe and Ploen 2007, J. Guid.
// Control Dyn. 30, 1353). The thrust per mass runs linearly between N nodes; the flight's time is found by a search over it. `slack` reports σ − |T|/m: where it is 0 the relaxation is exact.
//
// Checks: tests/check_guidance.cpp.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <vector>

#include <calx/optimisation/conic.hpp>
#include <calx/optimisation/minimise.hpp>
#include <calx/solvers/roots.hpp>
#include <calx/solvers/systems.hpp>
#include <physis/geometry/rotation.hpp>

namespace physis::control {

using geometry::Vec3;
using namespace geometry::operators;

inline Vec3 zem_zev(const Vec3& r, const Vec3& v, const Vec3& target, const Vec3& target_velocity, const Vec3& gravity, double to_go) {
  const double t = to_go;
  const Vec3 Z = target - (r + t * v + 0.5 * t * t * gravity), W = target_velocity - (v + t * gravity);
  return (6 / (t * t)) * Z - (2 / t) * W;
}
inline double time_to_go(const Vec3& r, const Vec3& v, double gravity, double price) {  // to rest at the origin
  const double A = price + 0.5 * gravity * gravity, vv = geometry::dot(v, v), vr = geometry::dot(v, r), rr = geometry::dot(r, r);
  if (!(A > 0)) throw std::invalid_argument("physis::control::time_to_go: a gravity or a price on time");
  auto f = [&](double t) { return ((A * t * t - 2 * vv) * t - 12 * vr) * t - 18 * rr; };
  double hi = 1;
  while (f(hi) < 0) hi *= 2;
  return calx::solvers::brent(f, 0, hi, 1e-14 * hi).x;
}

// ---- linear-tangent steering -------------------------------------------------------------------------------------------

struct Ascent { double tangent = 0, slope = 0, time = 0; std::array<double, 4> end{}; double residual = 0; bool converged = false; };  // tan θ = tangent − slope·t; end: (x, h, u, w)
// acceleration(t): the thrust's. From rest at the origin to height h with velocity (u, 0). `extra(t)`, added to tan θ, is for what departs from the law.
template <class Acceleration, class Extra>
inline Ascent linear_tangent_ascent(const Acceleration& acceleration, double gravity, double height, double speed, std::array<double, 3> guess, const Extra& extra, int nodes = 400) {
  auto fly = [&](double a, double c, double T) {
    // Gauss's rule of two points on each interval, for velocity and position alike.
    std::array<double, 4> s{};
    const double h = T / nodes, g = std::sqrt(3.0) / 6;
    for (int k = 0; k < nodes; k++) {
      double du = 0, dw = 0, dx = 0, dh = 0;
      for (double q : {0.5 - g, 0.5 + g}) {
        const double t = (k + q) * h, tn = a - c * t + extra(t / T), n = std::sqrt(1 + tn * tn), f = acceleration(t);
        du += 0.5 * h * f / n, dw += 0.5 * h * (f * tn / n - gravity);
        dx += 0.5 * h * h * (1 - q) * f / n, dh += 0.5 * h * h * (1 - q) * (f * tn / n - gravity);
      }
      s[0] += h * s[2] + dx, s[1] += h * s[3] + dh, s[2] += du, s[3] += dw;
    }
    return s;
  };
  const double t0 = guess[2];
  auto F = [&](const std::vector<double>& y) {
    const auto s = fly(y[0], y[1] / t0, y[2] * t0);
    return std::vector<double>{(s[1] - height) / height, (s[2] - speed) / speed, s[3] / speed};
  };
  calx::solvers::SystemOptions o;
  o.residual = 1e-11;
  const auto r = calx::solvers::newton_system(F, {guess[0], guess[1] * t0, 1.0}, o);
  Ascent a{r.x[0], r.x[1] / t0, r.x[2] * t0, {}, r.norm, r.converged};
  a.end = fly(a.tangent, a.slope, a.time);
  return a;
}
template <class Acceleration>
inline Ascent linear_tangent_ascent(const Acceleration& acceleration, double gravity, double height, double speed, std::array<double, 3> guess) {
  return linear_tangent_ascent(acceleration, gravity, height, speed, guess, [](double) { return 0.0; });
}

// ---- powered descent -----------------------------------------------------------------------------------------------------

struct Lander {
  double mass = 0, dry = 0;                 // kg
  double least_thrust = 0, most_thrust = 0; // N
  double exhaust = 0;                       // m/s
  Vec3 gravity{0, 0, -9.80665};             // z up, the landing place at the origin
  double glide_slope = 0;                   // the path stays above this angle over the ground, rad
  double pointing = std::numbers::pi;       // the thrust within this angle of the vertical, rad (below π/2 if bounded)
};
struct Descent {
  bool found = false;
  double time = 0, propellant = 0, slack = 0;  // slack: the greatest σ − |T|/m over the greatest σ
  std::vector<double> t, mass, thrust;
  std::vector<Vec3> r, v, acceleration;        // by the thrust
};

// In a given time.
inline Descent powered_descent(const Lander& L, const Vec3& r0, const Vec3& v0, double time, int nodes = 30) {
  if (nodes < 4 || !(time > 0)) throw std::invalid_argument("physis::control::powered_descent: four nodes and a time");
  const std::size_t N = static_cast<std::size_t>(nodes);
  const double h = time / (nodes - 1), g0 = geometry::norm(L.gravity), big = geometry::norm(r0) + geometry::norm(v0) * time + 1;
  // Unknowns: u_k/g₀ (three each) and σ_k/g₀. The states are linear in them.
  const std::size_t n = 4 * N;
  std::vector<std::vector<double>> R(N, std::vector<double>(N, 0.0)), V = R;  // the weights of u_j in r_k and v_k
  for (std::size_t k = 0; k + 1 < N; k++) {
    for (std::size_t j = 0; j < N; j++) R[k + 1][j] = R[k][j] + h * V[k][j], V[k + 1][j] = V[k][j];
    R[k + 1][k] += h * h / 3, R[k + 1][k + 1] += h * h / 6;
    V[k + 1][k] += h / 2, V[k + 1][k + 1] += h / 2;
  }
  auto drift = [&](std::size_t k) { const double t = h * k; return r0 + t * v0 + 0.5 * t * t * L.gravity; };
  calx::optimisation::ConicProgram P;
  P.c.assign(n, 0.0);
  for (std::size_t j = 0; j < N; j++) P.c[3 * N + j] = (j == 0 || j == N - 1) ? 0.5 : 1;
  P.A = calx::linalg::Rectangular(6, n);
  const Vec3 rf = drift(N - 1), vf = v0 + time * L.gravity;
  for (std::size_t i = 0; i < 3; i++) {
    for (std::size_t j = 0; j < N; j++) P.A(i, 3 * j + i) = g0 * R[N - 1][j] / big, P.A(i + 3, 3 * j + i) = g0 * V[N - 1][j] * time / big;
    P.b.push_back(-rf[i] / big);
  }
  for (std::size_t i = 0; i < 3; i++) P.b.push_back(-vf[i] * time / big);
  std::vector<std::vector<double>> rows;
  auto row = [&]() -> std::vector<double>& { rows.emplace_back(n, 0.0); return rows.back(); };
  // ln m_k = ln m₀ − (1/c) ∫σ, about the path of greatest thrust z⁰_k = ln(m₀ − ρ₂t/c).
  const double c = L.exhaust;
  auto mass_row = [&](std::vector<double>& w, std::size_t k, double s) {  // s · ln(m_k/m₀)
    for (std::size_t j = 0; j < k; j++) w[3 * N + j] -= s * g0 * h / (2 * c), w[3 * N + j + 1] -= s * g0 * h / (2 * c);
  };
  std::vector<double> z0(N);
  for (std::size_t k = 0; k < N; k++) z0[k] = std::log(std::max(L.dry, L.mass - L.most_thrust * h * k / c) / L.mass);
  for (std::size_t k = 0; k < N; k++) {  // σ ≤ (ρ₂/m₀)e^{−z⁰}(1 − (z − z⁰))
    const double m = L.most_thrust / L.mass * std::exp(-z0[k]) / g0;
    auto& w = row();
    w[3 * N + k] = 1;
    mass_row(w, k, m);
    P.h.push_back(m * (1 + z0[k]));
  }
  {  // the propellant there is
    auto& w = row();
    mass_row(w, N - 1, -1);
    P.h.push_back(std::log(L.mass / L.dry));
  }
  if (L.pointing < std::numbers::pi / 2)
    for (std::size_t k = 0; k < N; k++) {
      auto& w = row();
      w[3 * k + 2] = -1, w[3 * N + k] = std::cos(L.pointing);
      P.h.push_back(0);
    }
  P.nonnegative = rows.size();
  for (std::size_t k = 0; k < N; k++) {  // |u| ≤ σ
    row()[3 * N + k] = -1, P.h.push_back(0);
    for (std::size_t i = 0; i < 3; i++) row()[3 * k + i] = -1, P.h.push_back(0);
    P.cones.push_back(4);
  }
  if (L.least_thrust > 0)
    for (std::size_t k = 0; k < N; k++) {  // 1 − y + ½y² ≤ σ/μ₁, y = z − z⁰: 2y² ≤ 4q, q = σ/μ₁ − 1 + y
      const double m = L.least_thrust / L.mass * std::exp(-z0[k]) / g0;
      auto &a = row();
      a[3 * N + k] = -1 / m, mass_row(a, k, -1), P.h.push_back(-z0[k]);              // q + 1
      auto &b = row();
      mass_row(b, k, -std::numbers::sqrt2), P.h.push_back(-std::numbers::sqrt2 * z0[k]);  // √2 y
      auto &d = row();
      d[3 * N + k] = -1 / m, mass_row(d, k, -1), P.h.push_back(-2 - z0[k]);          // q − 1
      P.cones.push_back(3);
    }
  if (L.glide_slope > 0) {
    const double w = 1 / std::tan(L.glide_slope);
    for (std::size_t k = 1; k + 1 < N; k++) {  // |r_xy| ≤ z/tan γ
      const Vec3 d = drift(k);
      const double q[3] = {w, 1, 1};
      for (std::size_t i : {std::size_t{2}, std::size_t{0}, std::size_t{1}}) {
        const double f = (i == 2 ? q[0] : 1) / big;
        auto& a = row();
        for (std::size_t j = 0; j < N; j++) a[3 * j + i] = -f * g0 * R[k][j];
        P.h.push_back(f * d[i]);
      }
      P.cones.push_back(3);
    }
  }
  P.G = calx::linalg::Rectangular::from_rows(rows);
  const auto s = calx::optimisation::solve_conic(P, {1e-8, 100});
  Descent D;
  D.time = time;
  if (!s.converged) return D;
  D.found = true;
  double most = 0;
  for (std::size_t k = 0; k < N; k++) {
    Vec3 r = drift(k), v = v0 + (h * k) * L.gravity;
    double z = 0;
    for (std::size_t j = 0; j < N; j++)
      for (std::size_t i = 0; i < 3; i++) r[i] += g0 * R[k][j] * s.x[3 * j + i], v[i] += g0 * V[k][j] * s.x[3 * j + i];
    for (std::size_t j = 0; j < k; j++) z -= g0 * h / (2 * c) * (s.x[3 * N + j] + s.x[3 * N + j + 1]);
    const Vec3 u{g0 * s.x[3 * k], g0 * s.x[3 * k + 1], g0 * s.x[3 * k + 2]};
    const double m = L.mass * std::exp(z), q = g0 * s.x[3 * N + k];
    D.t.push_back(h * k), D.mass.push_back(m), D.r.push_back(r), D.v.push_back(v), D.acceleration.push_back(u), D.thrust.push_back(m * geometry::norm(u));
    D.slack = std::max(D.slack, q - geometry::norm(u)), most = std::max(most, q);
  }
  D.slack /= most;
  D.propellant = L.mass - D.mass.back();
  return D;
}
// With the time free between two bounds: the propellant is taken to have one least value in it.
inline Descent powered_descent(const Lander& L, const Vec3& r0, const Vec3& v0, double shortest, double longest, int nodes = 30) {
  auto cost = [&](double t) { const auto d = powered_descent(L, r0, v0, t, nodes); return d.found ? d.propellant : INFINITY; };
  // A coarse look first, for the times at which no landing is possible.
  const int looks = 16;
  int best = -1;
  double least = INFINITY;
  auto at = [&](int k) { return shortest + (longest - shortest) * k / (looks - 1); };
  for (int k = 0; k < looks; k++)
    if (const double c = cost(at(k)); c < least) least = c, best = k;
  if (best < 0) return {};
  double a = at(std::max(best - 1, 0)), b = at(std::min(best + 1, looks - 1));
  const double phi = (std::sqrt(5.0) - 1) / 2;
  double x = b - phi * (b - a), y = a + phi * (b - a), fx = cost(x), fy = cost(y);
  while (b - a > 1e-3 * (longest - shortest)) {
    if (fx < fy || (std::isinf(fx) && std::isinf(fy) && best > 0)) b = y, y = x, fy = fx, x = b - phi * (b - a), fx = cost(x);
    else a = x, x = y, fx = fy, y = a + phi * (b - a), fy = cost(y);
  }
  auto d = powered_descent(L, r0, v0, fx < fy ? x : y, nodes);
  return d.found && d.propellant <= least ? d : powered_descent(L, r0, v0, at(best), nodes);
}

}  // namespace physis::control
