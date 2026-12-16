// Motion under continuous thrust (decision 0034).
//
// Modified equinoctial elements (Walker, Ireland and Owens 1985, Celest. Mech. 36, 409): p, f = e cos(ω + Ω),
// g = e sin(ω + Ω), h = tan(i/2) cos Ω, k = tan(i/2) sin Ω, and the true longitude L = Ω + ω + ν, regular for every orbit
// but i = π. equinoctial_rates() are Gauss's equations in them, for an acceleration in the RTN frame.
//
// Edelbaum's transfer (1961, ARS J. 31, 1079; in Kéchichian's form, 1997, J. Guid. Control Dyn. 20, 988) between
// circles of speeds v₀ and v₁ in planes Δi apart, under a constant small acceleration f of one yaw angle β in each
// half-turn: Δv = √(v₀² − 2 v₀ v₁ cos(πΔi/2) + v₁²), time Δv/f.
//
// A flat reflecting sail of lightness number β at distance r from the Sun feels β (μ/r²)(n̂·r̂)² n̂ (McInnes 1999,
// Solar Sailing). Held at a fixed cone angle α it can fly a logarithmic spiral of flight-path angle γ with
// sin γ cos γ/(2 − sin²γ) = β cos²α sin α/(1 − β cos³α); the transverse force is greatest at tan α = 1/√2.
//
// Optimal transfers by Pontryagin's principle. Energy: ½∫|a|²dt least, with the acceleration a = −λ_v, free of any
// bound. Fuel: ∫ (T/c) u dt least for a thrust T, exhaust velocity c and throttle u ∈ [0, 1], the thrust along −λ_v and
// u = 1 or 0 as the switching function S = c|λ_v|/m + λ_m − 1 is positive or negative; the switch is smoothed,
// u = ½(1 + tanh(S/2ρ)), and ρ taken toward 0 by continuation from the energy-optimal adjoints (Bertrand and Epenoy
// 2002, Optim. Control Appl. Meth. 23, 171; Taheri and Junkins 2018, J. Guid. Control Dyn. 41, 2500). Each solution is
// a root of the shooting function, found by Newton's method with the exact transition matrix of state and adjoint: an
// extremal, locally optimal at best; there are others, one for each number of turns.
//
// Checks: tests/check_low_thrust.cpp.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/solvers/systems.hpp>
#include <physis/dynamics/transition.hpp>
#include <physis/mechanics/lambert.hpp>

namespace physis::mechanics {

// ---- modified equinoctial elements --------------------------------------------------------------------------

struct Equinoctial { double p = 0, f = 0, g = 0, h = 0, k = 0, L = 0; };

inline Equinoctial equinoctial(const Vec3& r, const Vec3& v, double mu) {
  const Vec3 H = cross(r, v);
  const double hn = norm(H), rn = norm(r);
  if (!(hn + H[2] > 0)) throw std::domain_error("physis::mechanics::equinoctial: singular at i = π");
  Equinoctial q;
  q.p = hn * hn / mu;
  q.h = -H[1] / (hn + H[2]);
  q.k = H[0] / (hn + H[2]);
  const double s2 = 1 + q.h * q.h + q.k * q.k;
  const Vec3 F{(1 - q.k * q.k + q.h * q.h) / s2, 2 * q.h * q.k / s2, -2 * q.k / s2}, G{2 * q.h * q.k / s2, (1 + q.k * q.k - q.h * q.h) / s2, 2 * q.h / s2};
  const Vec3 e = (1 / mu) * cross(v, H) - (1 / rn) * r;
  q.f = dot(e, F);
  q.g = dot(e, G);
  q.L = std::atan2(dot(r, G), dot(r, F));
  return q;
}
inline std::array<Vec3, 2> state(const Equinoctial& q, double mu) {
  const double s2 = 1 + q.h * q.h + q.k * q.k, c = std::cos(q.L), s = std::sin(q.L), w = 1 + q.f * c + q.g * s, rn = q.p / w, u = std::sqrt(mu / q.p);
  const Vec3 F{(1 - q.k * q.k + q.h * q.h) / s2, 2 * q.h * q.k / s2, -2 * q.k / s2}, G{2 * q.h * q.k / s2, (1 + q.k * q.k - q.h * q.h) / s2, 2 * q.h / s2};
  return {rn * (c * F + s * G), u * (-(s + q.g) * F + (c + q.f) * G)};
}
// The elements' rates under an acceleration (radial, transverse, normal).
inline Equinoctial equinoctial_rates(const Equinoctial& q, const Vec3& a, double mu) {
  const double c = std::cos(q.L), s = std::sin(q.L), w = 1 + q.f * c + q.g * s, s2 = 1 + q.h * q.h + q.k * q.k, u = std::sqrt(q.p / mu);
  const double z = q.h * s - q.k * c;
  Equinoctial d;
  d.p = 2 * q.p / w * u * a[1];
  d.f = u * (a[0] * s + ((w + 1) * c + q.f) * a[1] / w - z * q.g * a[2] / w);
  d.g = u * (-a[0] * c + ((w + 1) * s + q.g) * a[1] / w + z * q.f * a[2] / w);
  d.h = u * s2 * a[2] / (2 * w) * c;
  d.k = u * s2 * a[2] / (2 * w) * s;
  d.L = std::sqrt(mu * q.p) * (w / q.p) * (w / q.p) + u * z * a[2] / w;
  return d;
}

// ---- Edelbaum's transfer ------------------------------------------------------------------------------------------

struct EdelbaumTransfer {
  double v0 = 0, v1 = 0, angle = 0, acceleration = 0;
  double dv = 0, time = 0, beta0 = 0;
  double speed(double t) const { const double w = acceleration * t; return std::sqrt(v0 * v0 - 2 * v0 * w * std::cos(beta0) + w * w); }
  double yaw(double t) const { return std::atan2(v0 * std::sin(beta0), v0 * std::cos(beta0) - acceleration * t); }
  // The angle turned by the plane at t.
  double inclination(double t) const {
    return 2 / std::numbers::pi * (std::atan2(acceleration * t - v0 * std::cos(beta0), v0 * std::sin(beta0)) + std::numbers::pi / 2 - beta0);
  }
};
inline EdelbaumTransfer edelbaum(double r0, double r1, double angle, double acceleration, double mu) {
  if (!(angle >= 0 && angle < 2)) throw std::domain_error("physis::mechanics::edelbaum: a change of plane below 2 rad (114.6°)");
  EdelbaumTransfer e;
  e.v0 = std::sqrt(mu / r0);
  e.v1 = std::sqrt(mu / r1);
  e.angle = angle;
  e.acceleration = acceleration;
  const double q = std::numbers::pi / 2 * angle;
  e.dv = std::sqrt(std::max(0.0, e.v0 * e.v0 - 2 * e.v0 * e.v1 * std::cos(q) + e.v1 * e.v1));
  e.beta0 = std::atan2(std::sin(q), e.v0 / e.v1 - std::cos(q));
  e.time = e.dv / acceleration;
  return e;
}

// ---- solar sails ------------------------------------------------------------------------------------------------------

inline Vec3 sail_acceleration(const Vec3& r, const Vec3& normal, double lightness, double mu) {
  const double rn = norm(r), c = dot(normal, r) / rn;
  return c <= 0 ? Vec3{} : (lightness * mu / (rn * rn) * c * c) * normal;
}
inline double sail_best_cone_angle() { return std::atan(1 / std::numbers::sqrt2); }
// The flight-path angle γ of the logarithmic spiral a sail flies at cone angle α.
inline double sail_spiral_angle(double lightness, double alpha) {
  const double c = std::cos(alpha), k = lightness * c * c * std::sin(alpha) / (1 - lightness * c * c * c);
  // k (2 − s²) = s √(1 − s²), s = sin γ: a quadratic in tan γ: 2k + k tan²γ = tan γ.
  const double d = 1 - 8 * k * k;
  if (!(d >= 0)) throw std::domain_error("physis::mechanics::sail_spiral_angle: too light for a spiral at this angle");
  return std::atan(4 * k / (1 + std::sqrt(d)));
}

// ---- optimal transfers ------------------------------------------------------------------------------------------------

using State6 = std::array<double, 6>;
inline State6 join(const Vec3& r, const Vec3& v) { return {r[0], r[1], r[2], v[0], v[1], v[2]}; }
inline Vec3 position(const State6& s) { return {s[0], s[1], s[2]}; }
inline Vec3 velocity(const State6& s) { return {s[3], s[4], s[5]}; }

struct EnergyOptimal {
  std::array<double, 6> adjoint{};  // λ(t₀), (r, v) parts
  double cost = 0;                  // ½∫|a|²dt
  double dv = 0;                    // ∫|a|dt
  double largest = 0;               // the greatest |a|
  double miss = 0;                  // the shooting residual
  bool converged = false;
};

namespace detail {
template <class T>
std::array<T, 3> gravity_adjoint(const T* r, const T* lv, double mu) {  // λ_r' = −Gᵀλ_v = μ λ_v/r³ − 3μ (r·λ_v) r/r⁵
  using std::sqrt;
  const T r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2], i3 = mu / (r2 * sqrt(r2)), q = 3.0 * (r[0] * lv[0] + r[1] * lv[1] + r[2] * lv[2]) / r2;
  return {i3 * (lv[0] - q * r[0]), i3 * (lv[1] - q * r[1]), i3 * (lv[2] - q * r[2])};
}
// (r, v, λ_r, λ_v) with a = −λ_v.
struct EnergyField {
  double mu;
  template <class T>
  std::array<T, 12> operator()(double, const std::array<T, 12>& x) const {
    using std::sqrt;
    const T r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2], k = -mu / (r2 * sqrt(r2));
    const auto l = gravity_adjoint(&x[0], &x[9], mu);
    return {x[3], x[4], x[5], k * x[0] - x[9], k * x[1] - x[10], k * x[2] - x[11], l[0], l[1], l[2], -x[6], -x[7], -x[8]};
  }
};
// (r, v, m, λ_r, λ_v, λ_m) with the smoothed throttle.
struct FuelField {
  double mu, thrust, exhaust, rho;
  template <class T>
  T throttle(const std::array<T, 14>& x) const {
    using std::sqrt;
    using std::tanh;
    const T l = sqrt(x[10] * x[10] + x[11] * x[11] + x[12] * x[12]);
    return 0.5 * (1.0 + tanh((exhaust * l / x[6] + x[13] - 1.0) / (2 * rho)));
  }
  template <class T>
  std::array<T, 14> operator()(double, const std::array<T, 14>& x) const {
    using std::sqrt;
    const T r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2], k = -mu / (r2 * sqrt(r2));
    const T l = sqrt(x[10] * x[10] + x[11] * x[11] + x[12] * x[12]), u = throttle(x), a = -thrust * u / (x[6] * l);
    const auto g = gravity_adjoint(&x[0], &x[10], mu);
    return {x[3], x[4], x[5], k * x[0] + a * x[10], k * x[1] + a * x[11], k * x[2] + a * x[12], -thrust / exhaust * u,
            g[0], g[1], g[2], -x[7], -x[8], -x[9], -thrust * u * l / (x[6] * x[6])};
  }
};
}  // namespace detail

// The transfer from s₀ to s₁ in dt whose thrust acceleration has the least ∫a². The conic that joins the two positions in
// dt (Lambert's, with `revolutions` whole turns) needs no thrust, so its adjoints are zero: the search starts there and
// moves the velocities at both ends to those asked in `continuation` steps. Where positions on one line leave that conic
// undefined it starts from where s₀ coasts to, and moves the target.
inline EnergyOptimal energy_optimal(const State6& s0, const State6& s1, double dt, double mu, int revolutions = 0, int continuation = 8) {
  // Units of |r₀| and of the shorter of the orbit's time √(r₀³/μ) and the transfer's.
  const double L = norm(position(s0)), U = std::min(std::sqrt(L * L * L / mu), dt), V = L / U, m = mu * U * U / (L * L * L);
  auto scaled = [&](const State6& s) { State6 q; for (std::size_t i = 0; i < 6; i++) q[i] = s[i] / (i < 3 ? L : V); return q; };
  const State6 a = scaled(s0), b = scaled(s1);
  State6 a0 = a, b0{}, from = a;
  const double T = dt / U;
  const detail::EnergyField field{m};
  dynamics::FlowOptions fo;
  fo.absolute = fo.relative = 1e-13;
  auto start = [&](const std::vector<double>& l) {
    std::array<double, 12> x{};
    for (std::size_t i = 0; i < 6; i++) { x[i] = from[i]; x[6 + i] = l[i]; }
    return x;
  };
  EnergyOptimal out;
  try {
    const Vec3 h = cross(position(a), velocity(a));
    const auto all = lambert_all(position(a), position(b), T, m, revolutions, Sense::prograde, h);
    const LambertSolution* best = nullptr;
    for (const auto& q : all) {
      if (q.revolutions != revolutions) continue;
      auto cost = [&](const LambertSolution& w) { return norm(w.v1 - velocity(a)) + norm(w.v2 - velocity(b)); };
      if (!best || cost(q) < cost(*best)) best = &q;
    }
    if (!best) return out;  // the time does not allow that many turns
    a0 = join(position(a), best->v1);
    b0 = join(position(b), best->v2);
  } catch (const std::invalid_argument&) {
    const auto coast = propagate(position(a), velocity(a), T, m);
    b0 = join(coast[0], coast[1]);
  }
  std::vector<double> l(6, 0.0);
  const int steps = continuation;
  for (int k = 1; k <= steps; k++) {
    State6 target;
    const double w = static_cast<double>(k) / steps;
    for (std::size_t i = 0; i < 6; i++) { target[i] = b0[i] + w * (b[i] - b0[i]); from[i] = k == steps ? a[i] : a0[i] + w * (a[i] - a0[i]); }
    auto F = [&](const std::vector<double>& y) {
      std::vector<double> r(6, INFINITY);
      try {
        const auto e = dynamics::flow<12>(field, 0, start(y), T, fo);
        for (std::size_t i = 0; i < 6; i++) r[i] = e.x[i] - target[i];
      } catch (const std::exception&) {}
      return r;
    };
    auto J = [&](const std::vector<double>& y) {
      const auto e = dynamics::transition<12>(field, 0, start(y), T, fo);
      calx::linalg::Rectangular D(6, 6);
      for (std::size_t i = 0; i < 6; i++)
        for (std::size_t j = 0; j < 6; j++) D(i, j) = e.phi[i][6 + j];
      return D;
    };
    calx::solvers::SystemOptions o;
    o.residual = k == steps ? 1e-10 : 1e-6;
    o.maximum_iterations = 60;
    const auto s = calx::solvers::newton_system(F, J, l, o);
    l = s.x;
    out.miss = s.norm;
    out.converged = s.converged;
    if (!s.converged) break;
  }
  for (std::size_t i = 0; i < 6; i++) out.adjoint[i] = l[i] * (i < 3 ? L / (U * U * U) : L / (U * U));
  std::vector<double> t;
  for (int k = 0; k <= 2000; k++) t.push_back(T * k / 2000);
  double previous = 0;
  dynamics::flow_through<12>(field, 0, start(l), t, [&](std::size_t k, double, const std::array<double, 12>& x) {
    const double u = std::sqrt(x[9] * x[9] + x[10] * x[10] + x[11] * x[11]);
    out.largest = std::max(out.largest, u);
    if (k) { out.dv += 0.5 * (u + previous) * T / 2000; out.cost += 0.25 * (u * u + previous * previous) * T / 2000; }
    previous = u;
  }, fo);
  out.largest *= L / (U * U);
  out.dv *= V;
  out.cost *= L * L / (U * U * U);
  return out;
}

struct FuelOptimal {
  std::array<double, 7> adjoint{};  // at the start, in the scaled units of the search (μ = |r₀| = m₀ = 1)
  double final_mass = 0, dv = 0;
  double smoothing = 0;             // the ρ reached
  double miss = 0;
  int switches = 0;                 // crossings of u = ½
  bool converged = false;
  std::vector<std::array<double, 2>> throttle;  // (time, u)
};

// The transfer from s₀ to s₁ in dt for a craft of mass m₀ (kg), thrust (N) and exhaust velocity (m/s) that spends the least
// propellant. Fails (converged = false) where the thrust cannot make the transfer in the time.
inline FuelOptimal fuel_optimal(const State6& s0, const State6& s1, double dt, double mu, double m0, double thrust, double exhaust, int revolutions = 0, double smallest = 1e-3) {
  const double L = norm(position(s0)), U = std::sqrt(L * L * L / mu), V = L / U, T = dt / U;
  std::array<double, 14> x0{};
  State6 b;
  for (std::size_t i = 0; i < 6; i++) { x0[i] = s0[i] / (i < 3 ? L : V); b[i] = s1[i] / (i < 3 ? L : V); }
  x0[6] = 1;
  detail::FuelField f{1, thrust / m0 * U * U / L, exhaust / V, 1};
  FuelOptimal out;
  const auto e = energy_optimal(s0, s1, dt, mu, revolutions);
  if (!e.converged) return out;
  // Adjoints of the energy problem scaled so that S = c|λ_v| − 1 changes sign at the mean acceleration.
  std::vector<double> l(7, 0.0);
  const double mean = e.dv / dt;
  for (std::size_t i = 0; i < 6; i++) l[i] = e.adjoint[i] / (i < 3 ? mean / U : mean) / f.exhaust;
  dynamics::FlowOptions fo;
  fo.absolute = fo.relative = 1e-11;
  auto start = [&](const std::vector<double>& y) { auto x = x0; for (std::size_t i = 0; i < 7; i++) x[7 + i] = y[i]; return x; };
  auto F = [&](const std::vector<double>& y) {
    std::vector<double> r(7, INFINITY);
    try {
      const auto q = dynamics::flow<14>(f, 0, start(y), T, fo);
      for (std::size_t i = 0; i < 6; i++) r[i] = q.x[i] - b[i];
      r[6] = q.x[13];
    } catch (const std::exception&) {}
    return r;
  };
  auto J = [&](const std::vector<double>& y) {
    const auto q = dynamics::transition<14>(f, 0, start(y), T, fo);
    calx::linalg::Rectangular m(7, 7);
    for (std::size_t i = 0; i < 7; i++)
      for (std::size_t j = 0; j < 7; j++) m(i, j) = q.phi[i < 6 ? i : 13][7 + j];
    return m;
  };
  double good = 0, rho = 1, ratio = 0.5, mass = 0;
  auto kept = l;
  for (int guard = 0; guard < 80; guard++) {
    f.rho = rho;
    calx::solvers::SystemOptions o;
    o.residual = 1e-9;
    o.maximum_iterations = 80;
    const auto s = calx::solvers::newton_system(F, J, kept, o);
    // Newton's method may leap to another extremal; one that spends more than the last is refused as a step too long.
    double left = 0;
    if (s.converged) left = dynamics::flow<14>(f, 0, start(s.x), T, fo).x[6];
    if (s.converged && left > 0.99 * mass) {
      mass = left;
      kept = s.x;
      good = rho;
      out.miss = s.norm;
      if (rho <= smallest * (1 + 1e-12)) break;
      rho = std::max(smallest, rho * ratio);
    } else {
      if (good == 0) return out;
      ratio = std::sqrt(ratio);
      if (ratio > 0.98) break;
      rho = std::max(smallest, good * ratio);
    }
  }
  f.rho = good;
  out.smoothing = good;
  out.converged = good <= smallest * (1 + 1e-12);
  for (std::size_t i = 0; i < 7; i++) out.adjoint[i] = kept[i];
  std::vector<double> t;
  for (int k = 0; k <= 1000; k++) t.push_back(T * k / 1000);
  dynamics::flow_through<14>(f, 0, start(kept), t, [&](std::size_t, double q, const std::array<double, 14>& x) {
    const double u = f.throttle(x);
    if (!out.throttle.empty() && (out.throttle.back()[1] - 0.5) * (u - 0.5) < 0) out.switches++;
    out.throttle.push_back({q * U, u});
    out.final_mass = x[6] * m0;
  }, fo);
  out.dv = exhaust * std::log(m0 / out.final_mass);
  return out;
}

}  // namespace physis::mechanics
