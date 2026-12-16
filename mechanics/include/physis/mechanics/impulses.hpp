// Manoeuvres by impulses, and the propellant they cost (decision 0034).
//
// The rocket equation (Tsiolkovsky 1903): Δv = u ln(m₀/m₁), u the effective exhaust velocity. Stages of exhaust
// velocities u_k and structural ratios ε_k = m_structure/(m_structure + m_propellant) share a Δv with the least
// initial mass when stage k's mass ratio is n_k = (λ u_k − 1)/(λ u_k ε_k), with one multiplier λ fixed by
// Σ u_k ln n_k = Δv (Curtis 2014, Orbital Mechanics for Engineering Students, 3rd ed., §11.6).
//
// Transfers between circles. Hohmann's (1925) two tangential impulses; the bi-elliptic transfer's three through a
// far apoapsis r_b, cheaper than Hohmann's for every r_b > r₂ when r₂/r₁ > 15.58 and for none when r₂/r₁ < 11.94
// (Vallado 2013, §6.3); a change of plane, alone or divided between the two impulses of a Hohmann transfer where the
// total is least.
//
// The primer vector (Lawden 1963, Optimal Trajectories for Space Navigation): along a coast, the adjoint of the
// velocity p solves the linearised motion p'' = G(r) p, with p = Δv/|Δv| at each impulse. A transfer with
// impulses is locally optimal only if |p| ≤ 1 everywhere between them; where |p| > 1 an impulse added there lowers
// the cost to first order. primer() solves it by the Kepler transition matrix.
//
// Checks: tests/check_transfers.cpp.

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/linalg/qr.hpp>
#include <calx/optimisation/minimise.hpp>
#include <calx/solvers/roots.hpp>
#include <physis/mechanics/kepler_transition.hpp>

namespace physis::mechanics {

// ---- the rocket equation ----------------------------------------------------------------------------

inline double rocket_dv(double exhaust_velocity, double initial_mass, double final_mass) { return exhaust_velocity * std::log(initial_mass / final_mass); }
// The propellant as a share of the initial mass.
inline double propellant_fraction(double dv, double exhaust_velocity) { return -std::expm1(-dv / exhaust_velocity); }

struct Stage {
  double exhaust_velocity = 0;  // m/s
  double structure = 0;         // ε: structural mass / (structural + propellant mass)
};
struct Staging {
  std::vector<double> mass_ratio;   // n_k: the mass before a stage's burn over that after it
  std::vector<double> step_mass;    // structure and propellant of each stage (kg)
  double initial_mass = 0;          // at lift-off (kg)
};

// The division of dv among stages (the first burnt first) carrying `payload` kg that least weighs at lift-off.
inline Staging optimal_staging(const std::vector<Stage>& stages, double dv, double payload) {
  if (stages.empty() || !(payload > 0)) throw std::invalid_argument("physis::mechanics::optimal_staging: stages and a payload");
  double lo = 0, limit = 0;
  for (const auto& s : stages) {
    lo = std::max(lo, 1 / (s.exhaust_velocity * (1 - s.structure)));  // n_k ≥ 1
    limit -= s.exhaust_velocity * std::log(s.structure);              // λ → ∞: n_k → 1/ε_k
  }
  if (!(dv < limit)) throw std::domain_error("physis::mechanics::optimal_staging: beyond what these stages reach with any mass");
  auto total = [&](double lambda) {
    double v = 0;
    for (const auto& s : stages) v += s.exhaust_velocity * std::log(std::max(1.0, (lambda * s.exhaust_velocity - 1) / (lambda * s.exhaust_velocity * s.structure)));
    return v - dv;
  };
  double least = 1e300;
  for (const auto& s : stages) least = std::min(least, 1 / (s.exhaust_velocity * (1 - s.structure)));
  double hi = 2 * lo;
  while (total(hi) < 0) hi *= 2;
  const double lambda = calx::solvers::brent([&](double q) { return total(q); }, least, hi, 1e-18).x;
  Staging out;
  double above = payload;
  out.mass_ratio.resize(stages.size());
  out.step_mass.resize(stages.size());
  for (std::size_t k = stages.size(); k-- > 0;) {
    const auto& s = stages[k];
    const double n = std::max(1.0, (lambda * s.exhaust_velocity - 1) / (lambda * s.exhaust_velocity * s.structure));
    out.mass_ratio[k] = n;
    out.step_mass[k] = above * (n - 1) / (1 - n * s.structure);
    above += out.step_mass[k];
  }
  out.initial_mass = above;
  return out;
}

// ---- transfers between circular orbits -------------------------------------------------------------------

inline double circular_speed(double r, double mu) { return std::sqrt(mu / r); }
// The speed at distance r on an orbit of semi-major axis a (the vis-viva equation).
inline double vis_viva(double r, double a, double mu) { return std::sqrt(std::max(0.0, mu * (2 / r - 1 / a))); }
inline double orbital_period(double a, double mu) { return 2 * std::numbers::pi * std::sqrt(a * a * a / mu); }

struct CoplanarTransfer {
  std::vector<double> impulses;  // signed, along the motion (m/s)
  double dv = 0;                 // Σ|Δv|
  double time = 0;               // s
};

inline CoplanarTransfer hohmann(double r1, double r2, double mu) {
  const double a = 0.5 * (r1 + r2);
  CoplanarTransfer t;
  t.impulses = {vis_viva(r1, a, mu) - circular_speed(r1, mu), circular_speed(r2, mu) - vis_viva(r2, a, mu)};
  t.dv = std::fabs(t.impulses[0]) + std::fabs(t.impulses[1]);
  t.time = 0.5 * orbital_period(a, mu);
  return t;
}

inline CoplanarTransfer bielliptic(double r1, double r2, double rb, double mu) {
  const double a = 0.5 * (r1 + rb), b = 0.5 * (r2 + rb);
  CoplanarTransfer t;
  t.impulses = {vis_viva(r1, a, mu) - circular_speed(r1, mu), vis_viva(rb, b, mu) - vis_viva(rb, a, mu), circular_speed(r2, mu) - vis_viva(r2, b, mu)};
  for (double i : t.impulses) t.dv += std::fabs(i);
  t.time = 0.5 * (orbital_period(a, mu) + orbital_period(b, mu));
  return t;
}

// The impulse that turns a velocity of size v₁ into one of size v₂ at an angle to it.
inline double turn_dv(double v1, double v2, double angle) { return std::hypot(v2 - v1, 2 * std::sqrt(v1 * v2) * std::sin(angle / 2)); }

// Hohmann's transfer with a change of plane, divided between the two impulses where the total is least.
struct InclinedTransfer { double first_turn = 0, dv1 = 0, dv2 = 0, dv = 0, time = 0; };
inline InclinedTransfer hohmann_with_plane_change(double r1, double r2, double angle, double mu) {
  const double a = 0.5 * (r1 + r2), v1 = circular_speed(r1, mu), v2 = circular_speed(r2, mu), t1 = vis_viva(r1, a, mu), t2 = vis_viva(r2, a, mu);
  auto cost = [&](double s) { return turn_dv(v1, t1, s) + turn_dv(t2, v2, angle - s); };
  const auto m = calx::optimisation::brent_minimise(cost, 0, angle, 1e-12);
  InclinedTransfer t;
  t.first_turn = m.x;
  t.dv1 = turn_dv(v1, t1, m.x);
  t.dv2 = turn_dv(t2, v2, angle - m.x);
  t.dv = t.dv1 + t.dv2;
  t.time = 0.5 * orbital_period(a, mu);
  return t;
}

// Phasing on a circle of radius r: the body is to meet a point `lead` radians ahead of it (negative: behind) after
// `turns` revolutions of the phasing orbit. Two equal and opposite impulses.
struct Phasing { double a = 0, dv = 0, time = 0, other_apsis = 0; };
inline Phasing phasing(double r, double lead, int turns, double mu) {
  if (turns < 1) throw std::invalid_argument("physis::mechanics::phasing: at least one turn");
  const double T = orbital_period(r, mu);
  Phasing p;
  p.time = turns * T - lead / (2 * std::numbers::pi) * T;
  if (!(p.time > 0)) throw std::domain_error("physis::mechanics::phasing: more turns are needed");
  p.a = std::cbrt(mu * std::pow(p.time / turns / (2 * std::numbers::pi), 2));
  p.other_apsis = 2 * p.a - r;
  if (!(p.other_apsis > 0)) throw std::domain_error("physis::mechanics::phasing: no ellipse of that period passes here");
  p.dv = 2 * std::fabs(vis_viva(r, p.a, mu) - circular_speed(r, mu));
  return p;
}

// The speed to give a body on a circle of radius r so that it leaves with hyperbolic excess speed v∞ (Oberth's effect).
inline double escape_dv(double r, double v_infinity, double mu) { return std::sqrt(v_infinity * v_infinity + 2 * mu / r) - circular_speed(r, mu); }

// ---- the primer vector ---------------------------------------------------------------------------------------

struct PrimerSample { double t = 0; Vec3 p{}; double size = 0; };
struct Primer {
  std::vector<PrimerSample> history;
  double largest = 0, at = 0;  // the greatest |p| between the impulses, and when
  bool optimal() const { return largest <= 1 + 1e-9; }  // Lawden's necessary condition between the impulses
};

// Along the coast from (r₀, v₀) (after the first impulse dv0) of dt seconds to the second impulse dv1.
inline Primer primer(const Vec3& r0, const Vec3& v0, double dt, const Vec3& dv0, const Vec3& dv1, double mu, int samples = 200) {
  const Vec3 p0 = (1 / norm(dv0)) * dv0, p1 = (1 / norm(dv1)) * dv1;
  const auto end = propagate_with_transition(r0, v0, dt, mu);
  // After half a turn the block is singular along the normal, where nothing is asked: the basic least-squares solution.
  calx::linalg::Rectangular B(3, 3);
  std::vector<double> b(3);
  for (std::size_t i = 0; i < 3; i++) {
    b[i] = p1[i];
    for (std::size_t j = 0; j < 3; j++) { B(i, j) = end.phi[i][3 + j]; b[i] -= end.phi[i][j] * p0[j]; }
  }
  const auto q0 = calx::linalg::least_squares(calx::linalg::qr(B, true, 1e-9), b);
  Primer out;
  for (int k = 0; k <= samples; k++) {
    const double t = dt * k / samples;
    const auto s = propagate_with_transition(r0, v0, t, mu);
    PrimerSample u;
    u.t = t;
    for (std::size_t i = 0; i < 3; i++)
      for (std::size_t j = 0; j < 3; j++) u.p[i] += s.phi[i][j] * p0[j] + s.phi[i][3 + j] * q0[j];
    u.size = norm(u.p);
    if (u.size > out.largest) { out.largest = u.size; out.at = t; }
    out.history.push_back(u);
  }
  return out;
}

}  // namespace physis::mechanics
