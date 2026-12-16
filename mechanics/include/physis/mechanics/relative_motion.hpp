// Motion near an orbiting body: rendezvous and formation flight (decision 0034).
//
// A deputy is described in the chief's RTN frame (x radial outward, y along the motion, z along the orbit normal).
//
// About a circular chief of mean motion n, the linearised motion is x'' = 3n²x + 2ny', y'' = −2nx', z'' = −n²z (Hill
// 1878; Clohessy and Wiltshire 1960, J. Aerospace Sci. 27, 653), solved in closed form. It is unbounded unless
// y'₀ = −2n x₀, when the deputy moves on an ellipse of axes 1 : 2 in the plane.
//
// About any chief, the linearisation is exact with Kepler's own transition matrix: Φ_rel(t) = S(t)⁻¹ Φ(t) S(t₀), S the
// map from relative position and velocity in the turning frame to inertial ones, δv = R(ρ' + ω × ρ). This is what
// Tschauner and Hempel's equations (1965) and Yamanaka and Ankersen's solution (2002, J. Guid. Control Dyn. 25, 60)
// state in the true anomaly, obtained here from one formula for every conic.
//
// The error of either is of second order in separation/radius.
//
// Checks: tests/check_transfers.cpp.

#pragma once

#include <array>
#include <cmath>
#include <stdexcept>

#include <calx/linalg/small.hpp>
#include <physis/mechanics/kepler_transition.hpp>

namespace physis::mechanics {

struct RelativeState { Vec3 rho{}, rho_dot{}; };  // in the chief's RTN frame, as seen in it

inline RelativeState relative_state(const Vec3& r_chief, const Vec3& v_chief, const Vec3& r, const Vec3& v, double mu) {
  const auto f = orbit_frame(OrbitFrame::rtn, r_chief, v_chief, mu);
  const Mat3 Rt = geometry::transpose(f.r), Rdt = geometry::transpose(f.r_dot);
  return {Rt * (r - r_chief), Rt * (v - v_chief) + Rdt * (r - r_chief)};
}
inline std::array<Vec3, 2> inertial_state(const Vec3& r_chief, const Vec3& v_chief, const RelativeState& s, double mu) {
  const auto f = orbit_frame(OrbitFrame::rtn, r_chief, v_chief, mu);
  return {r_chief + f.r * s.rho, v_chief + f.r * s.rho_dot + f.r_dot * s.rho};
}

// Clohessy and Wiltshire's transition matrix over t, for a circular chief of mean motion n.
inline Mat6 clohessy_wiltshire(double n, double t) {
  const double c = std::cos(n * t), s = std::sin(n * t), nt = n * t;
  return {{{4 - 3 * c, 0, 0, s / n, 2 * (1 - c) / n, 0},
           {6 * (s - nt), 1, 0, 2 * (c - 1) / n, (4 * s - 3 * nt) / n, 0},
           {0, 0, c, 0, 0, s / n},
           {3 * n * s, 0, 0, c, 2 * s, 0},
           {6 * n * (c - 1), 0, 0, -2 * s, 4 * c - 3, 0},
           {0, 0, -n * s, 0, 0, c}}};
}

// The relative transition matrix over dt about a chief on any conic.
inline Mat6 relative_transition(const Vec3& r0, const Vec3& v0, double dt, double mu) {
  const auto k = propagate_with_transition(r0, v0, dt, mu);
  const auto f0 = orbit_frame(OrbitFrame::rtn, r0, v0, mu), f1 = orbit_frame(OrbitFrame::rtn, k.r, k.v, mu);
  auto block = [](const Mat3& a, const Mat3& b) {  // [a, 0; b, a]
    Mat6 m{};
    for (std::size_t i = 0; i < 3; i++)
      for (std::size_t j = 0; j < 3; j++) { m[i][j] = m[3 + i][3 + j] = a[i][j]; m[3 + i][j] = b[i][j]; }
    return m;
  };
  auto times = [](const Mat6& a, const Mat6& b) {
    Mat6 c{};
    for (std::size_t i = 0; i < 6; i++)
      for (std::size_t l = 0; l < 6; l++)
        for (std::size_t j = 0; j < 6; j++) c[i][j] += a[i][l] * b[l][j];
    return c;
  };
  return times(block(geometry::transpose(f1.r), geometry::transpose(f1.r_dot)), times(k.phi, block(f0.r, f0.r_dot)));
}

inline RelativeState carry(const Mat6& m, const RelativeState& s) {
  RelativeState o;
  for (std::size_t i = 0; i < 3; i++)
    for (std::size_t j = 0; j < 3; j++) {
      o.rho[i] += m[i][j] * s.rho[j] + m[i][3 + j] * s.rho_dot[j];
      o.rho_dot[i] += m[3 + i][j] * s.rho[j] + m[3 + i][3 + j] * s.rho_dot[j];
    }
  return o;
}

// Two impulses that bring the deputy from s to `target` (at rest there unless told otherwise) through a transition matrix.
struct RendezvousImpulses { Vec3 dv0{}, dv1{}; double dv = 0; };
inline RendezvousImpulses two_impulse_rendezvous(const Mat6& m, const RelativeState& s, const RelativeState& target = {}) {
  calx::linalg::SmallMatrix<3> B{};
  calx::linalg::SmallVector<3> b{};
  for (std::size_t i = 0; i < 3; i++) {
    b[i] = target.rho[i];
    for (std::size_t j = 0; j < 3; j++) { B[i][j] = m[i][3 + j]; b[i] -= m[i][j] * s.rho[j]; }
  }
  const auto w = calx::linalg::solve<3>(B, b);
  RendezvousImpulses o;
  RelativeState after{s.rho, {w[0], w[1], w[2]}};
  o.dv0 = after.rho_dot - s.rho_dot;
  o.dv1 = target.rho_dot - carry(m, after).rho_dot;
  o.dv = norm(o.dv0) + norm(o.dv1);
  return o;
}

}  // namespace physis::mechanics
