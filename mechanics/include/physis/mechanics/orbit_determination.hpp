// A first orbit from a few observations (decision 0034).
//
// Three positions. gibbs() gives the velocity at the middle one from the geometry of the conic alone, exact for
// coplanar positions well apart; herrick_gibbs() from their times by Taylor's series, for positions close together
// (Vallado 2013, Algorithms 54 and 55).
//
// Three directions. angles_only() takes sites R_i and unit directions L_i at instants t_i: Gauss's method (Gauss 1809;
// Vallado Algorithm 52) reduces them to an equation of the eighth degree in the middle distance r₂, whose positive
// roots are starts; each is refined as Gooding does (1997, Celest. Mech. Dyn. Astron. 66, 387): the outer two ranges
// are varied, Lambert's problem joins their ends in the time given, and the orbit's direction at the middle instant
// must be the one observed. What survives reproduces the three observations to rounding; more than one orbit may, and
// all are returned.
//
// Improving an orbit on many observations is least squares (calx's levenberg_marquardt) on the Kepler transition
// matrix or on a full force model; the navigation domain does it.
//
// Checks: tests/check_determination.cpp.

#pragma once

#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

#include <calx/linalg/eigenvalues.hpp>
#include <calx/linalg/small.hpp>
#include <calx/solvers/systems.hpp>
#include <physis/mechanics/lambert.hpp>

namespace physis::mechanics {

// The velocity at r₂ of the conic through three coplanar positions.
inline Vec3 gibbs(const Vec3& r1, const Vec3& r2, const Vec3& r3, double mu, double coplanar = 0.05) {
  const Vec3 z12 = cross(r1, r2), z23 = cross(r2, r3), z31 = cross(r3, r1);
  const double a = norm(r1), b = norm(r2), c = norm(r3);
  if (std::fabs(dot(z23, r1)) > std::sin(coplanar) * norm(z23) * a) throw std::domain_error("physis::mechanics::gibbs: the positions are not coplanar");
  const Vec3 N = a * z23 + b * z31 + c * z12, D = z12 + z23 + z31, S = (b - c) * r1 + (c - a) * r2 + (a - b) * r3;
  const double nd = norm(N) * norm(D);
  if (!(nd > 0)) throw std::domain_error("physis::mechanics::gibbs: the positions lie on one line");
  const double L = std::sqrt(mu / nd);
  return (L / b) * cross(D, r2) + L * S;
}

// The velocity at r₂ from three close positions and their times.
inline Vec3 herrick_gibbs(const Vec3& r1, const Vec3& r2, const Vec3& r3, double t1, double t2, double t3, double mu) {
  const double d31 = t3 - t1, d32 = t3 - t2, d21 = t2 - t1;
  auto k = [&](const Vec3& r) { return mu / (12 * std::pow(norm(r), 3)); };
  return (-d32 * (1 / (d21 * d31) + k(r1))) * r1 + ((d32 - d21) * (1 / (d21 * d32) + k(r2))) * r2 + (d21 * (1 / (d32 * d31) + k(r3))) * r3;
}

struct DirectionSighting { double t = 0; Vec3 site{}, direction{}; };  // the site's position and the unit vector seen from it

struct AnglesOnlyOrbit {
  Vec3 r{}, v{};  // at the middle instant
  std::array<double, 3> range{};
  double residual = 0;  // the angle by which the middle direction is missed (rad)
};

inline std::vector<AnglesOnlyOrbit> angles_only(const std::array<DirectionSighting, 3>& o, double mu, double least_range = 0) {
  std::array<Vec3, 3> L, R;
  for (std::size_t i = 0; i < 3; i++) { L[i] = geometry::unit(o[i].direction); R[i] = o[i].site; }
  const double t1 = o[0].t - o[1].t, t3 = o[2].t - o[1].t, T = t3 - t1;
  if (!(t1 < 0 && t3 > 0)) throw std::invalid_argument("physis::mechanics::angles_only: the sightings in the order of their times");
  calx::linalg::SmallMatrix<3> A{};
  for (std::size_t i = 0; i < 3; i++)
    for (std::size_t j = 0; j < 3; j++) A[i][j] = L[j][i];
  if (std::fabs(dot(L[0], cross(L[1], L[2]))) < 1e-14) throw std::domain_error("physis::mechanics::angles_only: the three directions are coplanar");
  auto solve = [&](const Vec3& b) { const auto x = calx::linalg::solve<3>(A, {b[0], b[1], b[2]}); return Vec3{x[0], x[1], x[2]}; };
  std::array<Vec3, 3> M;
  for (std::size_t j = 0; j < 3; j++) M[j] = solve(R[j]);
  const double a1 = t3 / T, a3 = -t1 / T, b1 = t3 * (T * T - t3 * t3) / (6 * T), b3 = -t1 * (T * T - t1 * t1) / (6 * T);
  const double d1 = M[0][1] * a1 - M[1][1] + M[2][1] * a3, d2 = M[0][1] * b1 + M[2][1] * b3, C = dot(L[1], R[1]);
  // r⁸ + p₆ r⁶ + p₃ r³ + p₀ = 0, in units of a length that makes the roots of order one.
  const double p6 = -(d1 * d1 + 2 * C * d1 + dot(R[1], R[1])), p3 = -2 * mu * d2 * (C + d1), p0 = -mu * mu * d2 * d2;
  const double u = std::max({std::sqrt(std::fabs(p6)), std::pow(std::fabs(p3), 0.2), std::pow(std::fabs(p0), 0.125), 1e-300});
  calx::linalg::Matrix K(8);  // the companion matrix
  for (std::size_t i = 1; i < 8; i++) K(i, i - 1) = 1;
  K(0, 7) = -p0 / std::pow(u, 8);
  K(3, 7) = -p3 / std::pow(u, 5);
  K(6, 7) = -p6 / (u * u);
  std::vector<AnglesOnlyOrbit> out;
  for (const auto& z : calx::linalg::eigenvalues(K)) {
    if (!(z.real() > 0) || std::fabs(z.imag()) > 1e-6) continue;
    const double r2 = z.real() * u, q = mu / (r2 * r2 * r2), c1 = a1 + b1 * q, c3 = a3 + b3 * q;
    const double rho1 = -(M[0][0] * c1 - M[1][0] + M[2][0] * c3) / c1, rho3 = -(M[0][2] * c1 - M[1][2] + M[2][2] * c3) / c3;
    if (!(std::isfinite(rho1) && std::isfinite(rho3))) continue;
    // The residual: the two components of the orbit's middle direction across the one observed.
    const Vec3 e1 = geometry::unit(std::fabs(L[1][2]) < 0.9 ? cross(L[1], Vec3{0, 0, 1}) : cross(L[1], Vec3{1, 0, 0})), e2 = cross(L[1], e1);
    const Vec3 sense = cross(R[0] + rho1 * L[0], R[2] + rho3 * L[2]);  // the shorter way between the outer positions
    const double scale = std::max({std::fabs(rho1), std::fabs(rho3), 1e-300});
    Vec3 rm{}, vm{};
    auto miss = [&](const std::vector<double>& x) -> std::vector<double> {
      try {
        const Vec3 p1 = R[0] + (x[0] * scale) * L[0], p3v = R[2] + (x[1] * scale) * L[2];
        const auto s = lambert(p1, p3v, T, mu, Sense::prograde, sense);
        const auto m = propagate(p1, s.v1, -t1, mu);
        rm = m[0];
        vm = m[1];
        const Vec3 d = rm - R[1];
        const double n = norm(d);
        return {dot(d, e1) / n, dot(d, e2) / n};
      } catch (const std::exception&) { return {INFINITY, INFINITY}; }
    };
    calx::solvers::SystemOptions opt;
    opt.residual = 1e-13;
    const auto s = calx::solvers::newton_system(miss, {rho1 / scale, rho3 / scale}, opt);
    if (!(s.norm < 1e-9)) continue;
    miss(s.x);
    AnglesOnlyOrbit a;
    a.r = rm;
    a.v = vm;
    a.range = {s.x[0] * scale, dot(rm - R[1], L[1]), s.x[1] * scale};
    a.residual = s.norm;
    if (*std::min_element(a.range.begin(), a.range.end()) <= least_range) continue;
    bool seen = false;
    for (const auto& b : out) seen = seen || norm(b.r - a.r) < 1e-6 * norm(a.r);
    if (!seen) out.push_back(a);
  }
  return out;
}

}  // namespace physis::mechanics
