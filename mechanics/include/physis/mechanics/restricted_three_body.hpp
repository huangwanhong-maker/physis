// The restricted problem of three bodies, its libration points, periodic orbits and their invariant manifolds
// (decision 0034).
//
// Circular: two primaries of masses 1 − μ and μ turn about their barycentre; in their rotating frame, with their distance,
// total mass and angular velocity as units, they rest at (−μ, 0, 0) and (1 − μ, 0, 0), and a body of no mass obeys
// x'' − 2y' = Ω_x, y'' + 2x' = Ω_y, z'' = Ω_z, Ω = ½(x² + y²) + (1 − μ)/r₁ + μ/r₂ (Szebehely 1967, Theory of Orbits).
// C = 2Ω − v² is conserved (Jacobi; without the constant μ(1 − μ) that some authors add), and bounds the motion to 2Ω ≥ C.
//
// Neighbours of it, as fields of the same form: Hill's problem (the primaries' ratio going to 0, lengths in (μ)^{1/3});
// the elliptic problem, in pulsating coordinates with the true anomaly as the time; and the bicircular problem, with a
// fourth body on a circle about the barycentre (Simó et al. 1995).
//
// Libration points: three on the line of the primaries, each the root of Ω_x between its singularities, and two at the
// corners of equilateral triangles, linearly stable when 27μ(1 − μ) < 1 (Routh).
//
// Symmetric periodic orbits. A path that crosses the plane y = 0 at a right angle twice is closed (the mirror theorem:
// Roy and Ovenden 1955). From (x₀, 0, z₀, 0, ẏ₀, 0) the next crossing must have ẋ = ż = 0: two equations in three
// unknowns, solved by Newton's method with the derivative of the crossing exact (Howell 1984, Celest. Mech. 32, 53), so that
// orbits come in families of one parameter, followed by pseudo-arclength: planar Lyapunov orbits from the linear motion
// about a collinear point; halo orbits from the Lyapunov orbit whose vertical stability index is 1, where they branch off.
//
// Stability. The monodromy matrix M = Φ(T) is symplectic with a double eigenvalue 1; its other two pairs λ, 1/λ have the
// indices ν = ½(λ + 1/λ), from tr M and tr M²; |ν| ≤ 1, real, is linear stability. The eigenvector of the greatest |λ|, carried
// along the orbit by Φ(t), spans the unstable manifold's tangent, and that of the least the stable one's: the tubes that
// low-energy transfers ride (Koon, Lo, Marsden and Ross 2011, Dynamical Systems, the Three-Body Problem and Space
// Mission Design).
//
// Checks: tests/check_three_body.cpp.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <functional>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <vector>

#include <calx/solvers/roots.hpp>
#include <calx/solvers/systems.hpp>
#include <physis/dynamics/transition.hpp>

namespace physis::mechanics {

using RotatingState = std::array<double, 6>;

// ---- the fields --------------------------------------------------------------------------------------

struct RestrictedThreeBody {
  double mu;
  template <class T>
  std::array<T, 6> operator()(double, const std::array<T, 6>& s) const {
    using std::sqrt;
    const T a = s[0] + mu, b = s[0] - (1 - mu), w = s[1] * s[1] + s[2] * s[2];
    const T r1 = a * a + w, r2 = b * b + w, p = (1 - mu) / (r1 * sqrt(r1)), q = mu / (r2 * sqrt(r2));
    return {s[3], s[4], s[5], 2.0 * s[4] + s[0] - p * a - q * b, -2.0 * s[3] + s[1] - (p + q) * s[1], -(p + q) * s[2]};
  }
};

// x'' − 2y' = 3x − x/r³, y'' + 2x' = −y/r³, z'' = −z − z/r³.
struct HillProblem {
  template <class T>
  std::array<T, 6> operator()(double, const std::array<T, 6>& s) const {
    using std::sqrt;
    const T r2 = s[0] * s[0] + s[1] * s[1] + s[2] * s[2], k = 1.0 / (r2 * sqrt(r2));
    return {s[3], s[4], s[5], 2.0 * s[4] + (3.0 - k) * s[0], -2.0 * s[3] - k * s[1], -(1.0 + k) * s[2]};
  }
};

// Pulsating coordinates, the independent variable the primaries' true anomaly f.
struct EllipticRestricted {
  double mu, e;
  template <class T>
  std::array<T, 6> operator()(double f, const std::array<T, 6>& s) const {
    const auto c = RestrictedThreeBody{mu}(0, s);
    const double w = 1 / (1 + e * std::cos(f));
    // Ω's gradient without the rotation's terms, scaled; z has +z from the pulsation.
    return {s[3], s[4], s[5], 2.0 * s[4] + w * (c[3] - 2.0 * s[4]), -2.0 * s[3] + w * (c[4] + 2.0 * s[3]), w * (c[5] + s[2]) - s[2]};
  }
};

// A fourth body of mass m at distance a, at angle phase + rate·t in the rotating frame (for the Sun in the Earth–Moon frame,
// rate = −0.9252 and m = 328900.5, a = 388.81).
struct BicircularProblem {
  double mu, m, a, rate, phase = 0;
  template <class T>
  std::array<T, 6> operator()(double t, const std::array<T, 6>& s) const {
    using std::sqrt;
    auto d = RestrictedThreeBody{mu}(t, s);
    const double th = phase + rate * t, X = a * std::cos(th), Y = a * std::sin(th), k = m / (a * a * a);
    const T u = s[0] - X, v = s[1] - Y, r2 = u * u + v * v + s[2] * s[2], q = m / (r2 * sqrt(r2));
    d[3] = d[3] - q * u - k * X;
    d[4] = d[4] - q * v - k * Y;
    d[5] = d[5] - q * s[2];
    return d;
  }
};

inline double jacobi_constant(const RotatingState& s, double mu) {
  const double w = s[1] * s[1] + s[2] * s[2], r1 = std::sqrt((s[0] + mu) * (s[0] + mu) + w), r2 = std::sqrt((s[0] - 1 + mu) * (s[0] - 1 + mu) + w);
  return s[0] * s[0] + s[1] * s[1] + 2 * (1 - mu) / r1 + 2 * mu / r2 - s[3] * s[3] - s[4] * s[4] - s[5] * s[5];
}

// ---- libration points ---------------------------------------------------------------------------------------

struct LibrationPoint {
  int index = 1;
  std::array<double, 3> at{};
  double jacobi = 0;  // the constant at which it opens
};
inline LibrationPoint libration_point(double mu, int index) {
  if (!(mu > 0 && mu <= 0.5)) throw std::invalid_argument("physis::mechanics::libration_point: 0 < μ ≤ ½");
  LibrationPoint L;
  L.index = index;
  if (index == 4 || index == 5) L.at = {0.5 - mu, (index == 4 ? 1 : -1) * std::sqrt(3.0) / 2, 0};
  else if (index >= 1 && index <= 3) {
    auto g = [&](double x) {
      const double a = x + mu, b = x - 1 + mu;
      return x - (1 - mu) * a / std::pow(std::fabs(a), 3) - mu * b / std::pow(std::fabs(b), 3);
    };
    const double h = std::cbrt(mu / 3), tiny = 1e-3 * h;
    const double lo = index == 1 ? -mu + 1e-3 : index == 2 ? 1 - mu + tiny : -2, hi = index == 1 ? 1 - mu - tiny : index == 2 ? 2 + h : -mu - 1e-3;
    L.at = {calx::solvers::brent(g, lo, hi, 1e-16).x, 0, 0};
  } else throw std::invalid_argument("physis::mechanics::libration_point: 1 to 5");
  L.jacobi = jacobi_constant({L.at[0], L.at[1], L.at[2], 0, 0, 0}, mu);
  return L;
}
inline bool triangular_points_stable(double mu) { return 27 * mu * (1 - mu) < 1; }

// The linear motion about a collinear point: c₂ = Σ m/r³, the planar frequency ω and ratio κ (y-amplitude over x-amplitude), the
// vertical frequency √c₂, and the rate of escape.
struct CollinearModes { double c2 = 0, planar = 0, ratio = 0, vertical = 0, escape = 0; };
inline CollinearModes collinear_modes(double mu, int index) {
  if (index > 3) throw std::invalid_argument("physis::mechanics::collinear_modes: 1 to 3");
  const double x = libration_point(mu, index).at[0];
  CollinearModes m;
  m.c2 = (1 - mu) / std::pow(std::fabs(x + mu), 3) + mu / std::pow(std::fabs(x - 1 + mu), 3);
  const double d = std::sqrt(9 * m.c2 * m.c2 - 8 * m.c2);
  m.planar = std::sqrt((2 - m.c2 + d) / 2);
  m.escape = std::sqrt((m.c2 - 2 + d) / 2);
  m.ratio = (m.planar * m.planar + 1 + 2 * m.c2) / (2 * m.planar);
  m.vertical = std::sqrt(m.c2);
  return m;
}

// ---- symmetric periodic orbits -------------------------------------------------------------------------------

struct PeriodicOrbit {
  RotatingState start{};  // on y = 0, crossing it at a right angle
  double period = 0;
  double jacobi = 0;
  dynamics::Square<6> monodromy{};
  // The indices ν = ½(λ + 1/λ) of the two non-trivial pairs, the greater modulus first (complex in a complex quadruple).
  std::array<std::complex<double>, 2> index{};
  bool stable() const {
    for (const auto& n : index)
      if (std::fabs(n.imag()) > 1e-6 || std::fabs(n.real()) > 1 + 1e-6) return false;
    return true;
  }
  double residual = 0;
};

namespace three_body_detail {
inline std::array<std::complex<double>, 2> indices(const dynamics::Square<6>& M) {
  double t1 = 0, t2 = 0;
  const auto S = dynamics::multiply<6>(M, M);
  for (std::size_t i = 0; i < 6; i++) { t1 += M[i][i]; t2 += S[i][i]; }
  const double a = t1 - 2, b = t2 + 2, p = 0.5 * (a * a - b);  // s₁ + s₂ = a, s₁² + s₂² = b, s = λ + 1/λ
  const std::complex<double> d = std::sqrt(std::complex<double>(a * a / 4 - p, 0));
  std::complex<double> s1 = a / 2 + d, s2 = a / 2 - d;
  if (std::abs(s2) > std::abs(s1)) std::swap(s1, s2);
  if (std::abs(s1) > 1e-12 && std::fabs(d.imag()) < 1e-300) s2 = p / s1;
  return {0.5 * s1, 0.5 * s2};
}
struct Crossed { dynamics::Transition<6> p; dynamics::Square<6> D; };
}  // namespace three_body_detail

struct PeriodicOptions {
  double tolerance = 1e-11;
  dynamics::FlowOptions flow{1e-13, 1e-13};
  double longest = 60;        // the longest half-period looked for
  double ignore_before = 1e-2;  // of the start on the section
};

// What is held, beside the two conditions of symmetry, while an orbit is corrected.
struct Held {
  enum Kind { none, x, z, period, jacobi, along } kind = none;
  double value = 0;
  std::array<double, 3> base{}, tangent{};  // along: (u − base)·tangent = value, u = (x₀, z₀, ẏ₀)
};

// The periodic orbit nearest to the guess (x₀, z₀, ẏ₀); nothing where the correction does not converge.
template <class Field>
inline std::optional<PeriodicOrbit> correct_symmetric(const Field& field, double mu, std::array<double, 3> guess, const Held& hold = {}, const PeriodicOptions& o = {}) {
  auto surface = [](double, const RotatingState& s) { return s[1]; };
  auto shoot = [&](const std::vector<double>& u) {
    three_body_detail::Crossed c;
    c.p = dynamics::transition_until<6>(field, 0, {u[0], 0, u[1], 0, u[2], 0}, o.longest, surface, dynamics::Crossing::either, o.ignore_before, o.flow);
    if (!c.p.crossed) throw std::domain_error("no crossing");
    c.D = dynamics::at_crossing<6>(field, c.p, {0, 1, 0, 0, 0, 0});
    return c;
  };
  const bool planar = guess[1] == 0 && hold.kind != Held::z && hold.kind != Held::along;
  auto F = [&](const std::vector<double>& u) -> std::vector<double> {
    const std::size_t rows = (planar ? 1 : 2) + (hold.kind == Held::none ? 0 : 1);
    try {
      const auto f = dynamics::flow_until<6>(field, 0, {u[0], 0, u[1], 0, u[2], 0}, o.longest, surface, dynamics::Crossing::either, o.ignore_before, o.flow);
      if (!f.crossed) return std::vector<double>(rows, INFINITY);
      std::vector<double> r{f.x[3]};
      if (!planar) r.push_back(f.x[5]);
      switch (hold.kind) {
        case Held::none: break;
        case Held::x: r.push_back(u[0] - hold.value); break;
        case Held::z: r.push_back(u[1] - hold.value); break;
        case Held::period: r.push_back(2 * f.t - hold.value); break;
        case Held::jacobi: r.push_back(jacobi_constant({u[0], 0, u[1], 0, u[2], 0}, mu) - hold.value); break;
        case Held::along: {
          double s = -hold.value;
          for (std::size_t i = 0; i < 3; i++) s += (u[i] - hold.base[i]) * hold.tangent[i];
          r.push_back(s);
        }
      }
      return r;
    } catch (const std::exception&) { return std::vector<double>(rows, INFINITY); }
  };
  auto J = [&](const std::vector<double>& u) {
    const auto c = shoot(u);
    const std::size_t cols[3] = {0, 2, 4};
    std::vector<std::vector<double>> rows;
    auto row = [&](std::size_t i) { std::vector<double> r; for (auto j : cols) r.push_back(c.D[i][j]); if (planar) r[1] = 0; return r; };
    rows.push_back(row(3));
    if (!planar) rows.push_back(row(5));
    if (hold.kind == Held::x) rows.push_back({1, 0, 0});
    if (hold.kind == Held::z) rows.push_back({0, 1, 0});
    if (hold.kind == Held::along) rows.push_back({hold.tangent[0], hold.tangent[1], hold.tangent[2]});
    if (hold.kind == Held::period) {
      std::vector<double> r;
      for (auto j : cols) r.push_back(-2 * c.p.phi[1][j] / c.p.x[4]);
      if (planar) r[1] = 0;
      rows.push_back(r);
    }
    if (hold.kind == Held::jacobi) {
      const auto v = field(0, RotatingState{u[0], 0, u[1], 0, u[2], 0});
      rows.push_back({2 * (v[3] - 2 * u[2]), planar ? 0 : 2 * v[5], -2 * u[2]});
    }
    return calx::linalg::Rectangular::from_rows(rows);
  };
  calx::solvers::SystemOptions so;
  so.residual = o.tolerance;
  so.maximum_iterations = 40;
  try {
    const auto s = calx::solvers::newton_system(F, J, {guess[0], guess[1], guess[2]}, so);
    if (!s.converged) return std::nullopt;
    PeriodicOrbit q;
    q.start = {s.x[0], 0, s.x[1], 0, s.x[2], 0};
    q.residual = s.norm;
    const auto half = dynamics::flow_until<6>(field, 0, q.start, o.longest, surface, dynamics::Crossing::either, o.ignore_before, o.flow);
    q.period = 2 * half.t;
    q.jacobi = jacobi_constant(q.start, mu);
    q.monodromy = dynamics::transition<6>(field, 0, q.start, q.period, o.flow).phi;
    q.index = three_body_detail::indices(q.monodromy);
    return q;
  } catch (const std::exception&) { return std::nullopt; }
}

// The family through an orbit, followed by pseudo-arclength in (x₀, z₀, ẏ₀) with steps of about ds from the tangent given (its
// orientation kept), until `stop` is true, `count` orbits are found, or it can be followed no further.
inline std::vector<PeriodicOrbit> follow_family(double mu, const PeriodicOrbit& first, std::array<double, 3> tangent, double ds, int count,
                                                const std::function<bool(const PeriodicOrbit&)>& stop = nullptr, const PeriodicOptions& o = {}) {
  const RestrictedThreeBody field{mu};
  std::vector<PeriodicOrbit> out{first};
  auto unit = [](std::array<double, 3> v) { const double n = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); for (auto& x : v) x /= n; return v; };
  tangent = unit(tangent);
  double step = ds;
  while (static_cast<int>(out.size()) < count) {
    const auto& p = out.back();
    const std::array<double, 3> u{p.start[0], p.start[2], p.start[4]};
    std::optional<PeriodicOrbit> next;
    for (; std::fabs(step) > 1e-4 * std::fabs(ds); step *= 0.5) {
      Held h;
      h.kind = Held::along;
      h.value = step;
      h.base = u;
      h.tangent = tangent;
      next = correct_symmetric(field, mu, {u[0] + step * tangent[0], u[1] + step * tangent[1], u[2] + step * tangent[2]}, h, o);
      // A leap to another family shows as a break in the period.
      if (next && std::fabs(next->period - p.period) < 0.2 * p.period) break;
      next.reset();
    }
    if (!next) break;
    const std::array<double, 3> d = unit({next->start[0] - u[0], next->start[2] - u[1], next->start[4] - u[2]});
    const double turn = d[0] * tangent[0] + d[1] * tangent[1] + d[2] * tangent[2];
    tangent = turn < 0 ? std::array<double, 3>{-d[0], -d[1], -d[2]} : d;
    out.push_back(*next);
    if (turn > 0.98) step = std::copysign(std::min(std::fabs(step) * 1.5, std::fabs(ds)), ds);
    if (stop && stop(*next)) break;
  }
  return out;
}

// Planar Lyapunov orbits about a collinear point, from amplitude `first` outward in steps of `step` in x₀.
inline std::vector<PeriodicOrbit> lyapunov_family(double mu, int index, int count, double first = 0, double step = 0, const PeriodicOptions& o = {}) {
  const double x = libration_point(mu, index).at[0], size = index == 3 ? 1 : std::fabs(x - 1 + mu);
  if (first == 0) first = 1e-3 * size;
  if (step == 0) step = 0.01 * size;
  const auto m = collinear_modes(mu, index);
  const RestrictedThreeBody field{mu};
  std::vector<PeriodicOrbit> out;
  double vy = m.ratio * m.planar * first, amplitude = first;
  while (static_cast<int>(out.size()) < count) {
    Held h;
    h.kind = Held::x;
    h.value = x - amplitude;
    auto q = correct_symmetric(field, mu, {x - amplitude, 0, vy}, h, o);
    if (!q) break;
    out.push_back(*q);
    const std::size_t n = out.size();
    const double slope = n > 1 ? (out[n - 1].start[4] - out[n - 2].start[4]) / (out[n - 2].start[0] - out[n - 1].start[0]) : out[0].start[4] / first;
    amplitude += step;
    vy = q->start[4] + slope * step;
  }
  return out;
}

// The vertical index of a planar orbit: half the trace of the (z, ż) block of its monodromy matrix.
inline double vertical_index(const PeriodicOrbit& q) { return 0.5 * (q.monodromy[2][2] + q.monodromy[5][5]); }

// The halo family of a collinear point (L₁ or L₂ most often), from the Lyapunov orbit where it branches off. Its orbits start at
// their crossing of y = 0 of lesser x, above the plane if positive_z; about L₂ that is the side of the second primary, so that
// positive_z gives the southern family, whose far side is below.
struct HaloFamily { PeriodicOrbit branch; std::vector<PeriodicOrbit> orbits; };
inline HaloFamily halo_family(double mu, int index, bool positive_z, int count, double ds = 0, const std::function<bool(const PeriodicOrbit&)>& stop = nullptr, const PeriodicOptions& o = {}) {
  const double x = libration_point(mu, index).at[0], size = std::fabs(x - 1 + mu);
  if (ds == 0) ds = 0.04 * size;
  const auto planar = lyapunov_family(mu, index, 120, 0.02 * size, 0.02 * size, o);
  const RestrictedThreeBody field{mu};
  std::size_t k = 1;
  while (k < planar.size() && (vertical_index(planar[k - 1]) - 1) * (vertical_index(planar[k]) - 1) > 0) k++;
  if (k >= planar.size()) throw std::runtime_error("physis::mechanics::halo_family: no vertical bifurcation found on the Lyapunov family");
  const auto &a = planar[k - 1], &b = planar[k];
  auto at = [&](double w) {
    const double xw = a.start[0] + w * (b.start[0] - a.start[0]);
    Held h;
    h.kind = Held::x;
    h.value = xw;
    const auto q = correct_symmetric(field, mu, {xw, 0, a.start[4] + w * (b.start[4] - a.start[4])}, h, o);
    if (!q) throw std::runtime_error("physis::mechanics::halo_family: the branch point could not be refined");
    return *q;
  };
  HaloFamily f;
  f.branch = at(calx::solvers::brent([&](double w) { return vertical_index(at(w)) - 1; }, 0, 1, 1e-12).x);
  f.orbits = follow_family(mu, f.branch, {0, positive_z ? 1.0 : -1.0, 0}, ds, count, stop, o);
  return f;
}

// The member of a followed family where `quantity` (its period, Jacobi constant or z₀, by hold.kind) takes hold.value.
inline std::optional<PeriodicOrbit> family_member(double mu, const std::vector<PeriodicOrbit>& family, const Held& hold, const PeriodicOptions& o = {}) {
  auto q = [&](const PeriodicOrbit& p) { return hold.kind == Held::period ? p.period : hold.kind == Held::jacobi ? p.jacobi : hold.kind == Held::z ? p.start[2] : p.start[0]; };
  for (std::size_t k = 1; k < family.size(); k++) {
    const double a = q(family[k - 1]) - hold.value, b = q(family[k]) - hold.value;
    if (a * b > 0) continue;
    const double w = a == b ? 0 : a / (a - b);
    std::array<double, 3> g;
    const std::size_t c[3] = {0, 2, 4};
    for (std::size_t i = 0; i < 3; i++) g[i] = family[k - 1].start[c[i]] + w * (family[k].start[c[i]] - family[k - 1].start[c[i]]);
    if (auto p = correct_symmetric(RestrictedThreeBody{mu}, mu, g, hold, o)) return p;
  }
  return std::nullopt;
}

// ---- invariant manifolds ----------------------------------------------------------------------------------------

struct ManifoldStart { double phase = 0; RotatingState point{}, state{}; };  // the time along the orbit, its point, the displaced state

// `count` starts on the stable or unstable manifold of an orbit, displaced by `epsilon` in position on the side of `sign`.
// Integrate the unstable ones forwards and the stable ones backwards.
inline std::vector<ManifoldStart> manifold(double mu, const PeriodicOrbit& q, bool stable, int count, double epsilon, int sign = 1, const dynamics::FlowOptions& o = {1e-13, 1e-13}) {
  if (!(std::abs(q.index[0]) > 1 + 1e-6) || std::fabs(q.index[0].imag()) > 1e-9) throw std::domain_error("physis::mechanics::manifold: the orbit has no real hyperbolic pair");
  // The eigenvector by the power method on M, or on M⁻¹ = Φ(−T).
  const RestrictedThreeBody field{mu};
  const auto M = stable ? dynamics::transition<6>(field, 0, q.start, -q.period, o).phi : q.monodromy;
  RotatingState v{0.5, 0.3, 0.1, 0.4, -0.6, 0.2};
  double change = 1;
  for (int k = 0; k < 5000 && change > 1e-15; k++) {
    auto w = dynamics::multiply<6>(M, v);
    double n = 0, d = 0;
    for (double x : w) n += x * x;
    n = std::sqrt(n);
    if (w[0] * v[0] + w[1] * v[1] + w[2] * v[2] + w[3] * v[3] + w[4] * v[4] + w[5] * v[5] < 0) n = -n;
    for (std::size_t i = 0; i < 6; i++) { w[i] /= n; d = std::max(d, std::fabs(w[i] - v[i])); }
    change = d;
    v = w;
  }
  std::vector<ManifoldStart> out;
  RotatingState x = q.start;
  double t = 0;
  for (int k = 0; k < count; k++) {
    const double tk = q.period * k / count;
    if (tk > t) {
      const auto s = dynamics::transition<6>(field, t, x, tk, o);
      v = dynamics::multiply<6>(s.phi, v);
      x = s.x;
      t = tk;
    }
    const double n = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    ManifoldStart m;
    m.phase = tk;
    m.point = m.state = x;
    for (std::size_t i = 0; i < 6; i++) m.state[i] += sign * epsilon * v[i] / n;
    out.push_back(m);
  }
  return out;
}

}  // namespace physis::mechanics
