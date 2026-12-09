// Adiabatic (geometric) pumping in a slowly driven Markov chain: the charge carried through an edge per cycle
// of slowly varied rates, as the line integral of a connection over the loop the rates trace, independent of
// the speed at which the loop is run — the stochastic pump of chemical kinetics.
//
// The setting (Sinitsyn and Nemenman 2007, Europhys. Lett. 77, 58001, and Phys. Rev. Lett. 99, 220408;
// Astumian 2007, Proc. Natl. Acad. Sci. 104, 19715). States 0 … n−1 with rates k_ij(λ) (i → j, as in
// statistical_mechanics/master_equation.hpp), smooth functions of parameters λ ∈ ℝᵈ that are driven round a
// closed loop λ(t/T), t ∈ [0, T]. A distribution p (a row vector) obeys dp/dt = p Q(λ(t/T)), and the current
// through the edge e = (a, b) is J_e(p) = p_a k_ab − p_b k_ba = p · w_e, with w_e = k_ab at a, −k_ba at b and
// zero elsewhere. The charge through e in one period of the periodic state is Q_e(T) = ∫₀ᵀ J_e(p(t)) dt.
//
// The adiabatic expansion (derived here in the row convention; Sinitsyn and Nemenman's counting-field form gives
// the same connection). Let π(λ) be the stationary law of the frozen chain, π Q = 0, π·1 = 1, and
// Z(λ) = (Q − 1π)⁻¹, which exists for an irreducible chain (the eigenvalue 0 of Q becomes −1, the others are
// kept) and satisfies Z 1 = −1. Writing p = π + δp with δp·1 = 0, the master equation gives to first order in
// 1/T the equation δp Q = dπ/dt, whose solution with δp·1 = 0 is δp = (dπ/dt) Z (since δp (Q − 1π) = δp Q).
// Differentiating π Q = 0 gives ∂_μπ = −π (∂_μQ) Z. Hence
//
//   Q_e(T) = T ∮ J_e(π(λ(s))) ds  +  ∮ A(λ) · dλ  +  O(1/T),     A_μ(λ) = (∂_μπ) Z w_e:
//
// a dynamic part proportional to the period, zero when every frozen chain is in detailed balance (then
// J_e(π) = 0 on every edge), and a geometric part, the line integral of the connection A, independent of the
// period and of how the loop is parametrised, odd under its reversal. By Stokes's theorem the geometric part is
// the integral of the curvature F_{μν} = ∂_μA_ν − ∂_νA_μ over a surface the loop bounds: a loop that encloses
// no area (a path run forward and back) pumps nothing, and neither does a family whose connection is exact.
//
// The no-pumping theorem (Rahav, Horowitz and Jarzynski 2008, Phys. Rev. Lett. 101, 140602; Chernyak and
// Sinitsyn 2008, Phys. Rev. Lett. 101, 160601). For Arrhenius rates k_ij = exp(−(B_ij − E_i)) with symmetric
// barriers B_ij = B_ji (k_B T = 1), every frozen chain is in detailed balance with π ∝ e^{−E}; varying only the
// energies E or only the barriers B pumps nothing in the adiabatic limit: with B fixed the connection is exact,
// with E fixed π is constant and A vanishes. A pump must vary both. arrhenius_rates builds such chains.
//
// Numerics. ∂_μQ by central differences of the rates (step h, error O(h²)); the curvature by central
// differences of A; the line integral by the trapezoid rule on n equal steps of the loop's parameter, which
// converges geometrically for a smooth periodic loop, its tangent by central differences in s. cycle_charge
// integrates the exact master equation with the charge as an extra component by the classical Runge–Kutta
// method (error O(h⁴) in the step h = T / steps), from π(λ(0)) through `cycles` periods, and reports the charge
// of the last period with the distance of its end from its start (the residual of the periodic state).
//
// Limits. Dense: O(n³) per evaluation; a few hundred states at most. Rates must be smooth in λ and every frozen
// chain irreducible. The adiabatic formula is the leading term in 1/T; the check of its order is the caller's.
// Checks: tests/check_pumping.cpp.

#pragma once

#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include <calx/linalg/dense.hpp>

#include <physis/statistical_mechanics/master_equation.hpp>

namespace physis::chemistry {

using Parameters = std::vector<double>;
// Rates k_ij(λ), i → j (the diagonal ignored), smooth in the parameters λ.
using RateFamily = std::function<calx::linalg::Matrix(std::span<const double>)>;
// A closed loop λ(s), s ∈ [0, 1], λ(1) = λ(0).
using Loop = std::function<Parameters(double)>;

struct Edge {
  std::size_t from = 0, to = 1;
};

// Arrhenius rates k_ij = exp(−(B_ij − E_i)), k_B T = 1, from energies E and a symmetric matrix of barriers B
// (an entry +∞ for a missing edge); every such chain is in detailed balance with π ∝ e^{−E}.
inline calx::linalg::Matrix arrhenius_rates(std::span<const double> energies, const calx::linalg::Matrix& barriers) {
  const std::size_t n = energies.size();
  if (barriers.n != n) throw std::invalid_argument("physis::chemistry::arrhenius_rates: one barrier for each pair of states");
  calx::linalg::Matrix k(n);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) {
      if (i == j) continue;
      if (barriers(i, j) != barriers(j, i)) throw std::invalid_argument("physis::chemistry::arrhenius_rates: symmetric barriers, B_ij = B_ji");
      k(i, j) = std::isinf(barriers(i, j)) ? 0.0 : std::exp(-(barriers(i, j) - energies[i]));
    }
  return k;
}

namespace detail {

inline calx::linalg::Matrix generator_of(const calx::linalg::Matrix& k) { return physis::statistical_mechanics::generator(k); }

// Z = (Q − 1π)⁻¹.
inline calx::linalg::Matrix drazin_fundamental(const calx::linalg::Matrix& Q, const std::vector<double>& pi) {
  const std::size_t n = Q.n;
  calx::linalg::Matrix M = Q;
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) M(i, j) -= pi[j];
  return calx::linalg::solve(M, calx::linalg::Matrix::identity(n));
}

inline std::vector<double> edge_weights(const calx::linalg::Matrix& k, Edge e) {
  if (e.from >= k.n || e.to >= k.n || e.from == e.to) throw std::invalid_argument("physis::chemistry::pumping: an edge between two distinct states");
  std::vector<double> w(k.n, 0.0);
  w[e.from] = k(e.from, e.to);
  w[e.to] = -k(e.to, e.from);
  return w;
}

}  // namespace detail

// J_e(π(λ)): the static current through e of the frozen chain.
inline double static_current(const RateFamily& rates, std::span<const double> lambda, Edge e) {
  const auto k = rates(lambda);
  const auto pi = physis::statistical_mechanics::stationary(k);
  const auto w = detail::edge_weights(k, e);
  double J = 0;
  for (std::size_t i = 0; i < k.n; i++) J += pi[i] * w[i];
  return J;
}

// ∂_μπ = −π (∂_μQ) Z for each μ, the rates differentiated by central differences of step h.
inline std::vector<std::vector<double>> stationary_gradient(const RateFamily& rates, std::span<const double> lambda, double h = 1e-5) {
  const auto k = rates(lambda);
  const auto pi = physis::statistical_mechanics::stationary(k);
  const auto Z = detail::drazin_fundamental(detail::generator_of(k), pi);
  const std::size_t n = k.n, d = lambda.size();
  std::vector<std::vector<double>> out(d, std::vector<double>(n, 0.0));
  Parameters plus(lambda.begin(), lambda.end()), minus = plus;
  for (std::size_t mu = 0; mu < d; mu++) {
    plus[mu] += h, minus[mu] -= h;
    const auto Qp = detail::generator_of(rates(plus)), Qm = detail::generator_of(rates(minus));
    plus[mu] = minus[mu] = lambda[mu];
    std::vector<double> piDQ(n, 0.0);  // π ∂_μQ
    for (std::size_t i = 0; i < n; i++)
      for (std::size_t l = 0; l < n; l++) piDQ[l] += pi[i] * (Qp(i, l) - Qm(i, l)) / (2 * h);
    for (std::size_t j = 0; j < n; j++) {
      double v = 0;
      for (std::size_t l = 0; l < n; l++) v += piDQ[l] * Z(l, j);
      out[mu][j] = -v;
    }
  }
  return out;
}

// A_μ(λ) = (∂_μπ) Z w_e, μ = 0 … d−1.
inline std::vector<double> pumping_connection(const RateFamily& rates, std::span<const double> lambda, Edge e, double h = 1e-5) {
  const auto k = rates(lambda);
  const auto pi = physis::statistical_mechanics::stationary(k);
  const auto Z = detail::drazin_fundamental(detail::generator_of(k), pi);
  const auto w = detail::edge_weights(k, e);
  std::vector<double> Zw(k.n, 0.0);
  for (std::size_t i = 0; i < k.n; i++)
    for (std::size_t j = 0; j < k.n; j++) Zw[i] += Z(i, j) * w[j];
  const auto grad = stationary_gradient(rates, lambda, h);
  std::vector<double> A(lambda.size(), 0.0);
  for (std::size_t mu = 0; mu < lambda.size(); mu++)
    for (std::size_t i = 0; i < k.n; i++) A[mu] += grad[mu][i] * Zw[i];
  return A;
}

// F_{μν} = ∂_μA_ν − ∂_νA_μ by central differences of A with step h (error O(h²) plus the connection's own).
inline double pumping_curvature(const RateFamily& rates, std::span<const double> lambda, Edge e, std::size_t mu = 0, std::size_t nu = 1, double h = 1e-3) {
  if (mu >= lambda.size() || nu >= lambda.size()) throw std::invalid_argument("physis::chemistry::pumping_curvature: indices within the parameters");
  Parameters p(lambda.begin(), lambda.end());
  const auto at = [&](std::size_t axis, double delta) {
    Parameters q = p;
    q[axis] += delta;
    return pumping_connection(rates, q, e);
  };
  const double dmu_Anu = (at(mu, h)[nu] - at(mu, -h)[nu]) / (2 * h);
  const double dnu_Amu = (at(nu, h)[mu] - at(nu, -h)[mu]) / (2 * h);
  return dmu_Anu - dnu_Amu;
}

// ∮ A · dλ by the trapezoid rule on n equal steps of s, the tangent dλ/ds by central differences.
inline double geometric_charge(const RateFamily& rates, const Loop& loop, Edge e, std::size_t n = 256) {
  if (n < 4) throw std::invalid_argument("physis::chemistry::geometric_charge: at least four points on the loop");
  const double ds = 1e-6;
  double total = 0;
  for (std::size_t m = 0; m < n; m++) {
    const double s = static_cast<double>(m) / static_cast<double>(n);
    const auto lam = loop(s), fwd = loop(s + ds), bwd = loop(s - ds < 0 ? s - ds + 1 : s - ds);
    const auto A = pumping_connection(rates, lam, e);
    for (std::size_t mu = 0; mu < lam.size(); mu++) total += A[mu] * (fwd[mu] - bwd[mu]) / (2 * ds);
  }
  return total / static_cast<double>(n);
}

// ∮ J_e(π(λ(s))) ds: the dynamic part per unit time (the charge per period grows as T times it).
inline double dynamic_current(const RateFamily& rates, const Loop& loop, Edge e, std::size_t n = 256) {
  double total = 0;
  for (std::size_t m = 0; m < n; m++) total += static_current(rates, loop(static_cast<double>(m) / static_cast<double>(n)), e);
  return total / static_cast<double>(n);
}

struct CycleCharge {
  double charge = 0;    // ∫ J_e dt over the last period
  double residual = 0;  // Σ |p(T) − p(0)| over the last period: the distance from the periodic state
};

// The exact master equation driven round the loop with period T, from π(λ(0)), through `cycles` periods.
inline CycleCharge cycle_charge(const RateFamily& rates, const Loop& loop, Edge e, double period, std::size_t steps_per_period, std::size_t cycles) {
  if (!(period > 0) || steps_per_period < 1 || cycles < 1) throw std::invalid_argument("physis::chemistry::cycle_charge: a positive period, steps and cycles");
  const auto k0 = rates(loop(0.0));
  const std::size_t n = k0.n;
  std::vector<double> p = physis::statistical_mechanics::stationary(k0);
  const double h = period / static_cast<double>(steps_per_period);
  // y = (p, charge); dy/dt at the loop's parameter s.
  const auto field = [&](double s, const std::vector<double>& y, std::vector<double>& dy) {
    const auto k = rates(loop(s));
    dy.assign(n + 1, 0.0);
    for (std::size_t i = 0; i < n; i++)
      for (std::size_t j = 0; j < n; j++)
        if (i != j && k(i, j) != 0) {
          const double f = y[i] * k(i, j);
          dy[i] -= f, dy[j] += f;
        }
    dy[n] = y[e.from] * k(e.from, e.to) - y[e.to] * k(e.to, e.from);
  };
  CycleCharge out;
  std::vector<double> y(n + 1), k1, k2, k3, k4, z(n + 1);
  for (std::size_t c = 0; c < cycles; c++) {
    for (std::size_t i = 0; i < n; i++) y[i] = p[i];
    y[n] = 0;
    for (std::size_t m = 0; m < steps_per_period; m++) {
      const double s0 = static_cast<double>(m) / static_cast<double>(steps_per_period), s1 = static_cast<double>(m + 1) / static_cast<double>(steps_per_period);
      const double sh = 0.5 * (s0 + s1);
      field(s0, y, k1);
      for (std::size_t i = 0; i <= n; i++) z[i] = y[i] + 0.5 * h * k1[i];
      field(sh, z, k2);
      for (std::size_t i = 0; i <= n; i++) z[i] = y[i] + 0.5 * h * k2[i];
      field(sh, z, k3);
      for (std::size_t i = 0; i <= n; i++) z[i] = y[i] + h * k3[i];
      field(s1, z, k4);
      for (std::size_t i = 0; i <= n; i++) y[i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
    }
    out.residual = 0;
    for (std::size_t i = 0; i < n; i++) out.residual += std::fabs(y[i] - p[i]), p[i] = y[i];
    out.charge = y[n];
  }
  return out;
}

}  // namespace physis::chemistry
