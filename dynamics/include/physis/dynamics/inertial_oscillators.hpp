// Networks of phase oscillators with inertia and damping: the second-order Kuramoto model, which is the swing
// equation of a power network, and the aggregate frequency response of such a network.
//
// The law. N oscillators with phases θᵢ, frequencies ωᵢ = θᵢ' measured in a frame turning at the nominal
// frequency, inertias Mᵢ > 0, dampings Dᵢ > 0, injections Pᵢ and a symmetric coupling K (Kᵢⱼ = Kⱼᵢ ≥ 0, Kᵢᵢ = 0):
//
//   Mᵢ ωᵢ' = Pᵢ + pᵢ − Dᵢ ωᵢ − Σⱼ Kᵢⱼ sin(θᵢ − θⱼ),   Tᵢ pᵢ' = −pᵢ − gᵢ ωᵢ,
//
// the second-order Kuramoto model of Filatrella, Nielsen and Pedersen (2008, Eur. Phys. J. B 61, 485–491), which
// is the classical swing equation of synchronous machines with the lossless DC-less power flow (Kundur 1994, Power
// System Stability and Control, ch. 3 and 12). pᵢ is an optional lagged proportional restoring term (a governor
// with droop 1/gᵢ and time constant Tᵢ; gᵢ = 0 leaves it out). Units are the caller's (per unit or SI) and must
// agree: M ω' and P in one unit of power, ω in rad/s.
//
// What is exact here:
// - the synchronous frequency. Summing the equations, the coupling cancels by symmetry, so any phase-locked state
//   turns at Ω = Σ Pᵢ / Σ (Dᵢ + gᵢ) (with no restoring terms, Σ P / Σ D): a network of damped oscillators computes
//   this weighted average of its injections, and a step ΔP moves it by ΔP / Σ(Dᵢ + gᵢ);
// - two nodes: the difference δ = θ₁ − θ₂ locks where sin δ* = (P₁D₂ − P₂D₁)/((D₁ + D₂)K), so a locked state exists
//   exactly when K ≥ K_c = |P₁D₂ − P₂D₁|/(D₁ + D₂) (K_c = P for injections ±P and equal dampings);
// - the locked states of any network, by Newton's method on the power-flow equations from the linear (DC)
//   estimate, and their linear stability from the weighted Laplacian Lᵢⱼ = −Kᵢⱼ cos(θᵢ* − θⱼ*): the eigenvalues of
//   the 2N × 2N linearisation (one zero from the phases' common rotation). For Mᵢ = M and Dᵢ = D they are
//   s = (−D ± √(D² − 4Mλ_k))/(2M) over the Laplacian's eigenvalues λ_k;
// - the test of Dörfler, Chertkov and Bullo (2013, PNAS 110, 2005–2010): a locked state with every edge's
//   |θᵢ − θⱼ| ≤ γ < π/2 exists when ‖Bᵀ L₀† (P − DΩ)‖_∞ ≤ sin γ, L₀ the Laplacian of K; on a tree the quantity is
//   exactly max |sin(θᵢ* − θⱼ*)|, so the test is necessary and sufficient there; on other graphs it is a test,
//   not a theorem (they show it exact for some families and accurate statistically);
// - the aggregate model. The centre-of-inertia frequency ω̄ = Σ Mᵢωᵢ / Σ Mᵢ obeys M ω̄' = ΣP − Σ Dᵢωᵢ + Σ pᵢ;
//   when Dᵢ/Mᵢ, gᵢ/Mᵢ and Tᵢ are uniform this is exactly M ω̄' = ΔP − D ω̄ + p, T p' = −p − g ω̄ with M = ΣMᵢ,
//   D = ΣDᵢ, g = Σgᵢ. Its response to a step ΔP from rest has, in closed form: the rate of change at once ΔP/M,
//   the steady deviation ΔP/(D + g), and the extreme (the nadir after a loss) and its time, from the two roots of
//   M T s² + (M + D T) s + D + g = 0 (the low-order system frequency response model of Anderson and Mirheydar
//   1990, IEEE Trans. Power Syst. 5, 720–729, with its reheat stage left out). With g = 0 the response is
//   (ΔP/D)(1 − e^{−Dt/M}) and has no nadir.
//
// The integrator is calx-free: the classical Runge–Kutta step of flows.hpp on the state (θ, ω, p).
//
// Limits: lossless lines (no conductances, no reactive power or voltages), constant injections between steps the
// caller makes; a restoring term without saturation or dead band; the aggregate's closed forms only under the
// uniform ratios stated. Checks: tests/check_inertial_oscillators.cpp.
#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/linalg/dense.hpp>
#include <calx/linalg/eigenvalues.hpp>

#include "flows.hpp"

namespace physis::dynamics {

struct InertialOscillators {
  std::vector<double> inertia, damping, power;  // Mᵢ, Dᵢ, Pᵢ
  calx::linalg::Matrix coupling;                // K, symmetric, zero diagonal
  std::vector<double> gain, lag;                // gᵢ, Tᵢ of the restoring terms; empty for none

  std::size_t size() const { return inertia.size(); }

  void validate() const {
    const std::size_t n = size();
    if (n < 1 || damping.size() != n || power.size() != n || coupling.n != n) throw std::invalid_argument("physis::dynamics::InertialOscillators: one inertia, damping and injection per node, and an N × N coupling");
    if (!gain.empty() && (gain.size() != n || lag.size() != n)) throw std::invalid_argument("physis::dynamics::InertialOscillators: one gain and one lag per node, or none");
    for (std::size_t i = 0; i < n; i++) {
      if (!(inertia[i] > 0) || !(damping[i] > 0)) throw std::invalid_argument("physis::dynamics::InertialOscillators: positive inertias and dampings");
      if (!gain.empty() && (gain[i] < 0 || (gain[i] > 0 && !(lag[i] > 0)))) throw std::invalid_argument("physis::dynamics::InertialOscillators: non-negative gains, positive lags");
      for (std::size_t j = 0; j < n; j++)
        if (coupling(i, j) < 0 || coupling(i, j) != coupling(j, i) || (i == j && coupling(i, j) != 0)) throw std::invalid_argument("physis::dynamics::InertialOscillators: a symmetric, non-negative coupling with zero diagonal");
    }
  }

  bool restoring() const { return !gain.empty(); }

  // The state (θ₁…θ_N, ω₁…ω_N, p₁…p_N).
  State rest() const { return State(3 * size(), 0.0); }

  void operator()(double, const State& x, State& dx) const {
    const std::size_t n = size();
    for (std::size_t i = 0; i < n; i++) {
      double s = 0;
      for (std::size_t j = 0; j < n; j++)
        if (coupling(i, j) != 0) s += coupling(i, j) * std::sin(x[i] - x[j]);
      const double p = x[2 * n + i];
      dx[i] = x[n + i];
      dx[n + i] = (power[i] + p - damping[i] * x[n + i] - s) / inertia[i];
      dx[2 * n + i] = restoring() && gain[i] > 0 ? (-p - gain[i] * x[n + i]) / lag[i] : 0.0;
    }
  }

  double total_inertia() const {
    double m = 0;
    for (double v : inertia) m += v;
    return m;
  }
  double total_damping() const {
    double d = 0;
    for (double v : damping) d += v;
    return d;
  }
  double total_gain() const {
    double g = 0;
    for (double v : gain) g += v;
    return g;
  }
  // Ω = Σ P / Σ (D + g), the frequency of every locked state.
  double synchronous_frequency() const {
    double p = 0;
    for (double v : power) p += v;
    return p / (total_damping() + total_gain());
  }
  // The centre-of-inertia frequency of a state.
  double centre_frequency(const State& x) const {
    const std::size_t n = size();
    double s = 0;
    for (std::size_t i = 0; i < n; i++) s += inertia[i] * x[n + i];
    return s / total_inertia();
  }
};

// Two nodes: the locked difference and the critical coupling.
inline double two_node_critical_coupling(double P1, double P2, double D1, double D2) { return std::fabs(P1 * D2 - P2 * D1) / (D1 + D2); }
// δ* = asin((P₁D₂ − P₂D₁)/((D₁ + D₂)K)), the stable one (|δ*| ≤ π/2); NaN when K < K_c.
inline double two_node_locked_difference(double P1, double P2, double D1, double D2, double K) {
  const double s = (P1 * D2 - P2 * D1) / ((D1 + D2) * K);
  return std::fabs(s) <= 1 ? std::asin(s) : std::numeric_limits<double>::quiet_NaN();
}

// The weighted Laplacian with weights Kᵢⱼ cos(θᵢ − θⱼ) (θ empty: the weights Kᵢⱼ).
inline calx::linalg::Matrix weighted_laplacian(const calx::linalg::Matrix& K, const std::vector<double>& theta = {}) {
  const std::size_t n = K.n;
  calx::linalg::Matrix L(n);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) {
      if (i == j || K(i, j) == 0) continue;
      const double w = K(i, j) * (theta.empty() ? 1.0 : std::cos(theta[i] - theta[j]));
      L(i, j) -= w;
      L(i, i) += w;
    }
  return L;
}

// L† of a connected graph's Laplacian, (L + J/N)⁻¹ − J/N with J the matrix of ones.
inline calx::linalg::Matrix laplacian_pseudoinverse(const calx::linalg::Matrix& L) {
  const std::size_t n = L.n;
  calx::linalg::Matrix A = L, J(n);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) A(i, j) += 1.0 / static_cast<double>(n), J(i, j) = 1.0 / static_cast<double>(n);
  return calx::linalg::solve(A, calx::linalg::Matrix::identity(n)) - J;
}

// ‖Bᵀ L₀† (P − DΩ)‖_∞ over the edges (Kᵢⱼ > 0): Dörfler, Chertkov and Bullo's measure of the network's stress.
inline double synchronisation_stress(const InertialOscillators& net) {
  net.validate();
  const std::size_t n = net.size();
  const double W = net.synchronous_frequency();
  std::vector<double> q(n);
  for (std::size_t i = 0; i < n; i++) q[i] = net.power[i] - (net.damping[i] + (net.restoring() ? net.gain[i] : 0.0)) * W;
  const auto Lp = laplacian_pseudoinverse(weighted_laplacian(net.coupling));
  std::vector<double> th(n, 0.0);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) th[i] += Lp(i, j) * q[j];
  double worst = 0;
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = i + 1; j < n; j++)
      if (net.coupling(i, j) > 0) worst = std::max(worst, std::fabs(th[i] - th[j]));
  return worst;
}

struct LockedState {
  std::vector<double> theta;  // θ* with θ₁* = 0
  double frequency = 0;       // Ω
  double residual = 0;        // the largest |power-flow residual|
  bool converged = false;
};

// A locked state by Newton's method on Pᵢ − (Dᵢ + gᵢ)Ω = Σⱼ Kᵢⱼ sin(θᵢ − θⱼ), from the linear estimate L₀†(P − DΩ).
inline LockedState locked_state(const InertialOscillators& net, int max_iterations = 50, double tolerance = 1e-13) {
  net.validate();
  const std::size_t n = net.size();
  LockedState out;
  out.frequency = net.synchronous_frequency();
  std::vector<double> q(n);
  for (std::size_t i = 0; i < n; i++) q[i] = net.power[i] - (net.damping[i] + (net.restoring() ? net.gain[i] : 0.0)) * out.frequency;
  const auto Lp = laplacian_pseudoinverse(weighted_laplacian(net.coupling));
  std::vector<double> th(n, 0.0);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) th[i] += Lp(i, j) * q[j];
  for (std::size_t i = n; i-- > 0;) th[i] -= th[0];
  auto residual = [&](const std::vector<double>& t, std::vector<double>& r) {
    double worst = 0;
    for (std::size_t i = 0; i < n; i++) {
      double s = 0;
      for (std::size_t j = 0; j < n; j++)
        if (net.coupling(i, j) != 0) s += net.coupling(i, j) * std::sin(t[i] - t[j]);
      r[i] = q[i] - s;
      worst = std::max(worst, std::fabs(r[i]));
    }
    return worst;
  };
  std::vector<double> r(n);
  out.residual = residual(th, r);
  for (int it = 0; it < max_iterations && out.residual > tolerance && n > 1; it++) {
    const auto L = weighted_laplacian(net.coupling, th);
    calx::linalg::Matrix A(n - 1), b(n - 1);
    for (std::size_t i = 1; i < n; i++) {
      for (std::size_t k = 1; k < n; k++) A(i - 1, k - 1) = L(i, k);
      b(i - 1, 0) = r[i];
    }
    const auto dx = calx::linalg::solve(A, b);
    for (std::size_t i = 1; i < n; i++) th[i] += dx(i - 1, 0);
    out.residual = residual(th, r);
  }
  out.theta = th;
  out.converged = out.residual <= std::max(tolerance, 1e-10);
  return out;
}

// The eigenvalues of the linearisation about a locked state, without the restoring terms' states when there are
// none: the 2N × 2N matrix [[0, I], [−M⁻¹L, −M⁻¹D]] (3N × 3N with them).
inline std::vector<std::complex<double>> linear_spectrum(const InertialOscillators& net, const std::vector<double>& theta) {
  net.validate();
  const std::size_t n = net.size(), m = net.restoring() ? 3 * n : 2 * n;
  const auto L = weighted_laplacian(net.coupling, theta);
  calx::linalg::Matrix J(m);
  for (std::size_t i = 0; i < n; i++) {
    J(i, n + i) = 1;
    for (std::size_t k = 0; k < n; k++) J(n + i, k) = -L(i, k) / net.inertia[i];
    J(n + i, n + i) = -net.damping[i] / net.inertia[i];
    if (net.restoring()) {
      J(n + i, 2 * n + i) = 1 / net.inertia[i];
      if (net.gain[i] > 0) {
        J(2 * n + i, n + i) = -net.gain[i] / net.lag[i];
        J(2 * n + i, 2 * n + i) = -1 / net.lag[i];
      } else {
        J(2 * n + i, 2 * n + i) = -1;  // an unused state, decaying on its own
      }
    }
  }
  return calx::linalg::eigenvalues(J);
}

// The largest real part among the eigenvalues other than the rotation's zero (the one of least modulus).
inline double stability_margin(const std::vector<std::complex<double>>& spectrum) {
  std::size_t zero = 0;
  for (std::size_t k = 1; k < spectrum.size(); k++)
    if (std::abs(spectrum[k]) < std::abs(spectrum[zero])) zero = k;
  double worst = -std::numeric_limits<double>::infinity();
  for (std::size_t k = 0; k < spectrum.size(); k++)
    if (k != zero) worst = std::max(worst, spectrum[k].real());
  return worst;
}

// The aggregate model M ω' = ΔP − D ω + p, T p' = −p − g ω, from rest, in closed form.
class AggregateResponse {
 public:
  // g = 0 (or T = 0) for no restoring term.
  AggregateResponse(double M, double D, double step, double g = 0, double T = 0) : M_(M), D_(D), dP_(step), g_(g), T_(T) {
    if (!(M > 0) || !(D > 0) || g < 0 || (g > 0 && !(T > 0))) throw std::invalid_argument("physis::dynamics::AggregateResponse: positive inertia and damping, a non-negative gain with a positive lag");
    if (g > 0) {
      // M T s² + (M + D T) s + (D + g) = 0.
      const double a = M * T, b = M + D * T, c = D + g;
      const std::complex<double> disc = std::sqrt(std::complex<double>(b * b - 4 * a * c, 0));
      s1_ = (-b + disc) / (2 * a), s2_ = (-b - disc) / (2 * a);
      if (std::abs(s1_ - s2_) < 1e-12 * std::abs(s1_)) s1_ *= 1 + 1e-9, s2_ *= 1 - 1e-9;  // a double root, split
      const std::complex<double> wss = steady_deviation();
      c1_ = (dP_ / M + s2_ * wss) / (s1_ - s2_);
      c2_ = -wss - c1_;
    }
  }
  double initial_rate() const { return dP_ / M_; }                // ω'(0)
  double steady_deviation() const { return dP_ / (D_ + g_); }    // ω(∞)
  double deviation(double t) const {
    if (g_ == 0) return dP_ / D_ * (1 - std::exp(-D_ * t / M_));
    return steady_deviation() + (c1_ * std::exp(s1_ * t) + c2_ * std::exp(s2_ * t)).real();
  }
  // The time of the first extreme after t = 0 (infinity when the response is monotone) and the deviation there.
  double extreme_time() const {
    if (g_ == 0) return std::numeric_limits<double>::infinity();
    const std::complex<double> a = s1_ * c1_, b = s2_ * c2_;
    if (std::fabs(s1_.imag()) > 0) {
      // ω'(t) = 2|a| e^{σt} cos(ω_d t + φ), φ = arg a.
      const double wd = std::fabs(s1_.imag()), phi = std::arg(s1_.imag() > 0 ? a : b);
      double t = (std::numbers::pi / 2 - phi) / wd;
      while (t <= 0) t += std::numbers::pi / wd;
      while (t - std::numbers::pi / wd > 0) t -= std::numbers::pi / wd;
      return t;
    }
    const double ratio = (-b / a).real();
    if (!(ratio > 0)) return std::numeric_limits<double>::infinity();
    const double t = std::log(ratio) / (s1_ - s2_).real();
    return t > 0 ? t : std::numeric_limits<double>::infinity();
  }
  double extreme() const {
    const double t = extreme_time();
    return std::isfinite(t) ? deviation(t) : steady_deviation();
  }
  std::complex<double> root(int k) const { return k == 0 ? s1_ : s2_; }

 private:
  double M_, D_, dP_, g_, T_;
  std::complex<double> s1_{0, 0}, s2_{0, 0}, c1_{0, 0}, c2_{0, 0};
};

}  // namespace physis::dynamics
