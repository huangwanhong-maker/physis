// Networks of phase oscillators with arbitrary coupling matrices, first-harmonic bias and sub-harmonic injection
// locking: the phase model of oscillator Ising and Potts machines (provisional; added for the physical-computing
// domain's analogue family, ADR 0076).
//
// The model. N oscillators near a common frequency ω₀, written in the frame rotating at ω₀ so that θ_i is each one's
// phase relative to the reference; weakly coupled and injected with a signal at m ω₀, their phases obey, after
// averaging over the fast carrier (Kuramoto 1984, Chemical Oscillations, Waves, and Turbulence, ch. 5; for the
// injection, Adler 1946, Proc. IRE 34, 351, and Wang and Roychowdhury 2019, UCNC, LNCS 11493, 232):
//
//   θ_i' = ω_i − K Σ_j J_ij sin(θ_i − θ_j) − K_h h_i sin θ_i − K_s(t) sin(m θ_i) + √(2D) ξ_i(t),
//
// with ω_i each oscillator's detuning from ω₀ (rad/s), J the coupling matrix, K its scale (1/s), h_i a bias
// coupled at K_h (a coupling to a reference oscillator held at phase 0), K_s the strength of the injection of
// order m, D the phase diffusion of white noise ξ (rad²/s). kuramoto.hpp is the case m-injection-free with
// J = A or J = 1/N; this header adds the bias, the injection and its ramp, and the noise.
//
// The Lyapunov function. When the detunings vanish and J is symmetric, the noiseless flow is the gradient flow
// θ' = −∇E of
//
//   E(θ) = −(K/2) Σ_{i,j} J_ij cos(θ_i − θ_j) − K_h Σ_i h_i cos θ_i − (K_s/m) Σ_i cos(m θ_i),
//
// so dE/dt = −|θ'|² ≤ 0 at constant K_s: E never rises, there are no cycles, and every trajectory goes to the set of
// equilibria (Wang and Roychowdhury 2019; the monograph's ch. 37, its theorem on Lyapunov minimisation). With
// m = 2 every configuration θ ∈ {0, π}^N is an equilibrium; writing s_i = cos θ_i, E = K H(s) − N K_s/2 when
// K_h = K, H(s) = −½ Σ J_ij s_i s_j − Σ h_i s_i the Ising energy; the Hessian of E there is
//   ∂²E/∂θ_i² = K Σ_l J_il s_i s_l + K_h h_i s_i + m K_s,  ∂²E/∂θ_i∂θ_j = −K J_ij s_i s_j,
// so that, by Gershgorin's theorem, every vertex is a strict local minimum once m K_s > 2 K D_max with
// D_max = max_i (Σ_j |J_ij| + |h_i|) (K_h = K, m = 2: K_s > K D_max), and the flow then freezes wherever it starts
// near a vertex. A ramp of K_s from 0 lets the coupling order the phases before the injection binarises them.
//
// The injection alone (Adler's equation). A single oscillator, θ' = ω − K_s sin(mθ), locks at
// θ* = arcsin(ω/K_s)/m when |ω| ≤ K_s, and otherwise slips with mean frequency √(ω² − K_s²) (Adler 1946).
// With noise and no detuning its stationary law is ∝ exp((K_s/(mD)) cos mθ) (a von Mises law on mθ), whose
// ⟨cos mθ⟩ = I₁(κ)/I₀(κ), κ = K_s/(mD).
//
// Integration: the noiseless flow is a field for flows.hpp's integrate() (classical Runge–Kutta, error O(h⁴));
// noisy_step() is Euler and Maruyama's step (weak order 1) with draws from calx's keyed streams.
// Limits: phases only (the amplitudes are slaved); couplings of first harmonic only; the averaging that gives the
// model holds for weak coupling and injection (K, K_s ≪ ω₀). Checks: tests/check_phase_oscillators.cpp.
#pragma once

#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/linalg/dense.hpp>
#include <calx/random/stream.hpp>

#include "flows.hpp"

namespace physis::dynamics {

struct PhaseNetwork {
  std::vector<double> detuning;     // ω_i, rad/s; empty for none
  calx::linalg::Matrix couplings;   // J
  double coupling = 1;              // K, 1/s
  std::vector<double> bias;         // h_i; empty for none
  double bias_coupling = 0;         // K_h, 1/s
  unsigned harmonic = 2;            // m, the order of the injection
  double injection = 0;             // K_s at the end of the ramp, 1/s
  double injection_start = 0;       // K_s at t = 0
  double ramp_time = 0;             // s; 0 for a constant injection

  std::size_t size() const { return couplings.n; }
  double injection_at(double t) const {
    if (ramp_time <= 0 || t >= ramp_time) return injection;
    return injection_start + (injection - injection_start) * (t > 0 ? t / ramp_time : 0.0);
  }
  void validate() const {
    const std::size_t n = size();
    if (n == 0 || (!detuning.empty() && detuning.size() != n) || (!bias.empty() && bias.size() != n) || harmonic == 0)
      throw std::invalid_argument("physis::dynamics::PhaseNetwork: one detuning and one bias per oscillator (or none), a harmonic m ≥ 1");
  }
  // The noiseless field at time t.
  // Σ_j J_ij sin(θ_i − θ_j) = sin θ_i Σ_j J_ij cos θ_j − cos θ_i Σ_j J_ij sin θ_j: 2N sines and cosines, not N².
  void operator()(double t, const State& th, State& d) const {
    const std::size_t n = size();
    const double ks = injection_at(t);
    thread_local std::vector<double> sn, cs;  // scratch, kept between calls to spare an allocation per evaluation
    sn.resize(n), cs.resize(n);
    for (std::size_t j = 0; j < n; j++) sn[j] = std::sin(th[j]), cs[j] = std::cos(th[j]);
    for (std::size_t i = 0; i < n; i++) {
      double sc = 0, ss = 0;
      for (std::size_t j = 0; j < n; j++) sc += couplings(i, j) * cs[j], ss += couplings(i, j) * sn[j];
      const double c = sn[i] * sc - cs[i] * ss;
      d[i] = (detuning.empty() ? 0.0 : detuning[i]) - coupling * c - ks * std::sin(harmonic * th[i]);
      if (!bias.empty()) d[i] -= bias_coupling * bias[i] * sn[i];
    }
  }
  // E at injection K_s(t); a Lyapunov function when the detunings vanish and J is symmetric.
  double lyapunov(const State& th, double t = std::numeric_limits<double>::infinity()) const {
    const std::size_t n = size();
    const double ks = injection_at(t);
    double e = 0;
    for (std::size_t i = 0; i < n; i++) {
      for (std::size_t j = 0; j < n; j++) e -= 0.5 * coupling * couplings(i, j) * std::cos(th[i] - th[j]);
      if (!bias.empty()) e -= bias_coupling * bias[i] * std::cos(th[i]);
      e -= ks / harmonic * std::cos(harmonic * th[i]);
    }
    return e;
  }
  bool is_gradient() const {
    for (double w : detuning)
      if (w != 0) return false;
    for (std::size_t i = 0; i < size(); i++)
      for (std::size_t j = 0; j < i; j++)
        if (couplings(i, j) != couplings(j, i)) return false;
    return true;
  }
};

// s_i = +1 where cos θ_i ≥ 0, −1 elsewhere: the phases read as spins.
inline std::vector<int> binarise(const State& th) {
  std::vector<int> s(th.size());
  for (std::size_t i = 0; i < th.size(); i++) s[i] = std::cos(th[i]) >= 0 ? 1 : -1;
  return s;
}
// The index k ∈ {0, …, m − 1} of the locking phase 2πk/m nearest each θ_i.
inline std::vector<unsigned> discretise(const State& th, unsigned m) {
  std::vector<unsigned> k(th.size());
  for (std::size_t i = 0; i < th.size(); i++) {
    const double x = std::remainder(th[i], 2 * std::numbers::pi);
    long r = std::lround(x * m / (2 * std::numbers::pi));
    r %= static_cast<long>(m);
    if (r < 0) r += m;
    k[i] = static_cast<unsigned>(r);
  }
  return k;
}
// The largest distance of a phase from its nearest locking phase (rad).
inline double distance_to_lock(const State& th, unsigned m) {
  double worst = 0;
  const double step = 2 * std::numbers::pi / m;
  for (double t : th) worst = std::max(worst, std::fabs(std::remainder(t, step)));
  return worst;
}
// The phases of a spin configuration: 0 for +1, π for −1.
inline State phases_of(const std::vector<int>& s) {
  State th(s.size());
  for (std::size_t i = 0; i < s.size(); i++) th[i] = s[i] > 0 ? 0.0 : std::numbers::pi;
  return th;
}

// The Hessian of E at the vertex of the spins s (m = 2 or any m: θ_i ∈ {0, π} are equilibria for even m).
inline calx::linalg::Matrix vertex_hessian(const PhaseNetwork& net, const std::vector<int>& s, double t = std::numeric_limits<double>::infinity()) {
  const std::size_t n = net.size();
  const double ks = net.injection_at(t);
  calx::linalg::Matrix H(n);
  for (std::size_t i = 0; i < n; i++) {
    double d = ks * net.harmonic * std::cos(net.harmonic * (s[i] > 0 ? 0.0 : std::numbers::pi));
    for (std::size_t l = 0; l < n; l++) d += net.coupling * net.couplings(i, l) * s[i] * s[l];
    if (!net.bias.empty()) d += net.bias_coupling * net.bias[i] * s[i];
    H(i, i) = d;
    for (std::size_t j = 0; j < n; j++)
      if (j != i) H(i, j) = -net.coupling * net.couplings(i, j) * s[i] * s[j];
  }
  return H;
}

// The Hessian of E at any phases θ (the negative of the field's Jacobian):
//   ∂²E/∂θ_i² = K Σ_l J_il cos(θ_i − θ_l) + K_h h_i cos θ_i + m K_s cos(m θ_i),  ∂²E/∂θ_i∂θ_j = −K J_ij cos(θ_i − θ_j).
inline calx::linalg::Matrix phase_hessian(const PhaseNetwork& net, const State& th, double t = std::numeric_limits<double>::infinity()) {
  const std::size_t n = net.size();
  const double ks = net.injection_at(t);
  calx::linalg::Matrix H(n);
  for (std::size_t i = 0; i < n; i++) {
    double d = ks * net.harmonic * std::cos(net.harmonic * th[i]);
    for (std::size_t l = 0; l < n; l++)
      if (l != i) {
        const double c = net.coupling * net.couplings(i, l) * std::cos(th[i] - th[l]);
        d += c;
        H(i, l) = -c;
      }
    if (!net.bias.empty()) d += net.bias_coupling * net.bias[i] * std::cos(th[i]);
    H(i, i) = d;
  }
  return H;
}

// The equilibrium of the noiseless field near θ₀ (detunings included), by Newton's method on the field with the
// Jacobian −phase_hessian; converged when the largest component of a Newton step falls below `tolerance` (rad), the
// step applied. Throws if it does not converge in `iterations` steps (a singular Hessian or a start outside the basin
// of Newton's method).
inline State equilibrium_near(const PhaseNetwork& net, State th, double t = std::numeric_limits<double>::infinity(), double tolerance = 1e-13,
                              int iterations = 50) {
  const std::size_t n = net.size();
  State f(n);
  for (int k = 0; k < iterations; k++) {
    net(t, th, f);
    calx::linalg::Matrix rhs(n);
    for (std::size_t i = 0; i < n; i++) rhs(i, 0) = f[i];
    const calx::linalg::Matrix step = calx::linalg::solve(phase_hessian(net, th, t), rhs);  // f(θ + δ) ≈ f − H δ = 0
    double worst = 0;
    for (std::size_t i = 0; i < n; i++) th[i] += step(i, 0), worst = std::max(worst, std::fabs(step(i, 0)));
    if (worst < tolerance) return th;
  }
  throw std::runtime_error("physis::dynamics::equilibrium_near: Newton's method did not converge");
}

// One Euler–Maruyama step with phase diffusion D (rad²/s).
inline void noisy_step(const PhaseNetwork& net, double t, State& th, double h, double diffusion, calx::random::Stream& rng) {
  thread_local State d;
  d.resize(th.size());
  net(t, th, d);
  const double s = std::sqrt(2 * diffusion * h);
  for (std::size_t i = 0; i < th.size(); i++) th[i] += h * d[i] + s * rng.normal();
}

// Adler's equation θ' = ω − K_s sin(mθ): the locked phase (|ω| ≤ K_s) and the slip frequency (|ω| > K_s).
inline double adler_locked_phase(double detuning, double injection, unsigned m) {
  if (std::fabs(detuning) > injection) throw std::invalid_argument("physis::dynamics::adler_locked_phase: |ω| ≤ K_s");
  return std::asin(detuning / injection) / m;
}
inline double adler_slip_frequency(double detuning, double injection) {
  return std::fabs(detuning) > injection ? std::sqrt(detuning * detuning - injection * injection) : 0.0;
}

}  // namespace physis::dynamics
