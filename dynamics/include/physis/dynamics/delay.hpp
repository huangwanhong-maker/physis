// Delay differential equations with one constant delay, by the method of steps.
//
// x'(t) = f(t, x(t), x(t − τ)) for x ∈ ℝⁿ, with a history x(t) = φ(t) on [−τ, 0]. The state of such a system is
// the whole stretch of its path over the last delay, a function, so that one scalar equation holds
// infinitely many modes. The method of steps (Bellman and Cooke 1963, Differential-Difference Equations, ch. 3)
// reads the equation on [kτ, (k + 1)τ] as an ordinary one whose delayed term is already known from the stretch
// before; the solution is smooth inside each stretch and gains one more continuous derivative at each
// breakpoint kτ.
//
// The integrator. The step is h = τ/m for a whole m, so that every breakpoint is a grid point and no step
// straddles one. Each step is the classical Runge–Kutta step; the delayed state it needs at t − τ and
// t + h − τ is a stored grid value, and at t + h/2 − τ it is the cubic Hermite interpolant of the stored values
// and derivatives at the two grid points about it, x_mid = (x₀ + x₁)/2 + h (x₀' − x₁')/8, whose error is
// h⁴ x''''/384. The global error is O(h⁴) wherever the solution is four times differentiable on each stretch
// (checked). Before t = τ the history function is called directly. Only the last m + 1 grid values are kept.
//
// The linear equation x' = a x + b x(t − τ) has the characteristic equation λ = a + b e^{−λτ}. Its zero solution
// loses stability by a pair of roots ±iω crossing the axis where a + b cos ωτ = 0 and ω = −b sin ωτ, that is
// ω = a tan(ωτ), b = −√(a² + ω²) (Hayes 1950, J. London Math. Soc. 25, 226–232, whose theorem gives the whole
// region); hopf_frequency() and hopf_gain() give the first such crossing for a ≤ 0 (ω τ in [π/2, π)), and
// characteristic_root() any root by Newton's method from a guess. For a = 0 the crossing is at b = −π/(2τ).
//
// Limits: one constant delay (several, or a delay that depends on the state, are not handled); explicit, so a
// stiff instantaneous part needs a small step; the history must be consistent with the smoothness claimed.
//
// Checks: tests/check_delay.cpp.
#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <functional>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include <calx/solvers/roots.hpp>

#include <physis/dynamics/flows.hpp>

namespace physis::dynamics {

// x'(t) = f(t, x(t), x(t − τ)): F is callable as f(t, x, x_delayed, dx), writing dx.
template <class F>
class DelayIntegrator {
 public:
  using History = std::function<void(double, State&)>;  // φ(t, x) for t ≤ 0, writing x

  DelayIntegrator(F f, std::size_t dimension, double delay, std::size_t steps_per_delay, History history)
      : f_(std::move(f)), n_(dimension), tau_(delay), m_(steps_per_delay), h_(delay / static_cast<double>(steps_per_delay)), history_(std::move(history)),
        x_(dimension), ring_x_((steps_per_delay + 1) * dimension), ring_d_((steps_per_delay + 1) * dimension) {
    if (dimension == 0 || !(delay > 0) || steps_per_delay == 0) throw std::invalid_argument("physis::dynamics::DelayIntegrator: a dimension, a positive delay and at least one step per delay");
    history_(0.0, x_);
    State xd(n_), dx(n_);
    history_(-tau_, xd);
    f_(0.0, static_cast<const State&>(x_), static_cast<const State&>(xd), dx);
    store(0, x_, dx);
  }

  double time() const { return static_cast<double>(k_) * h_; }
  double step_size() const { return h_; }
  double delay() const { return tau_; }
  std::size_t steps() const { return k_; }
  const State& state() const { return x_; }

  // The state at grid step j (k − m ≤ j ≤ k), as stored.
  State stored(std::size_t j) const {
    if (j > k_ || j + m_ < k_) throw std::out_of_range("physis::dynamics::DelayIntegrator::stored: within the last delay");
    const double* p = &ring_x_[(j % (m_ + 1)) * n_];
    return State(p, p + n_);
  }

  void step() {
    const double t = time();
    State d0(n_), dm(n_), d1(n_);
    delayed_grid(k_, d0);          // x(t − τ)
    delayed_grid(k_ + 1, d1);      // x(t + h − τ)
    delayed_mid(k_, dm);           // x(t + h/2 − τ)
    State k1(n_), k2(n_), k3(n_), k4(n_), y(n_);
    f_(t, static_cast<const State&>(x_), static_cast<const State&>(d0), k1);
    for (std::size_t i = 0; i < n_; i++) y[i] = x_[i] + 0.5 * h_ * k1[i];
    f_(t + 0.5 * h_, static_cast<const State&>(y), static_cast<const State&>(dm), k2);
    for (std::size_t i = 0; i < n_; i++) y[i] = x_[i] + 0.5 * h_ * k2[i];
    f_(t + 0.5 * h_, static_cast<const State&>(y), static_cast<const State&>(dm), k3);
    for (std::size_t i = 0; i < n_; i++) y[i] = x_[i] + h_ * k3[i];
    f_(t + h_, static_cast<const State&>(y), static_cast<const State&>(d1), k4);
    for (std::size_t i = 0; i < n_; i++) x_[i] += h_ / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
    k_++;
    f_(time(), static_cast<const State&>(x_), static_cast<const State&>(d1), k1);  // the derivative at the new grid point
    store(k_, x_, k1);
  }
  // Whole steps: the nearest number to duration / h, and at least one.
  void advance(double duration) {
    const auto steps = static_cast<std::size_t>(std::max(1.0, std::round(duration / h_)));
    for (std::size_t s = 0; s < steps; s++) step();
  }
  // Replaces the present state (an impulse, a reset by an event); its derivative is evaluated afresh.
  void set_state(const State& x) {
    if (x.size() != n_) throw std::invalid_argument("physis::dynamics::DelayIntegrator::set_state: the dimension");
    x_ = x;
    State d(n_), dx(n_);
    delayed_grid(k_, d);
    f_(time(), static_cast<const State&>(x_), static_cast<const State&>(d), dx);
    store(k_, x_, dx);
  }

 private:
  void store(std::size_t j, const State& x, const State& d) {
    const std::size_t at = (j % (m_ + 1)) * n_;
    for (std::size_t i = 0; i < n_; i++) ring_x_[at + i] = x[i], ring_d_[at + i] = d[i];
  }
  // x at grid step j − m, from the history when that is before 0.
  void delayed_grid(std::size_t j, State& out) const {
    if (j < m_) {
      history_((static_cast<double>(j) - static_cast<double>(m_)) * h_, out);
      return;
    }
    const std::size_t at = ((j - m_) % (m_ + 1)) * n_;
    for (std::size_t i = 0; i < n_; i++) out[i] = ring_x_[at + i];
  }
  // x at the midpoint between grid steps j − m and j + 1 − m.
  void delayed_mid(std::size_t j, State& out) const {
    if (j < m_) {
      history_((static_cast<double>(j) + 0.5 - static_cast<double>(m_)) * h_, out);
      return;
    }
    const std::size_t a = ((j - m_) % (m_ + 1)) * n_, b = ((j + 1 - m_) % (m_ + 1)) * n_;
    for (std::size_t i = 0; i < n_; i++) out[i] = 0.5 * (ring_x_[a + i] + ring_x_[b + i]) + h_ / 8 * (ring_d_[a + i] - ring_d_[b + i]);
  }

  F f_;
  std::size_t n_;
  double tau_;
  std::size_t m_;
  double h_;
  History history_;
  State x_;
  std::vector<double> ring_x_, ring_d_;
  std::size_t k_ = 0;
};

// A constant history φ(t) = x0.
inline std::function<void(double, State&)> constant_history(State x0) {
  return [x0 = std::move(x0)](double, State& x) { x = x0; };
}

// The linear delay equation x' = a x + b x(t − τ).

// The frequency ω of the first pair of roots ±iω on the axis, for a ≤ 0: the root of ω = a tan(ωτ) with
// ωτ in [π/2, π) (π/(2τ) at a = 0).
inline double hopf_frequency(double a, double tau) {
  if (!(tau > 0) || a > 0) throw std::invalid_argument("physis::dynamics::hopf_frequency: a positive delay and a ≤ 0");
  if (a == 0) return std::numbers::pi / (2 * tau);
  // g(θ) = θ cos θ − aτ sin θ on θ = ωτ ∈ (π/2, π): g(π/2) = −aτ > 0, g(π) = −π < 0.
  const double at = a * tau;
  const auto r = calx::solvers::brent([at](double th) { return th * std::cos(th) - at * std::sin(th); }, std::numbers::pi / 2, std::numbers::pi, 1e-15);
  return r.x / tau;
}
// The delayed gain b < 0 at that crossing: the zero solution is stable for hopf_gain < b < −a.
inline double hopf_gain(double a, double tau) {
  const double w = hopf_frequency(a, tau);
  return -std::sqrt(a * a + w * w);
}
// A root of λ = a + b e^{−λτ} by Newton's method from a guess; throws when it does not converge.
inline std::complex<double> characteristic_root(double a, double b, double tau, std::complex<double> guess, int max_iterations = 100) {
  std::complex<double> l = guess;
  for (int it = 0; it < max_iterations; it++) {
    const std::complex<double> e = b * std::exp(-l * tau);
    const std::complex<double> g = l - a - e, dg = 1.0 + tau * e;
    const std::complex<double> step = g / dg;
    l -= step;
    if (std::abs(step) <= 1e-15 * (1 + std::abs(l))) return l;
  }
  throw std::runtime_error("physis::dynamics::characteristic_root: Newton's method did not converge");
}

}  // namespace physis::dynamics
