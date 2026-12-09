// The elimination of fast variables from nonlinear kinetics: the slow manifold of a fast–slow system, the
// reduced (quasi-steady-state) equation of Tikhonov's theorem, and its first correction in the small ratio of
// time scales — for Michaelis and Menten's enzyme among others. The linear case, with its memory, is
// dynamics/elimination.hpp; this is the nonlinear, Markovian one.
//
// The system (Tikhonov 1952, Mat. Sb. 31, 575; Fenichel 1979, J. Differential Equations 31, 53; Segel and
// Slemrod 1989, SIAM Rev. 31, 446). Slow variables x ∈ ℝᵐ and fast variables y ∈ ℝᵏ obey
//
//   x′ = f(x, y),   ε y′ = g(x, y),   0 < ε ≪ 1.
//
// Where g(x, y) = 0 has a root y = h₀(x) at which the fast Jacobian g_y is stable (every eigenvalue in the left
// half-plane), Tikhonov's theorem says that after an initial layer of duration O(ε |ln ε|) the solution stays
// within O(ε) of the reduced solution x′ = f(x, h₀(x)), y = h₀(x), on bounded intervals. Fenichel's theory gives
// an invariant slow manifold y = h(x, ε) = h₀(x) + ε h₁(x) + O(ε²) near it; substituting into ε y′ = g gives
// ε h₀′(x) f(x, h₀) = g_y h₁ ε + O(ε²), so that
//
//   h₁(x) = g_y⁻¹ (∂_x h₀) f(x, h₀(x)),   ∂_x h₀ = −g_y⁻¹ g_x,
//
// and the slow flow on the corrected manifold, x′ = f(x, h₀ + ε h₁), follows the full solution to O(ε²) after the
// layer (derived here; the standard computation of the invariance equation, e.g. Kuehn 2015, Multiple Time
// Scale Dynamics, §11).
//
// Michaelis–Menten (Michaelis and Menten 1913; Briggs and Haldane 1925; scaled after Segel and Slemrod 1989).
// E + S ⇌ C → E + P with rate constants k₁, k₋₁, k₂, enzyme e₀ and substrate s₀ at the start, K_M = (k₋₁ + k₂)/k₁.
// With x = s/s₀, y = c/c̄, c̄ = e₀ s₀/(s₀ + K_M), time in units of t_s = (s₀ + K_M)/(k₂ e₀), and
// ε = e₀/(s₀ + K_M) (Segel and Slemrod's small parameter, derived here from their scaling):
//
//   x′ = (k₁/k₂) [−(s₀ + K_M) x + (s₀ x + K_M − k₂/k₁) y],   ε y′ = (k₁/k₂)(s₀ + K_M) [(s₀ + K_M) x − (s₀ x + K_M) y].
//
// The slow manifold is y = (s₀ + K_M) x/(s₀ x + K_M), that is c = e₀ s/(K_M + s), and the reduced equation the
// Michaelis–Menten law ds/dt = −k₂ e₀ s/(K_M + s), whose solution is s(t) = K_M W((s₀/K_M) e^{(s₀ − k₂ e₀ t)/K_M}),
// W Lambert's function (Schnell and Mendoza 1997, J. Theor. Biol. 187, 207). The first correction, derived here:
// h₁(x) = (k₂/k₁) K_M (s₀ + K_M) x / (s₀ x + K_M)⁴.
//
// Numerics. h₀ by Newton's method on g(x, ·) = 0 from a guess; the Jacobians g_y, g_x by central differences
// (step δ(1 + |·|), δ = 10⁻⁶, error O(δ²)); the corrected manifold's h₀′ by central differences of h₀. The flows
// are stepped by the classical Runge–Kutta method (dynamics/flows.hpp's rk4_step), the full one with a step that
// resolves the fast time ε.
//
// Limits. The reduction holds where the fast Jacobian is stable and away from folds of the manifold (where g_y is
// singular the reduction fails, and Newton's method is refused); it does not hold for fast oscillations
// (averaging, not elimination, applies then). Checks: tests/check_timescales.cpp.

#pragma once

#include <cmath>
#include <complex>
#include <cstddef>
#include <functional>
#include <span>
#include <stdexcept>
#include <vector>

#include <calx/linalg/dense.hpp>
#include <calx/linalg/eigenvalues.hpp>

#include <physis/dynamics/flows.hpp>

namespace physis::chemistry {

class FastSlow {
 public:
  // field(x, y, out): writes f(x, y) (m values) or g(x, y) (k values).
  using Field = std::function<void(std::span<const double>, std::span<const double>, std::span<double>)>;

  FastSlow(std::size_t slow, std::size_t fast, Field f, Field g, double epsilon) : m_(slow), k_(fast), f_(std::move(f)), g_(std::move(g)), eps_(epsilon) {
    if (slow == 0 || fast == 0 || !(epsilon > 0)) throw std::invalid_argument("physis::chemistry::FastSlow: slow and fast variables, and ε > 0");
  }
  std::size_t slow() const { return m_; }
  std::size_t fast() const { return k_; }
  double epsilon() const { return eps_; }

  std::vector<double> f(std::span<const double> x, std::span<const double> y) const {
    std::vector<double> out(m_);
    f_(x, y, out);
    return out;
  }
  std::vector<double> g(std::span<const double> x, std::span<const double> y) const {
    std::vector<double> out(k_);
    g_(x, y, out);
    return out;
  }

  // g_y (k × k) and g_x (k × m, stored in a k × max(k, m) square's first m columns) by central differences.
  calx::linalg::Matrix fast_jacobian(std::span<const double> x, std::span<const double> y) const {
    calx::linalg::Matrix J(k_);
    std::vector<double> yp(y.begin(), y.end()), ym = yp;
    for (std::size_t j = 0; j < k_; j++) {
      const double d = 1e-6 * (1 + std::fabs(y[j]));
      yp[j] += d, ym[j] -= d;
      const auto gp = g(x, yp), gm = g(x, ym);
      yp[j] = ym[j] = y[j];
      for (std::size_t i = 0; i < k_; i++) J(i, j) = (gp[i] - gm[i]) / (2 * d);
    }
    return J;
  }
  std::vector<std::vector<double>> slow_jacobian_of_g(std::span<const double> x, std::span<const double> y) const {
    std::vector<std::vector<double>> G(k_, std::vector<double>(m_, 0.0));
    std::vector<double> xp(x.begin(), x.end()), xm = xp;
    for (std::size_t j = 0; j < m_; j++) {
      const double d = 1e-6 * (1 + std::fabs(x[j]));
      xp[j] += d, xm[j] -= d;
      const auto gp = g(xp, y), gm = g(xm, y);
      xp[j] = xm[j] = x[j];
      for (std::size_t i = 0; i < k_; i++) G[i][j] = (gp[i] - gm[i]) / (2 * d);
    }
    return G;
  }

  // h₀(x): the root of g(x, ·) = 0 by Newton's method from `guess`.
  std::vector<double> slow_manifold(std::span<const double> x, std::vector<double> guess, double tolerance = 1e-13) const {
    if (guess.size() != k_) throw std::invalid_argument("physis::chemistry::FastSlow::slow_manifold: a guess for each fast variable");
    for (int it = 0; it < 100; it++) {
      const auto r = g(x, guess);
      double size = 0;
      for (double v : r) size = std::max(size, std::fabs(v));
      const auto J = fast_jacobian(x, guess);
      if (std::fabs(calx::linalg::determinant(J)) < 1e-300) throw std::runtime_error("physis::chemistry::FastSlow::slow_manifold: the fast Jacobian is singular (a fold)");
      calx::linalg::Matrix rhs(k_);
      for (std::size_t i = 0; i < k_; i++) rhs(i, 0) = -r[i];
      const auto d = calx::linalg::solve(J, rhs);
      double step = 0;
      for (std::size_t i = 0; i < k_; i++) guess[i] += d(i, 0), step = std::max(step, std::fabs(d(i, 0)) / (1 + std::fabs(guess[i])));
      if (step < tolerance && size < 1e-9) return guess;
    }
    throw std::runtime_error("physis::chemistry::FastSlow::slow_manifold: Newton's method did not converge");
  }

  // Whether the slow manifold attracts at (x, y): every eigenvalue of g_y has a negative real part.
  bool attracting(std::span<const double> x, std::span<const double> y) const {
    for (const auto& lambda : calx::linalg::eigenvalues(fast_jacobian(x, y)))
      if (!(lambda.real() < 0)) return false;
    return true;
  }

  // h₁(x) = g_y⁻¹ (∂_x h₀) f(x, h₀), with ∂_x h₀ = −g_y⁻¹ g_x.
  std::vector<double> first_correction(std::span<const double> x, std::span<const double> h0) const {
    const auto Gy = fast_jacobian(x, h0);
    const auto Gx = slow_jacobian_of_g(x, h0);
    const auto fx = f(x, h0);
    // v = g_x f, then ∂_x h₀ f = −g_y⁻¹ v, then h₁ = g_y⁻¹ (−g_y⁻¹ v).
    calx::linalg::Matrix v(k_);
    for (std::size_t i = 0; i < k_; i++)
      for (std::size_t j = 0; j < m_; j++) v(i, 0) += Gx[i][j] * fx[j];
    auto w = calx::linalg::solve(Gy, v);
    for (std::size_t i = 0; i < k_; i++) w(i, 0) = -w(i, 0);
    const auto h1 = calx::linalg::solve(Gy, w);
    std::vector<double> out(k_);
    for (std::size_t i = 0; i < k_; i++) out[i] = h1(i, 0);
    return out;
  }

  // One step of the full system; state = (x, y).
  void step_full(std::vector<double>& state, double h) const {
    const auto field = [&](double, const physis::dynamics::State& z, physis::dynamics::State& dz) {
      const std::span<const double> x(z.data(), m_), y(z.data() + m_, k_);
      const auto fx = f(x, y), gx = g(x, y);
      for (std::size_t i = 0; i < m_; i++) dz[i] = fx[i];
      for (std::size_t i = 0; i < k_; i++) dz[m_ + i] = gx[i] / eps_;
    };
    physis::dynamics::rk4_step(field, 0.0, state, h);
  }

  // One step of the reduced flow x′ = f(x, h₀(x)) (order 0) or x′ = f(x, h₀ + ε h₁) (order 1); `y` carries the last
  // manifold point as the next Newton guess and is left at the manifold of the new x.
  void step_reduced(std::vector<double>& x, std::vector<double>& y, double h, int order = 0) const {
    const auto field = [&](double, const physis::dynamics::State& z, physis::dynamics::State& dz) {
      auto h0 = slow_manifold(z, y);
      if (order >= 1) {
        const auto h1 = first_correction(z, h0);
        for (std::size_t i = 0; i < k_; i++) h0[i] += eps_ * h1[i];
      }
      const auto fx = f(z, h0);
      for (std::size_t i = 0; i < m_; i++) dz[i] = fx[i];
    };
    physis::dynamics::rk4_step(field, 0.0, x, h);
    y = slow_manifold(x, y);
  }

 private:
  std::size_t m_, k_;
  Field f_, g_;
  double eps_;
};

// Michaelis–Menten in Segel and Slemrod's scaling: x = s/s₀, y = c/c̄, time in t_s = (s₀ + K_M)/(k₂ e₀), ε = e₀/(s₀ + K_M).
struct MichaelisMenten {
  double k1 = 1, km1 = 1, k2 = 1, e0 = 0.01, s0 = 1;

  double michaelis_constant() const { return (km1 + k2) / k1; }
  double epsilon() const { return e0 / (s0 + michaelis_constant()); }
  double slow_time() const { return (s0 + michaelis_constant()) / (k2 * e0); }
  double complex_scale() const { return e0 * s0 / (s0 + michaelis_constant()); }

  FastSlow system() const {
    const double K = michaelis_constant(), a = k1 / k2, s0_ = s0;
    return FastSlow(
        1, 1,
        [=](std::span<const double> x, std::span<const double> y, std::span<double> out) {
          out[0] = a * (-(s0_ + K) * x[0] + (s0_ * x[0] + K - 1 / a) * y[0]);
        },
        [=](std::span<const double> x, std::span<const double> y, std::span<double> out) {
          out[0] = a * (s0_ + K) * ((s0_ + K) * x[0] - (s0_ * x[0] + K) * y[0]);
        },
        epsilon());
  }
  // The slow manifold and its first correction in closed form (scaled).
  double manifold(double x) const {
    const double K = michaelis_constant();
    return (s0 + K) * x / (s0 * x + K);
  }
  double correction(double x) const {
    const double K = michaelis_constant();
    return (k2 / k1) * K * (s0 + K) * x / std::pow(s0 * x + K, 4);
  }
};

}  // namespace physis::chemistry
