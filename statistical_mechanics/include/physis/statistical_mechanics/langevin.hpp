// Langevin dynamics in a potential: overdamped and underdamped, exact for quadratic potentials, with the work done
// on the system and the heat it gives to the bath (provisional; added for the physical-computing domain's
// probabilistic family, ADR 0076).
//
// Linear stochastic differential equations. dz = −F (z − z*) dt + B dW with D = B Bᵀ, the eigenvalues of F of
// positive real part. Its law stays Gaussian: the mean m(t) = z* + e^{−Ft}(m(0) − z*), and the covariance obeys
// Σ' = −FΣ − ΣFᵀ + D, whose stationary value solves Lyapunov's equation FΣ + ΣFᵀ = D (Gardiner 2009, Stochastic
// Methods, 4th ed., §4.5.6). Over a step h the solution is exactly z_{k+1} = z* + Φ (z_k − z*) + ξ_k with Φ = e^{−Fh}
// and ξ_k ~ N(0, Q_h), Q_h = ∫₀^h e^{−Fs} D e^{−Fᵀs} ds; Q_h is computed by Van Loan's method (Van Loan 1978, IEEE
// Trans. Automat. Control 23, 395–404, Theorem 1): with C = h [[F, D], [0, −Fᵀ]], exp C = [[·, G], [0, e^{−Fᵀh}]] and
// Q_h = e^{−Fh} G. For a long step the blocks e^{±Fh} part by e^{2‖F‖h} and Q_h would cancel catastrophically, so
// the step is first divided by 2^k until ‖F‖₁h/2^k ≤ ½, and then doubled k times by Q_{2h} = Q_h + Φ_h Q_h Φ_hᵀ,
// Φ_{2h} = Φ_h² (the semigroup property). No step-size error enters: the update is the transition law itself (only
// rounding).
// stationary_covariance() solves Lyapunov's equation in its Kronecker form (I ⊗ F + F ⊗ I) vec Σ = vec D, O(n⁶),
// for the small systems of the checks.
//
// Quadratic potentials. U(x) = ½ xᵀKx − fᵀx in joules, K symmetric positive definite (J per unit²), f a force,
// k_B T the bath's thermal energy (J):
// - overdamped, dx = −μ ∇U dt + √(2 μ k_B T) dW, μ the mobility (unit² per J·s): F = μK, z* = K⁻¹f, D = 2μk_BT I;
//   stationary law N(K⁻¹f, k_BT K⁻¹), the Gibbs law e^{−U/k_BT} (Einstein's relation D = 2 μ k_B T);
// - underdamped, m dv = −∇U dt − γ v dt + √(2 γ k_B T) dW, dx = v dt (mass m, friction γ in kg/s): z = (x, v),
//   F = [[0, −I], [K/m, (γ/m) I]], D = diag(0, 2γk_BT/m² I); stationary law N(K⁻¹f, k_BT K⁻¹) ⊗ N(0, k_BT/m I).
//
// Energetics (Sekimoto 1998, Prog. Theor. Phys. Suppl. 130, 17; Sekimoto 2010, Stochastic Energetics, ch. 4). The
// parameters (the force f) change only between steps, as instantaneous switches. A switch at state x does the work
// W = U_new(x) − U_old(x) on the system; a step at fixed parameters gives the bath the heat Q = −ΔE, E = U(x)
// (+ ½ m |v|² when underdamped), so that the first law E_final − E_initial = W − Q holds along every trajectory by
// construction. Jarzynski's equality ⟨e^{−W/k_BT}⟩ = e^{−ΔF/k_BT} (Jarzynski 1997, Phys. Rev. Lett. 78, 2690) holds
// for a switch from equilibrium; for a switch of f from 0 to f₁ in a quadratic potential, ΔF = −½ f₁ᵀK⁻¹f₁ and the
// mean heat over the whole relaxation is ½ f₁ᵀK⁻¹f₁.
//
// Nonlinear potentials. euler_maruyama_overdamped() steps dx = −μ∇U dt + √(2μk_BT) dW by Euler and Maruyama's
// scheme (Kloeden and Platen 1992, §9.1; weak order 1, so a stationary moment is biased by O(h)); for the harmonic
// potential its stationary variance is exactly k_BT/(K(1 − μKh/2)), the check of the scheme.
//
// Draws come from calx's keyed streams. Limits: Gaussian white noise, a scalar mobility, friction and mass; dense
// matrices of small order. Checks: tests/check_langevin.cpp.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <vector>

#include <calx/linalg/dense.hpp>
#include <calx/linalg/eigen.hpp>
#include <calx/linalg/expm.hpp>
#include <calx/random/stream.hpp>

namespace physis::statistical_mechanics {

using calx::linalg::Matrix;

namespace langevin_detail {
inline Matrix transpose(const Matrix& a) {
  Matrix t(a.n);
  for (std::size_t i = 0; i < a.n; i++)
    for (std::size_t j = 0; j < a.n; j++) t(j, i) = a(i, j);
  return t;
}
inline std::vector<double> apply(const Matrix& a, const std::vector<double>& x) {
  std::vector<double> y(a.n, 0.0);
  for (std::size_t i = 0; i < a.n; i++)
    for (std::size_t j = 0; j < a.n; j++) y[i] += a(i, j) * x[j];
  return y;
}
inline double quadratic(const Matrix& a, const std::vector<double>& x) {
  double s = 0;
  for (std::size_t i = 0; i < a.n; i++)
    for (std::size_t j = 0; j < a.n; j++) s += x[i] * a(i, j) * x[j];
  return s;
}
// A factor L with L Lᵀ = S for a symmetric positive semidefinite S, from its eigenvectors (negative rounding clipped).
inline Matrix psd_factor(const Matrix& S) {
  const auto e = calx::linalg::symmetric_eigen(S);
  Matrix L(S.n);
  for (std::size_t k = 0; k < S.n; k++) {
    const double r = std::sqrt(std::max(0.0, e.values[k]));
    for (std::size_t i = 0; i < S.n; i++) L(i, k) = e.vectors(i, k) * r;
  }
  return L;
}
inline Matrix inverse(const Matrix& a) { return calx::linalg::solve(a, Matrix::identity(a.n)); }
}  // namespace langevin_detail

struct ExactLinearStep {
  Matrix propagator;  // Φ = e^{−Fh}
  Matrix noise;       // Q_h
  Matrix factor;      // L, L Lᵀ = Q_h
};

// The exact transition of dz = −F(z − z*)dt + B dW over a step h, D = B Bᵀ.
inline ExactLinearStep exact_linear_step(const Matrix& F, const Matrix& D, double h) {
  const std::size_t n = F.n;
  if (D.n != n || !(h > 0)) throw std::invalid_argument("physis::statistical_mechanics::exact_linear_step: F and D of one order, a positive step");
  int doublings = 0;
  const double norm = calx::linalg::norm1(F);
  while (norm * h > 0.5 && doublings < 60) h /= 2, doublings++;
  Matrix C(2 * n);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) {
      C(i, j) = F(i, j) * h;
      C(i, n + j) = D(i, j) * h;
      C(n + i, n + j) = -F(j, i) * h;
    }
  const Matrix E = calx::linalg::expm(C);
  ExactLinearStep s;
  s.propagator = Matrix(n);
  Matrix G(n);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) {
      s.propagator(i, j) = E(n + j, n + i);  // (e^{−Fᵀh})ᵀ
      G(i, j) = E(i, n + j);
    }
  s.noise = s.propagator * G;
  for (int d = 0; d < doublings; d++) {
    s.noise = s.noise + s.propagator * s.noise * langevin_detail::transpose(s.propagator);
    s.propagator = s.propagator * s.propagator;
  }
  for (std::size_t i = 0; i < n; i++)  // symmetrise the rounding
    for (std::size_t j = 0; j < i; j++) s.noise(i, j) = s.noise(j, i) = 0.5 * (s.noise(i, j) + s.noise(j, i));
  s.factor = langevin_detail::psd_factor(s.noise);
  return s;
}

// The solution Σ of FΣ + ΣFᵀ = D (order up to about 20).
inline Matrix stationary_covariance(const Matrix& F, const Matrix& D) {
  const std::size_t n = F.n;
  if (n > 24) throw std::invalid_argument("physis::statistical_mechanics::stationary_covariance: order at most 24");
  Matrix M(n * n), b(n * n);
  // vec index (i, j) ↦ i n + j; (FΣ)_ij = Σ_k F_ik Σ_kj, (ΣFᵀ)_ij = Σ_k Σ_ik F_jk.
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) {
      const std::size_t r = i * n + j;
      for (std::size_t k = 0; k < n; k++) {
        M(r, k * n + j) += F(i, k);
        M(r, i * n + k) += F(j, k);
      }
      b(r, 0) = D(i, j);
    }
  const Matrix x = calx::linalg::solve(M, b);
  Matrix S(n);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) S(i, j) = x(i * n + j, 0);
  return S;
}

enum class LangevinRegime { overdamped, underdamped };

struct QuadraticLangevinOptions {
  Matrix stiffness;            // K, symmetric positive definite, J per unit²
  std::vector<double> force;   // f, J per unit
  double thermal_energy = 0;   // k_B T, J
  LangevinRegime regime = LangevinRegime::overdamped;
  double mobility = 1;         // μ (overdamped), unit² per J·s
  double mass = 1, friction = 1;  // m, γ (underdamped)
  double step = 1e-3;          // h, s
};

// Langevin dynamics in U(x) = ½ xᵀKx − fᵀx, stepped exactly, with its work and heat.
class QuadraticLangevin {
 public:
  explicit QuadraticLangevin(QuadraticLangevinOptions o) : o_(std::move(o)), n_(o_.stiffness.n) {
    if (n_ == 0 || o_.force.size() != n_) throw std::invalid_argument("physis::statistical_mechanics::QuadraticLangevin: one force per coordinate");
    if (!(o_.thermal_energy >= 0) || !(o_.step > 0)) throw std::invalid_argument("physis::statistical_mechanics::QuadraticLangevin: k_B T ≥ 0 and a positive step");
    const auto e = calx::linalg::symmetric_eigen(o_.stiffness);
    if (!(e.values[0] > 0)) throw std::invalid_argument("physis::statistical_mechanics::QuadraticLangevin: a positive definite stiffness");
    const std::size_t d = dimension();
    F_ = Matrix(d), D_ = Matrix(d);
    if (o_.regime == LangevinRegime::overdamped) {
      if (!(o_.mobility > 0)) throw std::invalid_argument("physis::statistical_mechanics::QuadraticLangevin: a positive mobility");
      for (std::size_t i = 0; i < n_; i++) {
        for (std::size_t j = 0; j < n_; j++) F_(i, j) = o_.mobility * o_.stiffness(i, j);
        D_(i, i) = 2 * o_.mobility * o_.thermal_energy;
      }
    } else {
      if (!(o_.mass > 0) || !(o_.friction > 0)) throw std::invalid_argument("physis::statistical_mechanics::QuadraticLangevin: a positive mass and friction");
      for (std::size_t i = 0; i < n_; i++) {
        F_(i, n_ + i) = -1;
        for (std::size_t j = 0; j < n_; j++) F_(n_ + i, j) = o_.stiffness(i, j) / o_.mass;
        F_(n_ + i, n_ + i) = o_.friction / o_.mass;
        D_(n_ + i, n_ + i) = 2 * o_.friction * o_.thermal_energy / (o_.mass * o_.mass);
      }
    }
    step_ = exact_linear_step(F_, D_, o_.step);
    z_.assign(d, 0.0);
    recentre();
  }

  std::size_t coordinates() const { return n_; }
  std::size_t dimension() const { return o_.regime == LangevinRegime::overdamped ? n_ : 2 * n_; }
  const Matrix& drift() const { return F_; }
  const Matrix& diffusion() const { return D_; }
  const std::vector<double>& state() const { return z_; }
  std::vector<double> position() const { return {z_.begin(), z_.begin() + static_cast<std::ptrdiff_t>(n_)}; }
  double time() const { return t_; }
  double work() const { return work_; }
  double heat() const { return heat_; }  // given to the bath
  const ExactLinearStep& exact_step() const { return step_; }

  // The minimum of U, K⁻¹f, and the stationary covariance (of the whole state).
  const std::vector<double>& centre() const { return centre_; }
  Matrix stationary_covariance() const { return physis::statistical_mechanics::stationary_covariance(F_, D_); }

  double potential(const std::vector<double>& x) const {
    double fx = 0;
    for (std::size_t i = 0; i < n_; i++) fx += o_.force[i] * x[i];
    return 0.5 * langevin_detail::quadratic(o_.stiffness, x) - fx;
  }
  double energy() const {
    double e = potential(position());
    if (o_.regime == LangevinRegime::underdamped)
      for (std::size_t i = 0; i < n_; i++) e += 0.5 * o_.mass * z_[n_ + i] * z_[n_ + i];
    return e;
  }

  void set_state(std::vector<double> z) {
    if (z.size() != dimension()) throw std::invalid_argument("physis::statistical_mechanics::QuadraticLangevin::set_state: the whole state");
    z_ = std::move(z);
  }
  // A draw from the stationary law of the present parameters.
  void equilibrate(calx::random::Stream& rng) {
    const Matrix L = langevin_detail::psd_factor(stationary_covariance());
    std::vector<double> xi(dimension());
    for (double& v : xi) v = rng.normal();
    const auto d = langevin_detail::apply(L, xi);
    for (std::size_t i = 0; i < dimension(); i++) z_[i] = centre_[i] + d[i];
  }
  // Switches the force to f at the present state; the work U_new(x) − U_old(x) is recorded.
  void set_force(std::vector<double> f) {
    if (f.size() != n_) throw std::invalid_argument("physis::statistical_mechanics::QuadraticLangevin::set_force: one force per coordinate");
    const double before = potential(position());
    o_.force = std::move(f);
    work_ += potential(position()) - before;
    recentre();
  }
  // One exact step of length h; the heat −ΔE is given to the bath.
  void step(calx::random::Stream& rng) {
    const std::size_t d = dimension();
    const double e0 = energy();
    std::vector<double> dev(d), xi(d);
    for (std::size_t i = 0; i < d; i++) dev[i] = z_[i] - centre_[i], xi[i] = rng.normal();
    const auto a = langevin_detail::apply(step_.propagator, dev);
    const auto b = langevin_detail::apply(step_.factor, xi);
    for (std::size_t i = 0; i < d; i++) z_[i] = centre_[i] + a[i] + b[i];
    heat_ += e0 - energy();
    t_ += o_.step;
  }
  // The exact mean at time t from a state z0 (parameters held).
  std::vector<double> mean_at(double t, const std::vector<double>& z0) const {
    Matrix Ft = F_;
    for (double& v : Ft.a) v *= -t;
    const Matrix P = calx::linalg::expm(Ft);
    std::vector<double> dev(dimension());
    for (std::size_t i = 0; i < dimension(); i++) dev[i] = z0[i] - centre_[i];
    auto m = langevin_detail::apply(P, dev);
    for (std::size_t i = 0; i < dimension(); i++) m[i] += centre_[i];
    return m;
  }

 private:
  void recentre() {
    const Matrix Kinv = langevin_detail::inverse(o_.stiffness);
    const auto x = langevin_detail::apply(Kinv, o_.force);
    centre_.assign(dimension(), 0.0);
    std::copy(x.begin(), x.end(), centre_.begin());
  }

  QuadraticLangevinOptions o_;
  std::size_t n_;
  Matrix F_, D_;
  ExactLinearStep step_;
  std::vector<double> z_, centre_;
  double t_ = 0, work_ = 0, heat_ = 0;
};

// The covariance of the mean of N consecutive states of the exact chain z_{k+1} − z* = Φ(z_k − z*) + ξ_k, started in
// its stationary law Σ: Cov(z_j, z_k) = Φ^{k−j} Σ for k ≥ j, so
//   N² Cov(z̄) = N Σ + M Σ + Σ Mᵀ,   M = Σ_{d=1}^{N−1} (N − d) Φ^d = (I − Φ)⁻² (N I − (N + 1) Φ + Φ^{N+1}) − N I,
// the matrix form of Σ_{d=0}^{N−1} (N − d) x^d = (N − (N + 1)x + x^{N+1})/(1 − x)² (all functions of Φ commute). For a
// scalar mode of correlation φ and variance σ² it is (σ²/N)[(1 + φ)/(1 − φ) − 2φ(1 − φ^N)/(N(1 − φ)²)]. The spectral
// radius of Φ must be below 1 (a positive step of a stable drift).
inline Matrix time_average_covariance(const Matrix& propagator, const Matrix& stationary, std::size_t samples) {
  const std::size_t n = propagator.n;
  if (samples == 0 || stationary.n != n) throw std::invalid_argument("physis::statistical_mechanics::time_average_covariance: at least one sample, matching orders");
  const double N = static_cast<double>(samples);
  // Φ^{N+1} by repeated squaring.
  Matrix power = Matrix::identity(n), base = propagator;
  for (std::size_t e = samples + 1; e > 0; e >>= 1) {
    if (e & 1) power = power * base;
    base = base * base;
  }
  Matrix I = Matrix::identity(n), ImP(n), rhs(n);
  for (std::size_t k = 0; k < n * n; k++) {
    ImP.a[k] = I.a[k] - propagator.a[k];
    rhs.a[k] = N * I.a[k] - (N + 1) * propagator.a[k] + power.a[k];
  }
  Matrix M = calx::linalg::solve(ImP, calx::linalg::solve(ImP, rhs));
  for (std::size_t i = 0; i < n; i++) M(i, i) -= N;
  const Matrix MS = M * stationary;
  Matrix out(n);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) out(i, j) = (N * stationary(i, j) + MS(i, j) + MS(j, i)) / (N * N);
  return out;
}

// One Euler–Maruyama step of overdamped Langevin dynamics in a potential with gradient grad(x, g); returns the heat
// −ΔU given to the bath when the potential U is supplied.
inline void euler_maruyama_overdamped(const std::function<void(const std::vector<double>&, std::vector<double>&)>& grad, std::vector<double>& x,
                                      double mobility, double thermal_energy, double h, calx::random::Stream& rng) {
  std::vector<double> g(x.size());
  grad(x, g);
  const double s = std::sqrt(2 * mobility * thermal_energy * h);
  for (std::size_t i = 0; i < x.size(); i++) x[i] += -mobility * g[i] * h + s * rng.normal();
}

// The stationary variance of Euler–Maruyama for a harmonic potential of stiffness K: k_BT/(K(1 − μKh/2)), stable for
// μKh < 2.
inline double euler_maruyama_harmonic_variance(double stiffness, double mobility, double thermal_energy, double h) {
  const double a = mobility * stiffness * h;
  if (!(a > 0 && a < 2)) throw std::invalid_argument("physis::statistical_mechanics::euler_maruyama_harmonic_variance: 0 < μKh < 2");
  return thermal_energy / (stiffness * (1 - a / 2));
}

}  // namespace physis::statistical_mechanics
