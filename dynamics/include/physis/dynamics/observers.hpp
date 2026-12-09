// Observers of linear time-invariant systems x' = A x + B u, y = C x: what the outputs reveal of the state, how
// fast an observer's error can be made to decay, and the optimal (Kalman–Bucy) observer of a scalar state.
//
// Observability. The state is determined by the outputs on any interval exactly when the observability matrix
// 𝒪 = [C; CA; …; CA^{n−1}] has rank n (Kalman 1960; e.g. Sontag 1998, Mathematical Control Theory, ch. 6); its
// rank is computed by Householder QR with column pivoting (calx). A real eigenvalue λ is unobservable when
// rank [λI − A; C] < n (the Popov–Belevitch–Hautus test), which for a symmetric A and a simple λ means that the
// sensors see nothing of its eigenvector v: C v = 0. The finite-horizon observability Gramian
// W(T) = ∫₀ᵀ e^{Aᵀt} CᵀC e^{At} dt is positive definite exactly when the pair is observable, and its smallest
// eigenvalue bounds how well the initial state can be read from outputs in noise of unit intensity; it is
// computed from one exponential, e^{[[−Aᵀ, CᵀC], [0, A]] T} = [[F₁₁, F₁₂], [0, F₂₂]] giving W = F₂₂ᵀ F₁₂ (Van Loan
// 1978, IEEE Trans. Autom. Control 23, 395–404). Controllability is the dual: (A, B) is controllable when (Aᵀ, Bᵀ)
// is observable.
//
// Pole placement. For a single input b and a controllable pair, the feedback u = −K x with
// K = e_nᵀ [b, Ab, …, A^{n−1}b]⁻¹ p(A) gives A − bK the characteristic polynomial p (Ackermann 1972). Its dual
// places the eigenvalues of A − L c for a single output c: L = p(A) 𝒪⁻¹ e_n. The Luenberger observer
// x̂' = A x̂ + B u + L (y − C x̂) (Luenberger 1964) then has the error e = x − x̂ with e' = (A − LC) e, which decays
// at the rate −max Re λ(A − LC): any rate at all for an observable pair, in the absence of noise. Ackermann's
// formula is ill-conditioned for large n; it is meant for small systems (n up to about ten).
//
// The scalar Kalman–Bucy filter. A state dx = a x dt + dw, observed as dy = c x dt + dv, with w and v
// independent Wiener processes of intensities q and r, has the error variance P(t) of the optimal filter solving
// Ṗ = 2aP + q − c²P²/r (Kalman and Bucy 1961). With γ = √(a² + c²q/r) and P± = r(a ± γ)/c², the solution is
// P(t) = (P₊ − P₋ ρ e^{−2γt})/(1 − ρ e^{−2γt}), ρ = (P₀ − P₊)/(P₀ − P₋), tending to P₊; the steady gain is
// L = c P₊/r = (a + γ)/c and the error decays at a − cL = −γ, whatever the sign of a. Noise thus sets both the
// floor P₊ and the rate γ: a faster observer is a noisier one.
//
// The data rate. A linear system can be held within bounds through a channel of R bits per second only if
// R > Σ_{Re λᵢ > 0} Re λᵢ / ln 2 (Tatikonda and Mitter 2004, IEEE Trans. Autom. Control 49, 1056–1068; Nair and
// Evans 2004, SIAM J. Control Optim. 43, 413–436): the unstable eigenvalues' sum, the system's rate of producing
// information. minimum_data_rate() returns it in bit/s.
//
// Limits: linear, time-invariant, finite-dimensional; the PBH test here takes real eigenvalues only; Ackermann's
// formula for one input or one output; the Kalman–Bucy filter in closed form for a scalar state only. Units are the
// caller's (time in s, rates in s⁻¹). Checks: tests/check_observers.cpp.
#pragma once

#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include <calx/linalg/dense.hpp>
#include <calx/linalg/eigenvalues.hpp>
#include <calx/linalg/expm.hpp>
#include <calx/linalg/qr.hpp>
#include <calx/linalg/rectangular.hpp>

namespace physis::dynamics {

namespace observers_detail {

inline calx::linalg::Rectangular times(const calx::linalg::Rectangular& X, const calx::linalg::Matrix& A) {
  return X * calx::linalg::Rectangular::from_square(A);
}

}  // namespace observers_detail

// 𝒪 = [C; CA; …; CA^{n−1}], (p n) × n.
inline calx::linalg::Rectangular observability_matrix(const calx::linalg::Matrix& A, const calx::linalg::Rectangular& C) {
  const std::size_t n = A.n, p = C.rows;
  if (C.cols != n) throw std::invalid_argument("physis::dynamics::observability_matrix: C must have n columns");
  calx::linalg::Rectangular O(p * n, n), block = C;
  for (std::size_t k = 0; k < n; k++) {
    for (std::size_t i = 0; i < p; i++)
      for (std::size_t j = 0; j < n; j++) O(k * p + i, j) = block(i, j);
    if (k + 1 < n) block = observers_detail::times(block, A);
  }
  return O;
}

// The numerical rank of 𝒪 (pivoted QR, tolerance relative to its largest column).
inline std::size_t observability_rank(const calx::linalg::Matrix& A, const calx::linalg::Rectangular& C, double tolerance = -1) {
  return calx::linalg::qr(observability_matrix(A, C), true, tolerance).rank;
}

inline bool observable(const calx::linalg::Matrix& A, const calx::linalg::Rectangular& C, double tolerance = -1) {
  return observability_rank(A, C, tolerance) == A.n;
}

// Controllability by duality: the rank of [B, AB, …, A^{n−1}B].
inline std::size_t controllability_rank(const calx::linalg::Matrix& A, const calx::linalg::Rectangular& B, double tolerance = -1) {
  calx::linalg::Rectangular Bt(B.cols, B.rows);
  for (std::size_t i = 0; i < B.rows; i++)
    for (std::size_t j = 0; j < B.cols; j++) Bt(j, i) = B(i, j);
  return observability_rank(calx::linalg::transpose(A), Bt, tolerance);
}

// The PBH rank of [λI − A; C] at a real λ (n when λ is not an unobservable eigenvalue).
inline std::size_t pbh_rank(const calx::linalg::Matrix& A, const calx::linalg::Rectangular& C, double lambda, double tolerance = -1) {
  const std::size_t n = A.n, p = C.rows;
  calx::linalg::Rectangular M(n + p, n);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) M(i, j) = (i == j ? lambda : 0.0) - A(i, j);
  for (std::size_t i = 0; i < p; i++)
    for (std::size_t j = 0; j < n; j++) M(n + i, j) = C(i, j);
  return calx::linalg::qr(M, true, tolerance).rank;
}

// W(T) = ∫₀ᵀ e^{Aᵀt} CᵀC e^{At} dt by Van Loan's exponential.
inline calx::linalg::Matrix observability_gramian(const calx::linalg::Matrix& A, const calx::linalg::Rectangular& C, double T) {
  const std::size_t n = A.n;
  const calx::linalg::Matrix Q = calx::linalg::gram(C);  // CᵀC
  calx::linalg::Matrix M(2 * n);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) {
      M(i, j) = -A(j, i) * T;
      M(i, n + j) = Q(i, j) * T;
      M(n + i, n + j) = A(i, j) * T;
    }
  const calx::linalg::Matrix F = calx::linalg::expm(M);
  calx::linalg::Matrix W(n);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) {
      double s = 0;
      for (std::size_t k = 0; k < n; k++) s += F(n + k, n + i) * F(k, n + j);  // F₂₂ᵀ F₁₂
      W(i, j) = s;
    }
  // Symmetrise the rounding.
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = i + 1; j < n; j++) W(i, j) = W(j, i) = 0.5 * (W(i, j) + W(j, i));
  return W;
}

// The real monic polynomial with the given roots (closed under conjugation): coefficients c with
// p(s) = s^n + c[1] s^{n−1} + … + c[n], c[0] = 1.
inline std::vector<double> polynomial_from_roots(std::span<const std::complex<double>> roots) {
  std::vector<std::complex<double>> c{1.0};
  for (const auto& r : roots) {
    std::vector<std::complex<double>> next(c.size() + 1, 0.0);
    for (std::size_t k = 0; k < c.size(); k++) {
      next[k] += c[k];
      next[k + 1] -= r * c[k];
    }
    c = next;
  }
  std::vector<double> out(c.size());
  double scale = 0;
  for (const auto& x : c) scale = std::max(scale, std::abs(x));
  for (std::size_t k = 0; k < c.size(); k++) {
    if (std::fabs(c[k].imag()) > 1e-9 * scale) throw std::invalid_argument("physis::dynamics::polynomial_from_roots: the roots are not closed under conjugation");
    out[k] = c[k].real();
  }
  return out;
}

inline std::vector<double> characteristic_polynomial(const calx::linalg::Matrix& A) {
  const auto ev = calx::linalg::eigenvalues(A);
  return polynomial_from_roots(ev);
}

// p(A) for p given by coefficients as above (Horner).
inline calx::linalg::Matrix polynomial_of(const calx::linalg::Matrix& A, std::span<const double> c) {
  calx::linalg::Matrix P(A.n);
  for (std::size_t k = 0; k < c.size(); k++) {
    P = A * P;
    for (std::size_t i = 0; i < A.n; i++) P(i, i) += c[k];
  }
  return P;
}

// Ackermann's state feedback K (one input b): eig(A − b K) = the given poles.
inline std::vector<double> ackermann_gain(const calx::linalg::Matrix& A, std::span<const double> b, std::span<const std::complex<double>> poles) {
  const std::size_t n = A.n;
  if (b.size() != n || poles.size() != n) throw std::invalid_argument("physis::dynamics::ackermann_gain: b of length n and n poles");
  calx::linalg::Matrix Ct(n);  // the transpose of [b, Ab, …]: row k is (A^k b)ᵀ
  std::vector<double> v(b.begin(), b.end());
  for (std::size_t k = 0; k < n; k++) {
    for (std::size_t j = 0; j < n; j++) Ct(k, j) = v[j];
    v = calx::linalg::multiply(A, v);
  }
  // x solves 𝒞ᵀ x = e_n, so that xᵀ = e_nᵀ 𝒞⁻¹.
  calx::linalg::Matrix rhs(n);
  rhs(n - 1, 0) = 1;
  const auto X = calx::linalg::solve(Ct, rhs);
  const auto P = polynomial_of(A, polynomial_from_roots(poles));
  std::vector<double> K(n, 0.0);
  for (std::size_t j = 0; j < n; j++)
    for (std::size_t i = 0; i < n; i++) K[j] += X(i, 0) * P(i, j);
  return K;
}

// The observer gain L (one output c): eig(A − L c) = the given poles; by duality from Ackermann's formula.
inline std::vector<double> observer_gain(const calx::linalg::Matrix& A, std::span<const double> c, std::span<const std::complex<double>> poles) {
  return ackermann_gain(calx::linalg::transpose(A), c, poles);
}

// The rate at which a Luenberger observer's error decays: −max Re λ(A − L C), with L n × p.
inline double observer_decay_rate(const calx::linalg::Matrix& A, const calx::linalg::Rectangular& L, const calx::linalg::Rectangular& C) {
  const auto LC = L * C;
  calx::linalg::Matrix E(A.n);
  for (std::size_t i = 0; i < A.n; i++)
    for (std::size_t j = 0; j < A.n; j++) E(i, j) = A(i, j) - LC(i, j);
  double m = -std::numeric_limits<double>::infinity();
  for (const auto& z : calx::linalg::eigenvalues(E)) m = std::max(m, z.real());
  return -m;
}

// The scalar Kalman–Bucy filter.
struct ScalarKalmanBucy {
  double a = 0, c = 1, q = 1, r = 1;

  double gamma() const { return std::sqrt(a * a + c * c * q / r); }
  double steady_variance() const { return r * (a + gamma()) / (c * c); }
  double steady_gain() const { return (a + gamma()) / c; }
  double error_rate() const { return a - c * steady_gain(); }  // = −γ
  double variance(double P0, double t) const {
    const double g = gamma(), Pp = r * (a + g) / (c * c), Pm = r * (a - g) / (c * c);
    if (P0 == Pp) return Pp;
    const double rho = (P0 - Pp) / (P0 - Pm), e = rho * std::exp(-2 * g * t);
    return (Pp - Pm * e) / (1 - e);
  }
};

// Σ_{Re λ > 0} Re λ / ln 2 (bit/s): the least data rate that can hold the system within bounds.
inline double minimum_data_rate(const calx::linalg::Matrix& A) {
  double s = 0;
  for (const auto& z : calx::linalg::eigenvalues(A))
    if (z.real() > 0) s += z.real();
  return s / std::log(2.0);
}

}  // namespace physis::dynamics
