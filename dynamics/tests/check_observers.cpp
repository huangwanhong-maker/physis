// Checks of observers.hpp.
//
// - Kalman's rank: the double integrator seen in position is observable (rank 2), seen in velocity it is not
//   (rank 1); the five-node path seen at an end is observable, seen at its centre it has rank 3, the two
//   antisymmetric modes being invisible, and the PBH test flags exactly those two eigenvalues (2 − 2cos(kπ/5),
//   k = 1, 3 of the Neumann path's Laplacian) and no other.
// - Controllability is observability's dual: [b, Ab, …] of the path driven at its centre has rank 3.
// - The characteristic polynomial from the eigenvalues recovers a companion matrix's coefficients (1e−10).
// - Ackermann's observer gain places the eigenvalues of A − Lc where asked for an unstable four-state system with
//   one output (1e−8, compared after sorting).
// - The Luenberger observer integrated by RK4 beside its plant: the error's late decay rate, log‖e(t₂)‖/‖e(t₁)‖
//   per unit time over [12, 16] s, equals −max Re λ(A − Lc) (1e−3 relative, the next pole's contribution e^{−12}
//   below it).
// - The scalar Kalman–Bucy filter: the steady variance solves the algebraic Riccati equation (1e−12 relative), the
//   closed-form P(t) equals the Riccati equation integrated by RK4 at h = 2 × 10⁻⁵ s (1e−10 relative), and for an unstable state
//   (a > 0) the error decays at −√(a² + c²q/r) (1e−14).
// - The observability Gramian: for a scalar state it is c²(e^{2aT} − 1)/(2a) (1e−12 relative); for the path seen at
//   its centre its condition number exceeds 10¹², seen at an end it is finite and positive.
// - The data rate of a similarity transform of diag(0.5, 0.2, −1) is 0.7/ln 2 bit/s (1e−10 relative).

#include <physis/dynamics/flows.hpp>
#include <physis/dynamics/observers.hpp>

#include <calx/linalg/dense.hpp>
#include <calx/linalg/eigen.hpp>
#include <calx/linalg/eigenvalues.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <vector>

using namespace physis::dynamics;
using calx::linalg::Matrix;
using calx::linalg::Rectangular;

namespace {

// The Laplacian of the n-node path with free (Neumann) ends, negated: A = −L (marginally stable diffusion).
Matrix path(std::size_t n) {
  Matrix A(n);
  for (std::size_t i = 0; i + 1 < n; i++) {
    A(i, i) -= 1, A(i + 1, i + 1) -= 1;
    A(i, i + 1) += 1, A(i + 1, i) += 1;
  }
  return A;
}

Rectangular sensor(std::size_t n, std::size_t at) {
  Rectangular C(1, n);
  C(0, at) = 1;
  return C;
}

}  // namespace

int main() {
  calx::verification::Suite s;

  {
    Matrix A(2);
    A(0, 1) = 1;
    s.require("double integrator: rank 2 seen in position, rank 1 in velocity",
              observability_rank(A, sensor(2, 0)) == 2 && observability_rank(A, sensor(2, 1)) == 1);
  }
  {
    const Matrix A = path(5);
    const auto end = observability_rank(A, sensor(5, 0)), centre = observability_rank(A, sensor(5, 2));
    s.require("five-node path: observable from an end, rank 3 from its centre", end == 5 && centre == 3,
              "ranks " + std::to_string(end) + " and " + std::to_string(centre));
    // The Neumann path's eigenvalues −(2 − 2 cos(kπ/5)), k = 0..4; odd k are antisymmetric about the centre.
    bool right = true;
    for (int k = 0; k < 5; k++) {
      const double lambda = -(2 - 2 * std::cos(k * std::numbers::pi / 5));
      const bool flagged = pbh_rank(A, sensor(5, 2), lambda) < 5;
      if (flagged != (k % 2 == 1)) right = false;
    }
    s.require("PBH flags exactly the two antisymmetric modes of the path seen at its centre", right);
    Rectangular b(5, 1);
    b(2, 0) = 1;
    s.require("duality: the path driven at its centre has controllability rank 3", controllability_rank(A, b) == 3);
  }

  {
    // Companion matrix of s⁴ + 2s³ − 3s² + 0.5s + 7.
    const std::vector<double> c{1, 2, -3, 0.5, 7};
    Matrix A(4);
    for (int i = 0; i < 3; i++) A(std::size_t(i), std::size_t(i + 1)) = 1;
    for (int j = 0; j < 4; j++) A(3, std::size_t(j)) = -c[std::size_t(4 - j)];
    const auto p = characteristic_polynomial(A);
    double err = 0;
    for (std::size_t k = 0; k < 5; k++) err = std::max(err, std::fabs(p[k] - c[k]));
    s.check("characteristic polynomial from the eigenvalues recovers a companion matrix's coefficients", err, 1e-10);
  }

  // Ackermann's observer gain, and the Luenberger observer beside its plant.
  {
    Matrix A(4);
    const double a[4][4] = {{0.3, 1, 0, 0}, {-1, 0.1, 1, 0}, {0, 0, 0.2, 1}, {0.5, 0, -2, -0.4}};
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++) A(std::size_t(i), std::size_t(j)) = a[i][j];
    const std::vector<double> c{1, 0, 0, 0};
    const std::vector<std::complex<double>> poles{{-1, 0}, {-2, 0}, {-3, 0}, {-4, 0}};
    const auto L = observer_gain(A, c, poles);
    Matrix E(4);
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++) E(std::size_t(i), std::size_t(j)) = A(std::size_t(i), std::size_t(j)) - L[std::size_t(i)] * c[std::size_t(j)];
    auto ev = calx::linalg::eigenvalues(E);
    std::sort(ev.begin(), ev.end(), [](auto x, auto y) { return x.real() < y.real(); });
    double err = 0;
    for (int k = 0; k < 4; k++) err = std::max(err, std::abs(ev[std::size_t(k)] - poles[std::size_t(3 - k)]));
    s.check("Ackermann: eig(A − Lc) are the requested poles", err, 1e-8);

    // Plant and observer together: z = (x, x̂), an input u(t) = sin t on the first state.
    auto f = [&](double t, const State& z, State& dz) {
      const double u = std::sin(t);
      const double y = z[0], yhat = z[4];
      for (int i = 0; i < 4; i++) {
        double ax = 0, axh = 0;
        for (int j = 0; j < 4; j++) ax += a[i][j] * z[std::size_t(j)], axh += a[i][j] * z[std::size_t(4 + j)];
        const double bu = i == 0 ? u : 0.0;
        dz[std::size_t(i)] = ax + bu;
        dz[std::size_t(4 + i)] = axh + bu + L[std::size_t(i)] * (y - yhat);
      }
    };
    State z{1, -0.5, 0.2, 0.3, 0, 0, 0, 0};
    double t = 0, e1 = 0, e2 = 0;
    const double h = 1e-3;
    auto err_norm = [&] {
      double q = 0;
      for (int i = 0; i < 4; i++) q += (z[std::size_t(i)] - z[std::size_t(4 + i)]) * (z[std::size_t(i)] - z[std::size_t(4 + i)]);
      return std::sqrt(q);
    };
    for (int k = 0; k < 16000; k++) {
      rk4_step(f, t, z, h);
      t += h;
      if (k == 11999) e1 = err_norm();
    }
    e2 = err_norm();
    const double rate = -std::log(e2 / e1) / 4.0;
    Rectangular Lm(4, 1), Cm(1, 4);
    for (int i = 0; i < 4; i++) Lm(std::size_t(i), 0) = L[std::size_t(i)], Cm(0, std::size_t(i)) = c[std::size_t(i)];
    s.check("Luenberger: the simulated error decays at −max Re λ(A − Lc) (relative)", rate / observer_decay_rate(A, Lm, Cm) - 1, 1e-3);
  }

  // The scalar Kalman–Bucy filter.
  {
    const ScalarKalmanBucy k{0.7, 2.0, 0.3, 0.05};
    const double P = k.steady_variance();
    s.check("Kalman–Bucy: P₊ solves 2aP + q − c²P²/r = 0 (relative to q)", (2 * k.a * P + k.q - k.c * k.c * P * P / k.r) / k.q, 1e-12);
    auto f = [&](double, const State& x, State& dx) { dx[0] = 2 * k.a * x[0] + k.q - k.c * k.c * x[0] * x[0] / k.r; };
    State x{2.0};
    double t = 0, worst = 0;
    const double h = 2e-5;  // the Riccati equation starts at a rate c²P₀/r = 160 s⁻¹
    for (int i = 0; i < 150000; i++) {
      rk4_step(f, t, x, h);
      t += h;
      worst = std::max(worst, std::fabs(x[0] / k.variance(2.0, t) - 1));
    }
    s.check("Kalman–Bucy: closed-form P(t) against the Riccati equation by RK4 (relative)", worst, 1e-10);
    s.check("Kalman–Bucy: an unstable state's error decays at −√(a² + c²q/r)", k.error_rate() + std::sqrt(k.a * k.a + k.c * k.c * k.q / k.r), 1e-14);
  }

  // The observability Gramian.
  {
    Matrix A(1);
    A(0, 0) = 0.4;
    Rectangular C(1, 1);
    C(0, 0) = 1.5;
    const double T = 3.0;
    const auto W = observability_gramian(A, C, T);
    const double closed = 1.5 * 1.5 * (std::exp(2 * 0.4 * T) - 1) / (2 * 0.4);
    s.check("Gramian of a scalar state: c²(e^{2aT} − 1)/(2a) (relative)", W(0, 0) / closed - 1, 1e-12);
    const auto centre = calx::linalg::symmetric_eigen(observability_gramian(path(5), sensor(5, 2), 4.0)).values;
    const auto end = calx::linalg::symmetric_eigen(observability_gramian(path(5), sensor(5, 0), 4.0)).values;
    const double cond_centre = centre.back() / std::max(std::fabs(centre.front()), 1e-300), cond_end = end.back() / end.front();
    s.require("Gramian: singular for the path seen at its centre, positive definite seen at an end",
              cond_centre > 1e12 && end.front() > 0 && std::isfinite(cond_end),
              "conditions " + std::to_string(cond_centre) + " and " + std::to_string(cond_end));
  }

  // The data rate.
  {
    Matrix D(3), T(3);
    D(0, 0) = 0.5, D(1, 1) = 0.2, D(2, 2) = -1;
    const double t[3][3] = {{1, 2, 0}, {0.5, -1, 1}, {0, 1, 3}};
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) T(std::size_t(i), std::size_t(j)) = t[i][j];
    const Matrix A = T * D * calx::linalg::inverse(T);
    s.check("minimum data rate of a similar matrix: 0.7/ln 2 bit/s (relative)", minimum_data_rate(A) / (0.7 / std::log(2.0)) - 1, 1e-10);
  }

  return s.done();
}
