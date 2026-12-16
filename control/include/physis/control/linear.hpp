// Linear systems with inputs and outputs, x' = Ax + Bu, y = Cx (decision 0034).
//
// Controllable when the columns of [B, AB, …, A^{n−1}B] span the space, observable when (Aᵀ, Cᵀ) is controllable (Kalman 1960). The linear–quadratic regulator u = −Kx makes
// ∫ xᵀQx + uᵀRu dt least: K = R⁻¹BᵀP with P the stabilising solution of Riccati's equation, the least cost being x₀ᵀPx₀; from P alone a stable closed loop follows. Its dual is the
// steady observer (the Kalman–Bucy gain) L = PCᵀV⁻¹ for process noise W and measurement noise V. Sampled with the input held over h, x_{k+1} = A_d x_k + B_d u_k from the exponential of
// [A, B; 0, 0]h (Van Loan 1978). Anderson and Moore 1990, Optimal Control: Linear Quadratic Methods.
//
// Checks: tests/check_linear.cpp.

#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

#include <calx/linalg/eigenvalues.hpp>
#include <calx/linalg/expm.hpp>
#include <calx/linalg/rectangular.hpp>
#include <calx/linalg/riccati.hpp>

namespace physis::control {

using calx::linalg::Matrix;
using calx::linalg::Rectangular;

inline Rectangular transposed(const Rectangular& A) {
  Rectangular T(A.cols, A.rows);
  for (std::size_t i = 0; i < A.rows; i++)
    for (std::size_t j = 0; j < A.cols; j++) T(j, i) = A(i, j);
  return T;
}
inline Rectangular from(const Matrix& A) { return Rectangular::from_square(A); }
inline Matrix square(const Rectangular& A) { return calx::linalg::to_square(A); }

// The dimension of what inputs can reach, by elimination with complete pivoting, each power of A scaled to the size of 1.
inline std::size_t controllable_dimension(const Matrix& A, const Rectangular& B, double tolerance = 1e-10) {
  const std::size_t n = A.n, m = B.cols;
  std::vector<std::vector<double>> v;  // an orthonormal basis of what has been reached
  std::vector<std::vector<double>> front;
  for (std::size_t j = 0; j < m; j++) {
    front.emplace_back(n);
    for (std::size_t i = 0; i < n; i++) front.back()[i] = B(i, j);
  }
  const double size = std::max(calx::linalg::norm1(A), 1e-300);
  while (!front.empty() && v.size() < n) {
    std::vector<std::vector<double>> next;
    for (auto& w : front) {
      double before = 0, after = 0;
      for (double x : w) before += x * x;
      if (before == 0) continue;
      for (int pass = 0; pass < 2; pass++)
        for (const auto& u : v) {
          double d = 0;
          for (std::size_t i = 0; i < n; i++) d += u[i] * w[i];
          for (std::size_t i = 0; i < n; i++) w[i] -= d * u[i];
        }
      for (double x : w) after += x * x;
      if (after <= tolerance * tolerance * before) continue;
      for (double& x : w) x /= std::sqrt(after);
      v.push_back(w);
      auto z = calx::linalg::multiply(A, w);
      for (double& x : z) x /= size;
      next.push_back(z);
    }
    front = std::move(next);
  }
  return v.size();
}
inline bool controllable(const Matrix& A, const Rectangular& B) { return controllable_dimension(A, B) == A.n; }
inline bool observable(const Matrix& A, const Rectangular& C) { return controllable_dimension(calx::linalg::transpose(A), transposed(C)) == A.n; }

struct Regulator { Rectangular K; Matrix P; };
inline Regulator lqr(const Matrix& A, const Rectangular& B, const Matrix& Q, const Matrix& R) {
  const auto RB = from(calx::linalg::inverse(R)) * transposed(B);
  Regulator r;
  r.P = calx::linalg::riccati(A, square(B * RB), Q);
  r.K = RB * from(r.P);
  return r;
}
// For x_{k+1} = Ax + Bu, the sum of xᵀQx + uᵀRu.
inline Regulator lqr_discrete(const Matrix& A, const Rectangular& B, const Matrix& Q, const Matrix& R) {
  Regulator r;
  r.P = calx::linalg::riccati_discrete(A, square(B * (from(calx::linalg::inverse(R)) * transposed(B))), Q);
  const auto BP = transposed(B) * from(r.P);
  r.K = from(calx::linalg::inverse(R + square(BP * B))) * (BP * from(A));
  return r;
}
// L of x̂' = Ax̂ + Bu + L(y − Cx̂), W the covariance density of the process noise, V of the measurements'.
inline Regulator steady_observer(const Matrix& A, const Rectangular& C, const Matrix& W, const Matrix& V) {
  auto r = lqr(calx::linalg::transpose(A), transposed(C), W, V);
  r.K = transposed(r.K);
  return r;
}
inline Matrix closed_loop(const Matrix& A, const Rectangular& B, const Rectangular& K) { return A - square(B * K); }
inline bool stable(const Matrix& A) {
  const auto e = calx::linalg::eigenvalues(A);
  return std::all_of(e.begin(), e.end(), [](const std::complex<double>& x) { return x.real() < 0; });
}

struct Sampled { Matrix A; Rectangular B; };
inline Sampled sampled(const Matrix& A, const Rectangular& B, double h) {
  const std::size_t n = A.n, m = B.cols;
  Matrix M(n + m);
  for (std::size_t i = 0; i < n; i++) {
    for (std::size_t j = 0; j < n; j++) M(i, j) = h * A(i, j);
    for (std::size_t j = 0; j < m; j++) M(i, n + j) = h * B(i, j);
  }
  const auto E = calx::linalg::expm(M);
  Sampled s{Matrix(n), Rectangular(n, m)};
  for (std::size_t i = 0; i < n; i++) {
    for (std::size_t j = 0; j < n; j++) s.A(i, j) = E(i, j);
    for (std::size_t j = 0; j < m; j++) s.B(i, j) = E(i, n + j);
  }
  return s;
}

}  // namespace physis::control
