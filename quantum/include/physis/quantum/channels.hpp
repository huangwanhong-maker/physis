// Completely Positive Trace-Preserving (CPTP) Quantum Channels: Hermitian
// spectral decomposition, Kraus operators, Choi-Jamiolkowski isomorphism,
// Stinespring isometric dilation, and Lindblad-to-Choi/Kraus conversions.
//
// References:
//   - Choi, M.-D. (1975), "Completely positive linear maps on complex matrices",
//     Linear Algebra Appl. 10, 285-290.
//   - Nielsen, M. A. and Chuang, I. L. (2010), Quantum Computation and Quantum
//     Information, ch. 8.
//   - Watrous, J. (2018), The Theory of Quantum Information, ch. 2.
//
// Pure header-only C++20 extending physis::quantum::Operator and Lindbladian.
#pragma once

#include <calx/linalg/eigen.hpp>
#include <physis/quantum/lindblad.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::quantum {

// ============================================================================
// 1. Exact Complex Hermitian Eigendecomposition via 2n x 2n Real Block Embedding
// ============================================================================

struct HermitianEigen {
  std::vector<double> values;                 // n real eigenvalues in ascending order
  std::vector<std::vector<Complex>> vectors;  // vectors[k] = orthonormal eigenvector of values[k]
};

// Symmetrize H <- (H + H^dagger)/2 and compute exact Hermitian eigenvalues & eigenvectors
// via calx::linalg::symmetric_eigen on the real symmetric 2n x 2n block matrix
//   B(H) = [[Re H, -Im H], [Im H, Re H]].
// Every eigenvalue lambda of H appears with doubled multiplicity in B(H) with eigenvectors
// (u, v) and (-v, u), representing complex eigenvector u + i v and i(u + i v).
inline HermitianEigen hermitian_eigen(const Operator& H) {
  const std::size_t n = H.n;
  HermitianEigen out;
  if (n == 0) return out;

  Operator Hs = Complex(0.5, 0.0) * (H + dagger(H));
  calx::linalg::Matrix B(2 * n);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < n; ++j) {
      const double re = Hs(i, j).real();
      const double im = Hs(i, j).imag();
      B(i, j) = re;
      B(i, j + n) = -im;
      B(i + n, j) = im;
      B(i + n, j + n) = re;
    }
  }
  const auto eig = calx::linalg::symmetric_eigen(B);

  // Extract n mutually complex-orthonormal eigenvectors via Gram-Schmidt within degenerate
  // eigenvalue clusters (handles arbitrary degeneracy cleanly, including identity matrices).
  out.values.reserve(n);
  out.vectors.reserve(n);

  auto inner_c = [](const std::vector<Complex>& a, const std::vector<Complex>& b) {
    Complex s(0.0, 0.0);
    for (std::size_t i = 0; i < a.size(); ++i) s += std::conj(a[i]) * b[i];
    return s;
  };

  for (std::size_t k = 0; k < 2 * n && out.values.size() < n; ++k) {
    std::vector<Complex> v(n);
    for (std::size_t i = 0; i < n; ++i) {
      v[i] = Complex(eig.vectors(i, k), eig.vectors(i + n, k));
    }
    // Orthogonalize against previously accepted complex eigenvectors.
    for (const auto& q : out.vectors) {
      const Complex proj = inner_c(q, v);
      for (std::size_t i = 0; i < n; ++i) v[i] -= proj * q[i];
    }
    double norm2 = 0.0;
    for (const auto& c : v) norm2 += std::norm(c);
    if (norm2 > 1e-10) {
      const double inv_norm = 1.0 / std::sqrt(norm2);
      for (auto& c : v) c *= inv_norm;
      out.values.push_back(eig.values[k]);
      out.vectors.push_back(std::move(v));
    }
  }
  return out;
}

// Hermitian functional calculus f(H) = sum_k f(lambda_k) |v_k><v_k|.
template <typename Fn>
inline Operator hermitian_apply(const Operator& H, Fn&& fn) {
  const auto eig = hermitian_eigen(H);
  const std::size_t n = H.n;
  Operator out(n);
  for (std::size_t k = 0; k < eig.values.size(); ++k) {
    const double val = fn(eig.values[k]);
    if (val == 0.0) continue;
    const auto& v = eig.vectors[k];
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t j = 0; j < n; ++j) {
        out(i, j) += Complex(val, 0.0) * v[i] * std::conj(v[j]);
      }
    }
  }
  return out;
}

inline Operator matrix_sqrt_psd(const Operator& rho, double floor_val = 0.0) {
  return hermitian_apply(rho, [floor_val](double lam) {
    return lam > floor_val ? std::sqrt(lam) : 0.0;
  });
}

inline Operator matrix_inv_sqrt_psd(const Operator& rho, double tol = 1e-12) {
  return hermitian_apply(rho, [tol](double lam) {
    return lam > tol ? (1.0 / std::sqrt(lam)) : 0.0;
  });
}

inline Operator transpose(const Operator& A) {
  Operator T(A.n);
  for (std::size_t i = 0; i < A.n; ++i) {
    for (std::size_t j = 0; j < A.n; ++j) T(j, i) = A(i, j);
  }
  return T;
}

inline double operator_frobenius_norm(const Operator& A) {
  double s = 0.0;
  for (const auto& z : A.a) s += std::norm(z);
  return std::sqrt(s);
}

// ============================================================================
// 2. Rectangular Operator (for general d_out x d_in Kraus & Stinespring maps)
// ============================================================================

struct RectOperator {
  std::size_t rows = 0;
  std::size_t cols = 0;
  std::vector<Complex> a;  // row-major

  RectOperator() = default;
  RectOperator(std::size_t r, std::size_t c) : rows(r), cols(c), a(r * c, Complex(0.0, 0.0)) {}
  Complex& operator()(std::size_t i, std::size_t j) { return a[i * cols + j]; }
  Complex operator()(std::size_t i, std::size_t j) const { return a[i * cols + j]; }
};

inline RectOperator dagger(const RectOperator& A) {
  RectOperator D(A.cols, A.rows);
  for (std::size_t i = 0; i < A.rows; ++i) {
    for (std::size_t j = 0; j < A.cols; ++j) D(j, i) = std::conj(A(i, j));
  }
  return D;
}

inline RectOperator operator*(const RectOperator& A, const RectOperator& B) {
  if (A.cols != B.rows) throw std::invalid_argument("physis::quantum::RectOperator: dimension mismatch");
  RectOperator C(A.rows, B.cols);
  for (std::size_t i = 0; i < A.rows; ++i) {
    for (std::size_t k = 0; k < A.cols; ++k) {
      const Complex v = A(i, k);
      if (v == Complex(0.0, 0.0)) continue;
      for (std::size_t j = 0; j < B.cols; ++j) C(i, j) += v * B(k, j);
    }
  }
  return C;
}

inline RectOperator to_rect(const Operator& A) {
  RectOperator R(A.n, A.n);
  R.a = A.a;
  return R;
}

// ============================================================================
// 3. CPTP Channel Representations: Kraus, Choi-Jamiolkowski, Stinespring
// ============================================================================

// Apply Kraus channel Phi(rho) = sum_alpha K_alpha rho K_alpha^dagger.
inline Operator kraus_apply(const std::vector<Operator>& kraus, const Operator& rho) {
  if (kraus.empty()) throw std::invalid_argument("physis::quantum::kraus_apply: empty Kraus set");
  Operator out(rho.n);
  for (const auto& K : kraus) {
    if (K.n != rho.n) throw std::invalid_argument("physis::quantum::kraus_apply: dimension mismatch");
    out = out + K * rho * dagger(K);
  }
  return out;
}

// Adjoint (Heisenberg-picture) channel Phi^dagger(X) = sum_alpha K_alpha^dagger X K_alpha.
inline Operator kraus_adjoint_apply(const std::vector<Operator>& kraus, const Operator& X) {
  if (kraus.empty()) throw std::invalid_argument("physis::quantum::kraus_adjoint_apply: empty Kraus set");
  Operator out(X.n);
  for (const auto& K : kraus) {
    if (K.n != X.n) throw std::invalid_argument("physis::quantum::kraus_adjoint_apply: dimension mismatch");
    out = out + dagger(K) * X * K;
  }
  return out;
}

// Unnormalized Choi-Jamiolkowski matrix J(Phi) = sum_{i,j} |i><j| \otimes Phi(|i><j|)
// on C^d \otimes C^d (dimension d^2 x d^2, first factor is input basis index).
inline Operator kraus_to_choi(const std::vector<Operator>& kraus) {
  if (kraus.empty()) throw std::invalid_argument("physis::quantum::kraus_to_choi: empty Kraus set");
  const std::size_t d = kraus[0].n;
  Operator J(d * d);
  for (const auto& K : kraus) {
    if (K.n != d) throw std::invalid_argument("physis::quantum::kraus_to_choi: inconsistent Kraus dims");
    // |vec(K)> has entry (i * d + a) = K(a, i), so J = sum_alpha |vec(K_alpha)><vec(K_alpha)|.
    for (std::size_t i = 0; i < d; ++i) {
      for (std::size_t a = 0; a < d; ++a) {
        const Complex v1 = K(a, i);
        if (v1 == Complex(0.0, 0.0)) continue;
        const std::size_t row = i * d + a;
        for (std::size_t j = 0; j < d; ++j) {
          for (std::size_t b = 0; b < d; ++b) {
            J(row, j * d + b) += v1 * std::conj(K(b, j));
          }
        }
      }
    }
  }
  return J;
}

// Exact Choi matrix J(e^{L t}) of a Markovian GKSL Lindbladian propagator at time t >= 0.
inline Operator lindblad_to_choi(const Lindbladian& L, double t) {
  const std::size_t d = L.n;
  const calx::linalg::Matrix P = propagator(L, t);
  Operator J(d * d);
  for (std::size_t i = 0; i < d; ++i) {
    for (std::size_t j = 0; j < d; ++j) {
      Operator e_ij(d);
      e_ij(i, j) = Complex(1.0, 0.0);
      const Operator phi_ij = stepped(P, e_ij);
      for (std::size_t a = 0; a < d; ++a) {
        for (std::size_t b = 0; b < d; ++b) {
          J(i * d + a, j * d + b) = phi_ij(a, b);
        }
      }
    }
  }
  return J;
}

// Apply channel from its Choi matrix: Phi(rho)_{a,b} = sum_{i,j} rho(i, j) * J(i*d + a, j*d + b).
inline Operator choi_apply(const Operator& J, const Operator& rho) {
  const std::size_t d = rho.n;
  if (J.n != d * d) throw std::invalid_argument("physis::quantum::choi_apply: Choi dimension != d^2");
  Operator out(d);
  for (std::size_t i = 0; i < d; ++i) {
    for (std::size_t j = 0; j < d; ++j) {
      const Complex rij = rho(i, j);
      if (rij == Complex(0.0, 0.0)) continue;
      for (std::size_t a = 0; a < d; ++a) {
        for (std::size_t b = 0; b < d; ++b) {
          out(a, b) += rij * J(i * d + a, j * d + b);
        }
      }
    }
  }
  return out;
}

// Canonical Kraus operators extracted from eigendecomposition of a PSD Choi matrix J(Phi).
inline std::vector<Operator> choi_to_kraus(const Operator& J, std::size_t d, double tol = 1e-11) {
  if (J.n != d * d) throw std::invalid_argument("physis::quantum::choi_to_kraus: Choi dimension != d^2");
  const auto eig = hermitian_eigen(J);
  std::vector<Operator> kraus;
  for (std::size_t k = 0; k < eig.values.size(); ++k) {
    if (eig.values[k] <= tol) continue;
    const double s = std::sqrt(eig.values[k]);
    Operator K(d);
    const auto& v = eig.vectors[k];
    for (std::size_t i = 0; i < d; ++i) {
      for (std::size_t a = 0; a < d; ++a) {
        K(a, i) = Complex(s, 0.0) * v[i * d + a];
      }
    }
    kraus.push_back(std::move(K));
  }
  return kraus;
}

// Exact Stinespring isometric dilation V : C^d -> C^d \otimes C^r (rows = d*r, cols = d)
// built from r Kraus operators {K_alpha}: V |psi> = sum_alpha (K_alpha |psi>) \otimes |alpha>,
// satisfying V^dagger V = sum_alpha K_alpha^dagger K_alpha = I_d and Tr_E(V rho V^dagger) = Phi(rho).
inline RectOperator kraus_to_stinespring(const std::vector<Operator>& kraus) {
  if (kraus.empty()) throw std::invalid_argument("physis::quantum::kraus_to_stinespring: empty Kraus set");
  const std::size_t d = kraus[0].n;
  const std::size_t r = kraus.size();
  RectOperator V(d * r, d);
  for (std::size_t alpha = 0; alpha < r; ++alpha) {
    if (kraus[alpha].n != d) throw std::invalid_argument("physis::quantum::kraus_to_stinespring: dim mismatch");
    for (std::size_t a = 0; a < d; ++a) {
      for (std::size_t j = 0; j < d; ++j) {
        // Basis order: system index `a` slow, environment index `alpha` fast -> row = a * r + alpha.
        V(a * r + alpha, j) = kraus[alpha](a, j);
      }
    }
  }
  return V;
}

struct ChannelAudit {
  bool completely_positive = false;
  bool trace_preserving = false;
  bool unital = false;
  double min_choi_eigenvalue = 0.0;
  double tp_error = 0.0;      // ||Tr_out(J) - I_in||_F
  double unital_error = 0.0;  // ||Phi(I) - I||_F
};

// Certify complete positivity (J >= 0), trace preservation (Tr_out(J) == I), and unitality (Phi(I) == I).
inline ChannelAudit certify_cptp(const Operator& J, std::size_t d, double tol = 1e-8) {
  if (J.n != d * d) throw std::invalid_argument("physis::quantum::certify_cptp: Choi dimension != d^2");
  ChannelAudit audit;
  const auto eig = hermitian_eigen(J);
  audit.min_choi_eigenvalue = eig.values.empty() ? 0.0 : eig.values.front();
  audit.completely_positive = (audit.min_choi_eigenvalue >= -tol);

  // Partial trace over output factor (second tensor slot): (Tr_out J)(i, j) = sum_a J(i*d + a, j*d + a).
  Operator tr_out(d);
  for (std::size_t i = 0; i < d; ++i) {
    for (std::size_t j = 0; j < d; ++j) {
      Complex s(0.0, 0.0);
      for (std::size_t a = 0; a < d; ++a) s += J(i * d + a, j * d + a);
      tr_out(i, j) = s;
    }
  }
  const Operator I = Operator::identity(d);
  audit.tp_error = operator_frobenius_norm(tr_out - I);
  audit.trace_preserving = (audit.tp_error <= tol);

  const Operator phi_I = choi_apply(J, I);
  audit.unital_error = operator_frobenius_norm(phi_I - I);
  audit.unital = (audit.unital_error <= tol);
  return audit;
}

}  // namespace physis::quantum
