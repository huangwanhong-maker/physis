// Composite Open Quantum Information Theory: Partial Trace, Partial Transpose,
// Entanglement Negativity, von Neumann & Relative Entropy, Quantum Mutual
// Information, Trace Distance, Uhlmann Fidelity, and Exact Petz Recovery Map.
//
// References:
//   - Nielsen, M. A. and Chuang, I. L. (2010), Quantum Computation and Quantum
//     Information, ch. 9, 11.
//   - Vidal, G. and Werner, R. F. (2002), "Computable measure of entanglement",
//     Phys. Rev. A 65, 032314.
//   - Petz, D. (1986), Commun. Math. Phys. 105, 123-131; Wilde, M. M. (2015),
//     Proc. R. Soc. A 471, 20150338 (Petz recovery and quantum DPI).
#pragma once

#include <physis/quantum/channels.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace physis::quantum {

// Partial trace over B on C^{d_a} \otimes C^{d_b} (first index A slow, second index B fast).
inline Operator partial_trace_b(const Operator& rho_ab, std::size_t d_a, std::size_t d_b) {
  if (rho_ab.n != d_a * d_b) {
    throw std::invalid_argument("physis::quantum::partial_trace_b: dimension mismatch");
  }
  Operator rho_a(d_a);
  for (std::size_t i = 0; i < d_a; ++i) {
    for (std::size_t j = 0; j < d_a; ++j) {
      Complex s(0.0, 0.0);
      for (std::size_t k = 0; k < d_b; ++k) s += rho_ab(i * d_b + k, j * d_b + k);
      rho_a(i, j) = s;
    }
  }
  return rho_a;
}

// Partial trace over A on C^{d_a} \otimes C^{d_b}.
inline Operator partial_trace_a(const Operator& rho_ab, std::size_t d_a, std::size_t d_b) {
  if (rho_ab.n != d_a * d_b) {
    throw std::invalid_argument("physis::quantum::partial_trace_a: dimension mismatch");
  }
  Operator rho_b(d_b);
  for (std::size_t k = 0; k < d_b; ++k) {
    for (std::size_t l = 0; l < d_b; ++l) {
      Complex s(0.0, 0.0);
      for (std::size_t i = 0; i < d_a; ++i) s += rho_ab(i * d_b + k, i * d_b + l);
      rho_b(k, l) = s;
    }
  }
  return rho_b;
}

// Partial transpose over subsystem B: (rho^{T_B})_{(i,k),(j,l)} = rho_{(i,l),(j,k)}.
inline Operator partial_transpose_b(const Operator& rho_ab, std::size_t d_a, std::size_t d_b) {
  if (rho_ab.n != d_a * d_b) {
    throw std::invalid_argument("physis::quantum::partial_transpose_b: dimension mismatch");
  }
  Operator pt(d_a * d_b);
  for (std::size_t i = 0; i < d_a; ++i) {
    for (std::size_t j = 0; j < d_a; ++j) {
      for (std::size_t k = 0; k < d_b; ++k) {
        for (std::size_t l = 0; l < d_b; ++l) {
          pt(i * d_b + k, j * d_b + l) = rho_ab(i * d_b + l, j * d_b + k);
        }
      }
    }
  }
  return pt;
}

// Entanglement negativity N(rho) = (||rho^{T_B}||_1 - 1) / 2 = sum_{lam < 0} |lam|.
inline double negativity(const Operator& rho_ab, std::size_t d_a, std::size_t d_b) {
  const auto eig = hermitian_eigen(partial_transpose_b(rho_ab, d_a, d_b));
  double neg = 0.0;
  for (double lam : eig.values) {
    if (lam < 0.0) neg -= lam;
  }
  return neg;
}

// Logarithmic negativity E_N(rho) = log_2(||rho^{T_B}||_1) = log_2(1 + 2 N(rho)) (ebits).
inline double logarithmic_negativity(const Operator& rho_ab, std::size_t d_a, std::size_t d_b) {
  return std::log2(1.0 + 2.0 * negativity(rho_ab, d_a, d_b));
}

// Exact von Neumann entropy S(rho) = -Tr(rho ln rho) (in nats; divide by ln 2 for bits).
inline double von_neumann_entropy(const Operator& rho, double tol = 1e-14) {
  const auto eig = hermitian_eigen(rho);
  double S = 0.0;
  for (double lam : eig.values) {
    if (lam > tol) S -= lam * std::log(lam);
  }
  return std::max(0.0, S);
}

// Quantum relative entropy D(rho || sigma) = Tr[rho (ln rho - ln sigma)] (nats).
// Returns +infinity if supp(rho) is not contained in supp(sigma).
inline double quantum_relative_entropy(const Operator& rho, const Operator& sigma,
                                       double tol = 1e-12) {
  if (rho.n != sigma.n) {
    throw std::invalid_argument("physis::quantum::quantum_relative_entropy: dimension mismatch");
  }
  const auto er = hermitian_eigen(rho);
  const auto es = hermitian_eigen(sigma);

  // Build support check and exact Tr(rho ln sigma) in eigenbasis:
  // Tr(rho ln sigma) = sum_{i,j} lam_i * ln(mu_j) * |<v_i | w_j>|^2.
  double div = 0.0;
  for (std::size_t i = 0; i < er.values.size(); ++i) {
    const double li = er.values[i];
    if (li <= tol) continue;
    div += li * std::log(li);
    for (std::size_t j = 0; j < es.values.size(); ++j) {
      Complex ov(0.0, 0.0);
      for (std::size_t k = 0; k < rho.n; ++k) ov += std::conj(er.vectors[i][k]) * es.vectors[j][k];
      const double w = std::norm(ov);
      if (w <= tol) continue;
      if (es.values[j] <= tol) return std::numeric_limits<double>::infinity();
      div -= li * w * std::log(es.values[j]);
    }
  }
  return std::max(0.0, div);
}

// Quantum mutual information I(A : B) = S(rho_A) + S(rho_B) - S(rho_AB) (nats).
inline double quantum_mutual_information(const Operator& rho_ab, std::size_t d_a, std::size_t d_b) {
  const double sa = von_neumann_entropy(partial_trace_a(rho_ab, d_a, d_b));
  const double sb = von_neumann_entropy(partial_trace_b(rho_ab, d_a, d_b));
  const double sab = von_neumann_entropy(rho_ab);
  return std::max(0.0, sa + sb - sab);
}

// Trace distance D_tr(rho, sigma) = (1/2) ||rho - sigma||_1 = (1/2) sum |lambda_k(rho - sigma)|.
inline double trace_distance(const Operator& rho, const Operator& sigma) {
  if (rho.n != sigma.n) {
    throw std::invalid_argument("physis::quantum::trace_distance: dimension mismatch");
  }
  const auto eig = hermitian_eigen(rho - sigma);
  double s = 0.0;
  for (double lam : eig.values) s += std::fabs(lam);
  return 0.5 * s;
}

// Uhlmann fidelity F(rho, sigma) = (Tr sqrt(sqrt(rho) sigma sqrt(rho)))^2 in [0, 1].
inline double uhlmann_fidelity(const Operator& rho, const Operator& sigma) {
  if (rho.n != sigma.n) {
    throw std::invalid_argument("physis::quantum::uhlmann_fidelity: dimension mismatch");
  }
  const Operator sq_rho = matrix_sqrt_psd(rho);
  const Operator M = sq_rho * sigma * sq_rho;
  const auto eig = hermitian_eigen(M);
  double tr_sqrt = 0.0;
  for (double lam : eig.values) {
    if (lam > 0.0) tr_sqrt += std::sqrt(lam);
  }
  return std::clamp(tr_sqrt * tr_sqrt, 0.0, 1.0);
}

// Exact Petz Recovery Map (Petz 1986; Wilde 2015) for CPTP channel Phi = {K_alpha}
// and reference state sigma (with full-rank Phi(sigma) on output support):
//   R_{sigma, Phi}(omega) = sum_alpha R_alpha omega R_alpha^dagger,
//   R_alpha = sigma^{1/2} K_alpha^dagger Phi(sigma)^{-1/2}.
// Satisfies R_{sigma, Phi}(Phi(sigma)) == sigma exactly, and achieves exact recovery
// R_{sigma, Phi}(Phi(rho)) == rho iff the DPI gap D(rho||sigma) - D(Phi(rho)||Phi(sigma)) == 0.
inline std::vector<Operator> petz_recovery_kraus(const std::vector<Operator>& kraus,
                                                 const Operator& sigma,
                                                 double tol = 1e-12) {
  const Operator phi_sigma = kraus_apply(kraus, sigma);
  const Operator sq_sigma = matrix_sqrt_psd(sigma);
  const Operator inv_sq_phi_sigma = matrix_inv_sqrt_psd(phi_sigma, tol);
  std::vector<Operator> rec;
  rec.reserve(kraus.size());
  for (const auto& K : kraus) {
    rec.push_back(sq_sigma * dagger(K) * inv_sq_phi_sigma);
  }
  return rec;
}

}  // namespace physis::quantum
