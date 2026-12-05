// Non-Markovian Open Quantum Dynamics, Information Backflow Witnesses (BLP & RHP),
// Generalized POVM Measurement, and Spohn Entropy Production.
//
// References:
//   - Breuer, H.-P., Laine, E.-M. and Piilo, J. (2009), "Measure for the degree of
//     non-Markovian behavior of quantum processes in open systems", Phys. Rev. Lett.
//     103, 210401 (BLP trace-distance backflow).
//   - Rivas, A., Huelga, S. F. and Plenio, M. B. (2010), "Entanglement and
//     non-Markovianity of quantum evolutions", Phys. Rev. Lett. 105, 050403 (RHP).
//   - Spohn, H. (1978), "Entropy production for quantum dynamical semigroups",
//     J. Math. Phys. 19, 1227-1230.
//   - Breuer, H.-P. and Petruccione, F. (2002), The Theory of Open Quantum Systems, ch. 9-10.
#pragma once

#include <calx/linalg/qr.hpp>
#include <calx/random/stream.hpp>
#include <physis/quantum/information.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::quantum {

// ============================================================================
// 1. Time-Convolutionless (TCL-2) / Time-Dependent Master Equation Integrator
// ============================================================================

struct TimeDependentChannel {
  Operator jump;                       // Jump operator L_k
  std::function<double(double)> rate;  // Time-dependent decay rate gamma_k(t) (may go negative!)
};

struct OpenQuantumTrajectory {
  std::vector<double> times;
  std::vector<Operator> states;
};

// Apply time-local master equation generator at time t:
//   L_t(rho) = -i [H(t), rho] + sum_k gamma_k(t) (L_k rho L_k^dagger - 1/2 {L_k^dagger L_k, rho}).
inline Operator apply_tcl_generator(const Operator& H,
                                    const std::vector<TimeDependentChannel>& channels,
                                    const Operator& rho,
                                    double t) {
  const Complex im(0.0, 1.0);
  Operator out = (-im) * (H * rho - rho * H);
  for (const auto& ch : channels) {
    const double g = ch.rate(t);
    if (g == 0.0) continue;
    const Operator Ld = dagger(ch.jump);
    const Operator LdL = Ld * ch.jump;
    const Operator diss = ch.jump * rho * Ld - Complex(0.5, 0.0) * (LdL * rho + rho * LdL);
    out = out + Complex(g, 0.0) * diss;
  }
  return out;
}

// Fourth-order Runge-Kutta integration of a time-convolutionless (TCL-2) non-Markovian
// master equation from t=0 to t=t_end in `n_steps` uniform steps.
inline OpenQuantumTrajectory evolve_tcl2(const Operator& H,
                                         const std::vector<TimeDependentChannel>& channels,
                                         Operator rho0,
                                         double t_end,
                                         std::size_t n_steps) {
  if (n_steps == 0 || t_end < 0.0) {
    throw std::invalid_argument("physis::quantum::evolve_tcl2: invalid time horizon or step count");
  }
  OpenQuantumTrajectory traj;
  traj.times.reserve(n_steps + 1);
  traj.states.reserve(n_steps + 1);

  const double dt = t_end / static_cast<double>(n_steps);
  traj.times.push_back(0.0);
  traj.states.push_back(rho0);

  for (std::size_t step = 0; step < n_steps; ++step) {
    const double t = static_cast<double>(step) * dt;
    const Operator k1 = apply_tcl_generator(H, channels, rho0, t);
    const Operator k2 = apply_tcl_generator(H, channels, rho0 + Complex(0.5 * dt, 0.0) * k1, t + 0.5 * dt);
    const Operator k3 = apply_tcl_generator(H, channels, rho0 + Complex(0.5 * dt, 0.0) * k2, t + 0.5 * dt);
    const Operator k4 = apply_tcl_generator(H, channels, rho0 + Complex(dt, 0.0) * k3, t + dt);

    rho0 = rho0 + Complex(dt / 6.0, 0.0) * (k1 + Complex(2.0, 0.0) * k2 + Complex(2.0, 0.0) * k3 + k4);
    // Re-enforce exact Hermiticity and unit trace against floating-point drift.
    rho0 = Complex(0.5, 0.0) * (rho0 + dagger(rho0));
    const Complex tr = trace(rho0);
    if (std::abs(tr) > 1e-15) rho0 = (Complex(1.0, 0.0) / tr) * rho0;

    traj.times.push_back(t + dt);
    traj.states.push_back(rho0);
  }
  return traj;
}

// ============================================================================
// 2. Non-Markovianity Witnesses: BLP Information Backflow & RHP CP-Divisibility
// ============================================================================

struct BlpResult {
  double backflow = 0.0;        // N_BLP = sum_{Delta D > 0} Delta D(rho1(t), rho2(t))
  double max_increase = 0.0;    // largest single-step trace-distance revival
  std::vector<double> trace_distances;
  bool non_markovian = false;
};

// Breuer-Laine-Piilo (2009) information backflow witness on a pair of evolved trajectories:
// under any CP-divisible (Markovian) dynamics, D_tr(rho1(t), rho2(t)) is strictly non-increasing;
// any positive revival Delta D > tol certifies non-Markovian information backflow from environment.
inline BlpResult blp_information_backflow(const OpenQuantumTrajectory& traj1,
                                          const OpenQuantumTrajectory& traj2,
                                          double tol = 1e-8) {
  if (traj1.states.size() != traj2.states.size() || traj1.states.empty()) {
    throw std::invalid_argument("physis::quantum::blp_information_backflow: trajectory mismatch");
  }
  BlpResult out;
  out.trace_distances.reserve(traj1.states.size());
  for (std::size_t k = 0; k < traj1.states.size(); ++k) {
    out.trace_distances.push_back(trace_distance(traj1.states[k], traj2.states[k]));
  }
  for (std::size_t k = 0; k + 1 < out.trace_distances.size(); ++k) {
    const double diff = out.trace_distances[k + 1] - out.trace_distances[k];
    if (diff > tol) {
      out.backflow += diff;
      if (diff > out.max_increase) out.max_increase = diff;
    }
  }
  out.non_markovian = (out.backflow > tol);
  return out;
}

// Rivas-Huelga-Plenio (2010) CP-divisibility witness for a single time-local step L_t over dt:
// tests whether the infinitesimal intermediate map Lambda_{t+dt, t} ~ I + dt * L_t has a
// negative Choi eigenvalue (equivalently negative canonical decay rate, certifying CP-indivisibility).
struct RhpStepResult {
  double min_choi_eigenvalue = 0.0;
  double rhp_rate = 0.0;  // (||J(Lambda_{t+dt,t})||_1 / d - 1) / dt >= 0; > 0 iff non-CP-divisible
  bool cp_divisible = true;
};

inline RhpStepResult rhp_cp_divisibility_step(const Operator& H,
                                              const std::vector<TimeDependentChannel>& channels,
                                              double t,
                                              double dt = 1e-3,
                                              double tol = 1e-7) {
  const std::size_t d = H.n;
  Operator J(d * d);
  for (std::size_t i = 0; i < d; ++i) {
    for (std::size_t j = 0; j < d; ++j) {
      Operator e_ij(d);
      e_ij(i, j) = Complex(1.0, 0.0);
      // 2nd-order Taylor propagator of local generator L_t over dt: (I + dt L_t + 0.5 dt^2 L_t^2)(e_ij)
      const Operator L1 = apply_tcl_generator(H, channels, e_ij, t);
      const Operator L2 = apply_tcl_generator(H, channels, L1, t);
      const Operator phi_ij = e_ij + Complex(dt, 0.0) * L1 + Complex(0.5 * dt * dt, 0.0) * L2;
      for (std::size_t a = 0; a < d; ++a) {
        for (std::size_t b = 0; b < d; ++b) J(i * d + a, j * d + b) = phi_ij(a, b);
      }
    }
  }
  const auto eig = hermitian_eigen(J);
  RhpStepResult out;
  out.min_choi_eigenvalue = eig.values.empty() ? 0.0 : eig.values.front();
  double neg_sum = 0.0;
  for (double lam : eig.values) {
    if (lam < 0.0) neg_sum -= lam;
  }
  // Since Tr(J) == d, ||J||_1 = d + 2 * neg_sum => (||J||_1 / d - 1) / dt = 2 * neg_sum / (d * dt).
  out.rhp_rate = (2.0 * neg_sum) / (static_cast<double>(d) * dt);
  out.cp_divisible = (out.min_choi_eigenvalue >= -tol);
  return out;
}

// ============================================================================
// 3. Generalized Quantum Measurement (POVM) & Spohn's Entropy Production Rate
// ============================================================================

struct PovmOutcome {
  std::vector<double> probabilities;
  std::vector<Operator> post_states;
  double completeness_error = 0.0;  // ||sum_m M_m^dagger M_m - I||_F
};

// Generalized Kraus measurement {M_m} with completeness sum_m M_m^dagger M_m = I.
inline PovmOutcome povm_measure(const std::vector<Operator>& measurement_ops,
                                const Operator& rho,
                                double prob_tol = 1e-14) {
  if (measurement_ops.empty()) {
    throw std::invalid_argument("physis::quantum::povm_measure: empty measurement operator set");
  }
  const std::size_t d = rho.n;
  Operator sum_E(d);
  PovmOutcome out;
  out.probabilities.reserve(measurement_ops.size());
  out.post_states.reserve(measurement_ops.size());

  for (const auto& M : measurement_ops) {
    if (M.n != d) throw std::invalid_argument("physis::quantum::povm_measure: dimension mismatch");
    const Operator Md = dagger(M);
    sum_E = sum_E + Md * M;
    const Operator unnorm = M * rho * Md;
    const double p = std::max(0.0, trace(unnorm).real());
    out.probabilities.push_back(p);
    if (p > prob_tol) {
      out.post_states.push_back((Complex(1.0 / p, 0.0)) * unnorm);
    } else {
      out.post_states.push_back(Operator(d));
    }
  }
  out.completeness_error = operator_frobenius_norm(sum_E - Operator::identity(d));
  return out;
}

// Spohn's (1978) entropy production rate for a GKSL Lindbladian L with full-rank
// stationary state rho_ss:
//   sigma(rho) = -d/dt D(rho(t) || rho_ss)|_{t=0} = -Tr[ L(rho) (ln rho - ln rho_ss) ] >= 0.
// Strictly non-negative by complete positivity (DPI) and vanishes at rho == rho_ss.
inline double spohn_entropy_production_rate(const Lindbladian& L,
                                            const Operator& rho,
                                            const Operator& rho_ss,
                                            double tol = 1e-12) {
  const Operator Lrho = L.apply(rho);
  const Operator log_rho = hermitian_apply(rho, [tol](double lam) {
    return lam > tol ? std::log(lam) : std::log(tol);
  });
  const Operator log_ss = hermitian_apply(rho_ss, [tol](double lam) {
    return lam > tol ? std::log(lam) : std::log(tol);
  });
  const double sigma = -trace(Lrho * (log_rho - log_ss)).real();
  return sigma;
}

}  // namespace physis::quantum
