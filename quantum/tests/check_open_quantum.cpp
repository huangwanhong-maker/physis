// Comprehensive verification suite for physis::quantum open-system extensions:
//   1. channels.hpp: Hermitian eigendecomposition, amplitude-damping & depolarizing
//      Choi-Jamiolkowski isomorphism, Kraus <-> Choi exact round-trip, Stinespring
//      isometry V^dagger V = I & Tr_E(V rho V^dagger) = Phi(rho), Lindblad-to-Choi
//      exact CPTP certification.
//   2. information.hpp: Partial trace on Bell & product states, partial transpose &
//      exact logarithmic negativity (1 ebit for Bell |Phi+>, 0 for separable), von
//      Neumann entropy & quantum mutual information (2 ln 2 for Bell, 0 for product),
//      trace distance & Uhlmann fidelity, exact Petz recovery map R_{sigma, Phi}(Phi(sigma)) == sigma
//      and quantum Data-Processing Inequality D(rho||sigma) >= D(Phi(rho)||Phi(sigma)).
//   3. non_markovian.hpp: Markovian GKSL semigroup has exact zero BLP backflow and
//      exact CP-divisibility (RHP == 0), while non-Markovian negative-rate TCL-2
//      damped Jaynes-Cummings channel exhibits strictly positive BLP trace-distance
//      revival and strictly positive RHP CP-indivisibility rate; generalized POVM
//      completeness & Born rule; Spohn entropy production sigma(rho) >= 0 and sigma(rho_ss) == 0.

#include <calx/verification/check.hpp>
#include <physis/quantum/non_markovian.hpp>

#include <cmath>
#include <numbers>
#include <vector>

using namespace physis::quantum;

int main() {
  calx::verification::Suite s;

  // -------------------------------------------------------------------------
  // 1. CPTP Quantum Channels, Choi-Jamiolkowski & Stinespring Dilation
  // -------------------------------------------------------------------------
  {
    // Amplitude damping channel with decay probability gamma = 0.35.
    const double gamma = 0.35;
    Operator K0(2), K1(2);
    K0(0, 0) = 1.0;
    K0(1, 1) = std::sqrt(1.0 - gamma);
    K1(0, 1) = std::sqrt(gamma);
    const std::vector<Operator> ad_kraus = {K0, K1};

    const Operator J = kraus_to_choi(ad_kraus);
    const auto audit = certify_cptp(J, 2);
    s.require("CH-1: Amplitude-damping Choi matrix is certified CP, TP, and non-unital",
              audit.completely_positive && audit.trace_preserving && !audit.unital &&
                  audit.tp_error < 1e-12);

    // Kraus -> Choi -> Kraus round-trip agrees on arbitrary density matrix rho.
    const Operator rho = pure_state({Complex(0.6, 0.0), Complex(0.0, 0.8)});
    const Operator out_direct = kraus_apply(ad_kraus, rho);
    const Operator out_choi = choi_apply(J, rho);
    const auto rec_kraus = choi_to_kraus(J, 2);
    const Operator out_rec = kraus_apply(rec_kraus, rho);
    s.require("CH-2: Kraus <-> Choi <-> reconstructed Kraus agree to machine precision",
              operator_frobenius_norm(out_direct - out_choi) < 1e-12 &&
                  operator_frobenius_norm(out_direct - out_rec) < 1e-11);

    // Stinespring isometric dilation V: V^dagger V == I_2 and Tr_E(V rho V^dagger) == Phi(rho).
    const RectOperator V = kraus_to_stinespring(ad_kraus);
    const RectOperator VdV = dagger(V) * V;
    double iso_err = 0.0;
    for (std::size_t i = 0; i < 2; ++i) {
      for (std::size_t j = 0; j < 2; ++j) {
        const Complex target = (i == j) ? Complex(1.0, 0.0) : Complex(0.0, 0.0);
        iso_err += std::norm(VdV(i, j) - target);
      }
    }
    const RectOperator VrhoVd = V * to_rect(rho) * dagger(V);
    Operator full_se(4);
    full_se.a = VrhoVd.a;
    const Operator tr_e = partial_trace_b(full_se, 2, 2);
    s.require("CH-3: Stinespring dilation is exact isometry (V^dag V = I) and Tr_E(V rho V^dag) = Phi(rho)",
              std::sqrt(iso_err) < 1e-12 && operator_frobenius_norm(tr_e - out_direct) < 1e-12);

    // Lindblad-to-Choi exact CPTP certification for driven decaying qubit.
    const Operator H = Complex(0.5, 0.0) * pauli_x() + Complex(0.3, 0.0) * pauli_z();
    const Operator Ljump = Complex(std::sqrt(0.7), 0.0) * lowering();
    const Lindbladian L = lindbladian(H, {Ljump});
    const Operator J_L = lindblad_to_choi(L, 0.8);
    const auto audit_L = certify_cptp(J_L, 2);
    const Operator rho_L1 = evolved(L, rho, 0.8);
    const Operator rho_L2 = choi_apply(J_L, rho);
    s.require("CH-4: Lindblad-to-Choi propagator is exact CPTP and matches evolved(L, rho, t)",
              audit_L.completely_positive && audit_L.trace_preserving &&
                  operator_frobenius_norm(rho_L1 - rho_L2) < 1e-11);
  }

  // -------------------------------------------------------------------------
  // 2. Composite Quantum Information, Entanglement & Petz Recovery Map
  // -------------------------------------------------------------------------
  {
    // Maximally entangled Bell state |Phi+> = (|00> + |11>) / sqrt(2).
    const double inv_sq2 = 1.0 / std::sqrt(2.0);
    const Operator bell = pure_state({Complex(inv_sq2, 0.0), Complex(0.0, 0.0),
                                      Complex(0.0, 0.0), Complex(inv_sq2, 0.0)});
    const Operator red_a = partial_trace_b(bell, 2, 2);
    const Operator max_mix = Complex(0.5, 0.0) * Operator::identity(2);

    const double en_bell = logarithmic_negativity(bell, 2, 2);
    const double mi_bell = quantum_mutual_information(bell, 2, 2);
    s.require("INFO-1: Bell |Phi+> has maximally mixed marginal, E_N == 1.0 ebit, and I(A:B) == 2 ln 2",
              operator_frobenius_norm(red_a - max_mix) < 1e-12 &&
                  std::fabs(en_bell - 1.0) < 1e-10 &&
                  std::fabs(mi_bell - 2.0 * std::log(2.0)) < 1e-10);

    // Product state |0><0| \otimes |+><+|: E_N == 0, I(A:B) == 0.
    const Operator s0 = basis_state(2, 0);
    const Operator s_plus = pure_state({Complex(inv_sq2, 0.0), Complex(inv_sq2, 0.0)});
    const Operator prod = kron(s0, s_plus);
    s.require("INFO-2: Separable product state has zero negativity and zero quantum mutual information",
              logarithmic_negativity(prod, 2, 2) < 1e-12 &&
                  quantum_mutual_information(prod, 2, 2) < 1e-12);

    // Trace distance & Uhlmann fidelity on orthogonal vs identical states.
    const Operator s1 = basis_state(2, 1);
    s.require("INFO-3: Trace distance and Uhlmann fidelity match exact bounds on orthogonal & identical states",
              std::fabs(trace_distance(s0, s1) - 1.0) < 1e-12 &&
                  std::fabs(uhlmann_fidelity(s0, s1) - 0.0) < 1e-12 &&
                  std::fabs(uhlmann_fidelity(s0, s_plus) - 0.5) < 1e-11 &&
                  std::fabs(uhlmann_fidelity(s_plus, s_plus) - 1.0) < 1e-11);

    // Quantum Data-Processing Inequality & Exact Petz Recovery Map on depolarizing channel.
    const double p = 0.30;
    const std::vector<Operator> depol = {
        Complex(std::sqrt(1.0 - 0.75 * p), 0.0) * Operator::identity(2),
        Complex(std::sqrt(0.25 * p), 0.0) * pauli_x(),
        Complex(std::sqrt(0.25 * p), 0.0) * pauli_y(),
        Complex(std::sqrt(0.25 * p), 0.0) * pauli_z(),
    };
    Operator rho_in(2), sigma_in(2);
    rho_in(0, 0) = 0.80; rho_in(1, 1) = 0.20; rho_in(0, 1) = 0.15; rho_in(1, 0) = 0.15;
    sigma_in(0, 0) = 0.40; sigma_in(1, 1) = 0.60; sigma_in(0, 1) = Complex(0.0, 0.10); sigma_in(1, 0) = Complex(0.0, -0.10);

    const Operator phi_rho = kraus_apply(depol, rho_in);
    const Operator phi_sigma = kraus_apply(depol, sigma_in);
    const double d_before = quantum_relative_entropy(rho_in, sigma_in);
    const double d_after = quantum_relative_entropy(phi_rho, phi_sigma);

    const auto petz_k = petz_recovery_kraus(depol, sigma_in);
    const Operator rec_sigma = kraus_apply(petz_k, phi_sigma);
    const auto petz_audit = certify_cptp(kraus_to_choi(petz_k), 2);
    s.require("INFO-4: Quantum DPI holds strictly (D_after < D_before) and Petz recovery is CPTP with R(Phi(sigma)) == sigma",
              d_after < d_before && d_after >= 0.0 &&
                  petz_audit.completely_positive && petz_audit.trace_preserving &&
                  operator_frobenius_norm(rec_sigma - sigma_in) < 1e-10);
  }

  // -------------------------------------------------------------------------
  // 3. Non-Markovian Backflow (BLP & RHP), POVM, and Spohn Entropy Production
  // -------------------------------------------------------------------------
  {
    const Operator H = Complex(0.5, 0.0) * pauli_z();
    const Operator sm = lowering();
    const Operator rho_a = basis_state(2, 0);
    const Operator rho_b = basis_state(2, 1);

    // 3a. Strictly Markovian channel: constant positive rate gamma(t) = 0.6.
    const std::vector<TimeDependentChannel> markov_ch = {
        {sm, [](double) { return 0.6; }}
    };
    const auto m1 = evolve_tcl2(H, markov_ch, rho_a, 4.0, 160);
    const auto m2 = evolve_tcl2(H, markov_ch, rho_b, 4.0, 160);
    const auto blp_m = blp_information_backflow(m1, m2);
    const auto rhp_m = rhp_cp_divisibility_step(H, markov_ch, 1.0, 1e-3);
    s.require("NM-1: Markovian Lindblad flow has zero BLP backflow and exact CP-divisibility (RHP == 0)",
              !blp_m.non_markovian && blp_m.backflow == 0.0 && rhp_m.cp_divisible);

    // 3b. Non-Markovian channel (oscillatory memory kernel): gamma(t) = 0.5 * (1 + 2.5 * cos(3 t))
    // goes temporarily negative around t = pi/3 (~1.05), driving trace-distance information revival
    // while keeping total integral Gamma(t) = int_0^t gamma(s) ds >= 0 (valid CPTP dynamical map!).
    const std::vector<TimeDependentChannel> nonmarkov_ch = {
        {sm, [](double t) { return 0.6 + 1.1 * std::cos(3.0 * t); }}
    };
    const auto nm1 = evolve_tcl2(H, nonmarkov_ch, rho_a, 3.0, 150);
    const auto nm2 = evolve_tcl2(H, nonmarkov_ch, rho_b, 3.0, 150);
    const auto blp_nm = blp_information_backflow(nm1, nm2);
    // At t = pi/3, cos(3 t) = -1 -> gamma = -0.5 < 0 (CP-indivisible window!).
    const auto rhp_nm = rhp_cp_divisibility_step(H, nonmarkov_ch, std::numbers::pi / 3.0, 1e-3);
    s.require("NM-2: Non-Markovian negative-rate TCL-2 triggers strictly positive BLP backflow & RHP witness",
              blp_nm.non_markovian && blp_nm.backflow > 0.05 &&
                  !rhp_nm.cp_divisible && rhp_nm.rhp_rate > 0.1);

    // 3c. Generalized POVM completeness & Born probabilities.
    const double eta = 0.7;
    Operator M0(2), M1(2);
    M0(0, 0) = std::sqrt(eta); M0(1, 1) = std::sqrt(1.0 - eta);
    M1(0, 0) = std::sqrt(1.0 - eta); M1(1, 1) = std::sqrt(eta);
    const auto povm = povm_measure({M0, M1}, rho_a);
    s.require("NM-3: Generalized POVM satisfies sum M_m^dag M_m = I and exact Born probabilities",
              povm.completeness_error < 1e-12 &&
                  std::fabs(povm.probabilities[0] - eta) < 1e-12 &&
                  std::fabs(povm.probabilities[1] - (1.0 - eta)) < 1e-12);

    // 3d. Spohn's entropy production rate on thermal qubit (decay + thermal excitation).
    const Operator L_down = Complex(std::sqrt(0.8), 0.0) * lowering();
    const Operator L_up = Complex(std::sqrt(0.2), 0.0) * dagger(lowering());
    const Lindbladian L_th = lindbladian(H, {L_down, L_up});
    const auto ss = stationary(L_th);
    const double sigma_ss = spohn_entropy_production_rate(L_th, ss.state, ss.state);
    Operator rho_neq(2);
    rho_neq(0, 0) = 0.85; rho_neq(1, 1) = 0.15; rho_neq(0, 1) = 0.12; rho_neq(1, 0) = 0.12;
    const double sigma_neq = spohn_entropy_production_rate(L_th, rho_neq, ss.state);
    s.require("NM-4: Spohn entropy production is strictly positive out of equilibrium and zero at rho_ss",
              sigma_neq > 0.2 && std::fabs(sigma_ss) < 1e-10);
  }

  return s.done();
}
