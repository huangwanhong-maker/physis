// Checks of physis/quantum/spin_models.hpp against exact results and independent methods.
//
// - The transverse-field Ising ring: the ground energy by exact diagonalisation equals the free-fermion sum
//   −Σ_k √(J² + h² − 2Jh cos k), k = (2m − 1)π/N (Pfeuty 1970), at N = 4, 6, 8 and h/J = 0.5, 1, 2 (1e-10).
// - The open XX chain (XXZ at Δ = 0, N = 7): the ground energy equals the sum of the negative single-particle
//   energies 4J cos(πm/(N + 1)) (1e-10).
// - The Heisenberg ring of four spins (XXZ at Δ = 1): E₀ = −8J in Pauli units (−2J in spin units, from
//   H = (J/2)(S² − S_A² − S_B²)); and [H, Σ Z_i] = 0 exactly in the Pauli algebra, for the ring of six.
// - The Pauli algebra: XY = iZ, YX = −iZ, and the dense matrix of a sum equals Σ c_k P_k built by Kronecker
//   products; the Rydberg Hamiltonian's diagonal equals −Δ Σ n_i + Σ C₆/r⁶ n_i n_j summed bit by bit.
// - Rydberg drive: one atom at resonance is excited as sin²(Ωt/2) (1e-12); two atoms well inside the blockade
//   radius (C₆/r⁶ = V = 200 Ω) are driven to (|01⟩ + |10⟩)/√2 at √2 Ω: at t = π/(√2 Ω) the single-excitation
//   population falls short of 1, and the doubly excited one rises above 0, each by less than 4(Ω/V)² (second
//   order in the coupling Ω/√2 of the pair state to |11⟩ over its detuning V, at most 2(Ω/V)², with the same
//   order for the shift of the collective frequency).
// - Exact evolution keeps ⟨H⟩ (1e-12) and the norm; the second-order product formula on a random state of the
//   Ising ring of six converges with order 2 (observed order within 0.15 of 2) and its error lies below the
//   commutator bound of Childs et al. (2021).
// - Open evolution: the Strang splitting with local amplitude damping and dephasing on a chain of three agrees
//   with physis's exact GKSL propagator, its error falling with order 2 in the step (within 0.2), stays a state
//   (trace 1, Hermitian), and for J = 0 reproduces a qubit's T₁ and T₂ decay in closed form (1e-12).

#include <physis/quantum/spin_models.hpp>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>

#include <cmath>
#include <numbers>
#include <vector>

using namespace physis::quantum;

namespace {
double vector_distance(const std::vector<Complex>& a, const std::vector<Complex>& b) {
  double s = 0;
  for (std::size_t i = 0; i < a.size(); i++) s += std::norm(a[i] - b[i]);
  return std::sqrt(s);
}
double operator_distance(const Operator& a, const Operator& b) {
  double m = 0;
  for (std::size_t i = 0; i < a.a.size(); i++) m = std::max(m, std::abs(a.a[i] - b.a[i]));
  return m;
}
}  // namespace

int main() {
  calx::verification::Suite s;
  calx::random::Stream rng(20261209, 3, 0, 0);

  // The transverse-field Ising ring against free fermions.
  {
    double worst = 0;
    for (std::size_t n : {4u, 6u, 8u})
      for (double h : {0.5, 1.0, 2.0}) {
        const double e = diagonalise(transverse_field_ising_chain(n, 1.0, h, true)).ground();
        worst = std::max(worst, std::fabs(e - transverse_field_ising_ground_energy(n, 1.0, h)));
      }
    s.check("spin models: Ising ring's ground energy equals free fermions'", worst, 1e-10);
  }
  // The XX chain and the Heisenberg ring.
  {
    s.check("spin models: open XX chain's ground energy equals free fermions'", diagonalise(xxz_chain(7, 0.8, 0, false)).ground() - xx_open_ground_energy(7, 0.8), 1e-10);
    s.check("spin models: Heisenberg ring of four, E₀ = −8J", diagonalise(xxz_chain(4, 1.3, 1, true)).ground() + 8 * 1.3, 1e-10);
    PauliSum total{6, {}};
    for (std::size_t i = 0; i < 6; i++) total.add(1, total.string_of({{i, 'Z'}}));
    s.check("spin models: XXZ keeps Σ Z exactly", coefficient_norm(commutator(as_map(xxz_chain(6, 1, 0.7, true)), as_map(total))), 0);
  }
  // The Pauli algebra and dense matrices.
  {
    const auto xy = pauli_product("X", "Y"), yx = pauli_product("Y", "X");
    s.require("spin models: XY = iZ and YX = −iZ", xy.second == "Z" && xy.first == Complex(0, 1) && yx.second == "Z" && yx.first == Complex(0, -1));
    PauliSum h{3, {}};
    h.add(0.7, "XYZ"), h.add(-1.2, "ZZI"), h.add(0.3, "IYY"), h.add(2.0, "III");
    Operator built(8);
    for (const auto& t : h.terms) built = built + Complex(t.coefficient) * pauli_operator(t.letters);
    s.check("spin models: dense matrix equals Σ c P by Kronecker products", operator_distance(dense(h), built), 1e-15);
    const std::vector<Atom> atoms{{0, 0}, {5e-6, 0}, {2e-6, 4e-6}, {9e-6, 3e-6}};
    const double C6 = 2 * std::numbers::pi * 862690e6 * 1e-36, Delta = 2 * std::numbers::pi * 3e6;
    const Operator D = dense(rydberg_diagonal(atoms, C6, Delta));
    double worst = 0;
    for (std::size_t i = 0; i < 16; i++) {
      double e = 0;
      for (std::size_t a = 0; a < 4; a++) {
        const bool na = (i >> (3 - a)) & 1;
        if (na) e -= Delta;
        for (std::size_t b = a + 1; b < 4; b++)
          if (na && ((i >> (3 - b)) & 1)) e += van_der_waals(atoms[a], atoms[b], C6);
      }
      worst = std::max(worst, std::fabs(D(i, i).real() - e) / std::fabs(Delta));
    }
    s.check("spin models: Rydberg diagonal equals the bit-by-bit sum (relative)", worst, 1e-12);
  }
  // Rydberg drive: one atom, and the blockaded pair.
  {
    const double Omega = 1.0;
    const Spectrum one = diagonalise(rydberg({{0, 0}}, 1.0, Omega, 0));
    double worst = 0;
    for (double t : {0.3, 1.7, 3.1, 5.9}) {
      const auto psi = evolve_exactly(one, {1, 0}, t);
      worst = std::max(worst, std::fabs(std::norm(psi[1]) - std::pow(std::sin(Omega * t / 2), 2)));
    }
    s.check("spin models: one atom's Rabi oscillation sin²(Ωt/2)", worst, 1e-12);
    const double V = 200 * Omega;  // C₆ = V r⁶ at r = 1
    const Spectrum pair = diagonalise(rydberg({{0, 0}, {1, 0}}, V, Omega, 0));
    const auto psi = evolve_exactly(pair, {1, 0, 0, 0}, std::numbers::pi / (std::sqrt(2.0) * Omega));
    const double rydberg_population = std::norm(psi[1]) + std::norm(psi[2]) + 2 * std::norm(psi[3]);
    s.check("spin models: blockaded pair excited at √2 Ω (population deficit)", 1 - (std::norm(psi[1]) + std::norm(psi[2])), 4 * std::pow(Omega / V, 2));
    s.check("spin models: blockaded pair's double excitation", std::norm(psi[3]), 4 * std::pow(Omega / V, 2));
    s.require("spin models: blockaded pair's mean Rydberg number near 1", std::fabs(rydberg_population - 1) < 4 * std::pow(Omega / V, 2));
  }
  // Exact and product-formula evolution.
  {
    const PauliSum h = transverse_field_ising_chain(6, 1.0, 0.7, true);
    const Spectrum sp = diagonalise(h);
    const StateRegister start = StateRegister::random(6, rng);
    const auto& psi0 = start.amplitudes();
    const double e0 = energy(h, psi0);
    const auto late = evolve_exactly(sp, psi0, 37.0);
    double nrm = 0;
    for (const auto& c : late) nrm += std::norm(c);
    s.check("spin models: exact evolution keeps the energy and the norm", std::max(std::fabs(energy(h, late) - e0), std::fabs(nrm - 1)), 1e-12);
    const double t = 2.0;
    const auto exact = evolve_exactly(sp, psi0, t);
    const double err1 = vector_distance(evolve_by_product_formula(h, psi0, t, 40), exact);
    const double err2 = vector_distance(evolve_by_product_formula(h, psi0, t, 80), exact);
    s.check("spin models: product formula of order 2", calx::verification::order(err1, err2) - 2, 0.15);
    const double bound = product_formula_error_bound(h, t, 40);
    s.require("spin models: product formula's error below the commutator bound", err1 <= bound,
              "error " + calx::verification::exponential(err1) + ", bound " + calx::verification::exponential(bound));
  }
  // Open evolution against physis's exact propagator.
  {
    const PauliSum h = transverse_field_ising_chain(3, 1.0, 0.8, false);
    const std::vector<LocalRates> rates{{0.05, 0.10}, {0.08, 0.02}, {0.03, 0.12}};
    const DensityRegister start = DensityRegister::from(StateRegister::random(3, rng));
    const double t = 3.0;
    const OpenSpinEvolution coarse(h, rates, 0.1), fine(h, rates, 0.05);
    const Lindbladian L = lindbladian(dense(h), coarse.jump_operators());
    const Operator exact = evolved(L, start.state(), t);
    DensityRegister a = start, b = start;
    coarse.advance(a, 30), fine.advance(b, 60);
    const double ea = operator_distance(a.state(), exact), eb = operator_distance(b.state(), exact);
    s.check("spin models: open splitting converges to the exact GKSL propagator with order 2", calx::verification::order(ea, eb) - 2, 0.2);
    s.check("spin models: open splitting's error at δ = 0.05", eb, 1e-3);
    s.check("spin models: open splitting keeps the trace and Hermiticity",
            std::max(std::fabs(b.trace_real() - 1), operator_distance(b.state(), dagger(b.state()))), 1e-13);
    // T₁ and T₂ in closed form: one spin with a field along z.
    PauliSum hz{1, {}};
    hz.add(0.9, "Z");
    const double g1 = 0.2, gphi = 0.3;
    const OpenSpinEvolution single(hz, {{g1, gphi}}, 0.01);
    DensityRegister q = DensityRegister::from(StateRegister::from({std::sqrt(0.3), std::sqrt(0.7)}));
    const double x0 = q.expectation("X");
    single.advance(q, 500);
    const double tt = 5.0, coherence = std::exp(-(g1 / 2 + gphi) * tt);
    const double want_z = 1 - 2 * 0.7 * std::exp(-g1 * tt), want_x = x0 * coherence * std::cos(2 * 0.9 * tt);
    s.check("spin models: T₁ and T₂ in closed form",
            std::max(std::fabs(q.expectation("Z") - want_z), std::fabs(q.expectation("X") - want_x)), 1e-12);
  }
  return s.done();
}
