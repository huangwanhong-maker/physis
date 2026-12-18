// Checks of physis/quantum/registers.hpp against exact identities and independent constructions.
//
// - Gate identities on a random state of three qubits, held exactly (to rounding): HZH = X, S² = Z, T² = S,
//   HR_z(θ)H = R_x(θ), Y = iXZ, CNOT = (I ⊗ H) CZ (I ⊗ H), SWAP = three alternating CNOTs.
// - Pauli strings: ⟨ψ|P|ψ⟩ and tr(ρP) in place agree with tr(ρ P) for P built by physis's Kronecker products, on a
//   random state of four qubits, for every string of a list that includes Y's.
// - The density register and the state register agree after the same random circuit of four qubits.
// - A local Kraus channel on one qubit agrees with physis's kraus_apply of the Kraus operators tensored with
//   identities; the depolarising channel shrinks the Bloch vector by exactly 1 − p.
// - Partial traces agree with physis's partial_trace_a and partial_trace_b.
// - Entanglement entropy: a Bell state's qubit carries ln 2; a GHZ state of eight qubits carries ln 2 across
//   every cut, with ⟨X^{⊗8}⟩ = 1 and ⟨Z₀Z₇⟩ = 1; the W state of three qubits carries ln 3 − (2/3) ln 2; a
//   product state carries 0.
// - Reset of one qubit of a Bell pair leaves |0⟩⟨0| ⊗ I/2.
// - Teleportation: over 400 runs with outcomes drawn from calx's streams, the third qubit holds the random
//   input state after the corrections (infidelity below 1e-12 in every run), and each of the four outcomes
//   occurs with frequency 1/4 within four binomial standard deviations.
// - Measurement of |+⟩ 4000 times gives 1 with frequency 1/2 within four standard deviations; collapse leaves
//   the measured basis state.

#include <physis/quantum/information.hpp>
#include <physis/quantum/registers.hpp>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>

#include <cmath>
#include <limits>
#include <numbers>
#include <string>
#include <vector>

using namespace physis::quantum;
namespace g = physis::quantum::gates;

namespace {
double distance(const StateRegister& a, const StateRegister& b) {
  double m = 0;
  for (std::size_t i = 0; i < a.dimension(); i++) m = std::max(m, std::abs(a.amplitudes()[i] - b.amplitudes()[i]));
  return m;
}
double distance(const Operator& a, const Operator& b) {
  double m = 0;
  for (std::size_t i = 0; i < a.a.size(); i++) m = std::max(m, std::abs(a.a[i] - b.a[i]));
  return m;
}
}  // namespace

int main() {
  calx::verification::Suite s;
  calx::random::Stream rng(20261209, 1, 0, 0);

  // All bits of a size_t can be used, including the top bit. One
  // additional qubit would make the shift count undefined.
  {
    constexpr auto width = std::numeric_limits<std::size_t>::digits;
    std::string letters(width,'I');
    letters.front() = 'X';
    letters.back() = 'Z';
    const auto mask = pauli_masks(letters);
    s.require("Pauli mask spans a whole word",mask.x == (std::size_t{1} << (width-1)) && mask.z_or_y == 1);
    bool rejected = false;
    try { (void)pauli_masks(letters+"I"); } catch (const std::invalid_argument&) { rejected = true; }
    s.require("Pauli mask rejects excess width before shifting",rejected);
    const auto invalid = [](auto f) {
      try { f(); } catch (const std::invalid_argument&) { return true; }
      return false;
    };
    s.require("state dimension validated before allocation", invalid([] { StateRegister a(25); }) &&
              invalid([] { StateRegister a(width); }) && invalid([&] { StateRegister::random(width, rng); }));
    s.require("density dimension validated before allocation", invalid([] { DensityRegister a(11); }) &&
              invalid([] { DensityRegister a(width); }));
    const std::vector<std::size_t> too_many(width, 0);
    const StateRegister v(2);
    const DensityRegister d(2);
    s.require("reject repeated retained qubits", invalid([&] { v.reduced({1, 1}); }) &&
              invalid([&] { d.reduced({0, 0}); }));
    s.require("reject overlong retained lists before shifting", invalid([&] { v.reduced(too_many); }) &&
              invalid([&] { d.reduced(too_many); }));
    s.require("empty retained list leaves a scalar trace", v.reduced({})(0,0) == 1. && d.reduced({})(0,0) == 1.);
  }

  // Gate identities.
  {
    const StateRegister psi = StateRegister::random(3, rng);
    double worst = 0;
    auto both = [&](auto lhs, auto rhs) {
      StateRegister a = psi, b = psi;
      lhs(a), rhs(b);
      worst = std::max(worst, distance(a, b));
    };
    both([](StateRegister& r) { r.apply(g::h(), 1), r.apply(g::z(), 1), r.apply(g::h(), 1); }, [](StateRegister& r) { r.apply(g::x(), 1); });
    both([](StateRegister& r) { r.apply(g::s(), 2), r.apply(g::s(), 2); }, [](StateRegister& r) { r.apply(g::z(), 2); });
    both([](StateRegister& r) { r.apply(g::t(), 0), r.apply(g::t(), 0); }, [](StateRegister& r) { r.apply(g::s(), 0); });
    both([](StateRegister& r) { r.apply(g::h(), 0), r.apply(g::rz(0.731), 0), r.apply(g::h(), 0); }, [](StateRegister& r) { r.apply(g::rx(0.731), 0); });
    both([](StateRegister& r) { r.apply(g::y(), 1); }, [](StateRegister& r) { r.apply(g::z(), 1), r.apply(g::x(), 1), r.apply(g::matrix(Complex(0, 1), 0, 0, Complex(0, 1)), 1); });
    both([](StateRegister& r) { r.apply(g::cnot(), 0, 2); }, [](StateRegister& r) { r.apply(g::h(), 2), r.apply(g::cz(), 0, 2), r.apply(g::h(), 2); });
    both([](StateRegister& r) { r.apply(g::swap(), 2, 0); }, [](StateRegister& r) { r.apply(g::cnot(), 2, 0), r.apply(g::cnot(), 0, 2), r.apply(g::cnot(), 2, 0); });
    s.check("registers: seven gate identities on a random state", worst, 1e-14);
  }

  // Pauli strings against Kronecker products.
  {
    const StateRegister psi = StateRegister::random(4, rng);
    const DensityRegister rho = DensityRegister::from(psi);
    const Operator full = psi.density();
    double worst = 0;
    for (const std::string p : {"XIII", "IYZI", "ZZZZ", "YYXI", "XYZY", "IIIY", "YIYI"}) {
      const double exact = expectation(full, pauli_operator(p)).real();
      worst = std::max({worst, std::fabs(psi.expectation(p) - exact), std::fabs(rho.expectation(p) - exact)});
      StateRegister moved = psi;
      moved.apply_pauli(p);  // P|ψ⟩ against the operator applied to the vector
      const Operator P = pauli_operator(p);
      for (std::size_t i = 0; i < psi.dimension(); i++) {
        Complex v = 0;
        for (std::size_t j = 0; j < psi.dimension(); j++) v += P(i, j) * psi.amplitudes()[j];
        worst = std::max(worst, std::abs(v - moved.amplitudes()[i]));
      }
    }
    s.check("registers: Pauli strings in place equal Kronecker products", worst, 1e-14);
  }

  // Density register against state register after a random circuit.
  {
    StateRegister psi(4);
    DensityRegister rho(4);
    for (int layer = 0; layer < 6; layer++) {
      for (std::size_t q = 0; q < 4; q++) {
        const double a = rng.uniform(0, 6.28), b = rng.uniform(0, 6.28);
        psi.apply(g::ry(a), q), rho.apply(g::ry(a), q);
        psi.apply(g::rz(b), q), rho.apply(g::rz(b), q);
      }
      for (std::size_t q = layer % 2; q + 1 < 4; q += 2) psi.apply(g::cz(), q, q + 1), rho.apply(g::cz(), q, q + 1);
      psi.apply(g::cnot(), 3, 0), rho.apply(g::cnot(), 3, 0);
    }
    s.check("registers: density and vector agree after a random circuit", distance(rho.state(), psi.density()), 1e-13);
  }

  // Local channels against tensored Kraus operators.
  {
    const DensityRegister start = DensityRegister::from(StateRegister::random(3, rng));
    double worst = 0;
    for (const auto& kraus : {local_channels::amplitude_damping(0.3), local_channels::dephasing(0.2), local_channels::depolarising(0.45)}) {
      DensityRegister r = start;
      r.channel(kraus, 1);
      std::vector<Operator> full;
      for (const auto& K : kraus) full.push_back(kron(kron(Operator::identity(2), operator_of(K)), Operator::identity(2)));
      worst = std::max(worst, distance(r.state(), kraus_apply(full, start.state())));
    }
    s.check("registers: local channels equal tensored Kraus maps", worst, 1e-14);
    DensityRegister one = DensityRegister::from(StateRegister::random(1, rng));
    const double x0 = one.expectation("X"), y0 = one.expectation("Y"), z0 = one.expectation("Z");
    one.channel(local_channels::depolarising(0.37), 0);
    s.check("registers: depolarisation shrinks the Bloch vector by 1 − p",
            std::max({std::fabs(one.expectation("X") - 0.63 * x0), std::fabs(one.expectation("Y") - 0.63 * y0), std::fabs(one.expectation("Z") - 0.63 * z0)}), 1e-15);
  }

  // Partial traces.
  {
    const StateRegister psi = StateRegister::random(5, rng);
    const DensityRegister rho = DensityRegister::from(psi);
    const Operator full = psi.density();
    const double e1 = distance(psi.reduced({0, 1}), partial_trace_b(full, 4, 8));
    const double e2 = distance(rho.reduced({2, 3, 4}), partial_trace_a(full, 4, 8));
    s.check("registers: partial traces equal physis's", std::max(e1, e2), 1e-14);
  }

  // Entanglement entropies of known states.
  {
    StateRegister bell(2);
    bell.apply(g::h(), 0), bell.apply(g::cnot(), 0, 1);
    StateRegister ghz(8);
    ghz.apply(g::h(), 0);
    for (std::size_t q = 1; q < 8; q++) ghz.apply(g::cnot(), q - 1, q);
    double worst = std::fabs(von_neumann_entropy(bell.reduced({0})) - std::numbers::ln2);
    for (std::size_t k = 1; k <= 4; k++) {
      std::vector<std::size_t> keep;
      for (std::size_t q = 0; q < k; q++) keep.push_back(q);
      worst = std::max(worst, std::fabs(von_neumann_entropy(ghz.reduced(keep)) - std::numbers::ln2));
    }
    worst = std::max({worst, std::fabs(ghz.expectation("XXXXXXXX") - 1), std::fabs(ghz.expectation("ZIIIIIIZ") - 1)});
    const double r3 = 1 / std::sqrt(3.0);
    const StateRegister w = StateRegister::from({0, r3, r3, 0, r3, 0, 0, 0});
    worst = std::max(worst, std::fabs(von_neumann_entropy(w.reduced({1})) - (std::log(3.0) - 2.0 / 3 * std::numbers::ln2)));
    StateRegister product(3);
    product.apply(g::ry(0.4), 0), product.apply(g::rx(1.1), 1);
    worst = std::max(worst, std::fabs(von_neumann_entropy(product.reduced({0}))));
    s.check("registers: entropies of Bell, GHZ, W and product states", worst, 1e-12);
  }

  // Reset of a Bell pair's qubit.
  {
    StateRegister bell(2);
    bell.apply(g::h(), 0), bell.apply(g::cnot(), 0, 1);
    DensityRegister r = DensityRegister::from(bell);
    r.reset(0);
    Operator want(4);
    want(0, 0) = 0.5, want(1, 1) = 0.5;
    s.check("registers: reset leaves |0⟩⟨0| ⊗ I/2", distance(r.state(), want), 1e-15);
  }

  // Teleportation.
  {
    const int runs = 400;
    int counts[4] = {0, 0, 0, 0};
    double worst = 0;
    for (int k = 0; k < runs; k++) {
      calx::random::Stream local(20261209, 2, static_cast<std::uint32_t>(k), 0);
      const StateRegister input = StateRegister::random(1, local);
      StateRegister r = StateRegister::from({input.amplitudes()[0], 0, 0, 0, input.amplitudes()[1], 0, 0, 0});
      r.apply(g::h(), 1), r.apply(g::cnot(), 1, 2);
      r.apply(g::cnot(), 0, 1), r.apply(g::h(), 0);
      const int m0 = r.measure(0, local), m1 = r.measure(1, local);
      if (m1) r.apply(g::x(), 2);
      if (m0) r.apply(g::z(), 2);
      counts[2 * m0 + m1]++;
      const Operator out = r.reduced({2});
      worst = std::max(worst, 1 - uhlmann_fidelity(out, input.density()));
    }
    s.check("registers: teleportation reproduces the input in every run", worst, 1e-12);
    double dev = 0;
    for (int c : counts) dev = std::max(dev, std::fabs(c / double(runs) - 0.25));
    s.check("registers: teleportation's four outcomes are equally likely", dev, 4 * std::sqrt(0.25 * 0.75 / runs));
  }

  // Measurement statistics and collapse.
  {
    const int n = 4000;
    int ones = 0;
    bool collapsed = true;
    for (int k = 0; k < n; k++) {
      StateRegister plus(1);
      plus.apply(g::h(), 0);
      const int m = plus.measure(0, rng);
      ones += m;
      collapsed = collapsed && std::fabs(plus.probability_one(0) - m) < 1e-15;
    }
    s.check("registers: |+⟩ reads 1 half of the time", ones / double(n) - 0.5, 4 * std::sqrt(0.25 / n));
    s.require("registers: measurement collapses to the basis state read", collapsed);
  }
  return s.done();
}
