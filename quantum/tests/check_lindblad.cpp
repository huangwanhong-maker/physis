// Checks of physis/quantum/lindblad.hpp against closed forms.
//
// - The generator keeps the trace and Hermitian matrices; a propagated state stays a state (trace 1, Hermitian,
//   eigenvalues not negative) for random Hamiltonians and jumps.
// - Spontaneous emission (H = ω σ_z / 2, L = √γ σ_−): the excited population is e^{−γt}, the coherence
//   e^{−γt/2 − iωt}; the spectrum of 𝓛 is {0, −γ, −γ/2 ± iω}; the stationary state is the lower level, unique,
//   with the gap γ/2.
// - Pure dephasing (L = √(γ/2) σ_z): populations are kept and the coherence decays at γ; the stationary states
//   are a space of dimension 2, and that is reported.
// - A driven atom at resonance (H = Ω σ_x / 2, L = √γ σ_−): the stationary excited population Ω²/(γ² + 2Ω²)
//   and the eigenvalues −γ/2 and −3γ/4 ± √(γ²/16 − Ω²) (Torrey 1949, Phys. Rev. 76, 1059), which meet at γ = 4Ω.
// - A damped oscillator (H = ω a†a, L = √κ a): from a coherent state ⟨a⟩ = α e^{−(κ/2 + iω)t} and
//   ⟨a†a⟩ = |α|² e^{−κt}; with a thermal bath (L = √(κ(n̄ + 1)) a, √(κ n̄) a†) the stationary ⟨a†a⟩ is n̄.
// - Tensor products: two spins that do not interact evolve as the product of their states.
// - Quantum jumps: the mean of the excited population over paths of a driven, decaying atom follows the master
//   equation within its standard error, and a path of pure decay jumps once at most.

#include <physis/quantum/lindblad.hpp>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>

#include <cmath>
#include <string>

using namespace physis::quantum;

int main() {
  calx::verification::Suite s;
  const Complex i(0, 1);

  // ---- the generator keeps states states ----
  {
    calx::random::Stream r(3, 1, 0, 0);
    double trace_drift = 0, hermitian_drift = 0, least = 1;
    for (int trial = 0; trial < 6; trial++) {
      const std::size_t n = 2 + static_cast<std::size_t>(trial % 3);
      Operator H(n), A(n), B(n), psi_state(n);
      for (std::size_t a = 0; a < n; a++)
        for (std::size_t b = 0; b < n; b++) {
          H(a, b) = Complex(r.normal(), r.normal());
          A(a, b) = Complex(r.normal(), r.normal()) * 0.5, B(a, b) = Complex(r.normal(), r.normal()) * 0.5;
        }
      H = Complex(0.5) * (H + dagger(H));
      const Lindbladian L = lindbladian(H, {A, B});
      std::vector<Complex> psi(n);
      for (auto& c : psi) c = Complex(r.normal(), r.normal());
      const Operator rho = evolved(L, pure_state(psi), 0.7);
      trace_drift = std::max(trace_drift, std::abs(trace(rho) - Complex(1)));
      const Operator anti = rho - dagger(rho);
      for (const auto& v : anti.a) hermitian_drift = std::max(hermitian_drift, std::abs(v));
      // The least eigenvalue of a Hermitian matrix, from its real embedding.
      calx::linalg::Matrix real(2 * n);
      for (std::size_t a = 0; a < n; a++)
        for (std::size_t b = 0; b < n; b++) real(a, b) = rho(a, b).real(), real(a, b + n) = -rho(a, b).imag(), real(a + n, b) = rho(a, b).imag(), real(a + n, b + n) = rho(a, b).real();
      for (const auto& l : calx::linalg::eigenvalues(real)) least = std::min(least, l.real());
    }
    s.check("a propagated state keeps its trace, for random Hamiltonians and jumps", trace_drift, 1e-12);
    s.check("and stays Hermitian", hermitian_drift, 1e-12);
    s.require("and positive", least > -1e-12, std::to_string(least));
  }

  // ---- spontaneous emission ----
  {
    const double omega = 3, gamma = 0.8, t = 1.3;
    const Lindbladian L = lindbladian(Complex(omega / 2) * pauli_z(), {Complex(std::sqrt(gamma)) * lowering()});
    const Operator rho = evolved(L, pure_state({Complex(std::sqrt(0.7)), Complex(std::sqrt(0.3))}), t);
    s.check("spontaneous emission: the excited population 0.7 exp(-gamma t)", rho(0, 0).real() - 0.7 * std::exp(-gamma * t), 1e-13);
    s.check("the coherence sqrt(0.21) exp(-gamma t / 2 - i omega t)", std::abs(rho(0, 1) - std::sqrt(0.21) * std::exp(Complex(-gamma * t / 2, -omega * t))), 1e-13);
    const auto eig = spectrum(L);
    double worst = 0;
    for (const Complex& l : eig) {
      double nearest = 1e300;
      for (const Complex& want : {Complex(0, 0), Complex(-gamma, 0), Complex(-gamma / 2, omega), Complex(-gamma / 2, -omega)}) nearest = std::min(nearest, std::abs(l - want));
      worst = std::max(worst, nearest);
    }
    s.check("the spectrum of the generator: 0, -gamma, -gamma/2 +- i omega", worst, 1e-10);
    const Stationary st = stationary(L);
    s.check("the stationary state is the lower level", std::abs(st.state(1, 1) - Complex(1)) + std::abs(st.state(0, 0)) + st.residual, 1e-12);
    s.require("it is unique", st.dimension == 1);
    s.check("the gap gamma / 2", st.gap - gamma / 2, 1e-10);
  }

  // ---- pure dephasing ----
  {
    const double gamma = 0.6, t = 2;
    const Lindbladian L = lindbladian(Operator(2), {Complex(std::sqrt(gamma / 2)) * pauli_z()});
    const Operator rho = evolved(L, pure_state({Complex(std::sqrt(0.7)), Complex(std::sqrt(0.3))}), t);
    s.check("dephasing keeps the populations and damps the coherence at gamma", std::fabs(rho(0, 0).real() - 0.7) + std::abs(rho(0, 1) - std::sqrt(0.21) * std::exp(-gamma * t)), 1e-13);
    s.require("its stationary states are a space of dimension 2, and that is reported", stationary(L).dimension == 2, std::to_string(stationary(L).dimension));
  }

  // ---- a driven atom at resonance ----
  {
    const double Omega = 0.5, gamma = 1;
    const Lindbladian L = lindbladian(Complex(Omega / 2) * pauli_x(), {Complex(std::sqrt(gamma)) * lowering()});
    const Stationary st = stationary(L);
    s.check("a driven atom: the stationary excited population Omega^2 / (gamma^2 + 2 Omega^2)", st.state(0, 0).real() - Omega * Omega / (gamma * gamma + 2 * Omega * Omega), 1e-12);
    const auto torrey = [&](double g, double W) {
      const Lindbladian M = lindbladian(Complex(W / 2) * pauli_x(), {Complex(std::sqrt(g)) * lowering()});
      const Complex root = std::sqrt(Complex(g * g / 16 - W * W, 0));
      double worst = 0;
      for (const Complex& l : spectrum(M)) {
        double nearest = 1e300;
        for (const Complex& want : {Complex(0, 0), Complex(-g / 2, 0), -0.75 * g + root, -0.75 * g - root}) nearest = std::min(nearest, std::abs(l - want));
        worst = std::max(worst, nearest);
      }
      return worst;
    };
    s.check("its eigenvalues -gamma/2 and -3 gamma/4 +- sqrt(gamma^2/16 - Omega^2), underdamped", torrey(1, 0.5), 1e-10);
    s.check("the same, overdamped", torrey(1, 0.1), 1e-10);
    s.check("they meet at gamma = 4 Omega, to the square root of rounding", torrey(1, 0.25), 1e-6);
  }

  // ---- a damped oscillator ----
  {
    const std::size_t N = 24;
    const double omega = 2, kappa = 0.5, t = 1.1;
    const Complex alpha(0.9, 0.4);
    const Operator a = annihilation(N), number = dagger(a) * a;
    std::vector<Complex> coherent(N);
    Complex term = 1;
    for (std::size_t k = 0; k < N; k++) coherent[k] = term, term *= alpha / std::sqrt(static_cast<double>(k + 1));
    const Lindbladian L = lindbladian(Complex(omega) * number, {Complex(std::sqrt(kappa)) * a});
    const Operator rho = evolved(L, pure_state(coherent), t);
    s.check("a damped oscillator from a coherent state: <a> = alpha exp(-(kappa/2 + i omega) t)", std::abs(expectation(rho, a) - alpha * std::exp(Complex(-kappa * t / 2, -omega * t))), 1e-9);
    s.check("and <a+ a> = |alpha|^2 exp(-kappa t)", expectation(rho, number).real() - std::norm(alpha) * std::exp(-kappa * t), 1e-9);
    const double nbar = 0.5;
    const Lindbladian thermal = lindbladian(Complex(omega) * number, {Complex(std::sqrt(kappa * (nbar + 1))) * a, Complex(std::sqrt(kappa * nbar)) * dagger(a)});
    const Stationary st = stationary(thermal);
    s.check("in a thermal bath the stationary <a+ a> is nbar", expectation(st.state, number).real() - nbar, 1e-6);
    s.check("and the populations fall as (nbar / (nbar + 1))^n", st.state(1, 1).real() / st.state(0, 0).real() - nbar / (nbar + 1), 1e-8);
  }

  // ---- tensor products ----
  {
    const Operator I = Operator::identity(2);
    const Lindbladian one = lindbladian(Complex(0.5) * pauli_x(), {Complex(0.6) * lowering()}), other = lindbladian(Complex(1.5) * pauli_z(), {Complex(0.3) * pauli_z()});
    const Lindbladian both = lindbladian(kron(one.hamiltonian, I) + kron(I, other.hamiltonian), {kron(one.jumps[0], I), kron(I, other.jumps[0])});
    const Operator r1 = pure_state({Complex(1), Complex(0)}), r2 = pure_state({Complex(0.6), Complex(0, 0.8)});
    const Operator together = evolved(both, kron(r1, r2), 0.9), apart = kron(evolved(one, r1, 0.9), evolved(other, r2, 0.9));
    double worst = 0;
    for (std::size_t k = 0; k < together.a.size(); k++) worst = std::max(worst, std::abs(together.a[k] - apart.a[k]));
    s.check("two spins that do not interact evolve as the product of their states", worst, 1e-13);
  }

  // ---- quantum jumps ----
  {
    const double Omega = 1.2, gamma = 0.7, t = 3, h = 0.002;
    const Lindbladian L = lindbladian(Complex(Omega / 2) * pauli_x(), {Complex(std::sqrt(gamma)) * lowering()});
    const std::size_t paths = 3000;
    double sum = 0, squares = 0;
    for (std::size_t p = 0; p < paths; p++) {
      calx::random::Stream r(7, 2, static_cast<std::uint32_t>(p), 0);
      const JumpPath path = jump_path(L, {Complex(0), Complex(1)}, t, h, r, 100000);
      const double excited = std::norm(path.states.back()[0]);
      sum += excited, squares += excited * excited;
    }
    const double mean = sum / static_cast<double>(paths), error = std::sqrt((squares / static_cast<double>(paths) - mean * mean) / static_cast<double>(paths));
    const double exact = evolved(L, basis_state(2, 1), t)(0, 0).real();
    s.check("quantum jumps: the mean excited population over 3000 paths against the master equation, in standard errors", (mean - exact) / error, 3.5);
    const Lindbladian decay = lindbladian(Operator(2), {Complex(std::sqrt(gamma)) * lowering()});
    std::size_t most = 0, jumped = 0;
    for (std::size_t p = 0; p < 2000; p++) {
      calx::random::Stream r(9, 3, static_cast<std::uint32_t>(p), 0);
      const JumpPath path = jump_path(decay, {Complex(1), Complex(0)}, 2, 0.002, r, 100000);
      most = std::max(most, path.jumps.size()), jumped += !path.jumps.empty();
    }
    s.require("a path of pure decay jumps once at most", most == 1);
    s.check("and the share that has jumped by t = 2 is 1 - exp(-gamma t), in standard errors",
            (static_cast<double>(jumped) / 2000 - (1 - std::exp(-gamma * 2))) / std::sqrt(std::exp(-gamma * 2) * (1 - std::exp(-gamma * 2)) / 2000), 3.5);
  }

  return s.done();
}
