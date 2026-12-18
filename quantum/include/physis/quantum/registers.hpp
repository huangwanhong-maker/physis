// Registers of qubits: states of n two-level systems as vectors of 2ⁿ amplitudes or as density matrices of order
// 2ⁿ, the standard gates applied in place, Pauli strings, partial traces, reset, local channels and measurement.
//
// Conventions. A qubit's basis is (|0⟩, |1⟩) with Z|0⟩ = +|0⟩, as physis's pauli_z has it (lindblad.hpp), so
// that a register's operators are the Kronecker products of physis's single-spin operators. Qubit 0 is the
// slowest index: the basis state |b₀ b₁ … b_{n−1}⟩ has the index Σ_q b_q 2^{n−1−q}, which is the order of
// physis's kron(), so that kron(A₀, A₁, …) acts on qubit 0 with A₀. A two-qubit gate is a 4 × 4 matrix in the
// basis |00⟩, |01⟩, |10⟩, |11⟩ of (first, second) qubit, whatever their places in the register. |0⟩ is taken as
// the ground state: amplitude damping relaxes towards it.
//
// The gates (Nielsen and Chuang 2010, Quantum Computation and Quantum Information, §4.2–4.3): H, X, Y, Z,
// S = diag(1, i), T = diag(1, e^{iπ/4}), the rotations R_a(θ) = e^{−iθσ_a/2}, the phase P(φ) = diag(1, e^{iφ}),
// CNOT, CZ, SWAP and a controlled single-qubit gate. A gate is applied in place: on a vector in O(2ⁿ), on a
// density matrix as ρ ↦ UρU† in O(4ⁿ), never by forming the operator on the whole register.
//
// A Pauli string P = σ_{a₀} ⊗ … ⊗ σ_{a_{n−1}} (a letter of I, X, Y, Z per qubit) maps the basis state |i⟩ to
// phase(i) |i ⊕ x⟩, where x marks the qubits carrying X or Y and phase(i) = i^{#Y} (−1)^{|i ∧ (z ∨ y)|}, z and y
// marking the qubits carrying Z and Y (since Y|b⟩ = i(−1)^b |1 − b⟩). Hence ⟨ψ|P|ψ⟩ = Σ_i ψ̄_{i⊕x} phase(i) ψ_i and
// tr(ρP) = Σ_i ρ_{i, i⊕x} phase(i), each in O(2ⁿ).
//
// Local channels are given by their Kraus operators on one qubit (Nielsen and Chuang 2010, §8.3): amplitude
// damping with probability γ (K₀ = diag(1, √(1−γ)), K₁ = √γ |0⟩⟨1|), dephasing ρ ↦ (1−q)ρ + qZρZ, depolarisation
// ρ ↦ (1−p)ρ + p I/2 (which shrinks the Bloch vector by 1 − p), and the bit flip. A channel on one qubit of a
// density register costs O(4ⁿ). Reset of a qubit is ρ ↦ |0⟩⟨0| ⊗ tr_q ρ; replacing it by a state σ is
// ρ ↦ σ ⊗ tr_q ρ (the input of a quantum reservoir).
//
// Measurement in the computational basis draws the outcome from calx's keyed streams with the Born
// probability and collapses the state; a whole register is sampled by inversion of its probabilities (calx's
// categorical). Measurement in another basis is a rotation before it.
//
// Limits. Vectors serve n up to about 20 in memory, the checks use n ≤ 10; density matrices n up to about 7
// (a matrix of order 128); there is no stabiliser or tensor-network representation. Checks:
// tests/check_registers.cpp.
#pragma once

#include <physis/quantum/lindblad.hpp>

#include <calx/random/categorical.hpp>
#include <calx/random/stream.hpp>

#include <array>
#include <bit>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace physis::quantum {

// ---- gates ----

struct Gate1 {
  std::array<Complex, 4> m{};  // row-major 2 × 2
  Complex operator()(std::size_t i, std::size_t j) const { return m[2 * i + j]; }
};
struct Gate2 {
  std::array<Complex, 16> m{};  // row-major 4 × 4 on |first second⟩
  Complex operator()(std::size_t i, std::size_t j) const { return m[4 * i + j]; }
};

namespace gates {
inline Gate1 matrix(Complex a, Complex b, Complex c, Complex d) { return Gate1{{a, b, c, d}}; }
inline Gate1 identity() { return matrix(1, 0, 0, 1); }
inline Gate1 x() { return matrix(0, 1, 1, 0); }
inline Gate1 y() { return matrix(0, Complex(0, -1), Complex(0, 1), 0); }
inline Gate1 z() { return matrix(1, 0, 0, -1); }
inline Gate1 h() {
  const double r = 1 / std::numbers::sqrt2;
  return matrix(r, r, r, -r);
}
inline Gate1 s() { return matrix(1, 0, 0, Complex(0, 1)); }
inline Gate1 t() { return matrix(1, 0, 0, std::polar(1.0, std::numbers::pi / 4)); }
inline Gate1 phase(double phi) { return matrix(1, 0, 0, std::polar(1.0, phi)); }
// e^{−iθX/2}, e^{−iθY/2}, e^{−iθZ/2}.
inline Gate1 rx(double theta) {
  const double c = std::cos(theta / 2), s = std::sin(theta / 2);
  return matrix(c, Complex(0, -s), Complex(0, -s), c);
}
inline Gate1 ry(double theta) {
  const double c = std::cos(theta / 2), s = std::sin(theta / 2);
  return matrix(c, -s, s, c);
}
inline Gate1 rz(double theta) { return matrix(std::polar(1.0, -theta / 2), 0, 0, std::polar(1.0, theta / 2)); }
inline Gate1 product(const Gate1& a, const Gate1& b) {  // a·b: b first
  Gate1 c;
  for (std::size_t i = 0; i < 2; i++)
    for (std::size_t j = 0; j < 2; j++) c.m[2 * i + j] = a(i, 0) * b(0, j) + a(i, 1) * b(1, j);
  return c;
}
inline Gate1 adjoint(const Gate1& a) { return matrix(std::conj(a(0, 0)), std::conj(a(1, 0)), std::conj(a(0, 1)), std::conj(a(1, 1))); }
// |0⟩⟨0| ⊗ I + |1⟩⟨1| ⊗ U: the first qubit controls.
inline Gate2 controlled(const Gate1& u) {
  Gate2 g;
  g.m[0] = 1, g.m[5] = 1;
  g.m[10] = u(0, 0), g.m[11] = u(0, 1), g.m[14] = u(1, 0), g.m[15] = u(1, 1);
  return g;
}
inline Gate2 cnot() { return controlled(x()); }
inline Gate2 cz() { return controlled(z()); }
inline Gate2 swap() {
  Gate2 g;
  g.m[0] = 1, g.m[6] = 1, g.m[9] = 1, g.m[15] = 1;
  return g;
}
}  // namespace gates

// ---- Pauli strings ----

// One letter of I, X, Y, Z per qubit, qubit 0 first.
struct PauliMasks {
  std::size_t x = 0, z_or_y = 0;
  int ys = 0;
};
inline PauliMasks pauli_masks(std::string_view letters) {
  const std::size_t n = letters.size();
  if (n > std::numeric_limits<std::size_t>::digits)
    throw std::invalid_argument("physis::quantum::pauli_masks: one bit per qubit must fit in size_t");
  PauliMasks m;
  for (std::size_t q = 0; q < n; q++) {
    const std::size_t bit = std::size_t{1} << (n - 1 - q);
    switch (letters[q]) {
      case 'I': break;
      case 'X': m.x |= bit; break;
      case 'Y': m.x |= bit, m.z_or_y |= bit, m.ys++; break;
      case 'Z': m.z_or_y |= bit; break;
      default: throw std::invalid_argument("physis::quantum::pauli_masks: letters I, X, Y and Z only");
    }
  }
  return m;
}
// phase(i) of the string at the basis index i.
inline Complex pauli_phase(const PauliMasks& m, std::size_t i) {
  static const Complex powers[4] = {Complex(1, 0), Complex(0, 1), Complex(-1, 0), Complex(0, -1)};
  const Complex p = powers[m.ys % 4];
  return (std::popcount(i & m.z_or_y) % 2) ? -p : p;
}
// The string as an operator on the whole register, by Kronecker products of physis's Pauli matrices.
inline Operator pauli_operator(std::string_view letters) {
  Operator out = Operator::identity(1);
  for (char c : letters) {
    const Operator f = c == 'I' ? Operator::identity(2) : c == 'X' ? pauli_x() : c == 'Y' ? pauli_y() : c == 'Z' ? pauli_z() : Operator();
    if (f.n == 0) throw std::invalid_argument("physis::quantum::pauli_operator: letters I, X, Y and Z only");
    out = kron(out, f);
  }
  return out;
}

// ---- local channels (Kraus operators on one qubit) ----

namespace local_channels {
inline std::vector<Gate1> amplitude_damping(double gamma) {
  if (!(gamma >= 0 && gamma <= 1)) throw std::invalid_argument("physis::quantum::amplitude_damping: a probability");
  return {gates::matrix(1, 0, 0, std::sqrt(1 - gamma)), gates::matrix(0, std::sqrt(gamma), 0, 0)};
}
inline std::vector<Gate1> dephasing(double q) {
  if (!(q >= 0 && q <= 1)) throw std::invalid_argument("physis::quantum::dephasing: a probability");
  return {gates::matrix(std::sqrt(1 - q), 0, 0, std::sqrt(1 - q)), gates::matrix(std::sqrt(q), 0, 0, -std::sqrt(q))};
}
// ρ ↦ (1 − p)ρ + p I/2 = (1 − 3p/4)ρ + (p/4)(XρX + YρY + ZρZ).
inline std::vector<Gate1> depolarising(double p) {
  if (!(p >= 0 && p <= 1)) throw std::invalid_argument("physis::quantum::depolarising: a probability");
  const double a = std::sqrt(1 - 0.75 * p), b = std::sqrt(p / 4);
  return {gates::matrix(a, 0, 0, a), gates::matrix(0, b, b, 0), gates::matrix(0, Complex(0, -b), Complex(0, b), 0), gates::matrix(b, 0, 0, -b)};
}
inline std::vector<Gate1> bit_flip(double p) {
  if (!(p >= 0 && p <= 1)) throw std::invalid_argument("physis::quantum::bit_flip: a probability");
  return {gates::matrix(std::sqrt(1 - p), 0, 0, std::sqrt(1 - p)), gates::matrix(0, std::sqrt(p), std::sqrt(p), 0)};
}
}  // namespace local_channels

namespace register_detail {
inline std::size_t dimension(std::size_t n, std::size_t maximum, const char* who) {
  if (!n || n > maximum || n >= std::numeric_limits<std::size_t>::digits)
    throw std::invalid_argument(std::string("physis::quantum::") + who + ": 1 to " + std::to_string(maximum) + " qubits");
  return std::size_t{1} << n;
}
inline std::size_t bit(std::size_t n, std::size_t q) { return std::size_t{1} << (n - 1 - q); }
inline void require_qubit(std::size_t n, std::size_t q, const char* who) {
  if (q >= n) throw std::invalid_argument(std::string("physis::quantum::") + who + ": a qubit of the register");
}
inline std::size_t retained_mask(std::size_t n, const std::vector<std::size_t>& keep, const char* who) {
  if (keep.size() > n || keep.size() >= std::numeric_limits<std::size_t>::digits)
    throw std::invalid_argument(std::string("physis::quantum::") + who + ": too many retained qubits");
  std::size_t mask = 0;
  for (auto q : keep) {
    require_qubit(n, q, who);
    const auto flag = bit(n, q);
    if (mask & flag) throw std::invalid_argument(std::string("physis::quantum::") + who + ": duplicate qubit");
    mask |= flag;
  }
  const auto d = std::size_t{1} << keep.size();
  if (d > std::vector<Complex>().max_size() / d) throw std::length_error("physis::quantum: reduced state too large");
  return mask;
}
}  // namespace register_detail

// ---- a register as a state vector ----

class StateRegister {
 public:
  StateRegister() = default;
  explicit StateRegister(std::size_t qubits) : n_(qubits), a_(register_detail::dimension(qubits, 24, "StateRegister")) {
    a_[0] = 1;
  }
  // From amplitudes (normalised here).
  static StateRegister from(std::vector<Complex> amplitudes) {
    const std::size_t d = amplitudes.size();
    if (d < 2 || (d & (d - 1)) != 0) throw std::invalid_argument("physis::quantum::StateRegister::from: 2ⁿ amplitudes");
    StateRegister r;
    r.n_ = static_cast<std::size_t>(std::countr_zero(d));
    r.a_ = std::move(amplitudes);
    r.normalise();
    return r;
  }
  // A state drawn from the unitarily invariant law (independent complex normal amplitudes, normalised).
  static StateRegister random(std::size_t qubits, calx::random::Stream& rng) {
    std::vector<Complex> v(register_detail::dimension(qubits, 24, "StateRegister::random"));
    for (auto& c : v) c = Complex(rng.normal(), rng.normal());
    return from(std::move(v));
  }

  std::size_t qubits() const { return n_; }
  std::size_t dimension() const { return a_.size(); }
  const std::vector<Complex>& amplitudes() const { return a_; }
  std::vector<Complex>& amplitudes() { return a_; }

  double norm() const {
    double s = 0;
    for (const auto& c : a_) s += std::norm(c);
    return std::sqrt(s);
  }
  void normalise() {
    const double s = norm();
    if (!(s > 0)) throw std::invalid_argument("physis::quantum::StateRegister: a state of zero norm");
    for (auto& c : a_) c /= s;
  }

  void apply(const Gate1& g, std::size_t q) {
    register_detail::require_qubit(n_, q, "StateRegister::apply");
    const std::size_t b = register_detail::bit(n_, q);
    for (std::size_t i = 0; i < a_.size(); i++) {
      if (i & b) continue;
      const Complex u = a_[i], v = a_[i | b];
      a_[i] = g(0, 0) * u + g(0, 1) * v;
      a_[i | b] = g(1, 0) * u + g(1, 1) * v;
    }
  }
  // A two-qubit gate on (first, second).
  void apply(const Gate2& g, std::size_t first, std::size_t second) {
    register_detail::require_qubit(n_, first, "StateRegister::apply"), register_detail::require_qubit(n_, second, "StateRegister::apply");
    if (first == second) throw std::invalid_argument("physis::quantum::StateRegister::apply: two different qubits");
    const std::size_t b0 = register_detail::bit(n_, first), b1 = register_detail::bit(n_, second);
    for (std::size_t i = 0; i < a_.size(); i++) {
      if (i & (b0 | b1)) continue;
      const std::size_t idx[4] = {i, i | b1, i | b0, i | b0 | b1};
      Complex in[4], out[4] = {0, 0, 0, 0};
      for (int k = 0; k < 4; k++) in[k] = a_[idx[k]];
      for (int r = 0; r < 4; r++)
        for (int c = 0; c < 4; c++) out[r] += g(r, c) * in[c];
      for (int k = 0; k < 4; k++) a_[idx[k]] = out[k];
    }
  }
  // |ψ⟩ ↦ P|ψ⟩ for a Pauli string.
  void apply_pauli(std::string_view letters) {
    if (letters.size() != n_) throw std::invalid_argument("physis::quantum::StateRegister::apply_pauli: one letter per qubit");
    const PauliMasks m = pauli_masks(letters);
    std::vector<Complex> out(a_.size());
    for (std::size_t i = 0; i < a_.size(); i++) out[i ^ m.x] = pauli_phase(m, i) * a_[i];
    a_ = std::move(out);
  }
  double expectation(std::string_view letters) const {
    if (letters.size() != n_) throw std::invalid_argument("physis::quantum::StateRegister::expectation: one letter per qubit");
    const PauliMasks m = pauli_masks(letters);
    Complex s = 0;
    for (std::size_t i = 0; i < a_.size(); i++) s += std::conj(a_[i ^ m.x]) * pauli_phase(m, i) * a_[i];
    return s.real();
  }
  // ⟨Z_q⟩ and the probability of reading 1 on qubit q.
  double probability_one(std::size_t q) const {
    register_detail::require_qubit(n_, q, "StateRegister::probability_one");
    const std::size_t b = register_detail::bit(n_, q);
    double p = 0;
    for (std::size_t i = 0; i < a_.size(); i++)
      if (i & b) p += std::norm(a_[i]);
    return p;
  }
  double z(std::size_t q) const { return 1 - 2 * probability_one(q); }
  std::vector<double> probabilities() const {
    std::vector<double> p(a_.size());
    for (std::size_t i = 0; i < a_.size(); i++) p[i] = std::norm(a_[i]);
    return p;
  }
  // Measures qubit q in the computational basis: the outcome 0 or 1, the state collapsed.
  int measure(std::size_t q, calx::random::Stream& rng) {
    const double p1 = probability_one(q);
    const int outcome = rng.uniform() < p1 ? 1 : 0;
    const std::size_t b = register_detail::bit(n_, q);
    for (std::size_t i = 0; i < a_.size(); i++)
      if (((i & b) != 0) != (outcome == 1)) a_[i] = 0;
    normalise();
    return outcome;
  }
  // A basis index drawn with the Born probabilities; the state is left as it is (a fresh copy per shot).
  std::size_t sample(calx::random::Stream& rng) const {
    const std::vector<double> p = probabilities();
    return calx::random::categorical(rng, p);
  }
  // |ψ⟩⟨ψ|.
  Operator density() const { return pure_state(a_); }
  // The reduced density matrix of the listed qubits (in that order), tracing out the others.
  Operator reduced(const std::vector<std::size_t>& keep) const {
    const auto keep_mask = register_detail::retained_mask(n_, keep, "StateRegister::reduced");
    const std::size_t k = keep.size(), dk = std::size_t{1} << k;
    Operator rho(dk);
    for (std::size_t i = 0; i < a_.size(); i++) {
      if (a_[i] == Complex(0, 0)) continue;
      const std::size_t ri = local_index(i, keep);
      const std::size_t rest = i & ~keep_mask;
      for (std::size_t kj = 0; kj < dk; kj++) {
        std::size_t j = rest;
        for (std::size_t t = 0; t < k; t++)
          if (kj & (std::size_t{1} << (k - 1 - t))) j |= register_detail::bit(n_, keep[t]);
        rho(ri, kj) += a_[i] * std::conj(a_[j]);
      }
    }
    return rho;
  }
  std::size_t local_index(std::size_t i, const std::vector<std::size_t>& keep) const {
    std::size_t r = 0;
    for (std::size_t t = 0; t < keep.size(); t++) r = (r << 1) | ((i & register_detail::bit(n_, keep[t])) ? 1 : 0);
    return r;
  }

 private:
  std::size_t n_ = 0;
  std::vector<Complex> a_;
};

// |⟨a|b⟩|².
inline double overlap(const StateRegister& a, const StateRegister& b) {
  if (a.dimension() != b.dimension()) throw std::invalid_argument("physis::quantum::overlap: registers of different sizes");
  Complex s = 0;
  for (std::size_t i = 0; i < a.dimension(); i++) s += std::conj(a.amplitudes()[i]) * b.amplitudes()[i];
  return std::norm(s);
}

// ---- a register as a density matrix ----

class DensityRegister {
 public:
  DensityRegister() = default;
  explicit DensityRegister(std::size_t qubits) : n_(qubits), rho_(register_detail::dimension(qubits, 10, "DensityRegister")) {
    rho_(0, 0) = 1;
  }
  static DensityRegister from(const Operator& rho) {
    const std::size_t d = rho.n;
    if (d < 2 || (d & (d - 1)) != 0) throw std::invalid_argument("physis::quantum::DensityRegister::from: an operator of order 2ⁿ");
    DensityRegister r;
    r.n_ = static_cast<std::size_t>(std::countr_zero(d));
    r.rho_ = rho;
    return r;
  }
  static DensityRegister from(const StateRegister& s) { return from(s.density()); }

  std::size_t qubits() const { return n_; }
  std::size_t dimension() const { return rho_.n; }
  const Operator& state() const { return rho_; }
  Operator& state() { return rho_; }
  double trace_real() const { return trace(rho_).real(); }

  // ρ ↦ GρG† for a single-qubit matrix G (not necessarily unitary: Kraus operators use it).
  void apply(const Gate1& g, std::size_t q) {
    register_detail::require_qubit(n_, q, "DensityRegister::apply");
    left(g, q, rho_);
    right_adjoint(g, q, rho_);
  }
  void apply(const Gate2& g, std::size_t first, std::size_t second) {
    register_detail::require_qubit(n_, first, "DensityRegister::apply"), register_detail::require_qubit(n_, second, "DensityRegister::apply");
    if (first == second) throw std::invalid_argument("physis::quantum::DensityRegister::apply: two different qubits");
    const std::size_t d = rho_.n, b0 = register_detail::bit(n_, first), b1 = register_detail::bit(n_, second);
    // Rows: ρ ↦ Gρ.
    for (std::size_t c = 0; c < d; c++)
      for (std::size_t i = 0; i < d; i++) {
        if (i & (b0 | b1)) continue;
        const std::size_t idx[4] = {i, i | b1, i | b0, i | b0 | b1};
        Complex in[4], out[4] = {0, 0, 0, 0};
        for (int k = 0; k < 4; k++) in[k] = rho_(idx[k], c);
        for (int r = 0; r < 4; r++)
          for (int k = 0; k < 4; k++) out[r] += g(r, k) * in[k];
        for (int k = 0; k < 4; k++) rho_(idx[k], c) = out[k];
      }
    // Columns: ρ ↦ ρG†.
    for (std::size_t r0 = 0; r0 < d; r0++)
      for (std::size_t j = 0; j < d; j++) {
        if (j & (b0 | b1)) continue;
        const std::size_t idx[4] = {j, j | b1, j | b0, j | b0 | b1};
        Complex in[4], out[4] = {0, 0, 0, 0};
        for (int k = 0; k < 4; k++) in[k] = rho_(r0, idx[k]);
        for (int c = 0; c < 4; c++)
          for (int k = 0; k < 4; k++) out[c] += in[k] * std::conj(g(c, k));
        for (int k = 0; k < 4; k++) rho_(r0, idx[k]) = out[k];
      }
  }
  // ρ ↦ Σ_k K_k ρ K_k† on qubit q.
  void channel(const std::vector<Gate1>& kraus, std::size_t q) {
    register_detail::require_qubit(n_, q, "DensityRegister::channel");
    if (kraus.empty()) throw std::invalid_argument("physis::quantum::DensityRegister::channel: Kraus operators");
    Operator sum(rho_.n);
    for (const auto& K : kraus) {
      Operator part = rho_;
      left(K, q, part);
      right_adjoint(K, q, part);
      for (std::size_t i = 0; i < sum.a.size(); i++) sum.a[i] += part.a[i];
    }
    rho_ = std::move(sum);
  }
  // ρ ↦ σ ⊗ tr_q ρ, σ a state of one qubit placed at q.
  void replace(std::size_t q, const Operator& sigma) {
    register_detail::require_qubit(n_, q, "DensityRegister::replace");
    if (sigma.n != 2) throw std::invalid_argument("physis::quantum::DensityRegister::replace: a state of one qubit");
    const std::size_t d = rho_.n, b = register_detail::bit(n_, q);
    Operator out(d);
    for (std::size_t i = 0; i < d; i++) {
      if (i & b) continue;
      for (std::size_t j = 0; j < d; j++) {
        if (j & b) continue;
        const Complex reduced = rho_(i, j) + rho_(i | b, j | b);  // (tr_q ρ) on the others
        if (reduced == Complex(0, 0)) continue;
        out(i, j) += sigma(0, 0) * reduced;
        out(i, j | b) += sigma(0, 1) * reduced;
        out(i | b, j) += sigma(1, 0) * reduced;
        out(i | b, j | b) += sigma(1, 1) * reduced;
      }
    }
    rho_ = std::move(out);
  }
  void reset(std::size_t q) { replace(q, basis_state(2, 0)); }

  double expectation(std::string_view letters) const {
    if (letters.size() != n_) throw std::invalid_argument("physis::quantum::DensityRegister::expectation: one letter per qubit");
    const PauliMasks m = pauli_masks(letters);
    Complex s = 0;
    for (std::size_t i = 0; i < rho_.n; i++) s += rho_(i, i ^ m.x) * pauli_phase(m, i);
    return s.real();
  }
  double probability_one(std::size_t q) const {
    register_detail::require_qubit(n_, q, "DensityRegister::probability_one");
    const std::size_t b = register_detail::bit(n_, q);
    double p = 0;
    for (std::size_t i = 0; i < rho_.n; i++)
      if (i & b) p += rho_(i, i).real();
    return p;
  }
  double z(std::size_t q) const { return 1 - 2 * probability_one(q); }
  // ⟨Z_a Z_b⟩.
  double zz(std::size_t a, std::size_t b) const {
    const std::size_t ba = register_detail::bit(n_, a), bb = register_detail::bit(n_, b);
    double s = 0;
    for (std::size_t i = 0; i < rho_.n; i++) s += (((i & ba) != 0) == ((i & bb) != 0) ? 1.0 : -1.0) * rho_(i, i).real();
    return s;
  }
  std::vector<double> probabilities() const {
    std::vector<double> p(rho_.n);
    for (std::size_t i = 0; i < rho_.n; i++) p[i] = std::max(0.0, rho_(i, i).real());
    return p;
  }
  int measure(std::size_t q, calx::random::Stream& rng) {
    const double p1 = probability_one(q);
    const int outcome = rng.uniform() < p1 ? 1 : 0;
    const std::size_t b = register_detail::bit(n_, q);
    const double p = outcome ? p1 : 1 - p1;
    for (std::size_t i = 0; i < rho_.n; i++)
      for (std::size_t j = 0; j < rho_.n; j++) {
        const bool keep = (((i & b) != 0) == (outcome == 1)) && (((j & b) != 0) == (outcome == 1));
        rho_(i, j) = keep ? rho_(i, j) / p : Complex(0, 0);
      }
    return outcome;
  }
  std::size_t sample(calx::random::Stream& rng) const {
    const std::vector<double> p = probabilities();
    return calx::random::categorical(rng, p);
  }
  // The reduced density matrix of the listed qubits (in that order).
  Operator reduced(const std::vector<std::size_t>& keep) const {
    const auto keep_mask = register_detail::retained_mask(n_, keep, "DensityRegister::reduced");
    const std::size_t k = keep.size(), dk = std::size_t{1} << k;
    Operator out(dk);
    for (std::size_t i = 0; i < rho_.n; i++)
      for (std::size_t j = 0; j < rho_.n; j++) {
        if ((i & ~keep_mask) != (j & ~keep_mask)) continue;
        out(local(i, keep), local(j, keep)) += rho_(i, j);
      }
    return out;
  }

 private:
  std::size_t local(std::size_t i, const std::vector<std::size_t>& keep) const {
    std::size_t r = 0;
    for (std::size_t t = 0; t < keep.size(); t++) r = (r << 1) | ((i & register_detail::bit(n_, keep[t])) ? 1 : 0);
    return r;
  }
  void left(const Gate1& g, std::size_t q, Operator& m) const {
    const std::size_t d = m.n, b = register_detail::bit(n_, q);
    for (std::size_t c = 0; c < d; c++)
      for (std::size_t i = 0; i < d; i++) {
        if (i & b) continue;
        const Complex u = m(i, c), v = m(i | b, c);
        m(i, c) = g(0, 0) * u + g(0, 1) * v;
        m(i | b, c) = g(1, 0) * u + g(1, 1) * v;
      }
  }
  void right_adjoint(const Gate1& g, std::size_t q, Operator& m) const {
    const std::size_t d = m.n, b = register_detail::bit(n_, q);
    for (std::size_t r = 0; r < d; r++)
      for (std::size_t j = 0; j < d; j++) {
        if (j & b) continue;
        const Complex u = m(r, j), v = m(r, j | b);
        m(r, j) = u * std::conj(g(0, 0)) + v * std::conj(g(0, 1));
        m(r, j | b) = u * std::conj(g(1, 0)) + v * std::conj(g(1, 1));
      }
  }

  std::size_t n_ = 0;
  Operator rho_;
};

// A single-qubit gate as a physis operator.
inline Operator operator_of(const Gate1& g) {
  Operator m(2);
  for (std::size_t i = 0; i < 2; i++)
    for (std::size_t j = 0; j < 2; j++) m(i, j) = g(i, j);
  return m;
}

}  // namespace physis::quantum
