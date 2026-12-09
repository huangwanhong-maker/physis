// Hamiltonians of spin-1/2 lattices as sums of Pauli strings, their exact diagonalisation, their time evolution
// exactly and by a second-order product formula with its error bound, and their open evolution under local
// dissipators by Strang splitting.
//
// A Hamiltonian is H = Σ_k c_k P_k with real c_k and Pauli strings P_k on n qubits (registers.hpp's conventions:
// qubit 0 slowest, Z|0⟩ = |0⟩). It is applied to a vector term by term in O(K 2ⁿ) without forming its matrix, and
// formed as a dense matrix of order 2ⁿ for diagonalisation. Pauli strings multiply exactly: σ_aσ_b = δ_ab I +
// i ε_abc σ_c on each qubit, so a product of strings is a phase in {±1, ±i} times a string, and commutators of
// sums are computed exactly in that algebra.
//
// The lattices (all with ħ = 1, energies in the caller's unit, which a substrate sets to rad/s):
// - the transverse-field Ising chain H = −J Σ Z_i Z_{i+1} − h Σ X_i, open or periodic; on the periodic chain its
//   ground energy is E₀ = −Σ_k √(J² + h² − 2Jh cos k) over k = (2m − 1)π/N, m = 1 … N (the even sector with
//   antiperiodic fermions after the Jordan–Wigner transformation; Pfeuty 1970, Ann. Phys. 57, 79–90; Lieb,
//   Schultz and Mattis 1961, Ann. Phys. 16, 407–466);
// - the Ising model with any couplings H = Σ_{i<j} J_ij X_i X_j + h Σ Z_i (the reservoir of Fujii and Nakajima
//   2017, Phys. Rev. Applied 8, 024030);
// - the XXZ chain H = J Σ (X_iX_{i+1} + Y_iY_{i+1} + Δ Z_iZ_{i+1}); at Δ = 0 on an open chain it is free fermions
//   hopping with amplitude 2J, whose single-particle energies are 4J cos(πm/(N + 1)), m = 1 … N;
// - Rydberg atoms in the rotating frame, H = (Ω/2) Σ X_i − Δ Σ n_i + Σ_{i<j} C₆/r_ij⁶ n_i n_j with n = |1⟩⟨1| =
//   (I − Z)/2, |0⟩ the ground and |1⟩ the Rydberg state (Jaksch et al. 2000, Phys. Rev. Lett. 85, 2208–2211;
//   Ebadi et al. 2021, Nature 595, 227–232, their Eq. 1). Two atoms closer than the blockade radius
//   (C₆/Ω)^{1/6} are not both excited, and the pair is driven between |00⟩ and (|01⟩ + |10⟩)/√2 at √2 Ω.
//
// Time evolution.
// - Exactly, from the eigendecomposition H = V Λ V†: ψ(t) = V e^{−iΛt} V† ψ(0), to rounding for any t.
// - By the second-order (Strang–Suzuki) product formula over r steps of δ = t/r: each step applies e^{−iδc_kP_k/2}
//   for k = 1 … K and then for k = K … 1, each exactly as cos(δc_k/2) − i sin(δc_k/2) P_k. Its error obeys the
//   commutator bound of Childs, Su, Tran, Wiebe and Zhu (2021, Phys. Rev. X 11, 011020, Proposition 10), as
//   recalled here:
//     ‖S₂(δ)^r − e^{−iHt}‖ ≤ r δ³ [ (1/12) Σ_a ‖[Σ_{c>a} H_c, [Σ_{b>a} H_b, H_a]]‖ + (1/24) Σ_a ‖[H_a, [H_a, Σ_{b>a} H_b]]‖ ],
//   in which each norm is bounded here by the sum of the absolute coefficients of the commutator written exactly
//   in Pauli strings (so the bound returned is an upper bound of the bound). The checks hold the observed error
//   below it and its order to 2.
//
// Open evolution with local dissipators. The GKSL generator 𝓛 = −i[H, ·] + Σ_q (D_{1,q} + D_{φ,q}), with amplitude
// damping L = √γ₁ |0⟩⟨1| and dephasing L = √(γ_φ/2) Z on each qubit (lindblad.hpp's form: populations relax at γ₁,
// coherences at γ₁/2 + γ_φ), is stepped by Strang splitting: the local dissipators over δ/2 as exact channels
// (registers.hpp: amplitude damping of probability 1 − e^{−γ₁δ/2}, dephasing of probability (1 − e^{−γ_φδ/2})/2,
// which commute with each other on one qubit), the unitary e^{−iHδ} exactly, the dissipators over δ/2 again. Each
// step is completely positive and trace preserving; its error against e^{𝓛δ} is O(δ³) per step and O(δ²) over a
// fixed time, which the checks hold against physis's exact propagator (lindblad.hpp's evolved()). This is the
// integrator for registers too large for the generator's matrix of order 2·4ⁿ.
//
// Limits. Dense diagonalisation serves n ≤ 10 (order 1024); the product formula serves vectors of any size the
// register holds; open evolution is on density matrices (n ≤ 7). No symmetry sectors are used, and no Lanczos
// method. Checks: tests/check_spin_models.cpp.
#pragma once

#include <physis/quantum/channels.hpp>
#include <physis/quantum/registers.hpp>

#include <calx/linalg/dense.hpp>
#include <calx/linalg/eigen.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <map>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace physis::quantum {

struct PauliTerm {
  double coefficient = 0;
  std::string letters;  // one of I, X, Y, Z per qubit; all I for a constant
};

struct PauliSum {
  std::size_t n = 0;
  std::vector<PauliTerm> terms;

  void add(double c, std::string letters) {
    if (letters.size() != n) throw std::invalid_argument("physis::quantum::PauliSum::add: one letter per qubit");
    pauli_masks(letters);  // validates
    terms.push_back({c, std::move(letters)});
  }
  // A string with the given letters at the given qubits and I elsewhere.
  std::string string_of(std::initializer_list<std::pair<std::size_t, char>> at) const {
    std::string s(n, 'I');
    for (const auto& [q, c] : at) {
      if (q >= n) throw std::invalid_argument("physis::quantum::PauliSum: a qubit of the register");
      s[q] = c;
    }
    return s;
  }
  // True when every term has an even number of Y's: then H is real symmetric in the computational basis.
  bool real() const {
    for (const auto& t : terms) {
      int y = 0;
      for (char c : t.letters) y += c == 'Y';
      if (y % 2) return false;
    }
    return true;
  }
};

// ---- the Pauli algebra ----

// P·Q = phase · R.
inline std::pair<Complex, std::string> pauli_product(const std::string& p, const std::string& q) {
  if (p.size() != q.size()) throw std::invalid_argument("physis::quantum::pauli_product: strings of one length");
  Complex phase(1, 0);
  std::string r(p.size(), 'I');
  const Complex i(0, 1);
  for (std::size_t k = 0; k < p.size(); k++) {
    const char a = p[k], b = q[k];
    if (a == 'I') r[k] = b;
    else if (b == 'I') r[k] = a;
    else if (a == b) r[k] = 'I';
    else {
      // σ_a σ_b = i ε_abc σ_c.
      const char c = static_cast<char>('X' + 'Y' + 'Z' - a - b);
      r[k] = c;
      const bool cyclic = (a == 'X' && b == 'Y') || (a == 'Y' && b == 'Z') || (a == 'Z' && b == 'X');
      phase *= cyclic ? i : -i;
    }
  }
  return {phase, r};
}

// A sum with complex coefficients, keyed by string: the result of products and commutators.
using PauliMap = std::map<std::string, Complex>;

inline PauliMap as_map(const PauliSum& h) {
  PauliMap m;
  for (const auto& t : h.terms) m[t.letters] += t.coefficient;
  return m;
}
inline PauliMap commutator(const PauliMap& a, const PauliMap& b) {
  PauliMap out;
  for (const auto& [p, x] : a)
    for (const auto& [q, y] : b) {
      const auto [phase_pq, r] = pauli_product(p, q);
      const auto [phase_qp, r2] = pauli_product(q, p);
      const Complex c = x * y * (phase_pq - phase_qp);
      if (std::abs(c) > 0) out[r] += c;
    }
  return out;
}
// Σ |coefficients|: an upper bound of the operator norm.
inline double coefficient_norm(const PauliMap& m) {
  double s = 0;
  for (const auto& [p, c] : m) s += std::abs(c);
  return s;
}

// ---- action and matrices ----

inline std::vector<Complex> apply(const PauliSum& h, const std::vector<Complex>& psi) {
  if (psi.size() != (std::size_t{1} << h.n)) throw std::invalid_argument("physis::quantum::apply: a vector of 2ⁿ amplitudes");
  std::vector<Complex> out(psi.size(), Complex(0, 0));
  for (const auto& t : h.terms) {
    const PauliMasks m = pauli_masks(t.letters);
    for (std::size_t i = 0; i < psi.size(); i++) out[i ^ m.x] += t.coefficient * pauli_phase(m, i) * psi[i];
  }
  return out;
}
inline double energy(const PauliSum& h, const std::vector<Complex>& psi) {
  const auto hp = apply(h, psi);
  Complex s = 0;
  for (std::size_t i = 0; i < psi.size(); i++) s += std::conj(psi[i]) * hp[i];
  return s.real();
}
inline double energy(const PauliSum& h, const DensityRegister& rho) {
  double e = 0;
  for (const auto& t : h.terms) e += t.coefficient * rho.expectation(t.letters);
  return e;
}
inline Operator dense(const PauliSum& h) {
  const std::size_t d = std::size_t{1} << h.n;
  Operator m(d);
  for (const auto& t : h.terms) {
    const PauliMasks k = pauli_masks(t.letters);
    for (std::size_t i = 0; i < d; i++) m(i ^ k.x, i) += t.coefficient * pauli_phase(k, i);
  }
  return m;
}

// ---- exact diagonalisation ----

struct Spectrum {
  std::vector<double> values;               // ascending
  std::vector<std::vector<Complex>> vectors;  // orthonormal, vectors[k] for values[k]
  double ground() const { return values.front(); }
};

inline Spectrum diagonalise(const PauliSum& h) {
  const Operator H = dense(h);
  const std::size_t d = H.n;
  Spectrum out;
  if (h.real()) {
    calx::linalg::Matrix A(d);
    for (std::size_t i = 0; i < d; i++)
      for (std::size_t j = 0; j < d; j++) A(i, j) = H(i, j).real();
    const auto e = calx::linalg::symmetric_eigen(A);
    out.values = e.values;
    out.vectors.assign(d, std::vector<Complex>(d));
    for (std::size_t k = 0; k < d; k++)
      for (std::size_t i = 0; i < d; i++) out.vectors[k][i] = e.vectors(i, k);
  } else {
    const auto e = hermitian_eigen(H);
    out.values = e.values;
    out.vectors = e.vectors;
  }
  return out;
}

// ψ(t) = V e^{−iΛt} V† ψ.
inline std::vector<Complex> evolve_exactly(const Spectrum& sp, const std::vector<Complex>& psi, double t) {
  const std::size_t d = psi.size();
  std::vector<Complex> out(d, Complex(0, 0));
  for (std::size_t k = 0; k < sp.values.size(); k++) {
    Complex c = 0;
    for (std::size_t i = 0; i < d; i++) c += std::conj(sp.vectors[k][i]) * psi[i];
    c *= std::polar(1.0, -sp.values[k] * t);
    for (std::size_t i = 0; i < d; i++) out[i] += c * sp.vectors[k][i];
  }
  return out;
}
// The propagator e^{−iHt} as a matrix.
inline Operator propagator_of(const Spectrum& sp, double t) {
  const std::size_t d = sp.vectors.front().size();
  Operator U(d);
  for (std::size_t k = 0; k < sp.values.size(); k++) {
    const Complex ph = std::polar(1.0, -sp.values[k] * t);
    for (std::size_t i = 0; i < d; i++) {
      const Complex vi = ph * sp.vectors[k][i];
      for (std::size_t j = 0; j < d; j++) U(i, j) += vi * std::conj(sp.vectors[k][j]);
    }
  }
  return U;
}

// ---- the second-order product formula ----

// e^{−iθP} ψ in place.
inline void apply_pauli_rotation(const std::string& letters, double theta, std::vector<Complex>& psi) {
  const PauliMasks m = pauli_masks(letters);
  const double c = std::cos(theta), s = std::sin(theta);
  if (m.x == 0) {  // diagonal: a phase on each basis state
    for (std::size_t i = 0; i < psi.size(); i++) psi[i] *= Complex(c, 0) - Complex(0, s) * pauli_phase(m, i);
    return;
  }
  std::vector<Complex> out(psi.size());
  for (std::size_t i = 0; i < psi.size(); i++) out[i] = c * psi[i];
  for (std::size_t i = 0; i < psi.size(); i++) out[i ^ m.x] += Complex(0, -s) * pauli_phase(m, i) * psi[i];
  psi = std::move(out);
}
// One step of S₂(δ).
inline void trotter_step(const PauliSum& h, double delta, std::vector<Complex>& psi) {
  for (std::size_t k = 0; k < h.terms.size(); k++) apply_pauli_rotation(h.terms[k].letters, h.terms[k].coefficient * delta / 2, psi);
  for (std::size_t k = h.terms.size(); k-- > 0;) apply_pauli_rotation(h.terms[k].letters, h.terms[k].coefficient * delta / 2, psi);
}
inline std::vector<Complex> evolve_by_product_formula(const PauliSum& h, std::vector<Complex> psi, double t, std::size_t steps) {
  if (steps == 0) throw std::invalid_argument("physis::quantum::evolve_by_product_formula: one step or more");
  const double delta = t / static_cast<double>(steps);
  for (std::size_t s = 0; s < steps; s++) trotter_step(h, delta, psi);
  return psi;
}
// The bound on ‖S₂(t/r)^r − e^{−iHt}‖ above (constant terms, which commute with all, are left out of it).
inline double product_formula_error_bound(const PauliSum& h, double t, std::size_t steps) {
  std::vector<PauliMap> parts;
  for (const auto& term : h.terms)
    if (term.letters.find_first_not_of('I') != std::string::npos) parts.push_back(PauliMap{{term.letters, term.coefficient}});
  double first = 0, second = 0;
  for (std::size_t a = 0; a < parts.size(); a++) {
    PauliMap later;
    for (std::size_t b = a + 1; b < parts.size(); b++)
      for (const auto& [p, c] : parts[b]) later[p] += c;
    if (later.empty()) continue;
    first += coefficient_norm(commutator(later, commutator(later, parts[a])));
    second += coefficient_norm(commutator(parts[a], commutator(parts[a], later)));
  }
  const double r = static_cast<double>(steps), delta = t / r;
  return r * delta * delta * delta * (first / 12 + second / 24);
}

// ---- lattices ----

inline PauliSum transverse_field_ising_chain(std::size_t n, double J, double h, bool periodic) {
  if (n < 2) throw std::invalid_argument("physis::quantum::transverse_field_ising_chain: two spins or more");
  PauliSum H{n, {}};
  for (std::size_t i = 0; i + 1 < n + (periodic ? 1 : 0); i++) H.add(-J, H.string_of({{i, 'Z'}, {(i + 1) % n, 'Z'}}));
  for (std::size_t i = 0; i < n; i++) H.add(-h, H.string_of({{i, 'X'}}));
  return H;
}
// E₀ of the periodic chain by free fermions.
inline double transverse_field_ising_ground_energy(std::size_t n, double J, double h) {
  double e = 0;
  for (std::size_t m = 1; m <= n; m++) {
    const double k = (2.0 * static_cast<double>(m) - 1) * std::numbers::pi / static_cast<double>(n);
    e -= std::sqrt(J * J + h * h - 2 * J * h * std::cos(k));
  }
  return e;
}
// Σ_{i<j} J_ij X_i X_j + h Σ Z_i, J given as a full symmetric matrix (row-major, n × n; the diagonal ignored).
inline PauliSum ising_with_couplings(std::size_t n, const std::vector<double>& J, double h) {
  if (J.size() != n * n) throw std::invalid_argument("physis::quantum::ising_with_couplings: an n × n matrix of couplings");
  PauliSum H{n, {}};
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = i + 1; j < n; j++)
      if (J[i * n + j] != 0) H.add(J[i * n + j], H.string_of({{i, 'X'}, {j, 'X'}}));
  for (std::size_t i = 0; i < n; i++) H.add(h, H.string_of({{i, 'Z'}}));
  return H;
}
inline PauliSum xxz_chain(std::size_t n, double J, double Delta, bool periodic) {
  if (n < 2) throw std::invalid_argument("physis::quantum::xxz_chain: two spins or more");
  PauliSum H{n, {}};
  for (std::size_t i = 0; i + 1 < n + (periodic ? 1 : 0); i++) {
    const std::size_t j = (i + 1) % n;
    H.add(J, H.string_of({{i, 'X'}, {j, 'X'}}));
    H.add(J, H.string_of({{i, 'Y'}, {j, 'Y'}}));
    if (Delta != 0) H.add(J * Delta, H.string_of({{i, 'Z'}, {j, 'Z'}}));
  }
  return H;
}
// Ground energy of the open XX chain (Δ = 0) by free fermions: the sum of the negative 4J cos(πm/(n + 1)).
inline double xx_open_ground_energy(std::size_t n, double J) {
  double e = 0;
  for (std::size_t m = 1; m <= n; m++) {
    const double eps = 4 * J * std::cos(std::numbers::pi * static_cast<double>(m) / static_cast<double>(n + 1));
    if (eps < 0) e += eps;
  }
  return e;
}

// Rydberg atoms: positions (x, y) in metres, C₆ in rad/s·m⁶ (ħ = 1: energies are angular frequencies), Ω and Δ in
// rad/s. The van der Waals tail is kept for every pair (none is cut off).
struct Atom {
  double x = 0, y = 0;
};
inline double van_der_waals(const Atom& a, const Atom& b, double C6) {
  const double r2 = (a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y);
  if (!(r2 > 0)) throw std::invalid_argument("physis::quantum::van_der_waals: two atoms at one place");
  return C6 / (r2 * r2 * r2);
}
inline double blockade_radius(double C6, double Omega) { return std::pow(C6 / Omega, 1.0 / 6); }
// The diagonal part −Δ Σ n_i + Σ V_ij n_i n_j and, separately, the drive (Ω/2) Σ X_i.
inline PauliSum rydberg_diagonal(const std::vector<Atom>& atoms, double C6, double Delta) {
  const std::size_t n = atoms.size();
  PauliSum H{n, {}};
  double constant = 0;
  std::vector<double> z(n, 0.0);
  // −Δ n_i = −Δ/2 (I − Z_i); V n_i n_j = V/4 (I − Z_i − Z_j + Z_iZ_j).
  for (std::size_t i = 0; i < n; i++) constant -= Delta / 2, z[i] += Delta / 2;
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = i + 1; j < n; j++) {
      const double V = van_der_waals(atoms[i], atoms[j], C6);
      constant += V / 4, z[i] -= V / 4, z[j] -= V / 4;
      H.add(V / 4, H.string_of({{i, 'Z'}, {j, 'Z'}}));
    }
  for (std::size_t i = 0; i < n; i++) H.add(z[i], H.string_of({{i, 'Z'}}));
  H.add(constant, std::string(n, 'I'));
  return H;
}
inline PauliSum rydberg_drive(std::size_t n, double Omega) {
  PauliSum H{n, {}};
  for (std::size_t i = 0; i < n; i++) H.add(Omega / 2, H.string_of({{i, 'X'}}));
  return H;
}
inline PauliSum rydberg(const std::vector<Atom>& atoms, double C6, double Omega, double Delta) {
  PauliSum H = rydberg_diagonal(atoms, C6, Delta);
  for (const auto& t : rydberg_drive(atoms.size(), Omega).terms) H.terms.push_back(t);
  return H;
}

// ---- open evolution under local dissipators ----

// x·y in real arithmetic: the product of lindblad.hpp's operator*, without the checks for infinities that each
// std::complex multiplication carries (which dominate the cost of dense products of order 2ⁿ).
inline Operator matrix_product(const Operator& x, const Operator& y) {
  if (x.n != y.n) throw std::invalid_argument("physis::quantum::matrix_product: operators of one order");
  const std::size_t d = x.n;
  std::vector<double> yr(d * d), yi(d * d), zr(d), zi(d);
  for (std::size_t k = 0; k < d * d; k++) yr[k] = y.a[k].real(), yi[k] = y.a[k].imag();
  Operator z(d);
  for (std::size_t i = 0; i < d; i++) {
    std::fill(zr.begin(), zr.end(), 0.0), std::fill(zi.begin(), zi.end(), 0.0);
    for (std::size_t k = 0; k < d; k++) {
      const double xr = x.a[i * d + k].real(), xi = x.a[i * d + k].imag();
      const double* ykr = &yr[k * d];
      const double* yki = &yi[k * d];
      for (std::size_t j = 0; j < d; j++) {
        zr[j] += xr * ykr[j] - xi * yki[j];
        zi[j] += xr * yki[j] + xi * ykr[j];
      }
    }
    for (std::size_t j = 0; j < d; j++) z.a[i * d + j] = Complex(zr[j], zi[j]);
  }
  return z;
}

struct LocalRates {
  double relaxation = 0;  // γ₁ (1/s): amplitude damping towards |0⟩
  double dephasing = 0;   // γ_φ (1/s): coherences decay at γ_φ beyond γ₁/2
};

class OpenSpinEvolution {
 public:
  // The Hamiltonian's dense propagator over δ is computed once.
  OpenSpinEvolution(const PauliSum& h, std::vector<LocalRates> rates, double delta)
      : n_(h.n), rates_(std::move(rates)), delta_(delta), U_(propagator_of(diagonalise(h), delta)) {
    if (rates_.size() != n_) throw std::invalid_argument("physis::quantum::OpenSpinEvolution: rates for every qubit");
    if (!(delta > 0)) throw std::invalid_argument("physis::quantum::OpenSpinEvolution: a positive step");
    Ud_ = dagger(U_);
  }
  double step() const { return delta_; }
  void advance(DensityRegister& rho, std::size_t steps = 1) const {
    if (rho.qubits() != n_) throw std::invalid_argument("physis::quantum::OpenSpinEvolution: a register of the Hamiltonian's size");
    for (std::size_t s = 0; s < steps; s++) {
      dissipate(rho, delta_ / 2);
      rho.state() = matrix_product(matrix_product(U_, rho.state()), Ud_);
      dissipate(rho, delta_ / 2);
    }
  }
  // The GKSL jump operators of these rates, for physis's lindbladian().
  std::vector<Operator> jump_operators() const {
    std::vector<Operator> out;
    for (std::size_t q = 0; q < n_; q++) {
      if (rates_[q].relaxation > 0) {
        Operator l(2);
        l(0, 1) = std::sqrt(rates_[q].relaxation);
        out.push_back(embedded(l, q));
      }
      if (rates_[q].dephasing > 0) out.push_back(embedded(Complex(std::sqrt(rates_[q].dephasing / 2)) * pauli_z(), q));
    }
    return out;
  }

 private:
  Operator embedded(const Operator& single, std::size_t q) const {
    Operator out = Operator::identity(1);
    for (std::size_t k = 0; k < n_; k++) out = kron(out, k == q ? single : Operator::identity(2));
    return out;
  }
  // Amplitude damping (probability 1 − e^{−γ₁t}) then dephasing on each qubit, applied in closed form: on the
  // 2 × 2 blocks of qubit q, ρ₀₀ += (1 − e^{−γ₁t}) ρ₁₁, ρ₁₁ ×= e^{−γ₁t}, ρ₀₁ and ρ₁₀ ×= e^{−(γ₁/2 + γ_φ)t}; the
  // Kraus forms of registers.hpp give the same map (check_spin_models holds it to the exact generator).
  void dissipate(DensityRegister& rho, double t) const {
    Operator& m = rho.state();
    const std::size_t d = m.n;
    for (std::size_t q = 0; q < n_; q++) {
      if (!(rates_[q].relaxation > 0) && !(rates_[q].dephasing > 0)) continue;
      const double keep = std::exp(-rates_[q].relaxation * t), coherence = std::exp(-(rates_[q].relaxation / 2 + rates_[q].dephasing) * t);
      const std::size_t b = std::size_t{1} << (n_ - 1 - q);
      for (std::size_t i = 0; i < d; i++) {
        if (i & b) continue;
        for (std::size_t j = 0; j < d; j++) {
          if (j & b) continue;
          Complex& p00 = m.a[i * d + j];
          Complex& p11 = m.a[(i | b) * d + (j | b)];
          p00 += (1 - keep) * p11;
          p11 *= keep;
          m.a[i * d + (j | b)] *= coherence;
          m.a[(i | b) * d + j] *= coherence;
        }
      }
    }
  }

  std::size_t n_;
  std::vector<LocalRates> rates_;
  double delta_;
  Operator U_, Ud_;
};

}  // namespace physis::quantum
