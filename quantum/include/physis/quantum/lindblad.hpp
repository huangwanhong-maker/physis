// Open quantum systems of finite dimension: operators, the GKSL generator as a matrix, its stationary state, its
// spectrum, its propagator, and quantum jumps (decision 0028).
//
// The state of an open system is a density matrix ρ on ℂⁿ (ρ ≥ 0, tr ρ = 1). With a Hamiltonian H and jump
// operators L_k its Markovian evolution is the master equation of Gorini, Kossakowski and Sudarshan (1976, J.
// Math. Phys. 17, 821–825) and Lindblad (1976, Commun. Math. Phys. 48, 119–130), here with ħ = 1 and the rates
// inside the jump operators (Breuer and Petruccione 2002, The Theory of Open Quantum Systems, Eq. 3.63):
//
//     dρ/dt = 𝓛ρ = −i [H, ρ] + Σ_k ( L_k ρ L_k† − ½ { L_k† L_k, ρ } ).
//
// Sources that write a rate γ_k outside the dissipator have L_k = √γ_k times their operator; those that write
// L ρ L† − ½{…} with a factor 2 outside have L_k = √(2κ) a. This is the usual source of factors of two.
//
// The generator as a matrix. ρ is written as the real vector of its 2n² real and imaginary parts, and 𝓛 is the
// real matrix of order 2n² that acts on it, built column by column by applying 𝓛 to each unit matrix. The
// classical master equation is the case where everything commutes; the two-level system of two_level.hpp is the
// case n = 2 written on the Bloch vector.
//   - 𝓛 keeps the trace (each column's image is traceless) and Hermitian matrices Hermitian.
//   - A stationary state solves 𝓛ρ = 0, tr ρ = 1: found by least squares on the two together, with the number
//     of eigenvalues of 𝓛 at zero reported, since the stationary state is unique only when that number is one.
//   - The eigenvalues of 𝓛 lie in the closed left half-plane and come in conjugate pairs; the gap is the least
//     distance of the others from zero, the slowest rate of relaxation.
//   - e^{𝓛t} is the propagator, by calx's matrix exponential.
// The cost is that of matrices of order 2n²: fit for n up to a few tens.
//
// Quantum jumps (Dalibard, Castin and Mølmer 1992, Phys. Rev. Lett. 68, 580–583; Carmichael 1993, An Open Systems
// Approach to Quantum Optics, ch. 7–8). A pure state follows the non-Hermitian H_eff = H − (i/2) Σ L_k† L_k, under
// which its norm decays; when the squared norm has fallen to a number drawn uniformly on (0, 1) a jump happens,
// to L_k ψ with the chance ‖L_k ψ‖² among the channels, and the state is normalised again. The average of
// |ψ⟩⟨ψ| over paths is ρ(t). Here the non-Hermitian evolution over a step is exact (a matrix exponential) and a
// jump is placed at the end of the step in which the norm crossed, so that the error of a path is of the first
// order in the step.
#pragma once

#include <calx/linalg/dense.hpp>
#include <calx/linalg/eigenvalues.hpp>
#include <calx/linalg/expm.hpp>
#include <calx/linalg/qr.hpp>
#include <calx/linalg/rectangular.hpp>
#include <calx/random/stream.hpp>

#include <cmath>
#include <complex>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace physis::quantum {

using Complex = std::complex<double>;

// A complex square matrix: an operator on ℂⁿ.
struct Operator {
  std::size_t n = 0;
  std::vector<Complex> a;  // row-major

  Operator() = default;
  explicit Operator(std::size_t order) : n(order), a(order * order, Complex(0, 0)) {}
  Complex& operator()(std::size_t i, std::size_t j) { return a[i * n + j]; }
  Complex operator()(std::size_t i, std::size_t j) const { return a[i * n + j]; }

  static Operator identity(std::size_t order) {
    Operator m(order);
    for (std::size_t i = 0; i < order; i++) m(i, i) = 1;
    return m;
  }
};

inline Operator operator+(Operator x, const Operator& y) {
  if (x.n != y.n) throw std::invalid_argument("physis::quantum: operators on spaces of different dimensions");
  for (std::size_t i = 0; i < x.a.size(); i++) x.a[i] += y.a[i];
  return x;
}
inline Operator operator-(Operator x, const Operator& y) {
  if (x.n != y.n) throw std::invalid_argument("physis::quantum: operators on spaces of different dimensions");
  for (std::size_t i = 0; i < x.a.size(); i++) x.a[i] -= y.a[i];
  return x;
}
inline Operator operator*(Complex s, Operator x) {
  for (auto& v : x.a) v *= s;
  return x;
}
inline Operator operator*(const Operator& x, const Operator& y) {
  if (x.n != y.n) throw std::invalid_argument("physis::quantum: operators on spaces of different dimensions");
  Operator z(x.n);
  for (std::size_t i = 0; i < x.n; i++)
    for (std::size_t k = 0; k < x.n; k++) {
      const Complex v = x(i, k);
      if (v == Complex(0, 0)) continue;
      for (std::size_t j = 0; j < x.n; j++) z(i, j) += v * y(k, j);
    }
  return z;
}
inline Operator dagger(const Operator& x) {
  Operator z(x.n);
  for (std::size_t i = 0; i < x.n; i++)
    for (std::size_t j = 0; j < x.n; j++) z(i, j) = std::conj(x(j, i));
  return z;
}
inline Complex trace(const Operator& x) {
  Complex t = 0;
  for (std::size_t i = 0; i < x.n; i++) t += x(i, i);
  return t;
}
// x ⊗ y on ℂ^{n_x} ⊗ ℂ^{n_y}, the index of the first factor the slower.
inline Operator kron(const Operator& x, const Operator& y) {
  Operator z(x.n * y.n);
  for (std::size_t i = 0; i < x.n; i++)
    for (std::size_t j = 0; j < x.n; j++)
      for (std::size_t k = 0; k < y.n; k++)
        for (std::size_t l = 0; l < y.n; l++) z(i * y.n + k, j * y.n + l) = x(i, j) * y(k, l);
  return z;
}
inline Operator power(const Operator& x, unsigned k) {
  Operator z = Operator::identity(x.n);
  for (unsigned i = 0; i < k; i++) z = z * x;
  return z;
}
// tr(ρ A): the expectation of A in the state ρ.
inline Complex expectation(const Operator& rho, const Operator& A) { return trace(rho * A); }

// ---- the operators of a spin one half and of an oscillator ----
// A spin: the basis is (up, down), σ_z = diag(1, −1); σ_− takes up to down.
inline Operator pauli_x() {
  Operator m(2);
  m(0, 1) = 1, m(1, 0) = 1;
  return m;
}
inline Operator pauli_y() {
  Operator m(2);
  m(0, 1) = Complex(0, -1), m(1, 0) = Complex(0, 1);
  return m;
}
inline Operator pauli_z() {
  Operator m(2);
  m(0, 0) = 1, m(1, 1) = -1;
  return m;
}
inline Operator lowering() {
  Operator m(2);
  m(1, 0) = 1;
  return m;
}
// An oscillator cut at `levels` levels: the basis is the number states 0 … levels − 1, a|n⟩ = √n |n − 1⟩.
inline Operator annihilation(std::size_t levels) {
  Operator m(levels);
  for (std::size_t k = 1; k < levels; k++) m(k - 1, k) = std::sqrt(static_cast<double>(k));
  return m;
}
// The pure state |k⟩⟨k| of a basis vector.
inline Operator basis_state(std::size_t n, std::size_t k) {
  Operator m(n);
  m(k, k) = 1;
  return m;
}
// |ψ⟩⟨ψ| of a vector, normalised.
inline Operator pure_state(const std::vector<Complex>& psi) {
  double norm = 0;
  for (const auto& c : psi) norm += std::norm(c);
  Operator m(psi.size());
  for (std::size_t i = 0; i < psi.size(); i++)
    for (std::size_t j = 0; j < psi.size(); j++) m(i, j) = psi[i] * std::conj(psi[j]) / norm;
  return m;
}

namespace lindblad_detail {
// A complex matrix as the real matrix [[Re, −Im], [Im, Re]], which multiplies and exponentiates as it does.
inline calx::linalg::Matrix embedded(const Operator& x) {
  const std::size_t n = x.n;
  calx::linalg::Matrix r(2 * n);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) {
      r(i, j) = x(i, j).real(), r(i, j + n) = -x(i, j).imag();
      r(i + n, j) = x(i, j).imag(), r(i + n, j + n) = x(i, j).real();
    }
  return r;
}
inline Operator extracted(const calx::linalg::Matrix& r) {
  const std::size_t n = r.n / 2;
  Operator x(n);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) x(i, j) = Complex(r(i, j), r(i + n, j));
  return x;
}
}  // namespace lindblad_detail

// e^{x} of a complex matrix.
inline Operator exponential(const Operator& x) { return lindblad_detail::extracted(calx::linalg::expm(lindblad_detail::embedded(x))); }

// ---- the generator ----

struct Lindbladian {
  std::size_t n = 0;
  Operator hamiltonian;
  std::vector<Operator> jumps;
  calx::linalg::Matrix generator;  // of order 2n²: on the vector (Re ρ_00, Re ρ_01, …, Im ρ_00, …)

  // 𝓛ρ.
  Operator apply(const Operator& rho) const {
    const Complex i(0, 1);
    Operator out = (-i) * (hamiltonian * rho - rho * hamiltonian);
    for (const auto& L : jumps) {
      const Operator Ld = dagger(L), LdL = Ld * L;
      out = out + L * rho * Ld - Complex(0.5) * (LdL * rho + rho * LdL);
    }
    return out;
  }
};

inline std::vector<double> vectorised(const Operator& rho) {
  std::vector<double> v(2 * rho.a.size());
  for (std::size_t k = 0; k < rho.a.size(); k++) v[k] = rho.a[k].real(), v[k + rho.a.size()] = rho.a[k].imag();
  return v;
}
inline Operator matrix_of(const std::vector<double>& v) {
  const std::size_t n = static_cast<std::size_t>(std::llround(std::sqrt(static_cast<double>(v.size() / 2))));
  Operator rho(n);
  for (std::size_t k = 0; k < n * n; k++) rho.a[k] = Complex(v[k], v[k + n * n]);
  return rho;
}

inline Lindbladian lindbladian(const Operator& H, const std::vector<Operator>& jumps) {
  Lindbladian L;
  L.n = H.n, L.hamiltonian = H, L.jumps = jumps;
  for (const auto& J : jumps)
    if (J.n != H.n) throw std::invalid_argument("physis::quantum::lindbladian: a jump operator on a space of another dimension");
  const std::size_t n2 = H.n * H.n;
  L.generator = calx::linalg::Matrix(2 * n2);
  for (std::size_t column = 0; column < 2 * n2; column++) {
    Operator unit(H.n);
    unit.a[column % n2] = column < n2 ? Complex(1, 0) : Complex(0, 1);
    const std::vector<double> image = vectorised(L.apply(unit));
    for (std::size_t row = 0; row < 2 * n2; row++) L.generator(row, column) = image[row];
  }
  return L;
}

// The eigenvalues of 𝓛 on the n² complex dimensions of matrices: each eigenvalue of the real generator once
// (they come twice, the real matrix acting on real and imaginary parts alike), by decreasing real part.
inline std::vector<Complex> spectrum(const Lindbladian& L) {
  std::vector<Complex> all = calx::linalg::eigenvalues(L.generator);
  std::sort(all.begin(), all.end(), [](const Complex& a, const Complex& b) { return a.real() != b.real() ? a.real() > b.real() : a.imag() > b.imag(); });
  return all;
}

struct Stationary {
  Operator state;
  std::size_t dimension = 0;  // the stationary states form a space of this dimension: 1 when the state is unique
  double gap = 0;             // the least −Re λ among the eigenvalues that are not zero
  double residual = 0;        // the size of 𝓛ρ at the state returned
};

inline Stationary stationary(const Lindbladian& L, double zero = 1e-9) {
  const std::size_t n = L.n, n2 = n * n, m = 2 * n2;
  // 𝓛ρ = 0 and tr ρ = 1, with ρ Hermitian, by least squares.
  calx::linalg::Rectangular A(m + 2, m);
  for (std::size_t i = 0; i < m; i++)
    for (std::size_t j = 0; j < m; j++) A(i, j) = L.generator(i, j);
  for (std::size_t k = 0; k < n; k++) A(m, k * n + k) = 1, A(m + 1, n2 + k * n + k) = 1;  // the real and the imaginary part of the trace
  std::vector<double> b(m + 2, 0.0);
  b[m] = 1;
  Stationary s;
  Operator rho = matrix_of(calx::linalg::least_squares(A, b));
  rho = Complex(0.5) * (rho + dagger(rho));
  const Complex t = trace(rho);
  if (std::abs(t) > 0) rho = (Complex(1) / t) * rho;
  s.state = rho;
  for (double v : vectorised(L.apply(rho))) s.residual = std::max(s.residual, std::fabs(v));
  s.gap = INFINITY;
  std::size_t zeros = 0;
  for (const Complex& l : calx::linalg::eigenvalues(L.generator)) {
    if (std::abs(l) < zero) zeros++;
    else s.gap = std::min(s.gap, -l.real());
  }
  // The real generator has each eigenvalue of 𝓛 on Hermitian matrices once and on anti-Hermitian ones once.
  s.dimension = (zeros + 1) / 2;
  return s;
}

// ρ(t) = e^{𝓛t} ρ(0).
inline Operator evolved(const Lindbladian& L, const Operator& rho, double t) {
  calx::linalg::Matrix scaled = L.generator;
  for (double& v : scaled.a) v *= t;
  const calx::linalg::Matrix P = calx::linalg::expm(scaled);
  const std::vector<double> v = vectorised(rho);
  std::vector<double> w(v.size(), 0.0);
  for (std::size_t i = 0; i < v.size(); i++)
    for (std::size_t j = 0; j < v.size(); j++) w[i] += P(i, j) * v[j];
  return matrix_of(w);
}

// The propagator over one step, to apply again and again.
inline calx::linalg::Matrix propagator(const Lindbladian& L, double h) {
  calx::linalg::Matrix scaled = L.generator;
  for (double& v : scaled.a) v *= h;
  return calx::linalg::expm(scaled);
}
inline Operator stepped(const calx::linalg::Matrix& P, const Operator& rho) {
  const std::vector<double> v = vectorised(rho);
  std::vector<double> w(v.size(), 0.0);
  for (std::size_t i = 0; i < v.size(); i++)
    for (std::size_t j = 0; j < v.size(); j++) w[i] += P(i, j) * v[j];
  return matrix_of(w);
}

// tr ρ², and the von Neumann entropy −tr ρ ln ρ of a state that is diagonal in the basis (its populations'),
// which bounds the entropy of any state from above.
inline double purity(const Operator& rho) { return trace(rho * rho).real(); }

// ---- quantum jumps ----

struct Jump {
  double time = 0;
  std::size_t channel = 0;
};

struct JumpPath {
  std::vector<double> times;
  std::vector<std::vector<Complex>> states;  // the normalised state at each recorded time
  std::vector<Jump> jumps;
};

// One path of a pure state from ψ, recorded at every `every`-th step of length h up to time t.
inline JumpPath jump_path(const Lindbladian& L, std::vector<Complex> psi, double t, double h, calx::random::Stream& r, std::size_t every = 1) {
  const std::size_t n = L.n;
  if (psi.size() != n) throw std::invalid_argument("physis::quantum::jump_path: a state of another dimension");
  Operator effective = Complex(0, -1) * L.hamiltonian;
  for (const auto& J : L.jumps) effective = effective - Complex(0.5) * (dagger(J) * J);
  const Operator U = exponential(Complex(h) * effective);  // e^{−i H_eff h}
  const auto normalised = [&](std::vector<Complex> v) {
    double norm = 0;
    for (const auto& c : v) norm += std::norm(c);
    for (auto& c : v) c /= std::sqrt(norm);
    return v;
  };
  const auto applied = [&](const Operator& A, const std::vector<Complex>& v) {
    std::vector<Complex> w(n, Complex(0, 0));
    for (std::size_t i = 0; i < n; i++)
      for (std::size_t j = 0; j < n; j++) w[i] += A(i, j) * v[j];
    return w;
  };
  psi = normalised(psi);
  JumpPath path;
  path.times.push_back(0), path.states.push_back(psi);
  double threshold = r.uniform();
  const std::size_t steps = static_cast<std::size_t>(std::llround(t / h));
  for (std::size_t s = 1; s <= steps; s++) {
    psi = applied(U, psi);
    double norm = 0;
    for (const auto& c : psi) norm += std::norm(c);
    if (norm <= threshold) {
      std::vector<double> weight(L.jumps.size());
      std::vector<std::vector<Complex>> after(L.jumps.size());
      double total = 0;
      for (std::size_t k = 0; k < L.jumps.size(); k++) {
        after[k] = applied(L.jumps[k], psi);
        for (const auto& c : after[k]) weight[k] += std::norm(c);
        total += weight[k];
      }
      if (total > 0) {
        double u = r.uniform() * total;
        std::size_t chosen = L.jumps.size() - 1;
        for (std::size_t k = 0; k < L.jumps.size(); k++) {
          u -= weight[k];
          if (u < 0) {
            chosen = k;
            break;
          }
        }
        psi = normalised(after[chosen]);
        path.jumps.push_back({static_cast<double>(s) * h, chosen});
      }
      threshold = r.uniform();
    }
    if (s % every == 0 || s == steps) path.times.push_back(static_cast<double>(s) * h), path.states.push_back(normalised(psi));
  }
  return path;
}

}  // namespace physis::quantum
