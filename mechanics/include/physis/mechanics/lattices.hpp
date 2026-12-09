// Mass–spring lattices: Bloch bands of a periodic unit cell in one or two dimensions, the finite chain and its
// forced response, the topology of the two-site chain (Su–Schrieffer–Heeger) and of the honeycomb (the valley's
// Berry flux), and chains of bistable elements with the speed of their transition fronts.
//
// The lattice. Each site carries one scalar displacement u (a longitudinal chain, or the out-of-plane motion of a
// plate of masses). A unit cell holds masses m_s (kg), springs to the ground g_s (N/m) and springs k (N/m) from
// site a of the cell (0, 0) to site b of the cell (n₁, n₂). With u_b(n) = U_b e^{i(θ₁n₁ + θ₂n₂)} the equations of
// motion M ü = −Φ u become the Hermitian eigenproblem D(θ) U = ω² U with the dynamical matrix
//
//   D(θ) = M^{−1/2} Φ(θ) M^{−1/2},   Φ_aa += k, Φ_bb += k, Φ_ab −= k e^{iθ·n}, Φ_ba −= k e^{−iθ·n} for each spring,
//
// Φ_ss += g_s for each ground spring (Born and von Kármán; Brillouin 1946, Wave Propagation in Periodic
// Structures, ch. 1). Its eigenvalues are found through the real symmetric embedding [[A, −B], [B, A]] of
// A + iB, whose spectrum is that of D with every value twice (calx's Jacobi method, exact to rounding).
//
// Closed forms held here, each checked against the bands: the monatomic chain ω = 2√(k/m)|sin(θ/2)|; the diatomic
// chain ω² = k(1/m₁ + 1/m₂) ± k√((1/m₁ + 1/m₂)² − 4 sin²(θ/2)/(m₁m₂)) with its gap from √(2k/m_max) to
// √(2k/m_min) at θ = π (Brillouin 1946, §2); the chain of two springs (Su, Schrieffer and Heeger 1979, PRL 42, 1698,
// in its mechanical form) ω² = [(k₁ + k₂) ± |k₁ + k₂e^{iθ}|]/m, whose off-diagonal entry −(k₁ + k₂e^{iθ})/m winds once
// about the origin when k₂ > k₁ and not at all when k₁ > k₂; the locally resonant chain (a mass m_r on a spring k_r
// inside each mass m₀) whose effective mass m₀ + m_r ω₀²/(ω₀² − ω²), ω₀² = k_r/m_r, is negative exactly on
// (ω₀, ω₀√(1 + m_r/m₀)) (Liu et al. 2000, Science 289, 1734; Huang, Sun and Huang 2009, Int. J. Eng. Sci. 47,
// 610); the honeycomb of nearest-neighbour springs, whose bands touch at the corners K = (2π/3, −2π/3) of the zone at
// ω² = 3k/m when its two masses are equal and split there into 3k/m_A and 3k/m_B when they differ.
//
// The edge of the two-spring chain. A chain of N cells ending on rigid walls through springs k₂ (as though the cell
// beyond were held still) keeps the diagonal of D uniform, (k₁ + k₂)/m, so that D − (k₁ + k₂)/m is chiral. When
// k₂ > k₁ it has two modes at ω² = (k₁ + k₂)/m up to a splitting of order (k₁/k₂)^N, each confined to an end with
// the amplitude on its first sublattice falling by −k₁/k₂ per cell: a localisation length ξ = 1/ln(k₂/k₁) cells.
// (A free end instead changes the end mass's diagonal and moves the mode off the middle of the gap.)
//
// The valley. The Berry flux of a band through a region of the zone is computed by Fukui, Hatsugai and Suzuki's
// lattice of link variables (2005, J. Phys. Soc. Jpn. 74, 1674): it is an integer multiple of 2π over the whole
// zone (the Chern number, zero for a lattice of springs, which keeps time reversal) and, for the honeycomb with a
// small difference of masses, near ±π over the half of the zone about K or K′ (the valley Chern number ±1/2 of the
// massive Dirac equation; Xiao, Yao and Niu 2007, PRL 99, 236809).
//
// The finite chain. finite_chain() repeats a one-dimensional cell N times; springs that leave the chain are dropped
// (free ends) or tied to rigid walls. modes() gives its frequencies and mass-normalised shapes. response() gives the
// complex amplitude under a harmonic force f e^{iωt} with Rayleigh damping C = αM + βK, solving
// (K − ω²M + iωC) u = f by calx's band LU on the real embedding with real and imaginary parts interleaved, so that
// the band is kept. In a gap the response of a long chain falls by e^{−κ} per cell, cosh κ = −cos θ(ω) from the
// dispersion continued to complex θ.
//
// Bistable chains. Sites coupled by springs k carry an on-site quartic potential
// V(u) = β[u⁴/4 − (1 + α)u³/3 + αu²/2], stable at u = 0 and u = 1, unstable at α, with V(1) − V(0) = β(2α − 1)/12:
// for α < 1/2 the state 1 invades the state 0. Overdamped (γ u̇ = k Δu − V′(u)) and in the continuum (a front many
// sites wide, k ≫ β) this is Nagumo's equation, whose front moves at exactly
//
//   c = (1 − 2α) √(kβ/2) / γ  sites per second
//
// (Nagumo, Yoshizawa and Arimoto 1965; McKean 1970). With a mass m and small damping and tilt, the energy released per
// site equals the dissipation γ v ∫u_x² dx of the Lorentz-contracted static kink, ∫u₀_x² dx = √(β/(2k))/6 at
// α = 1/2 (McLaughlin and Scott 1978, PRA 18, 1652):
//
//   β(1 − 2α)/12 = G v / √(1 − v²/c₀²),  G = γ √(β/(2k)) / 6,  c₀ = √(k/m),
//
// so that v = (ΔV/G)/√(1 + (ΔV/(G c₀))²), which tends to Nagumo's speed as m → 0 and to the speed of sound c₀ as
// γ → 0. On a coarse chain (k/β small) a front is pinned for α near 1/2 (Keener 1987, SIAM J. Appl. Math. 47, 556):
// the continuum speed is then wrong, which the checks show.
//
// Limits: scalar displacements (no vector elasticity, no rotations, no bending), linear springs between sites,
// nearest cells only as declared by the caller. Checks: tests/check_lattices.cpp.
#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/linalg/band.hpp>
#include <calx/linalg/dense.hpp>
#include <calx/linalg/eigen.hpp>

namespace physis::mechanics {

struct Spring {
  std::size_t a = 0, b = 0;  // site a of the cell (0, 0) to site b of the cell (n1, n2)
  int n1 = 0, n2 = 0;
  double k = 0;              // N/m
};

struct Lattice {
  std::vector<double> mass;    // kg, one per site of the unit cell
  std::vector<double> ground;  // N/m, springs to the ground, one per site (empty: none)
  std::vector<Spring> springs;
  std::size_t sites() const { return mass.size(); }
  void validate() const {
    if (mass.empty()) throw std::invalid_argument("physis::mechanics::Lattice: at least one site");
    for (double m : mass)
      if (!(m > 0)) throw std::invalid_argument("physis::mechanics::Lattice: positive masses");
    if (!ground.empty() && ground.size() != mass.size()) throw std::invalid_argument("physis::mechanics::Lattice: one ground spring per site, or none");
    for (const auto& s : springs)
      if (s.a >= sites() || s.b >= sites() || !(s.k >= 0)) throw std::invalid_argument("physis::mechanics::Lattice: springs between sites of the cell, non-negative");
  }
};

using Complex = std::complex<double>;

// D(θ) as its real and imaginary parts.
struct Hermitian {
  calx::linalg::Matrix re, im;
};

inline Hermitian dynamical_matrix(const Lattice& L, double theta1, double theta2 = 0) {
  L.validate();
  const std::size_t n = L.sites();
  std::vector<Complex> phi(n * n, Complex(0, 0));
  for (std::size_t s = 0; s < n && !L.ground.empty(); s++) phi[s * n + s] += L.ground[s];
  for (const auto& sp : L.springs) {
    const Complex e = std::polar(1.0, theta1 * sp.n1 + theta2 * sp.n2);
    phi[sp.a * n + sp.a] += sp.k;
    phi[sp.b * n + sp.b] += sp.k;
    phi[sp.a * n + sp.b] -= sp.k * e;
    phi[sp.b * n + sp.a] -= sp.k * std::conj(e);
  }
  Hermitian D{calx::linalg::Matrix(n), calx::linalg::Matrix(n)};
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) {
      const Complex v = phi[i * n + j] / std::sqrt(L.mass[i] * L.mass[j]);
      D.re(i, j) = v.real(), D.im(i, j) = v.imag();
    }
  return D;
}

struct HermitianEigen {
  std::vector<double> values;                // ascending
  std::vector<std::vector<Complex>> vectors;  // vectors[k], unit, for values[k]
};

// The eigenpairs of a Hermitian matrix through its real symmetric embedding.
inline HermitianEigen hermitian_eigen(const Hermitian& H) {
  const std::size_t n = H.re.n;
  calx::linalg::Matrix E(2 * n);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) {
      E(i, j) = H.re(i, j), E(i + n, j + n) = H.re(i, j);
      E(i, j + n) = -H.im(i, j), E(i + n, j) = H.im(i, j);
    }
  const auto eig = calx::linalg::symmetric_eigen(E);
  HermitianEigen out;
  // Each value of H appears twice, with eigenvectors (x; y) and (−y; x) = i(x + iy): one of each pair is kept.
  for (std::size_t k = 0; k < 2 * n; k += 2) {
    out.values.push_back(0.5 * (eig.values[k] + eig.values[k + 1]));
    std::vector<Complex> v(n);
    double norm = 0;
    for (std::size_t i = 0; i < n; i++) {
      v[i] = Complex(eig.vectors(i, k), eig.vectors(i + n, k));
      norm += std::norm(v[i]);
    }
    for (auto& c : v) c /= std::sqrt(norm);
    out.vectors.push_back(std::move(v));
  }
  return out;
}

// The band frequencies ω (rad/s) at θ, ascending; a negative ω² (an unstable lattice) is returned as −√|ω²|.
inline std::vector<double> frequencies(const Lattice& L, double theta1, double theta2 = 0) {
  auto e = hermitian_eigen(dynamical_matrix(L, theta1, theta2));
  for (auto& v : e.values) v = v >= 0 ? std::sqrt(v) : -std::sqrt(-v);
  return e.values;
}

// ---- closed forms -------------------------------------------------------------------------------------------------

inline Lattice monatomic_chain(double k, double m) { return {{m}, {}, {{0, 0, 1, 0, k}}}; }
inline double monatomic_frequency(double k, double m, double theta) { return 2 * std::sqrt(k / m) * std::fabs(std::sin(theta / 2)); }

inline Lattice diatomic_chain(double k, double m1, double m2) { return {{m1, m2}, {}, {{0, 1, 0, 0, k}, {1, 0, 1, 0, k}}}; }
// The acoustic and optical frequencies of the diatomic chain at θ.
inline std::pair<double, double> diatomic_frequencies(double k, double m1, double m2, double theta) {
  const double s = 1 / m1 + 1 / m2, r = std::sqrt(std::max(0.0, s * s - 4 * std::pow(std::sin(theta / 2), 2) / (m1 * m2)));
  return {std::sqrt(k * (s - r)), std::sqrt(k * (s + r))};
}
// The gap at θ = π: from √(2k/m_max) to √(2k/m_min).
inline std::pair<double, double> diatomic_gap(double k, double m1, double m2) {
  return {std::sqrt(2 * k / std::max(m1, m2)), std::sqrt(2 * k / std::min(m1, m2))};
}

// The two-spring chain: k1 within the cell (site 0 to site 1), k2 between cells (site 1 to the next cell's site 0).
inline Lattice ssh_chain(double k1, double k2, double m) { return {{m, m}, {}, {{0, 1, 0, 0, k1}, {1, 0, 1, 0, k2}}}; }
inline std::pair<double, double> ssh_frequencies(double k1, double k2, double m, double theta) {
  const double h = std::abs(Complex(k1, 0) + k2 * std::polar(1.0, theta));
  return {std::sqrt((k1 + k2 - h) / m), std::sqrt((k1 + k2 + h) / m)};
}
// The winding of the off-diagonal entry D₁₀(θ) = −(k1 + k2 e^{iθ})/m about the origin as θ runs once round the zone,
// counted from its phase in `samples` steps: the topological index of a two-site chiral chain (1 or 0 for the
// two-spring chain; its sign is the orientation of the cell).
inline int winding_number(const Lattice& L, std::size_t samples = 2048) {
  if (L.sites() != 2) throw std::invalid_argument("physis::mechanics::winding_number: a two-site cell");
  double total = 0, previous = 0;
  for (std::size_t s = 0; s <= samples; s++) {
    const double theta = 2 * std::numbers::pi * static_cast<double>(s) / static_cast<double>(samples);
    const auto D = dynamical_matrix(L, theta);
    const double phase = std::atan2(D.im(1, 0), D.re(1, 0));
    if (std::hypot(D.re(1, 0), D.im(1, 0)) < 1e-14) throw std::domain_error("physis::mechanics::winding_number: the gap closes on the path");
    if (s > 0) {
      double d = phase - previous;
      while (d > std::numbers::pi) d -= 2 * std::numbers::pi;
      while (d < -std::numbers::pi) d += 2 * std::numbers::pi;
      total += d;
    }
    previous = phase;
  }
  return static_cast<int>(std::lround(total / (2 * std::numbers::pi)));
}
struct EdgeMode {
  double frequency = 0;           // rad/s
  double decay = 0;               // the amplitude ratio from one cell to the next on the first sublattice (−k1/k2)
  double localisation_cells = 0;  // ξ = 1/ln(k2/k1)
};
inline EdgeMode ssh_edge_mode(double k1, double k2, double m) {
  if (!(k2 > k1)) throw std::domain_error("physis::mechanics::ssh_edge_mode: an edge mode needs k2 > k1 (the end cuts the stronger spring)");
  return {std::sqrt((k1 + k2) / m), -k1 / k2, 1 / std::log(k2 / k1)};
}

// The locally resonant chain: outer masses m0 coupled by k, each holding a mass mr on a spring kr.
inline Lattice resonant_chain(double k, double m0, double mr, double kr) { return {{m0, mr}, {}, {{0, 0, 1, 0, k}, {0, 1, 0, 0, kr}}}; }
inline double effective_mass(double m0, double mr, double kr, double omega) {
  const double w0sq = kr / mr;
  return m0 + mr * w0sq / (w0sq - omega * omega);
}
// The band of negative effective mass, (ω₀, ω₀√(1 + mr/m0)).
inline std::pair<double, double> negative_mass_band(double m0, double mr, double kr) {
  const double w0 = std::sqrt(kr / mr);
  return {w0, w0 * std::sqrt(1 + mr / m0)};
}

// The honeycomb: sites A (0) and B (1), each A joined to the B of its own cell and of the cells (−1, 0) and (0, −1).
inline Lattice honeycomb(double k, double mA, double mB) { return {{mA, mB}, {}, {{0, 1, 0, 0, k}, {0, 1, -1, 0, k}, {0, 1, 0, -1, k}}}; }
inline constexpr double valley_K1 = 2 * std::numbers::pi / 3, valley_K2 = -2 * std::numbers::pi / 3;

// The Berry flux of band `band` (counted from the lowest) through the rectangle of the zone [a1, b1] × [a2, b2],
// divided by 2π, on an n1 × n2 grid of links (Fukui, Hatsugai and Suzuki 2005). Over the whole zone it is an integer.
inline double berry_flux(const Lattice& L, std::size_t band, double a1, double b1, double a2, double b2, std::size_t n1, std::size_t n2) {
  if (band >= L.sites()) throw std::invalid_argument("physis::mechanics::berry_flux: no such band");
  std::vector<std::vector<Complex>> u((n1 + 1) * (n2 + 1));
  for (std::size_t i = 0; i <= n1; i++)
    for (std::size_t j = 0; j <= n2; j++) {
      const double t1 = a1 + (b1 - a1) * static_cast<double>(i) / static_cast<double>(n1);
      const double t2 = a2 + (b2 - a2) * static_cast<double>(j) / static_cast<double>(n2);
      u[i * (n2 + 1) + j] = hermitian_eigen(dynamical_matrix(L, t1, t2)).vectors[band];
    }
  const auto link = [&](std::size_t p, std::size_t q) {
    Complex s(0, 0);
    for (std::size_t c = 0; c < u[p].size(); c++) s += std::conj(u[p][c]) * u[q][c];
    return s / std::abs(s);
  };
  double flux = 0;
  for (std::size_t i = 0; i < n1; i++)
    for (std::size_t j = 0; j < n2; j++) {
      const std::size_t p00 = i * (n2 + 1) + j, p10 = (i + 1) * (n2 + 1) + j, p11 = (i + 1) * (n2 + 1) + j + 1, p01 = i * (n2 + 1) + j + 1;
      flux += std::arg(link(p00, p10) * link(p10, p11) * link(p11, p01) * link(p01, p00));
    }
  return flux / (2 * std::numbers::pi);
}

// ---- the finite chain -----------------------------------------------------------------------------------------------

struct Entry {
  std::size_t i, j;
  double v;
};
struct Assembly {
  std::vector<double> mass;   // one per degree of freedom
  std::vector<Entry> stiffness;  // symmetric: each entry once with i ≤ j
  std::size_t size() const { return mass.size(); }
  std::size_t bandwidth() const {
    std::size_t w = 0;
    for (const auto& e : stiffness) w = std::max(w, e.j - e.i);
    return w;
  }
  calx::linalg::Matrix dense() const {
    calx::linalg::Matrix K(size());
    for (const auto& e : stiffness) {
      K(e.i, e.j) += e.v;
      if (e.i != e.j) K(e.j, e.i) += e.v;
    }
    return K;
  }
};

namespace lattices_detail {
inline void add_spring(Assembly& A, std::size_t i, std::size_t j, double k) {
  if (i > j) std::swap(i, j);
  A.stiffness.push_back({i, i, k});
  A.stiffness.push_back({j, j, k});
  A.stiffness.push_back({i, j, -k});
}
}  // namespace lattices_detail

// N cells of a one-dimensional lattice, site s of cell c at index c·sites + s. A spring that leaves the chain is
// dropped (walls = false: free ends) or joins its site to a rigid wall (walls = true).
inline Assembly finite_chain(const Lattice& L, std::size_t cells, bool walls) {
  L.validate();
  const std::size_t p = L.sites();
  Assembly A;
  A.mass.resize(cells * p);
  for (std::size_t c = 0; c < cells; c++)
    for (std::size_t s = 0; s < p; s++) {
      A.mass[c * p + s] = L.mass[s];
      if (!L.ground.empty() && L.ground[s] > 0) A.stiffness.push_back({c * p + s, c * p + s, L.ground[s]});
    }
  for (std::size_t c = 0; c < cells; c++)
    for (const auto& sp : L.springs) {
      if (sp.n2 != 0) throw std::invalid_argument("physis::mechanics::finite_chain: a one-dimensional lattice");
      const long other = static_cast<long>(c) + sp.n1;
      const std::size_t i = c * p + sp.a;
      if (other >= 0 && other < static_cast<long>(cells)) {
        lattices_detail::add_spring(A, i, static_cast<std::size_t>(other) * p + sp.b, sp.k);
      } else if (walls) {
        A.stiffness.push_back({i, i, sp.k});
      }
      // The same spring from the cell c − n1, when that cell lies outside, reaches site b of this cell from a wall.
      if (walls) {
        const long from = static_cast<long>(c) - sp.n1;
        if (from < 0 || from >= static_cast<long>(cells)) A.stiffness.push_back({c * p + sp.b, c * p + sp.b, sp.k});
      }
    }
  return A;
}

struct Modes {
  std::vector<double> frequencies;  // rad/s, ascending
  calx::linalg::Matrix shapes;      // column k: the displacements of mode k, mass-normalised (uᵀMu = 1)
};
inline Modes modes(const Assembly& A) {
  const std::size_t n = A.size();
  calx::linalg::Matrix K = A.dense();
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) K(i, j) /= std::sqrt(A.mass[i] * A.mass[j]);
  const auto e = calx::linalg::symmetric_eigen(K);
  Modes m{std::vector<double>(n), calx::linalg::Matrix(n)};
  for (std::size_t k = 0; k < n; k++) {
    m.frequencies[k] = e.values[k] >= 0 ? std::sqrt(e.values[k]) : -std::sqrt(-e.values[k]);
    for (std::size_t i = 0; i < n; i++) m.shapes(i, k) = e.vectors(i, k) / std::sqrt(A.mass[i]);
  }
  return m;
}

// The complex amplitudes under the force f e^{iωt} with Rayleigh damping C = alpha·M + beta·K.
inline std::vector<Complex> response(const Assembly& A, const std::vector<double>& force, double omega, double alpha = 0, double beta = 0) {
  const std::size_t n = A.size();
  if (force.size() != n) throw std::invalid_argument("physis::mechanics::response: one force per degree of freedom");
  const std::size_t w = 2 * A.bandwidth() + 1;
  calx::linalg::Band B(2 * n, w, w);
  // Unknowns ordered (Re u0, Im u0, Re u1, Im u1, ...): (S + iωC) u = f with S = K − ω²M.
  const auto put = [&](std::size_t i, std::size_t j, double s, double c) {
    B(2 * i, 2 * j) += s, B(2 * i, 2 * j + 1) -= omega * c;
    B(2 * i + 1, 2 * j) += omega * c, B(2 * i + 1, 2 * j + 1) += s;
  };
  for (std::size_t i = 0; i < n; i++) put(i, i, -omega * omega * A.mass[i], alpha * A.mass[i]);
  for (const auto& e : A.stiffness) {
    put(e.i, e.j, e.v, beta * e.v);
    if (e.i != e.j) put(e.j, e.i, e.v, beta * e.v);
  }
  std::vector<double> rhs(2 * n, 0.0);
  for (std::size_t i = 0; i < n; i++) rhs[2 * i] = force[i];
  const auto x = calx::linalg::band_solve(B, rhs);
  std::vector<Complex> u(n);
  for (std::size_t i = 0; i < n; i++) u[i] = Complex(x[2 * i], x[2 * i + 1]);
  return u;
}

// The evanescent decay per cell, e^{−κ}, of the diatomic chain at a frequency in its gap: cosh κ = −cos θ(ω) with
// cos θ = (2k − m1ω²)(2k − m2ω²)/(2k²) − 1.
inline double diatomic_gap_decay(double k, double m1, double m2, double omega) {
  const double c = (2 * k - m1 * omega * omega) * (2 * k - m2 * omega * omega) / (2 * k * k) - 1;
  if (!(c < -1)) throw std::domain_error("physis::mechanics::diatomic_gap_decay: the frequency is not in the gap");
  return std::exp(-std::acosh(-c));
}

// ---- bistable chains --------------------------------------------------------------------------------------------------

struct BistableChain {
  double k = 1;      // N/m between neighbours
  double beta = 1;   // N/m: the scale of the on-site force βu(1 − u)(u − α)
  double alpha = 0.25;
  double gamma = 1;  // N·s/m, damping per site
  double mass = 0;   // kg per site; 0: overdamped

  double force(double u) const { return beta * u * (1 - u) * (u - alpha); }
  double potential(double u) const { return beta * (u * u * u * u / 4 - (1 + alpha) * u * u * u / 3 + alpha * u * u / 2); }
  double released_per_site() const { return beta * (1 - 2 * alpha) / 12; }  // V(0) − V(1)
  // Nagumo's continuum speed of the overdamped front, sites per second (positive: the state 1 invades).
  double overdamped_speed() const { return (1 - 2 * alpha) * std::sqrt(k * beta / 2) / gamma; }
  double sound_speed() const { return mass > 0 ? std::sqrt(k / mass) : INFINITY; }  // sites per second
  // McLaughlin and Scott's speed of the damped inertial kink (perturbative in the tilt and the damping).
  double kink_speed() const {
    const double G = gamma * std::sqrt(beta / (2 * k)) / 6, v = released_per_site() / G;
    if (!(mass > 0)) return v;
    return v / std::sqrt(1 + std::pow(v / sound_speed(), 2));
  }
  // The right-hand side: forces on every site, free ends (no spring beyond them). State: u then (with mass) u̇.
  void field(const std::vector<double>& x, std::vector<double>& dx) const {
    const std::size_t n = mass > 0 ? x.size() / 2 : x.size();
    for (std::size_t i = 0; i < n; i++) {
      double f = force(x[i]);
      if (i > 0) f += k * (x[i - 1] - x[i]);
      if (i + 1 < n) f += k * (x[i + 1] - x[i]);
      if (mass > 0) {
        dx[i] = x[n + i];
        dx[n + i] = (f - gamma * x[n + i]) / mass;
      } else {
        dx[i] = f / gamma;
      }
    }
  }
};

// The position of a front between the states 0 and 1: the interpolated site where u crosses 1/2 (−1 when none does).
inline double front_position(const std::vector<double>& u, std::size_t n) {
  for (std::size_t i = 0; i + 1 < n; i++)
    if ((u[i] - 0.5) * (u[i + 1] - 0.5) <= 0 && u[i] != u[i + 1]) return static_cast<double>(i) + (u[i] - 0.5) / (u[i] - u[i + 1]);
  return -1;
}

}  // namespace physis::mechanics
