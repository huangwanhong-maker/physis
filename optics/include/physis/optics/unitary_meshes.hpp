// Meshes of two-mode interferometers that realise any unitary map of N optical modes, and the singular value
// decomposition by which two meshes and a column of attenuators realise any matrix.
//
// The element. A Mach–Zehnder interferometer on adjacent modes (m, m + 1) is a phase shifter φ on the upper input,
// a 50:50 coupler, a phase shifter θ on the upper arm, and a second coupler:
//
//   E(θ, φ) = B · diag(e^{iθ}, 1) · B · diag(e^{iφ}, 1),   B = (1/√2) [[1, i], [i, 1]],
//           = i e^{iθ/2} [[e^{iφ} sin(θ/2), cos(θ/2)], [e^{iφ} cos(θ/2), −sin(θ/2)]],
//
// so θ sets the splitting (θ = 0 crosses the modes, θ = π passes them straight) and φ the relative phase. A coupler
// with splitting angle α is B(α) = [[cos α, i sin α], [i sin α, cos α]], B = B(π/4). The mesh is a list of elements
// in the order light meets them, followed by an output screen of phases D = diag(e^{iδ_j}); its transfer matrix is
// U = D E_K ⋯ E_1, each E_k embedded on its two modes.
//
// The factorisations (exact, to rounding).
// - Reck et al. (1994, Phys. Rev. Lett. 73, 58): the entries below the diagonal are nulled row by row from the
//   bottom, left to right, by elements multiplied from the right; U = D R_p ⋯ R_1. N(N − 1)/2 elements, a triangle
//   whose longest path crosses 2N − 3 of them.
// - Clements et al. (2016, Optica 3, 1460): the lower anti-diagonals are nulled in turn, the odd ones from the right
//   and the even ones from the left, so that no zero made is unmade; the left elements are then carried through the
//   diagonal that remains, E(θ, φ)^{−1} diag(d) = diag(d′) E(θ′, φ′) on their two modes, leaving U = D ∏E in a
//   rectangle of N(N − 1)/2 elements and depth N (N ≥ 3). The block identities are solved here in closed form for
//   the convention above (not copied from the paper, whose element is written differently).
// - depth(): the layers of the mesh by as-soon-as-possible placement, an element going one layer after the last
//   element that shares a mode with it; elements of one layer act on disjoint modes and commute.
//
// Non-idealities (each switchable; realised()). Each coupler's splitting angle drawn about π/4 with a declared
// spread (a finite extinction ratio follows); each phase shifter's phase drawn about its setting; an insertion loss
// per element, in dB, with idle positions of a layer given the same loss when the mesh is balanced (dummy
// waveguides of equal length), so that a uniform loss is then the scalar t^depth exactly. A caller may also give
// each element's realised phases, angles and transmission directly (transfer_with()), for quantisation and thermal
// crosstalk, which are a device's (the physical-computing domain's mesh). Draws come from calx's keyed streams.
//
// The fidelity of a realised matrix V to its target U is F = |tr(U†V)|² / (N tr(V†V)), which a uniform loss leaves
// at 1. For independent phase errors of spread σ on M shifters each of which is exp(iδP) with P a rank-one projector,
// a second-order expansion gives E[1 − F] = σ² M (N − 1)/N² + O(σ⁴) whatever the target and the layout (checked);
// the two layouts differ in loss and in coupler errors, not in phase errors.
//
// The singular value decomposition A = W Σ V† of a square complex matrix, by Hestenes's one-sided Jacobi method:
// pairs of columns are orthogonalised by complex Jacobi rotations until every pair is orthogonal to rounding
// (Hestenes 1958, J. SIAM 6, 51–90; Demmel and Veselić 1992, SIAM J. Matrix Anal. Appl. 13, 1204–1245, for its
// accuracy). Provisional: a general method, to move to calx's linalg, which has no complex SVD yet. A matrix is then
// realised as mesh(V†), attenuators σ_j/σ_max, mesh(W), with the gain σ_max applied outside (Miller 2013, Photonics
// Research 1, 1–15).
//
// Limits: lossless couplers apart from the declared loss; no reflections; one wavelength (the couplers' and phases'
// dispersion is not modelled); modes are ideal and single.
//
// Checks: tests/check_unitary_meshes.cpp.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include <calx/random/stream.hpp>

#include <physis/symmetry/sun.hpp>

namespace physis::optics {

using Complex = std::complex<double>;

// A complex matrix, row-major.
struct ComplexMatrix {
  std::size_t rows = 0, cols = 0;
  std::vector<Complex> a;
  ComplexMatrix() = default;
  ComplexMatrix(std::size_t r, std::size_t c) : rows(r), cols(c), a(r * c) {}
  static ComplexMatrix identity(std::size_t n) {
    ComplexMatrix m(n, n);
    for (std::size_t i = 0; i < n; i++) m(i, i) = 1;
    return m;
  }
  Complex& operator()(std::size_t i, std::size_t j) { return a[i * cols + j]; }
  const Complex& operator()(std::size_t i, std::size_t j) const { return a[i * cols + j]; }
};

inline ComplexMatrix operator*(const ComplexMatrix& x, const ComplexMatrix& y) {
  if (x.cols != y.rows) throw std::invalid_argument("physis::optics::operator*: the shapes");
  ComplexMatrix z(x.rows, y.cols);
  for (std::size_t i = 0; i < x.rows; i++)
    for (std::size_t k = 0; k < x.cols; k++) {
      const Complex v = x(i, k);
      for (std::size_t j = 0; j < y.cols; j++) z(i, j) += v * y(k, j);
    }
  return z;
}
inline ComplexMatrix adjoint(const ComplexMatrix& x) {
  ComplexMatrix y(x.cols, x.rows);
  for (std::size_t i = 0; i < x.rows; i++)
    for (std::size_t j = 0; j < x.cols; j++) y(j, i) = std::conj(x(i, j));
  return y;
}
inline std::vector<Complex> apply(const ComplexMatrix& m, const std::vector<Complex>& x) {
  if (x.size() != m.cols) throw std::invalid_argument("physis::optics::apply: the length");
  std::vector<Complex> y(m.rows);
  for (std::size_t i = 0; i < m.rows; i++)
    for (std::size_t j = 0; j < m.cols; j++) y[i] += m(i, j) * x[j];
  return y;
}
// The largest |x_ij − y_ij|.
inline double max_difference(const ComplexMatrix& x, const ComplexMatrix& y) {
  if (x.rows != y.rows || x.cols != y.cols) return INFINITY;
  double d = 0;
  for (std::size_t k = 0; k < x.a.size(); k++) d = std::max(d, std::abs(x.a[k] - y.a[k]));
  return d;
}
inline double frobenius(const ComplexMatrix& x) {
  double s = 0;
  for (const auto& v : x.a) s += std::norm(v);
  return std::sqrt(s);
}
// max |(X†X − I)_ij|.
inline double unitarity_defect(const ComplexMatrix& x) { return max_difference(adjoint(x) * x, ComplexMatrix::identity(x.cols)); }

// F = |tr(U†V)|² / (N tr(V†V)).
inline double fidelity(const ComplexMatrix& target, const ComplexMatrix& realised) {
  if (target.rows != target.cols || realised.rows != target.rows || realised.cols != target.cols) throw std::invalid_argument("physis::optics::fidelity: square matrices of one order");
  Complex t = 0;
  double v = 0;
  for (std::size_t k = 0; k < target.a.size(); k++) t += std::conj(target.a[k]) * realised.a[k], v += std::norm(realised.a[k]);
  return std::norm(t) / (static_cast<double>(target.rows) * v);
}

// A draw from the Haar measure on U(N): a Haar SU(N) element (physis::symmetry) times a uniform phase, since
// U(N) = (SU(N) × U(1)) / ℤ_N and the product of the Haar measures pushes forward to Haar.
inline ComplexMatrix haar_unitary(std::size_t n, calx::random::Stream& z, bool special = false) {
  const auto g = physis::symmetry::haar_sun(n, z);
  const Complex phase = special ? Complex(1, 0) : std::polar(1.0, 2 * std::numbers::pi * z.uniform());
  ComplexMatrix m(n, n);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) m(i, j) = phase * g(i, j);
  return m;
}

// One interferometer: its upper mode m, its internal phase θ and its external phase φ, in rad.
struct Interferometer {
  std::size_t mode = 0;
  double theta = 0, phi = 0;
};

// What one element realises: its phases, its two couplers' splitting angles, its amplitude transmission.
struct ElementRealisation {
  double theta = 0, phi = 0;
  double alpha1 = std::numbers::pi / 4, alpha2 = std::numbers::pi / 4;
  double amplitude = 1;
};

// The 2 × 2 block of an element, row-major [e00, e01, e10, e11].
inline std::array<Complex, 4> element_block(const ElementRealisation& r) {
  const auto coupler = [](double a) { return std::array<Complex, 4>{Complex(std::cos(a), 0), Complex(0, std::sin(a)), Complex(0, std::sin(a)), Complex(std::cos(a), 0)}; };
  const auto mul = [](const std::array<Complex, 4>& x, const std::array<Complex, 4>& y) {
    return std::array<Complex, 4>{x[0] * y[0] + x[1] * y[2], x[0] * y[1] + x[1] * y[3], x[2] * y[0] + x[3] * y[2], x[2] * y[1] + x[3] * y[3]};
  };
  const std::array<Complex, 4> pt{std::polar(1.0, r.theta), 0, 0, 1}, pp{std::polar(1.0, r.phi), 0, 0, 1};
  auto e = mul(coupler(r.alpha2), mul(pt, mul(coupler(r.alpha1), pp)));
  for (auto& v : e) v *= r.amplitude;
  return e;
}
inline std::array<Complex, 4> element_block(double theta, double phi) { return element_block(ElementRealisation{theta, phi}); }

namespace mesh_detail {
// M ← E M on rows (m, m + 1).
inline void left(ComplexMatrix& M, std::size_t m, const std::array<Complex, 4>& e) {
  for (std::size_t j = 0; j < M.cols; j++) {
    const Complex a = M(m, j), b = M(m + 1, j);
    M(m, j) = e[0] * a + e[1] * b, M(m + 1, j) = e[2] * a + e[3] * b;
  }
}
// M ← M E† on columns (m, m + 1), E unitary.
inline void right_inverse(ComplexMatrix& M, std::size_t m, const std::array<Complex, 4>& e) {
  // E† = [[conj e00, conj e10], [conj e01, conj e11]].
  for (std::size_t i = 0; i < M.rows; i++) {
    const Complex a = M(i, m), b = M(i, m + 1);
    M(i, m) = a * std::conj(e[0]) + b * std::conj(e[1]);
    M(i, m + 1) = a * std::conj(e[2]) + b * std::conj(e[3]);
  }
}
inline double arg_or_zero(Complex z) { return z == Complex(0, 0) ? 0.0 : std::arg(z); }
// The element on columns (m, m + 1) that, multiplied from the right as E†, nulls the entry a = W(r, m) against b = W(r, m + 1).
inline Interferometer null_from_right(std::size_t m, Complex a, Complex b) {
  if (std::abs(a) == 0 && std::abs(b) == 0) return {m, 0, 0};
  const double theta = 2 * std::atan2(std::abs(b), std::abs(a));
  const double phi = (std::abs(a) == 0 || std::abs(b) == 0) ? 0.0 : arg_or_zero(a) - arg_or_zero(b) + std::numbers::pi;
  return {m, theta, phi};
}
// The element on rows (m, m + 1) that, multiplied from the left, nulls b = W(m + 1, c) against a = W(m, c).
inline Interferometer null_from_left(std::size_t m, Complex a, Complex b) {
  if (std::abs(a) == 0 && std::abs(b) == 0) return {m, 0, 0};
  const double theta = 2 * std::atan2(std::abs(a), std::abs(b));
  const double phi = (std::abs(a) == 0 || std::abs(b) == 0) ? 0.0 : arg_or_zero(b) - arg_or_zero(a);
  return {m, theta, phi};
}
}  // namespace mesh_detail

// W = diag(d1, d2) E(θ, φ) for a 2 × 2 unitary W, row-major: returns {θ, φ} and writes d1, d2.
inline std::pair<double, double> factor_diagonal_left(const std::array<Complex, 4>& W, Complex& d1, Complex& d2) {
  const double s = 0.5 * (std::abs(W[0]) + std::abs(W[3])), c = 0.5 * (std::abs(W[1]) + std::abs(W[2]));
  const double theta = 2 * std::atan2(s, c);
  // diag(d) E = [[g1 e^{iφ} s, g1 c], [g2 e^{iφ} c, −g2 s]] with g = d · i e^{iθ/2}.
  Complex g1, g2, ephi(1, 0);
  const bool has_c = std::abs(W[1]) > 0, has_s = std::abs(W[3]) > 0;
  if (has_c && has_s) {
    g1 = W[1] / std::abs(W[1]), g2 = -W[3] / std::abs(W[3]);
    ephi = std::abs(W[0]) >= std::abs(W[2]) ? (W[0] / std::abs(W[0])) / g1 : (W[2] / std::abs(W[2])) / g2;
  } else if (has_c) {  // s = 0: W = [[0, g1], [g2 e^{iφ}, 0]], φ = 0
    g1 = W[1] / std::abs(W[1]), g2 = W[2] / std::abs(W[2]);
  } else {  // c = 0: W = [[g1 e^{iφ}, 0], [0, −g2]], φ = 0
    g1 = W[0] / std::abs(W[0]), g2 = -W[3] / std::abs(W[3]);
  }
  const Complex k = Complex(0, 1) * std::polar(1.0, theta / 2);
  d1 = g1 / k, d2 = g2 / k;
  return {theta, std::arg(ephi)};
}

struct Mesh {
  std::size_t modes = 0;
  std::vector<Interferometer> elements;  // in the order light meets them
  std::vector<double> output_phases;     // δ_j of D = diag(e^{iδ_j}), rad
};

// The layer of each element by as-soon-as-possible placement.
inline std::vector<std::size_t> layers(const Mesh& mesh) {
  std::vector<std::size_t> next(mesh.modes, 0), out;
  out.reserve(mesh.elements.size());
  for (const auto& e : mesh.elements) {
    const std::size_t l = std::max(next[e.mode], next[e.mode + 1]);
    out.push_back(l);
    next[e.mode] = next[e.mode + 1] = l + 1;
  }
  return out;
}
inline std::size_t depth(const Mesh& mesh) {
  std::size_t d = 0;
  for (auto l : layers(mesh)) d = std::max(d, l + 1);
  return d;
}

// The transfer matrix with each element realised as given, and the idle positions of each layer transmitting
// `idle_amplitude` (1: lossless; an element's amplitude: a balanced mesh).
inline ComplexMatrix transfer_with(const Mesh& mesh, const std::vector<ElementRealisation>& realised, const std::vector<double>& output_phases, double idle_amplitude = 1) {
  if (realised.size() != mesh.elements.size() || output_phases.size() != mesh.modes) throw std::invalid_argument("physis::optics::transfer_with: one realisation per element and one output phase per mode");
  ComplexMatrix M = ComplexMatrix::identity(mesh.modes);
  const auto lay = layers(mesh);
  std::size_t d = 0;
  for (auto l : lay) d = std::max(d, l + 1);
  for (std::size_t layer = 0; layer < d; layer++) {
    std::vector<bool> busy(mesh.modes, false);
    for (std::size_t k = 0; k < mesh.elements.size(); k++) {
      if (lay[k] != layer) continue;
      const std::size_t m = mesh.elements[k].mode;
      mesh_detail::left(M, m, element_block(realised[k]));
      busy[m] = busy[m + 1] = true;
    }
    if (idle_amplitude != 1)
      for (std::size_t i = 0; i < mesh.modes; i++)
        if (!busy[i])
          for (std::size_t j = 0; j < M.cols; j++) M(i, j) *= idle_amplitude;
  }
  for (std::size_t i = 0; i < mesh.modes; i++) {
    const Complex p = std::polar(1.0, output_phases[i]);
    for (std::size_t j = 0; j < M.cols; j++) M(i, j) *= p;
  }
  return M;
}
// The ideal transfer matrix.
inline ComplexMatrix transfer(const Mesh& mesh) {
  std::vector<ElementRealisation> r;
  r.reserve(mesh.elements.size());
  for (const auto& e : mesh.elements) r.push_back({e.theta, e.phi});
  return transfer_with(mesh, r, mesh.output_phases);
}

// Reck's triangle.
inline Mesh reck(ComplexMatrix W) {
  const std::size_t n = W.rows;
  if (n < 2 || W.cols != n) throw std::invalid_argument("physis::optics::reck: a square matrix of order 2 or more");
  Mesh mesh{n, {}, std::vector<double>(n)};
  for (std::size_t r = n - 1; r >= 1; r--)
    for (std::size_t c = 0; c < r; c++) {
      const auto e = mesh_detail::null_from_right(c, W(r, c), W(r, c + 1));
      mesh_detail::right_inverse(W, c, element_block(e.theta, e.phi));
      mesh.elements.push_back(e);
    }
  for (std::size_t i = 0; i < n; i++) mesh.output_phases[i] = std::arg(W(i, i));
  return mesh;
}

// Clements's rectangle.
inline Mesh clements(ComplexMatrix W) {
  const std::size_t n = W.rows;
  if (n < 2 || W.cols != n) throw std::invalid_argument("physis::optics::clements: a square matrix of order 2 or more");
  std::vector<Interferometer> right, left;
  for (std::size_t i = 1; i < n; i++) {
    if (i % 2 == 1) {
      for (std::size_t j = 0; j < i; j++) {
        const std::size_t r = n - 1 - j, c = i - 1 - j;
        const auto e = mesh_detail::null_from_right(c, W(r, c), W(r, c + 1));
        mesh_detail::right_inverse(W, c, element_block(e.theta, e.phi));
        right.push_back(e);
      }
    } else {
      for (std::size_t j = 1; j <= i; j++) {
        const std::size_t r = n - 1 - i + j, c = j - 1;
        const auto e = mesh_detail::null_from_left(r - 1, W(r - 1, c), W(r, c));
        mesh_detail::left(W, r - 1, element_block(e.theta, e.phi));
        left.push_back(e);
      }
    }
  }
  // W = L_k ⋯ L_1 U R_1^{-1} ⋯ R_p^{-1} = D, so U = L_1^{-1} ⋯ L_k^{-1} D R_p ⋯ R_1; carry each L^{-1} through D.
  std::vector<Complex> d(n);
  for (std::size_t i = 0; i < n; i++) d[i] = W(i, i) / std::abs(W(i, i));
  std::vector<Interferometer> carried(left.size());
  for (std::size_t k = left.size(); k-- > 0;) {
    const auto& e = left[k];
    const auto b = element_block(e.theta, e.phi);
    // E^{-1} diag(d_m, d_{m+1}) = E† diag(...): E† = [[conj b0, conj b2], [conj b1, conj b3]].
    const Complex dm = d[e.mode], dn = d[e.mode + 1];
    const std::array<Complex, 4> w{std::conj(b[0]) * dm, std::conj(b[2]) * dn, std::conj(b[1]) * dm, std::conj(b[3]) * dn};
    Complex d1, d2;
    const auto [th, ph] = factor_diagonal_left(w, d1, d2);
    d[e.mode] = d1, d[e.mode + 1] = d2;
    carried[k] = {e.mode, th, ph};
  }
  Mesh mesh{n, right, std::vector<double>(n)};
  for (std::size_t k = left.size(); k-- > 0;) mesh.elements.push_back(carried[k]);
  for (std::size_t i = 0; i < n; i++) mesh.output_phases[i] = std::arg(d[i]);
  return mesh;
}

// The non-idealities of a fabricated mesh.
struct Imperfections {
  double splitter_error = 0;       // rad: the spread (sd) of each coupler's splitting angle about π/4
  double phase_error = 0;          // rad: the spread (sd) of each phase shifter's realised phase about its setting
  bool output_phase_errors = true; // whether the output screen's shifters err too
  double element_loss_db = 0;      // dB: each element's insertion loss
  bool balanced = true;            // idle positions lose as an element does (dummy waveguides)
};

// A realisation of the mesh under the imperfections, drawn from the stream.
inline ComplexMatrix realised(const Mesh& mesh, const Imperfections& im, calx::random::Stream& z) {
  const double t = std::pow(10.0, -im.element_loss_db / 20);
  std::vector<ElementRealisation> r;
  r.reserve(mesh.elements.size());
  for (const auto& e : mesh.elements) {
    ElementRealisation x{e.theta, e.phi};
    if (im.phase_error > 0) x.theta += im.phase_error * z.normal(), x.phi += im.phase_error * z.normal();
    if (im.splitter_error > 0) x.alpha1 += im.splitter_error * z.normal(), x.alpha2 += im.splitter_error * z.normal();
    x.amplitude = t;
    r.push_back(x);
  }
  std::vector<double> out = mesh.output_phases;
  if (im.phase_error > 0 && im.output_phase_errors)
    for (auto& p : out) p += im.phase_error * z.normal();
  return transfer_with(mesh, r, out, im.balanced ? t : 1.0);
}
// The number of phase shifters a mesh holds: two per element and one per output.
inline std::size_t phase_shifters(const Mesh& mesh) { return 2 * mesh.elements.size() + mesh.modes; }
// E[1 − F] to second order in the phase errors' spread σ, for M erring shifters on N modes.
inline double phase_error_infidelity(double sigma, std::size_t shifters, std::size_t modes) {
  const double n = static_cast<double>(modes);
  return sigma * sigma * static_cast<double>(shifters) * (n - 1) / (n * n);
}

// The singular value decomposition A = W diag(σ) V† of a square complex matrix (provisional: to move to calx).
struct SingularValueDecomposition {
  ComplexMatrix w, v;
  std::vector<double> sigma;  // in decreasing order
};
inline SingularValueDecomposition svd(const ComplexMatrix& A, double tolerance = 1e-15, int max_sweeps = 60) {
  const std::size_t n = A.rows;
  if (n == 0 || A.cols != n) throw std::invalid_argument("physis::optics::svd: a square matrix");
  ComplexMatrix G = A, V = ComplexMatrix::identity(n);
  bool converged = false;
  for (int sweep = 0; sweep < max_sweeps && !converged; sweep++) {
    converged = true;
    for (std::size_t p = 0; p + 1 < n; p++)
      for (std::size_t q = p + 1; q < n; q++) {
        double alpha = 0, beta = 0;
        Complex gamma = 0;
        for (std::size_t i = 0; i < n; i++) alpha += std::norm(G(i, p)), beta += std::norm(G(i, q)), gamma += std::conj(G(i, p)) * G(i, q);
        const double g = std::abs(gamma);
        if (g == 0 || g <= tolerance * std::sqrt(alpha * beta)) continue;
        converged = false;
        // Columns rotated by J = diag(1, e^{−iψ}) Q, Q the real rotation that diagonalises [[α, g], [g, β]].
        const double zeta = (beta - alpha) / (2 * g);
        const double tt = (zeta >= 0 ? 1.0 : -1.0) / (std::fabs(zeta) + std::sqrt(1 + zeta * zeta));
        const double c = 1 / std::sqrt(1 + tt * tt), s = c * tt;
        const Complex e = std::conj(gamma) / g;  // e^{−iψ}
        auto rotate = [&](ComplexMatrix& M) {
          for (std::size_t i = 0; i < M.rows; i++) {
            const Complex x = M(i, p), y = M(i, q);
            M(i, p) = c * x - s * e * y;
            M(i, q) = s * x + c * e * y;
          }
        };
        rotate(G), rotate(V);
      }
  }
  if (!converged) throw std::runtime_error("physis::optics::svd: Jacobi sweeps did not converge");
  std::vector<double> sig(n);
  for (std::size_t j = 0; j < n; j++) {
    double s = 0;
    for (std::size_t i = 0; i < n; i++) s += std::norm(G(i, j));
    sig[j] = std::sqrt(s);
  }
  std::vector<std::size_t> order(n);
  for (std::size_t j = 0; j < n; j++) order[j] = j;
  std::stable_sort(order.begin(), order.end(), [&](std::size_t x, std::size_t y) { return sig[x] > sig[y]; });
  SingularValueDecomposition out{ComplexMatrix(n, n), ComplexMatrix(n, n), std::vector<double>(n)};
  const double big = sig[order[0]];
  std::vector<bool> filled(n, false);
  for (std::size_t k = 0; k < n; k++) {
    const std::size_t j = order[k];
    out.sigma[k] = sig[j];
    for (std::size_t i = 0; i < n; i++) out.v(i, k) = V(i, j);
    if (sig[j] > 1e-14 * big && sig[j] > 0) {
      for (std::size_t i = 0; i < n; i++) out.w(i, k) = G(i, j) / sig[j];
      filled[k] = true;
    }
  }
  // Columns of W for zero singular values: completed by Gram–Schmidt from the unit vectors.
  for (std::size_t k = 0; k < n; k++) {
    if (filled[k]) continue;
    for (std::size_t u = 0; u < n; u++) {
      std::vector<Complex> x(n, 0);
      x[u] = 1;
      for (std::size_t l = 0; l < n; l++) {
        if (!filled[l]) continue;
        Complex dot = 0;
        for (std::size_t i = 0; i < n; i++) dot += std::conj(out.w(i, l)) * x[i];
        for (std::size_t i = 0; i < n; i++) x[i] -= dot * out.w(i, l);
      }
      double nx = 0;
      for (const auto& v : x) nx += std::norm(v);
      if (nx > 0.25) {
        nx = std::sqrt(nx);
        for (std::size_t i = 0; i < n; i++) out.w(i, k) = x[i] / nx;
        filled[k] = true;
        break;
      }
    }
  }
  return out;
}

}  // namespace physis::optics
