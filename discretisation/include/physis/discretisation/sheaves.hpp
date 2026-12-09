// Cellular sheaves of real vector spaces on a graph: their coboundary, Laplacian and cohomology, harmonic extension
// and sheaf diffusion; connection sheaves, whose restriction maps are orthogonal and whose frustration measures the
// holonomy of their cycles.
//
// The structure (Curry 2014, Sheaves, Cosheaves and Applications, PhD thesis, Pennsylvania; Hansen and Ghrist 2019,
// "Toward a spectral theory of cellular sheaves", J. Appl. Comput. Topol. 3, 315). A cellular sheaf F on a graph
// G = (V, E) assigns a stalk F(v) = ℝ^{d_v} to each vertex, a stalk F(e) = ℝ^{d_e} to each edge, and to each incidence
// v ⊴ e a linear restriction map F_{v⊴e}: F(v) → F(e). With every edge oriented e = (u → v), the coboundary
// δ: C⁰ = ⊕_v F(v) → C¹ = ⊕_e F(e) is
//
//   (δx)_e = F_{v⊴e} x_v − F_{u⊴e} x_u,
//
// and with positive edge weights w_e (inner products w_e⟨·,·⟩ on the edge stalks) the sheaf Laplacian is
// L = δᵀ W δ, symmetric and non-negative, with Dirichlet energy xᵀ L x = Σ_e w_e ‖F_{v⊴e} x_v − F_{u⊴e} x_u‖².
// On a graph (no 2-cells) the cohomology is H⁰ = ker δ = ker L, the global sections on which every pair of
// neighbours agrees through their restrictions, and H¹ = C¹ / im δ, so dim H¹ = dim C¹ − rank δ and
// dim H⁰ − dim H¹ = dim C⁰ − dim C¹ (rank–nullity, the sheaf's Euler characteristic). The constant sheaf ℝ (every
// stalk ℝ, every map 1) has L the graph Laplacian D − A, H⁰ of dimension the number of components and H¹ of
// dimension the number of independent cycles E − V + C.
//
// Connection sheaves (Singer and Wu 2012, "Vector diffusion maps and the connection Laplacian", Comm. Pure Appl.
// Math. 65, 1067; Bandeira, Singer and Spielman 2013, SIAM J. Matrix Anal. Appl. 34, 1611). Every stalk is ℝⁿ, an
// edge e = (u → v) carries an orthogonal transport O_e: F(u) → F(v), and the restrictions are F_{u⊴e} = O_e,
// F_{v⊴e} = I, so that a global section obeys x_v = O_e x_u. The holonomy of a cycle is the ordered product of
// its transports (inverses where the cycle runs against an edge); on a connected graph H⁰ is isomorphic to the
// subspace that every cycle's holonomy fixes. The frustration λ_min(L) is zero exactly when H⁰ ≠ 0; on a cycle of
// m vertices with unit weights whose holonomy is the plane rotation by θ (|θ| ≤ π) it is 2 − 2 cos(θ/m).
//
// Harmonic extension: with the values on a set B of vertices held, the others minimise the energy, solving
// L_II x_I = −L_IB x_B (a least-squares minimiser where L_II is singular); the minimum is the residual
// disagreement that no choice of the free values removes. Sheaf diffusion dx/dt = −L x has the solution
// x(t) = exp(−tL) x(0), computed from L's spectrum; it tends to the orthogonal projection of x(0) onto H⁰, the
// distance falling at least as fast as exp(−λ₊ t) with λ₊ the least positive eigenvalue.
//
// Dense: O(N³) in N = dim C⁰ for the spectrum; a few hundred dimensions. Ranks are decided on L's spectrum with
// a relative tolerance (default 1e−9 of the largest eigenvalue). Checks: tests/check_sheaves.cpp.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include <calx/linalg/dense.hpp>
#include <calx/linalg/eigen.hpp>
#include <calx/linalg/qr.hpp>
#include <calx/linalg/rectangular.hpp>

namespace physis::discretisation {

struct SheafEdge {
  std::size_t u = 0, v = 0;            // oriented u → v
  calx::linalg::Rectangular from_u;    // F_{u⊴e}: d_e × d_u
  calx::linalg::Rectangular from_v;    // F_{v⊴e}: d_e × d_v
  double weight = 1;
  std::size_t dimension() const { return from_u.rows; }
};

class CellularSheaf {
 public:
  explicit CellularSheaf(std::vector<std::size_t> vertex_dimensions) : dim_(std::move(vertex_dimensions)) {
    offset_.assign(dim_.size() + 1, 0);
    for (std::size_t v = 0; v < dim_.size(); v++) offset_[v + 1] = offset_[v] + dim_[v];
  }
  void add_edge(std::size_t u, std::size_t v, calx::linalg::Rectangular from_u, calx::linalg::Rectangular from_v, double weight = 1) {
    if (u >= dim_.size() || v >= dim_.size()) throw std::invalid_argument("physis::discretisation::CellularSheaf: an edge between vertices of the graph");
    if (from_u.cols != dim_[u] || from_v.cols != dim_[v] || from_u.rows != from_v.rows)
      throw std::invalid_argument("physis::discretisation::CellularSheaf: restriction maps from the vertex stalks to one edge stalk");
    if (!(weight > 0) || !std::isfinite(weight)) throw std::invalid_argument("physis::discretisation::CellularSheaf: a positive edge weight");
    edges_.push_back({u, v, std::move(from_u), std::move(from_v), weight});
  }
  std::size_t vertices() const { return dim_.size(); }
  const std::vector<SheafEdge>& edges() const { return edges_; }
  std::size_t vertex_dimension(std::size_t v) const { return dim_[v]; }
  std::size_t offset(std::size_t v) const { return offset_[v]; }
  std::size_t c0() const { return offset_.back(); }
  std::size_t c1() const {
    std::size_t s = 0;
    for (const auto& e : edges_) s += e.dimension();
    return s;
  }

  // δ as a (dim C¹) × (dim C⁰) matrix, unweighted.
  calx::linalg::Rectangular coboundary() const {
    calx::linalg::Rectangular d(c1(), c0());
    std::size_t row = 0;
    for (const auto& e : edges_) {
      for (std::size_t i = 0; i < e.dimension(); i++) {
        for (std::size_t j = 0; j < dim_[e.v]; j++) d(row + i, offset_[e.v] + j) += e.from_v(i, j);
        for (std::size_t j = 0; j < dim_[e.u]; j++) d(row + i, offset_[e.u] + j) -= e.from_u(i, j);
      }
      row += e.dimension();
    }
    return d;
  }
  // L = δᵀ W δ.
  calx::linalg::Matrix laplacian() const {
    const auto d = coboundary();
    calx::linalg::Matrix L(c0());
    std::size_t row = 0;
    for (const auto& e : edges_) {
      for (std::size_t i = 0; i < e.dimension(); i++) {
        const std::size_t r = row + i;
        for (std::size_t a = 0; a < c0(); a++) {
          const double da = d(r, a);
          if (da == 0) continue;
          for (std::size_t b = 0; b < c0(); b++)
            if (d(r, b) != 0) L(a, b) += e.weight * da * d(r, b);
        }
      }
      row += e.dimension();
    }
    return L;
  }
  // Σ_e w_e ‖F_{v⊴e} x_v − F_{u⊴e} x_u‖².
  double energy(const std::vector<double>& x) const {
    check_size(x);
    const auto d = coboundary();
    std::size_t row = 0;
    double sum = 0;
    for (const auto& e : edges_) {
      for (std::size_t i = 0; i < e.dimension(); i++) {
        double r = 0;
        for (std::size_t a = 0; a < c0(); a++) r += d(row + i, a) * x[a];
        sum += e.weight * r * r;
      }
      row += e.dimension();
    }
    return sum;
  }

  struct Spectrum {
    std::vector<double> values;   // ascending
    calx::linalg::Matrix vectors;  // column k: unit eigenvector of values[k]
    std::size_t kernel = 0;        // dim H⁰
    double tolerance = 0;          // absolute threshold used for the kernel
    double least_positive() const { return kernel < values.size() ? values[kernel] : 0.0; }
    double frustration() const { return values.empty() ? 0.0 : values.front(); }
  };
  Spectrum spectrum(double relative_tolerance = 1e-9) const {
    Spectrum s;
    if (c0() == 0) return s;
    const auto E = calx::linalg::symmetric_eigen(laplacian());
    s.values = E.values;
    s.vectors = E.vectors;
    const double top = std::max(std::fabs(s.values.back()), 1.0);
    s.tolerance = relative_tolerance * top;
    for (double v : s.values) s.kernel += std::fabs(v) <= s.tolerance;
    return s;
  }
  std::size_t h0(double relative_tolerance = 1e-9) const { return spectrum(relative_tolerance).kernel; }
  // dim H¹ = dim C¹ − rank δ (a graph has no 2-cells).
  std::size_t h1(double relative_tolerance = 1e-9) const { return c1() - (c0() - h0(relative_tolerance)); }
  // An orthonormal basis of H⁰, one vector per column.
  std::vector<std::vector<double>> global_sections(double relative_tolerance = 1e-9) const {
    const auto s = spectrum(relative_tolerance);
    std::vector<std::vector<double>> out(s.kernel, std::vector<double>(c0()));
    for (std::size_t k = 0; k < s.kernel; k++)
      for (std::size_t i = 0; i < c0(); i++) out[k][i] = s.vectors(i, k);
    return out;
  }
  // The orthogonal projection of x onto H⁰.
  std::vector<double> project_to_sections(const std::vector<double>& x, double relative_tolerance = 1e-9) const {
    check_size(x);
    std::vector<double> p(c0(), 0.0);
    for (const auto& b : global_sections(relative_tolerance)) {
      double c = 0;
      for (std::size_t i = 0; i < c0(); i++) c += b[i] * x[i];
      for (std::size_t i = 0; i < c0(); i++) p[i] += c * b[i];
    }
    return p;
  }
  // x(t) = exp(−tL) x(0).
  std::vector<double> diffuse(const std::vector<double>& x0, double t) const {
    check_size(x0);
    if (!(t >= 0)) throw std::invalid_argument("physis::discretisation::CellularSheaf::diffuse: t ≥ 0");
    const auto s = spectrum();
    std::vector<double> x(c0(), 0.0);
    for (std::size_t k = 0; k < c0(); k++) {
      double c = 0;
      for (std::size_t i = 0; i < c0(); i++) c += s.vectors(i, k) * x0[i];
      c *= std::exp(-t * std::max(s.values[k], 0.0));
      for (std::size_t i = 0; i < c0(); i++) x[i] += c * s.vectors(i, k);
    }
    return x;
  }

  struct Extension {
    std::vector<double> x;  // the whole 0-cochain, the held values in place
    double energy = 0;      // the least Dirichlet energy with those values held
  };
  // Holds the vertices in `held` at the values in `values` (concatenated in the order of `held`) and minimises the
  // energy over the others.
  Extension harmonic_extension(const std::vector<std::size_t>& held, const std::vector<double>& values) const {
    std::vector<int> is_held(vertices(), 0);
    std::size_t nb = 0;
    for (std::size_t v : held) {
      if (v >= vertices() || is_held[v]) throw std::invalid_argument("physis::discretisation::CellularSheaf::harmonic_extension: distinct vertices of the graph");
      is_held[v] = 1, nb += dim_[v];
    }
    if (values.size() != nb) throw std::invalid_argument("physis::discretisation::CellularSheaf::harmonic_extension: one value per dimension of the held stalks");
    Extension ext;
    ext.x.assign(c0(), 0.0);
    std::size_t k = 0;
    for (std::size_t v : held)
      for (std::size_t j = 0; j < dim_[v]; j++) ext.x[offset_[v] + j] = values[k++];
    std::vector<std::size_t> free;
    for (std::size_t v = 0; v < vertices(); v++)
      if (!is_held[v])
        for (std::size_t j = 0; j < dim_[v]; j++) free.push_back(offset_[v] + j);
    if (!free.empty()) {
      const auto L = laplacian();
      calx::linalg::Rectangular A(free.size(), free.size());
      std::vector<double> rhs(free.size(), 0.0);
      for (std::size_t i = 0; i < free.size(); i++) {
        for (std::size_t j = 0; j < free.size(); j++) A(i, j) = L(free[i], free[j]);
        for (std::size_t a = 0; a < c0(); a++) rhs[i] -= L(free[i], a) * ext.x[a];  // free entries of x are 0
      }
      const auto sol = calx::linalg::least_squares(A, rhs);
      for (std::size_t i = 0; i < free.size(); i++) ext.x[free[i]] = sol[i];
    }
    ext.energy = energy(ext.x);
    return ext;
  }

 private:
  void check_size(const std::vector<double>& x) const {
    if (x.size() != c0()) throw std::invalid_argument("physis::discretisation::CellularSheaf: a 0-cochain of the sheaf's dimension");
  }
  std::vector<std::size_t> dim_, offset_;
  std::vector<SheafEdge> edges_;
};

inline calx::linalg::Rectangular identity_map(std::size_t n) {
  calx::linalg::Rectangular I(n, n);
  for (std::size_t i = 0; i < n; i++) I(i, i) = 1;
  return I;
}

// The constant sheaf ℝ^k on a graph given by its edges.
inline CellularSheaf constant_sheaf(std::size_t vertices, const std::vector<std::pair<std::size_t, std::size_t>>& edges, std::size_t k = 1) {
  CellularSheaf F(std::vector<std::size_t>(vertices, k));
  for (const auto& [u, v] : edges) F.add_edge(u, v, identity_map(k), identity_map(k));
  return F;
}

// A connection sheaf: stalks ℝⁿ, edge (u → v) transporting by the orthogonal n × n matrix O (row-major), so that a
// global section obeys x_v = O x_u.
struct Transport {
  std::size_t u = 0, v = 0;
  calx::linalg::Rectangular O;
  double weight = 1;
};
inline CellularSheaf connection_sheaf(std::size_t vertices, std::size_t n, const std::vector<Transport>& transports, double orthogonality_tolerance = 1e-10) {
  CellularSheaf F(std::vector<std::size_t>(vertices, n));
  for (const auto& t : transports) {
    if (t.O.rows != n || t.O.cols != n) throw std::invalid_argument("physis::discretisation::connection_sheaf: n × n transports");
    for (std::size_t i = 0; i < n; i++)
      for (std::size_t j = 0; j < n; j++) {
        double s = 0;
        for (std::size_t k = 0; k < n; k++) s += t.O(k, i) * t.O(k, j);
        if (std::fabs(s - (i == j ? 1.0 : 0.0)) > orthogonality_tolerance)
          throw std::invalid_argument("physis::discretisation::connection_sheaf: orthogonal transports");
      }
    F.add_edge(t.u, t.v, t.O, identity_map(n), t.weight);
  }
  return F;
}

}  // namespace physis::discretisation
