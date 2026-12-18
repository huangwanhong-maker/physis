// Lowest-order Whitney forms on an oriented triangle surface. The cochain
// coordinates are simplex integrals. See geometry/whitney.md.
#pragma once

#include "surface_geometry.hpp"
#include "surface_factor.hpp"
#include <calx/linalg/eigen.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::geometry {

class WhitneySurface {
public:
  using Form = std::vector<double>;
  using View = std::span<const double>;
  using Indices = std::vector<std::size_t>;
  enum class Boundary { absolute, relative };
  struct Decomposition {
    Form exact, coexact, harmonic;
    Form potential, face_potential; // d(potential), delta(face_potential).
  };
  struct Spectrum {
    Form eigenvalues;
    std::vector<Form> modes; // modes[i] is a mass-normalized eigenvector.
    std::size_t betti;       // Predicted topologically, independent of eigensolver tolerance.
  };

  explicit WhitneySurface(SurfaceGeometry surface, Boundary boundary = Boundary::absolute,
                          std::size_t max_band_entries = 8000000)
      : surface_(std::move(surface)), boundary_(boundary) {
    if (!surface_.size() || (boundary != Boundary::absolute && boundary != Boundary::relative))
      throw std::invalid_argument("Whitney: invalid surface or boundary condition");
    build_dofs();
    assemble();
    for (unsigned k : {0u, 1u})
      factors_[k] = surface_detail::Factor(size(k), mass_[k], max_band_entries);
  }

  const SurfaceGeometry& surface() const { return surface_; }
  Boundary boundary() const { return boundary_; }
  std::size_t size(unsigned k) const { return active_.at(k).size(); }
  const Indices& indices(unsigned k) const { return active_.at(k); }
  const std::array<std::size_t, 3>& betti() const { return betti_; }

  // Restriction discards boundary trace values in the relative complex.
  // Extension inserts zeros on those simplices.
  Form restrict_form(unsigned k, View full) const {
    validate(full, local_.at(k).size());
    Form out;
    out.reserve(size(k));
    for (auto i : active_[k])
      out.push_back(full[i]);
    return out;
  }
  Form extend(unsigned k, View u) const {
    validate(u, size(k));
    Form out(local_[k].size());
    for (std::size_t i = 0; i < u.size(); ++i)
      out[active_[k][i]] = u[i];
    return out;
  }

  // Incidence and Euclidean transpose in active coordinates. An edge points
  // from its lower to its higher input label, a face follows its vertex order.
  Form d(unsigned k, View u) const { return incidence(k, u, false); }
  Form transpose_d(unsigned k, View u) const { return incidence(k, u, true); }

  Form mass(unsigned k, View u) const {
    validate(u, size(k));
    Form result(u.size());
    for (auto [i, j, a] : mass_[k]) {
      result[i] += a * u[j];
      if (i != j) result[j] += a * u[i];
    }
    validate(result, u.size());
    return result;
  }

  Form inverse_mass(unsigned k, View rhs) const {
    validate(rhs, size(k));
    if (k < 2) return factors_[k].solve(rhs);
    Form out(size(2));
    for (std::size_t i = 0; i < out.size(); ++i)
      out[i] = rhs[i] * surface_.faces()[i].area;
    validate(out, rhs.size());
    return out;
  }

  double inner(unsigned k, View a, View b) const {
    validate(a, size(k));
    const auto mb = mass(k, b);
    long double sum = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
      sum += static_cast<long double>(a[i]) * mb[i];
    return checked(sum);
  }

  Form delta(unsigned k, View u) const {
    if (k != 1 && k != 2) throw std::invalid_argument("Whitney: codifferential needs a 1- or 2-form");
    return inverse_mass(k - 1, transpose_d(k - 1, mass(k, u)));
  }

  // Positive Hodge Laplacian. Its mass-weighted action is symmetric.
  Form laplacian(unsigned k, View u) const {
    validate(u, size(k));
    Form result(size(k));
    if (k > 0) result = d(k - 1, delta(k, u));
    if (k < 2) {
      const auto part = delta(k + 1, d(k, u));
      for (std::size_t i = 0; i < u.size(); ++i)
        result[i] += part[i];
    }
    validate(result, u.size());
    return result;
  }

  // Whitney reconstruction in the face tangent plane, using that face's
  // ordered barycentric coordinates. The tangential trace is single-valued.
  Vec3 evaluate(View edges, std::size_t face, const Vec3& barycentric) const {
    if (edges.size() != size(1)) throw std::invalid_argument("Whitney: wrong edge count");
    validate(barycentric, 3);
    const auto& t = triangles_.at(face);
    if (*std::min_element(barycentric.begin(), barycentric.end()) < 0 ||
        std::abs(barycentric[0] + barycentric[1] + barycentric[2] - 1) > 1e-12)
      throw std::invalid_argument("Whitney: invalid barycentric point");
    Vec3 value{};
    for (int i = 0; i < 3; ++i)
      if (t.edge[i] != none) value = value + edges[t.edge[i]] * basis(face, i, barycentric);
    validate(value, 3);
    return value;
  }

  // Exact integral of the piecewise-linear interpolant along each mesh edge.
  Form integrate_edges(std::span<const Vec3> vertex_field) const {
    if (vertex_field.size() != surface_.size()) throw std::invalid_argument("Whitney: wrong vertex field length");
    for (const auto& v : vertex_field)
      validate(v, 3);
    Form result;
    result.reserve(size(1));
    const auto& p = surface_.mesh().points;
    for (auto e : active_[1]) {
      const auto [a, b] = surface_.edges()[e].ends;
      result.push_back(dot(.5 * vertex_field[a] + .5 * vertex_field[b], p[b] - p[a]));
    }
    validate(result, size(1));
    return result;
  }

  // L² projection of piecewise-constant face vectors. Normal components drop out.
  Form project_faces(std::span<const Vec3> field) const {
    if (field.size() != size(2)) throw std::invalid_argument("Whitney: wrong face field length");
    Form rhs(size(1));
    constexpr Vec3 center{1. / 3, 1. / 3, 1. / 3};
    for (std::size_t f = 0; f < size(2); ++f) {
      validate(field[f], 3);
      const auto& t = triangles_[f];
      for (int i = 0; i < 3; ++i)
        if (t.edge[i] != none) rhs[t.edge[i]] += surface_.faces()[f].area * dot(field[f], basis(f, i, center));
    }
    return inverse_mass(1, rhs);
  }

  // Integrate the wedge of the two Whitney reconstructions. For a relative
  // complex all inputs and the result have zero boundary trace.
  Form wedge(unsigned k, View a, unsigned l, View b) const {
    if (k > 2 || l > 2 || k + l > 2) throw std::invalid_argument("Whitney: invalid product degrees");
    validate(a, size(k));
    validate(b, size(l));
    if (k > l) return wedge(l, b, k, a);
    Form out(size(k + l));
    if (k == 1) {
      for (std::size_t f = 0; f < size(2); ++f) {
        const auto u = local_edges(f, a), v = local_edges(f, b);
        for (int i = 0; i < 3; ++i) {
          const int j = (i + 1) % 3;
          out[f] += (u[i] * v[j] - u[j] * v[i]) / 6;
        }
      }
    } else {
      const auto u = extend(0, a);
      if (l == 0)
        for (std::size_t i = 0; i < out.size(); ++i)
          out[i] = a[i] * b[i];
      if (l == 1)
        for (std::size_t i = 0; i < out.size(); ++i) {
          const auto [x, y] = surface_.edges()[active_[1][i]].ends;
          out[i] = (.5 * u[x] + .5 * u[y]) * b[i];
        }
      if (l == 2)
        for (std::size_t f = 0; f < out.size(); ++f) {
          const auto [x, y, z] = surface_.mesh().triangles[f];
          out[f] = (u[x] / 3 + u[y] / 3 + u[z] / 3) * b[f];
        }
    }
    validate(out, out.size());
    return out;
  }

  // Projected Hodge star on 1-forms, <b,*a> = integral(a wedge b).
  Form star(View a) const {
    validate(a, size(1));
    Form rhs(size(1));
    for (std::size_t f = 0; f < size(2); ++f) {
      const auto& t = triangles_[f];
      const auto u = local_edges(f, a);
      for (int j = 0; j < 3; ++j)
        if (t.edge[j] != none) rhs[t.edge[j]] += t.sign[j] * (u[(j + 2) % 3] - u[(j + 1) % 3]) / 6;
    }
    return inverse_mass(1, rhs);
  }

  // Two independent elliptic solves. Pin only the constant nullspaces on
  // each connected component. The chosen potential gauges do not affect
  // the three projections. Dense systems are explicitly bounded.
  Decomposition decompose(View a, std::size_t max_order = 1024) const {
    validate(a, size(1));
    check_dense(size(0), max_order);
    check_dense(size(2), max_order);
    Decomposition out;
    out.potential = poisson(0, transpose_d(0, mass(1, a)));
    out.face_potential = poisson(2, mass(2, d(1, a)));
    out.exact = d(0, out.potential);
    out.coexact = delta(2, out.face_potential);
    out.harmonic.resize(size(1));
    for (std::size_t i = 0; i < size(1); ++i)
      out.harmonic[i] = a[i] - out.exact[i] - out.coexact[i];
    validate(out.harmonic, size(1));
    return out;
  }

  // Generalized symmetric eigensystem K u = lambda M u. Whiten with the
  // Cholesky factor L of M and return original coordinates u=L^(-T) v.
  Spectrum spectrum(unsigned k, std::size_t max_order = 1024) const {
    const auto n = size(k);
    check_dense(n, max_order);
    auto a = stiffness(k);
    calx::linalg::Matrix m(n);
    for (auto [i, j, value] : mass_[k]) {
      m(i, j) += value;
      if (i != j) m(j, i) += value;
    }
    const auto chol = calx::linalg::cholesky(m);
    if (!chol.positive_definite) throw std::domain_error("Whitney: unresolved mass matrix");
    const auto& l = chol.l;
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t r = 0; r < i; ++r)
          a(i, j) -= l(i, r) * a(r, j);
        a(i, j) /= l(i, i);
      }
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t r = 0; r < j; ++r)
          a(i, j) -= l(j, r) * a(i, r);
        a(i, j) /= l(j, j);
      }
    symmetrize(a);
    auto eig = calx::linalg::symmetric_eigen(a);
    validate(eig.values, n);
    Spectrum result{std::move(eig.values), {}, betti_[k]};
    result.modes.reserve(n);
    for (std::size_t j = 0; j < n; ++j) {
      Form v(n);
      for (std::size_t i = n; i-- > 0;) {
        v[i] = eig.vectors(i, j);
        for (std::size_t r = i + 1; r < n; ++r)
          v[i] -= l(r, i) * v[r];
        v[i] /= l(i, i);
      }
      validate(v, n);
      result.modes.push_back(std::move(v));
    }
    return result;
  }

private:
  static constexpr auto none = std::numeric_limits<std::size_t>::max();
  struct TriangleDofs {
    std::array<std::size_t, 3> vertex, edge;
    std::array<int, 3> sign;
  };
  SurfaceGeometry surface_;
  Boundary boundary_;
  std::array<Indices, 3> active_, local_;
  std::array<std::vector<surface_detail::Entry>, 3> mass_;
  std::array<surface_detail::Factor, 2> factors_;
  std::vector<TriangleDofs> triangles_;
  std::array<std::size_t, 3> betti_{};
  std::vector<bool> closed_;

  static double checked(long double value) {
    if (!std::isfinite(value) || std::abs(value) > std::numeric_limits<double>::max())
      throw std::overflow_error("Whitney: overflow");
    return static_cast<double>(value);
  }
  static void validate(View x, std::size_t n) {
    if (x.size() != n) throw std::invalid_argument("Whitney: incompatible form size");
    for (double v : x)
      if (!std::isfinite(v)) throw std::domain_error("Whitney: nonfinite form");
  }
  static void check_dense(std::size_t n, std::size_t limit) {
    if (n > limit || (n && n > std::vector<double>().max_size() / n))
      throw std::length_error("Whitney: dense order limit");
  }

  void build_dofs() {
    auto add = [&](unsigned k, bool boundary) {
      const auto index = local_[k].size();
      if (boundary && boundary_ == Boundary::relative)
        local_[k].push_back(none);
      else {
        local_[k].push_back(active_[k].size());
        active_[k].push_back(index);
      }
    };
    closed_.assign(surface_.components(), true);
    for (std::size_t i = 0; i < surface_.size(); ++i) {
      add(0, surface_.boundary()[i]);
      if (surface_.boundary()[i]) closed_[surface_.component()[i]] = false;
    }
    std::map<SurfaceGeometry::EdgeKey, std::size_t> edges;
    for (const auto& e : surface_.edges()) {
      add(1, e.boundary);
      edges.emplace(e.ends, local_[1].back());
    }
    for (const auto& t : surface_.mesh().triangles) {
      add(2, false);
      TriangleDofs triangle{};
      for (int i = 0; i < 3; ++i) {
        const auto u = t[i], v = t[(i + 1) % 3];
        triangle.vertex[i] = local_[0][u];
        triangle.edge[i] = edges.at({std::min(u, v), std::max(u, v)});
        triangle.sign[i] = u < v ? 1 : -1;
      }
      triangles_.push_back(triangle);
    }
    // Poincare-Lefschetz duality and Euler characteristic for oriented surfaces.
    const std::size_t closed = std::count(closed_.begin(), closed_.end(), true);
    betti_[0] = boundary_ == Boundary::absolute ? surface_.components() : closed;
    betti_[2] = boundary_ == Boundary::relative ? surface_.components() : closed;
    betti_[1] = betti_[0] + betti_[2] + size(1) - size(0) - size(2);
  }

  Vec3 basis(std::size_t f, int i, const Vec3& x) const {
    const auto& g = surface_.faces()[f].gradient;
    const int j = (i + 1) % 3;
    return double(triangles_[f].sign[i]) * (x[i] * g[j] - x[j] * g[i]);
  }
  Vec3 local_edges(std::size_t f, View x) const {
    Vec3 u{};
    const auto& t = triangles_[f];
    for (int i = 0; i < 3; ++i)
      if (t.edge[i] != none) u[i] = t.sign[i] * x[t.edge[i]];
    return u;
  }

  void assemble() {
    constexpr std::array<Vec3, 3> midpoints{{{.5, .5, 0}, {0, .5, .5}, {.5, 0, .5}}};
    for (std::size_t f = 0; f < triangles_.size(); ++f) {
      const auto& local = triangles_[f];
      const double area = surface_.faces()[f].area;
      // Edge shape functions are affine. Three midpoint samples integrate
      // their products exactly, even on triangles with a negative cotangent.
      std::array<std::array<Vec3, 3>, 3> w{};
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          w[i][j] = std::sqrt(area / 3) * basis(f, i, midpoints[j]);
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j <= i; ++j) {
          const auto v = local.vertex[i], u = local.vertex[j];
          if (v != none && u != none) mass_[0].push_back({v, u, area / (i == j ? 6 : 12)});
          const auto e = local.edge[i], g = local.edge[j];
          if (e != none && g != none) {
            double m = 0;
            for (int p = 0; p < 3; ++p)
              m += dot(w[i][p], w[j][p]);
            mass_[1].push_back({e, g, m});
          }
        }
      mass_[2].push_back({f, f, checked(1.L / area)});
    }
  }

  Form incidence(unsigned k, View in, bool transpose) const {
    if (k >= 2) throw std::invalid_argument("Whitney: incidence degree must be 0 or 1");
    validate(in, size(transpose ? k + 1 : k));
    Form out(size(transpose ? k : k + 1));
    auto term = [&](std::size_t row, std::size_t col, double sign) {
      if (col == none) return;
      if (transpose)
        out[col] += sign * in[row];
      else
        out[row] += sign * in[col];
    };
    if (k == 0) {
      for (std::size_t i = 0; i < size(1); ++i) {
        const auto [a, b] = surface_.edges()[active_[1][i]].ends;
        term(i, local_[0][a], -1);
        term(i, local_[0][b], 1);
      }
    } else
      for (std::size_t f = 0; f < size(2); ++f) {
        const auto& t = triangles_[f];
        for (int j = 0; j < 3; ++j)
          term(f, t.edge[j], t.sign[j]);
      }
    validate(out, out.size());
    return out;
  }

  static void symmetrize(calx::linalg::Matrix& a) {
    for (std::size_t i = 0; i < a.n; ++i)
      for (std::size_t j = 0; j < i; ++j)
        a(i, j) = a(j, i) = .5 * a(i, j) + .5 * a(j, i);
    validate(a.a, a.a.size());
  }

  calx::linalg::Matrix stiffness(unsigned k) const {
    const auto n = size(k);
    calx::linalg::Matrix a(n);
    Form unit(n);
    for (std::size_t j = 0; j < n; ++j) {
      unit[j] = 1;
      if (k < 2) {
        const auto upper = transpose_d(k, mass(k + 1, d(k, unit)));
        for (std::size_t i = 0; i < n; ++i)
          a(i, j) = upper[i];
      }
      if (k > 0) {
        const auto lower = mass(k, d(k - 1, delta(k, unit)));
        for (std::size_t i = 0; i < n; ++i)
          a(i, j) += lower[i];
      }
      unit[j] = 0;
    }
    symmetrize(a);
    return a;
  }

  // Only degrees zero and two. Each possible nullspace has one generator
  // on each qualifying component, constant or oriented area respectively.
  Form poisson(unsigned k, Form rhs) const {
    auto a = stiffness(k);
    std::vector<bool> pinned(closed_.size());
    for (std::size_t i = 0; i < a.n; ++i) {
      const auto v = k == 0 ? active_[0][i] : surface_.mesh().triangles[i][0];
      const auto c = surface_.component()[v];
      const bool nullspace = closed_[c] || (k == 0 ? boundary_ == Boundary::absolute : boundary_ == Boundary::relative);
      if (!pinned[c] && nullspace) {
        pinned[c] = true;
        for (std::size_t j = 0; j < a.n; ++j)
          a(i, j) = a(j, i) = 0;
        a(i, i) = 1;
        rhs[i] = 0;
      }
    }
    auto x = calx::linalg::cholesky_solve(calx::linalg::cholesky(a), rhs);
    validate(x, a.n);
    return x;
  }
};

} // namespace physis::geometry
