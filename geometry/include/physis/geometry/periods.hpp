// Integral periods and energy-minimizing real 1-forms on closed surfaces.
#pragma once
#include "surface_geometry.hpp"
#include <calx/linalg/conjugate_gradient.hpp>
#include <complex>
#include <cstdint>

namespace physis::geometry {

struct TorusChart {
  std::vector<double> du, dv;            // lifted differentials on oriented edges
  std::vector<std::array<double, 2>> uv; // coordinates modulo one
  std::complex<double> tau;              // energy-optimal lattice (1,tau)
  int orientation;
  double area_excess; // sqrt(det(energy Gram))-1
  double min_area_ratio, max_area_ratio;
};

class SurfacePeriods {
public:
  using Form = std::vector<double>;
  using Path = std::vector<size_t>; // ordered vertex labels, repeat start to close
private:
  using EdgeKey = SurfaceGeometry::EdgeKey;
  struct Step {
    size_t edge;
    int sign;
  };
  struct Pairing {
    size_t parent, edge;
  };
  SurfaceGeometry surface_;
  std::map<EdgeKey, size_t> index_;
  std::vector<std::array<Step, 3>> faces_;
  std::vector<Form> cocycles_, forms_, potential_;
  std::vector<Path> cycles_;
  static double finite(long double x) {
    if (!std::isfinite(x) || std::abs(x) > std::numeric_limits<double>::max())
      throw std::domain_error("surface periods: unresolved geometry");
    return static_cast<double>(x);
  }
  Step step(size_t i, size_t j) const {
    const auto found = index_.find({std::min(i, j), std::max(i, j)});
    if (found == index_.end()) throw std::invalid_argument("surface periods: path leaves mesh edges");
    return {found->second, i < j ? 1 : -1};
  }
  void check(std::span<const double> a) const {
    if (a.size() != surface_.edges().size()) throw std::invalid_argument("surface periods: wrong form length");
    for (double x : a)
      finite(x);
  }
  static double entry(std::span<const double> a, Step e) { return e.sign * a[e.edge]; }
  static long double integral(std::span<const double> a, const std::array<Step, 3>& face) {
    return static_cast<long double>(entry(a, face[0])) + entry(a, face[1]) + entry(a, face[2]);
  }
  static long double wedge_face(std::span<const double> a, std::span<const double> b, const std::array<Step, 3>& face) {
    // Half the determinant at edges (0->1,0->2). The last stored
    // edge is oriented 2->0, so the two terms appear in reverse order.
    return .5L * (static_cast<long double>(entry(a, face[2])) * entry(b, face[0]) -
                  static_cast<long double>(entry(a, face[0])) * entry(b, face[2]));
  }
  static std::vector<size_t> tree(const std::vector<std::vector<Pairing>>& graph, std::vector<bool>& used,
                                  std::vector<Pairing>& parent) {
    const auto n = graph.size();
    parent.assign(n, Pairing{n, used.size()});
    parent[0].parent = 0;
    std::vector<size_t> order{0};
    for (size_t i = 0; i < order.size(); ++i) {
      const auto v = order[i];
      for (auto [u, e] : graph[v])
        if (!used[e] && parent[u].parent == n) {
          parent[u] = {v, e};
          used[e] = true;
          order.push_back(u);
        }
    }
    if (order.size() != n) throw std::logic_error("surface periods: spanning tree disconnected");
    return order;
  }

  void establish_cycles() {
    const auto n = surface_.size(), m = surface_.edges().size(), f = surface_.faces().size();
    std::vector<std::vector<Pairing>> primal(n), dual(f);
    for (size_t e = 0; e < m; ++e) {
      const auto& edge = surface_.edges()[e];
      if (edge.boundary) throw std::invalid_argument("surface periods: closed mesh required");
      index_[edge.ends] = e;
      auto [i, j] = edge.ends;
      primal[i].push_back({j, e});
      primal[j].push_back({i, e});
    }
    std::vector<size_t> incident(m, f);
    for (const auto& t : surface_.mesh().triangles) {
      const auto i = faces_.size();
      auto& face = faces_.emplace_back();
      for (size_t j = 0; j < 3; ++j) {
        face[j] = step(t[j], t[(j + 1) % 3]);
        const auto e = face[j].edge;
        if (incident[e] == f)
          incident[e] = i;
        else {
          const auto k = incident[e];
          dual[i].push_back({k, e});
          dual[k].push_back({i, e});
        }
      }
    }
    std::vector<Pairing> parents, dual_parent;
    std::vector<bool> used(m);
    tree(primal, used, parents);
    const auto order = tree(dual, used, dual_parent);
    const auto rank = std::count(used.begin(), used.end(), false);
    if (rank % 2) throw std::logic_error("surface periods: inconsistent Euler characteristic");
    if (static_cast<size_t>(rank) > (size_t(1) << 22) / m) throw std::length_error("surface periods: basis too large");
    for (size_t e = 0; e < m; ++e)
      if (!used[e]) {
        auto [i, j] = surface_.edges()[e].ends;
        auto& path = cycles_.emplace_back();
        while (i) {
          path.push_back(i);
          i = parents[i].parent;
        }
        path.push_back(0);
        std::reverse(path.begin(), path.end());
        while (j) {
          path.push_back(j);
          j = parents[j].parent;
        }
        path.push_back(0);
        // Normalize to unit period on this cycle. A leaf of the dual
        // tree has one remaining unknown in its closure equation.
        auto& a = cocycles_.emplace_back(m, 0.);
        a[e] = 1;
        for (size_t k = order.size() - 1; k > 0; --k) {
          const auto face = order[k], edge = dual_parent[face].edge;
          for (const auto q : faces_[face])
            if (q.edge == edge) a[edge] = -q.sign * integral(a, faces_[face]);
        }
        if (integral(a, faces_[0]) != 0) throw std::logic_error("surface periods: residual circulation");
      }
  }

  // Variation by exact forms yields L u = -d^T W a. The cotangent
  // form is positive on gradients modulo constants even when some
  // diagonal entries of W are negative on an obtuse mesh.
  void minimize() {
    const auto n = surface_.size();
    if (cocycles_.empty()) return;
    std::vector<std::map<size_t, double>> rows(n);
    for (const auto& e : surface_.edges()) {
      const auto [i, j] = e.ends;
      rows[i][i] += e.weight;
      rows[i][j] -= e.weight;
      rows[j][j] += e.weight;
      rows[j][i] -= e.weight;
    }
    calx::linalg::Csr<size_t> K;
    K.rows = K.cols = n - 1;
    K.row.push_back(0);
    Form values;
    for (size_t i = 1; i < n; ++i) {
      for (auto [j, w] : rows[i])
        if (j && w != 0) {
          K.col.push_back(j - 1);
          values.push_back(finite(w));
        }
      K.row.push_back(K.col.size());
    }
    for (const auto& a : cocycles_) {
      Form rhs(n - 1);
      for (size_t k = 0; k < a.size(); ++k) {
        const auto& e = surface_.edges()[k];
        const auto [i, j] = e.ends;
        if (i) rhs[i - 1] += e.weight * a[k];
        if (j) rhs[j - 1] -= e.weight * a[k];
      }
      auto solved = calx::linalg::conjugate_gradient(K, std::span<const double>(values), rhs, 1e-12);
      if (!solved.converged || !std::isfinite(solved.relative_residual))
        throw std::runtime_error("surface periods: harmonic solve failed");
      auto& u = potential_.emplace_back(n);
      for (size_t i = 1; i < n; ++i)
        u[i] = finite(solved.x[i - 1]);
      auto& w = forms_.emplace_back(a);
      for (size_t k = 0; k < w.size(); ++k) {
        const auto [i, j] = surface_.edges()[k].ends;
        w[k] = finite(a[k] + u[j] - u[i]);
      }
    }
  }

public:
  explicit SurfacePeriods(SurfaceGeometry mesh) : surface_(std::move(mesh)) {
    if (surface_.components() != 1) throw std::invalid_argument("surface periods: connected surface required");
    establish_cycles();
    minimize();
  }
  size_t genus() const { return forms_.size() / 2; }
  const auto& surface() const { return surface_; }
  const auto& cycles() const { return cycles_; }
  const auto& integral_basis() const { return cocycles_; }
  const auto& harmonic_basis() const { return forms_; }
  double integrate(std::span<const double> a, std::span<const size_t> path) const {
    check(a);
    if (path.empty() || path.front() >= surface_.size()) throw std::invalid_argument("surface periods: invalid path");
    long double sum = 0;
    for (size_t i = 1; i < path.size(); ++i)
      sum += entry(a, step(path[i - 1], path[i]));
    return finite(sum);
  }
  double closure(std::span<const double> a) const {
    check(a);
    long double maximum = 0;
    for (const auto& face : faces_)
      maximum = std::max(maximum, std::abs(integral(a, face)));
    return finite(maximum);
  }
  double divergence(std::span<const double> a) const {
    check(a);
    std::vector<long double> rhs(surface_.size());
    for (size_t i = 0; i < a.size(); ++i) {
      auto [x, y] = surface_.edges()[i].ends;
      auto w = static_cast<long double>(surface_.edges()[i].weight) * a[i];
      rhs[x] -= w;
      rhs[y] += w;
    }
    long double maximum = 0;
    for (auto x : rhs)
      maximum = std::max(maximum, std::abs(x));
    return finite(maximum);
  }
  // Energy and wedge are interpreted on closed forms. The finite
  // element expression avoids cancellation across negative edge weights.
  double inner(std::span<const double> a, std::span<const double> b) const {
    check(a);
    check(b);
    long double sum = 0;
    for (size_t i = 0; i < faces_.size(); ++i) {
      const auto& face = surface_.faces()[i];
      auto gradient = [&](std::span<const double> w) {
        return std::sqrt(face.area) *
               (entry(w, faces_[i][0]) * face.gradient[1] - entry(w, faces_[i][2]) * face.gradient[2]);
      };
      sum += dot(gradient(a), gradient(b));
    }
    return finite(sum);
  }
  double wedge(std::span<const double> a, std::span<const double> b) const {
    check(a);
    check(b);
    long double sum = 0;
    for (const auto& face : faces_)
      sum += wedge_face(a, b, face);
    return finite(sum);
  }
  Form harmonic(std::span<const double> periods) const {
    if (periods.size() != forms_.size()) throw std::invalid_argument("surface periods: wrong period count");
    Form out(surface_.edges().size());
    for (size_t i = 0; i < periods.size(); ++i) {
      const auto coeff = finite(periods[i]);
      for (size_t j = 0; j < out.size(); ++j)
        out[j] = finite(out[j] + coeff * forms_[i][j]);
    }
    return out;
  }

  // The periods of two supplied loops in the integral basis must give
  // a unimodular 2x2 matrix. Determine this before all metric operations.
  TorusChart torus(std::span<const size_t> first, std::span<const size_t> second) const {
    if (genus() != 1) throw std::invalid_argument("surface periods: torus required");
    auto winding = [&](auto path, size_t i) {
      if (path.size() < 2 || path.size() > (1u << 24) || path.front() != path.back())
        throw std::invalid_argument("surface periods: expected closed edge loop");
      return static_cast<std::int64_t>(integrate(cocycles_[i], path));
    };
    const auto a = winding(first, 0), b = winding(first, 1), c = winding(second, 0), d = winding(second, 1);
    const auto det = a * d - b * c;
    if (det != 1 && det != -1) throw std::invalid_argument("surface periods: loops do not generate integral homology");
    const std::array<double, 2> u{double(det * d), double(-det * c)}, v{double(-det * b), double(det * a)};
    TorusChart result{};
    result.du = harmonic(u);
    result.dv = harmonic(v);
    const auto& x = result.du;
    const auto& y = result.dv;
    const long double G = inner(x, x), F = inner(x, y), H = inner(y, y);
    const auto determinant = G * H - F * F;
    if (!(G > 0 && H > 0 && determinant > 1e-13L * G * H))
      throw std::domain_error("surface periods: ill-conditioned periods");
    const int sign = wedge(x, y) > 0 ? 1 : -1;
    result.orientation = sign;
    result.tau = {finite(-F / H), finite(sign * std::sqrt(determinant) / H)};
    result.area_excess = finite(std::sqrt(determinant) - 1);
    for (size_t j = 0; j < surface_.size(); ++j) {
      auto coordinate = [&](const auto& t) {
        const double z = t[0] * potential_[0][j] + t[1] * potential_[1][j];
        const auto fraction = z - std::floor(z);
        return fraction == 1. ? 0. : fraction;
      };
      result.uv.push_back({coordinate(u), coordinate(v)});
    }
    long double total = 0;
    for (const auto& face : surface_.faces())
      total += face.area;
    result.min_area_ratio = std::numeric_limits<double>::infinity();
    result.max_area_ratio = -result.min_area_ratio;
    for (size_t i = 0; i < faces_.size(); ++i) {
      const auto ratio = finite(sign * wedge_face(x, y, faces_[i]) * total / surface_.faces()[i].area);
      result.min_area_ratio = std::min(result.min_area_ratio, ratio);
      result.max_area_ratio = std::max(result.max_area_ratio, ratio);
    }
    return result;
  }
};
} // namespace physis::geometry
