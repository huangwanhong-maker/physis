// Signed dihedral curvature and variation of a closed discrete Helfrich surface.
// All derivatives are with respect to Cartesian vertex coordinates. See bending.md.
#pragma once

#include <physis/geometry/surface_geometry.hpp>
#include <calx/differentiation/jet.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::geometry {

using ShapeField = std::vector<Vec3>;
enum class DualArea { barycentric, circumcentric };

struct ShapeVariation {
  double energy;
  ShapeField gradient;
  ShapeField hessian_action; // empty when no direction is supplied
};

struct Helfrich {
  double rigidity = 1;
  double spontaneous = 0; // target 2H (inverse length)
  double gaussian = 0;
  double tension = 0;  // coefficient of area
  double pressure = 0; // coefficient of negative signed volume
  double moment_stiffness = 0;
  double target_moment = 0; // target integral of 2H
};

struct SurfaceMeasures {
  double area = 0;
  double volume = 0; // signed
  double gaussian = 0;
  double moment = 0;   // integral of 2H
  double willmore = 0; // integral of H^2
  std::vector<double> twice_mean;
};

struct Hinge {
  std::array<std::size_t, 4> vertices; // oriented faces (i,j,k) and (j,i,l)
  double length;
  double angle; // signed exterior, convex positive for outward orientation
};

namespace bending_detail {
inline double checked(double x) {
  if (!std::isfinite(x)) throw std::overflow_error("bending: nonfinite computation");
  return x;
}

inline void check(std::span<const Vec3> x, std::size_t n) {
  if (x.size() != n) throw std::invalid_argument("bending: wrong field size");
  for (const auto& v : x)
    for (double a : v)
      if (!std::isfinite(a)) throw std::domain_error("bending: nonfinite field");
}

inline void check(Helfrich m) {
  for (auto x : {m.rigidity, m.spontaneous, m.gaussian, m.tension, m.pressure, m.moment_stiffness, m.target_moment})
    if (!std::isfinite(x)) throw std::invalid_argument("bending: nonfinite material");
  if (m.rigidity < 0 || m.moment_stiffness < 0) throw std::invalid_argument("bending: negative stiffness");
}

template <class T> using V = std::array<T, 3>;
template <class T> V<T> sub(const V<T>& a, const V<T>& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
template <class T> V<T> scale(const T& s, const V<T>& a) { return {s * a[0], s * a[1], s * a[2]}; }
template <class T> V<T> wedge(const V<T>& a, const V<T>& b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
template <class T> T inner(const V<T>& a, const V<T>& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
template <class T> T magnitude(const V<T>& a) {
  using std::sqrt;
  return sqrt(inner(a, a));
}

template <class T> T moment(const std::array<V<T>, 4>& x, double h) {
  using std::atan2;
  auto e = scale(T(1 / h), sub(x[1], x[0]));
  auto n = wedge(e, scale(T(1 / h), sub(x[2], x[0])));
  auto m = wedge(scale(T(1 / h), sub(x[3], x[0])), e);
  auto len = magnitude(e);
  auto theta = atan2(inner(wedge(n, m), e) / len, inner(n, m));
  return (h * len) * theta;
}

// Smooth signed circumcentric pieces. A triangle can contribute a
// negative area but the assembled cell at every vertex must be positive.
template <class T> std::array<T, 3> circumcentric(const std::array<V<T>, 3>& x, const T& twice_area) {
  std::array<T, 3> a{};
  for (std::size_t i = 0; i < 3; ++i) {
    auto j = (i + 1) % 3, k = (i + 2) % 3;
    auto edge = sub(x[j], x[k]);
    T part = inner(edge, edge) * inner(sub(x[j], x[i]), sub(x[k], x[i])) / (8 * twice_area);
    a[j] += part;
    a[k] += part;
  }
  return a;
}

// Normalize by a constant local area for the expansion. Squaring
// a full-scale normal can overflow even for finite triangle areas.
template <class T> V<T> scaled_normal(std::array<V<T>, 3>& x, double area) {
  const auto origin = x[0];
  double scale = 1 / std::sqrt(area);
  for (auto& p : x)
    for (std::size_t j = 0; j < 3; ++j) {
      p[j].v -= origin[j].v;
      p[j] = p[j] * scale;
    }
  return wedge(sub(x[1], x[0]), sub(x[2], x[0]));
}

// Jet dimensions stay at 9 or 12 independent of mesh size.
template <unsigned K, std::size_t N> auto variables(const ShapeField& points, const std::array<std::size_t, N>& ids) {
  using T = calx::differentiation::Taylor<3 * N, K>;
  std::array<V<T>, N> x;
  for (std::size_t i = 0; i < N; ++i)
    for (std::size_t j = 0; j < 3; ++j) {
      x[i][j].v = points[ids[i]][j];
      x[i][j].d[3 * i + j] = 1;
    }
  return x;
}

// Assemble coefficient * Df and, optionally, its directional derivative.
// The coefficient itself can depend on data at more distant vertices.
template <std::size_t N, unsigned K>
void scatter(ShapeVariation& result, const std::array<std::size_t, N>& ids,
             const calx::differentiation::Taylor<3 * N, K>& f, double coefficient, double derivative,
             std::span<const Vec3> v) {
  for (std::size_t i = 0; i < 3 * N; ++i) {
    auto row = ids[i / 3];
    result.gradient[row][i % 3] += coefficient * f.d[i];
    if constexpr (K == 2) {
      double a = 0;
      for (std::size_t j = 0; j < 3 * N; ++j)
        a += f.h[i][j] * v[ids[j / 3]][j % 3];
      result.hessian_action[row][i % 3] += coefficient * a + derivative * f.d[i];
    }
  }
}

inline std::vector<Hinge> hinges(const SurfaceGeometry& g) {
  using Half = std::array<std::size_t, 2>;
  std::map<Half, std::size_t> opposite;
  for (const auto& t : g.mesh().triangles)
    for (std::size_t k = 0; k < 3; ++k)
      opposite[{t[k], t[(k + 1) % 3]}] = t[(k + 2) % 3];
  const auto& p = g.mesh().points;
  std::vector<Hinge> out;
  out.reserve(g.edges().size());
  for (const auto& e : g.edges()) {
    if (e.boundary) throw std::invalid_argument("bending: expected closed surface");
    auto [i, j] = e.ends;
    auto k = opposite.at({i, j}), l = opposite.at({j, i});
    Vec3 axis = unit(p[j] - p[i]);
    Vec3 n = unit(cross(axis, p[k] - p[i])), m = unit(cross(p[l] - p[i], axis));
    double s = dot(cross(n, m), axis), c = dot(n, m);
    if (c < 0 && std::abs(s) < 1e-10) throw std::domain_error("bending: folded hinge at angle branch cut");
    out.push_back({{i, j, k, l}, e.length, checked(std::atan2(s, c))});
  }
  return out;
}

inline double volume(const SurfaceGeometry& g, Vec3 origin) {
  long double sum = 0;
  const auto& p = g.mesh().points;
  for (auto [i, j, k] : g.mesh().triangles)
    sum += dot(p[i] - origin, cross(p[j] - p[i], p[k] - p[i])) / 6;
  return checked(static_cast<double>(sum));
}
} // namespace bending_detail

inline double shape_pairing(std::span<const Vec3> a, std::span<const Vec3> b) {
  if (a.size() != b.size()) throw std::invalid_argument("shape pairing: unequal lengths");
  long double s = 0;
  for (std::size_t i = 0; i < a.size(); ++i)
    for (std::size_t j = 0; j < 3; ++j)
      s += static_cast<long double>(a[i][j]) * b[i][j];
  return bending_detail::checked(static_cast<double>(s));
}

class BendingSurface {
  SurfaceGeometry surface_;
  std::vector<Hinge> hinges_;
  DualArea dual_;
  std::vector<double> cells_;
  SurfaceMeasures data_;

  template <unsigned K> ShapeVariation evaluate(Helfrich m, std::span<const Vec3> v) const {
    const auto& points = surface_.mesh().points;
    const auto& triangles = surface_.mesh().triangles;
    auto n = surface_.size();
    ShapeVariation result{energy(m), ShapeField(n), ShapeField(K == 2 ? n : 0)};
    std::vector<double> da(n), dc(n);
    if constexpr (K == 2) {
      // Directional changes of vertex mass and integrated curvature.
      for (std::size_t t = 0; t < triangles.size(); ++t) {
        const auto& f = surface_.faces()[t];
        if (dual_ == DualArea::barycentric) {
          double a = 0;
          for (std::size_t i = 0; i < 3; ++i)
            a += dot(f.gradient[i], v[triangles[t][i]]);
          for (auto i : triangles[t])
            da[i] += f.area * a / 3;
        } else {
          std::array<bending_detail::V<calx::differentiation::Dual<1>>, 3> x;
          for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t j = 0; j < 3; ++j) {
              x[i][j].v = points[triangles[t][i]][j];
              x[i][j].d[0] = v[triangles[t][i]][j];
            }
          auto normal = bending_detail::scaled_normal(x, f.area);
          auto area = bending_detail::circumcentric(x, bending_detail::magnitude(normal));
          for (std::size_t i = 0; i < 3; ++i)
            da[triangles[t][i]] += f.area * area[i].d[0];
        }
      }
      for (const auto& e : hinges_) {
        std::array<bending_detail::V<calx::differentiation::Dual<1>>, 4> x;
        for (std::size_t i = 0; i < 4; ++i)
          for (std::size_t j = 0; j < 3; ++j) {
            x[i][j].v = points[e.vertices[i]][j];
            x[i][j].d[0] = v[e.vertices[i]][j];
          }
        double c = .5 * bending_detail::moment(x, e.length).d[0];
        dc[e.vertices[0]] += c;
        dc[e.vertices[1]] += c;
      }
    }

    // Differentiate E(A_i,C_i) first. These weights multiply the local
    // shape derivatives of A_i and C_i and include a global moment term.
    double dmoment = std::accumulate(dc.begin(), dc.end(), 0.);
    std::vector<double> a(n), b(n), ap(n), bp(n);
    for (std::size_t i = 0; i < n; ++i) {
      double h = data_.twice_mean[i];
      a[i] = m.tension + .5 * m.rigidity * (m.spontaneous * m.spontaneous - h * h);
      b[i] = m.rigidity * (h - m.spontaneous) + m.moment_stiffness * (data_.moment - m.target_moment);
      if constexpr (K == 2) {
        double dh = (dc[i] - h * da[i]) / cells_[i];
        ap[i] = -m.rigidity * h * dh;
        bp[i] = m.rigidity * dh + m.moment_stiffness * dmoment;
      }
    }
    for (std::size_t t = 0; t < triangles.size(); ++t) {
      auto ids = triangles[t];
      auto [i, j, k] = ids;
      auto x = bending_detail::variables<K>(points, ids);
      double area = surface_.faces()[t].area;
      auto normal = bending_detail::scaled_normal(x, area);
      auto double_area = bending_detail::magnitude(normal);
      if (dual_ == DualArea::barycentric) {
        bending_detail::scatter(result, ids, double_area * area, (a[i] + a[j] + a[k]) / 6, (ap[i] + ap[j] + ap[k]) / 6, v);
      } else {
        auto areas = bending_detail::circumcentric(x, double_area);
        for (std::size_t l = 0; l < 3; ++l)
          bending_detail::scatter(result, ids, areas[l] * area, a[ids[l]], ap[ids[l]], v);
      }
      if (m.pressure != 0) {
        // On a closed surface dV = integral(v dot n). Differentiate
        // the oriented face vector directly, avoiding a distant origin.
        for (std::size_t axis = 0; axis < 3; ++axis) {
          double dn = 0;
          if constexpr (K == 2)
            for (std::size_t r = 0; r < 9; ++r)
              dn += normal[axis].d[r] * v[ids[r / 3]][r % 3];
          for (auto id : ids) {
            result.gradient[id][axis] -= m.pressure * (area / 6) * normal[axis].v;
            if constexpr (K == 2) result.hessian_action[id][axis] -= m.pressure * (area / 6) * dn;
          }
        }
      }
    }
    for (const auto& e : hinges_) {
      auto x = bending_detail::variables<K>(points, e.vertices);
      std::size_t i = e.vertices[0], j = e.vertices[1];
      bending_detail::scatter(result, e.vertices, bending_detail::moment(x, e.length), .5 * (b[i] + b[j]),
                              .5 * (bp[i] + bp[j]), v);
    }
    bending_detail::check(result.gradient, n);
    if constexpr (K == 2) bending_detail::check(result.hessian_action, n);
    return result;
  }

public:
  explicit BendingSurface(SurfaceGeometry surface, DualArea dual = DualArea::barycentric)
      : surface_(std::move(surface)), hinges_(bending_detail::hinges(surface_)), dual_(dual), cells_(surface_.mass()) {
    using bending_detail::checked;
    if (surface_.components() != 1) throw std::invalid_argument("bending: expected one connected component");
    if (dual_ == DualArea::circumcentric) {
      std::fill(cells_.begin(), cells_.end(), 0.);
      for (const auto& e : surface_.edges()) {
        double piece = .25 * e.weight * e.length * e.length;
        for (auto i : e.ends)
          cells_[i] += piece;
      }
      for (std::size_t i = 0; i < surface_.size(); ++i)
        if (!(checked(cells_[i]) > 1e-10 * surface_.mass()[i]))
          throw std::domain_error("bending: nonpositive or unresolved circumcentric cell");
    } else if (dual_ != DualArea::barycentric)
      throw std::invalid_argument("bending: invalid dual area rule");
    data_.area = checked(std::accumulate(surface_.mass().begin(), surface_.mass().end(), 0.));
    data_.volume = bending_detail::volume(surface_, surface_.mesh().points.front());
    double chi = static_cast<double>(surface_.size()) - static_cast<double>(hinges_.size()) +
                 static_cast<double>(surface_.faces().size());
    data_.gaussian = 2 * std::numbers::pi * chi;
    data_.twice_mean.resize(surface_.size());
    for (const auto& e : hinges_) {
      double arc = e.length * e.angle;
      data_.twice_mean[e.vertices[0]] += .5 * arc;
      data_.twice_mean[e.vertices[1]] += .5 * arc;
      data_.moment += arc;
    }
    for (std::size_t i = 0; i < surface_.size(); ++i) {
      auto& c = data_.twice_mean[i];
      c = checked(c / cells_[i]);
      data_.willmore += .25 * cells_[i] * c * c;
    }
    checked(data_.moment);
    checked(data_.willmore);
  }

  explicit BendingSurface(SurfaceGeometry::Mesh mesh, DualArea dual = DualArea::barycentric)
      : BendingSurface(SurfaceGeometry(std::move(mesh)), dual) {}
  const SurfaceGeometry& surface() const { return surface_; }
  DualArea dual_area() const { return dual_; }
  const std::vector<double>& cells() const { return cells_; }
  const SurfaceMeasures& measures() const { return data_; }
  const std::vector<Hinge>& hinges() const { return hinges_; }

  double energy(Helfrich m = {}) const {
    bending_detail::check(m);
    double diff = data_.moment - m.target_moment;
    double value = m.gaussian * data_.gaussian + m.tension * data_.area - m.pressure * data_.volume +
                   .5 * m.moment_stiffness * diff * diff;
    for (std::size_t i = 0; i < surface_.size(); ++i) {
      double h = data_.twice_mean[i] - m.spontaneous;
      value += .5 * m.rigidity * cells_[i] * h * h;
    }
    return bending_detail::checked(value);
  }

  ShapeVariation variation(Helfrich m = {}, std::span<const Vec3> direction = {}) const {
    if (direction.empty()) return evaluate<1>(m, {});
    bending_detail::check(direction, surface_.size());
    return evaluate<2>(m, direction);
  }

  ShapeField area_gradient() const {
    auto g = surface_.mean_curvature_normal();
    for (std::size_t i = 0; i < g.size(); ++i)
      g[i] = (2 * surface_.mass()[i]) * g[i];
    bending_detail::check(g, g.size());
    return g;
  }

  ShapeField volume_gradient() const {
    ShapeField g(surface_.size());
    for (std::size_t t = 0; t < surface_.faces().size(); ++t) {
      const auto& f = surface_.faces()[t];
      for (auto i : surface_.mesh().triangles[t])
        g[i] = g[i] + (f.area / 3) * f.normal;
    }
    bending_detail::check(g, g.size());
    return g;
  }

  // Euclidean Schlafli identity: sum length*d(angle) = 0 on a closed surface.
  ShapeField moment_gradient() const {
    ShapeField g(surface_.size());
    const auto& p = surface_.mesh().points;
    for (const auto& e : hinges_) {
      auto i = e.vertices[0], j = e.vertices[1];
      auto v = (e.angle / e.length) * (p[i] - p[j]);
      g[i] = g[i] + v;
      g[j] = g[j] - v;
    }
    bending_detail::check(g, g.size());
    return g;
  }
};

} // namespace physis::geometry
