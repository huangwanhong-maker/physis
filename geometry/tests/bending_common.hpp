#pragma once

#include <physis/geometry/bending.hpp>
#include <calx/verification/check.hpp>

namespace {
using namespace physis::geometry;
using calx::verification::Suite;
using Mesh = SurfaceGeometry::Mesh;
constexpr double pi = std::numbers::pi;

template <class E = std::invalid_argument> bool rejects(auto f) {
  try {
    f();
  } catch (const E&) {
    return true;
  }
  return false;
}

inline Mesh sphere(int levels = 0) {
  Mesh m{{{0, 0, 1}, {0, 0, -1}, {1, 0, 0}, {0, 1, 0}, {-1, 0, 0}, {0, -1, 0}},
         {{0, 2, 3}, {0, 3, 4}, {0, 4, 5}, {0, 5, 2}, {1, 3, 2}, {1, 4, 3}, {1, 5, 4}, {1, 2, 5}}};
  for (int level = 0; level < levels; ++level) {
    std::map<SurfaceGeometry::EdgeKey, std::size_t> mids;
    auto mid = [&](auto i, auto j) {
      auto [it, fresh] = mids.try_emplace({std::min(i, j), std::max(i, j)}, m.points.size());
      if (fresh) m.points.push_back(unit(m.points[i] + m.points[j]));
      return it->second;
    };
    auto faces = std::move(m.triangles);
    m.triangles.clear();
    for (auto [a, b, c] : faces) {
      auto u = mid(a, b), v = mid(b, c), w = mid(c, a);
      m.triangles.insert(m.triangles.end(), {{a, u, w}, {u, b, v}, {w, v, c}, {u, v, w}});
    }
  }
  return m;
}

inline Mesh example() {
  auto m = sphere();
  m.points = {{.12, -.08, 1.45}, {-.11, .05, -.84}, {1.24, .08, .04},
              {-.14, .83, -.08}, {-.96, -.07, -.1}, {.04, -1.03, .12}};
  return m;
}

inline Mesh torus(std::size_t n, bool stagger = false) {
  Mesh m;
  for (std::size_t i = 0; i < 2 * n; ++i)
    for (std::size_t j = 0; j < n; ++j) {
      double u = pi * i / n, v = 2 * pi * j / n;
      double r = std::numbers::sqrt2 + std::cos(v);
      m.points.push_back({r * std::cos(u), r * std::sin(u), std::sin(v)});
      auto a = i * n + j, b = ((i + 1) % (2 * n)) * n + j, c = ((i + 1) % (2 * n)) * n + (j + 1) % n,
           d = i * n + (j + 1) % n;
      if (stagger && (i + j) % 2)
        m.triangles.insert(m.triangles.end(), {{a, b, d}, {b, c, d}});
      else
        m.triangles.insert(m.triangles.end(), {{a, b, c}, {a, c, d}});
    }
  return m;
}

inline Helfrich law() { return {1.3, .45, -.12, .18, .07, .03, 18.1}; }

inline ShapeField direction(std::size_t n, int offset = 3) {
  ShapeField v(n);
  for (std::size_t i = 0; i < n * 3; ++i)
    v[i / 3][i % 3] = static_cast<double>((static_cast<int>(i) * 7 + offset) % 13 - 6) / 9;
  return v;
}

inline double error(const ShapeField& v, std::span<const double> ref) {
  if (v.size() * 3 != ref.size()) return std::numeric_limits<double>::infinity();
  double e = 0;
  for (std::size_t i = 0; i < ref.size(); ++i)
    e = std::max(e, std::abs(v[i / 3][i % 3] - ref[i]));
  return e;
}
inline double difference(const ShapeField& a, const ShapeField& b, double scale = 1) {
  if (a.size() != b.size()) return std::numeric_limits<double>::infinity();
  double e = 0;
  for (std::size_t i = 0; i < a.size(); ++i)
    e = std::max(e, norm(a[i] - scale * b[i]));
  return e;
}
inline Mesh moved(Mesh m, const ShapeField& v, double t) {
  for (std::size_t i = 0; i < m.points.size(); ++i)
    m.points[i] = m.points[i] + t * v[i];
  return m;
}

inline ShapeField central(const ShapeField& a, const ShapeField& b, double step) {
  ShapeField r(a.size());
  for (std::size_t i = 0; i < a.size(); ++i)
    r[i] = (.5 / step) * (a[i] - b[i]);
  return r;
}

inline double pairing(const ShapeField& a, const ShapeField& b) {
  double sum = 0;
  for (std::size_t i = 0; i < a.size(); ++i)
    sum += dot(a[i], b[i]);
  return sum;
}
} // namespace
