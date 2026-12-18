// Second variation on the constraint tangent space of a small mesh.
// Interpret signs as stability information only at a stationary shape.
#pragma once

#include <physis/geometry/shape_relaxation.hpp>
#include <calx/linalg/eigen.hpp>
#include <calx/linalg/qr.hpp>

namespace physis::geometry {

struct BendingModes {
  std::vector<double> eigenvalues;
  std::vector<ShapeField> modes; // barycentric mass orthonormal
  double projected_norm = 0;
  double full_norm = 0;
  double area_multiplier = 0;
  double volume_multiplier = 0;
  double asymmetry = 0; // before symmetrizing the reduced matrix
};

struct ModeOptions {
  ShapeConstraints preserve{true, false};
  bool remove_rigid = true;
  std::size_t max_dofs = 180;
};

inline BendingModes bending_modes(const BendingSurface& s, Helfrich law = {}, ModeOptions options = {}) {
  using namespace calx::linalg;
  auto n = s.surface().size();
  if (n > options.max_dofs / 3 || 3 * n > std::numeric_limits<std::size_t>::max() / (3 * n))
    throw std::length_error("bending modes: dense order limit");
  ShapeMetric metric(s.surface(), 0, n);
  auto d = projected_descent(s, s.variation(law).gradient, metric, options.preserve);
  if (d.dependent) throw std::domain_error("bending modes: dependent constraints");
  BendingModes result;
  result.projected_norm = d.projected_norm;
  result.full_norm = d.full_norm;
  result.area_multiplier = d.area_multiplier;
  result.volume_multiplier = d.volume_multiplier;
  law.tension += d.area_multiplier;
  law.pressure -= d.volume_multiplier;

  // Whiten first. In y=M^1/2 dx coordinates, a constraint normal is
  // M^-1/2 grad C, whereas the direction of a rigid motion is M^1/2 v.
  const auto& mass = s.surface().mass();
  const auto& p = s.surface().mesh().points;
  std::vector<std::vector<double>> excluded;
  auto add = [&](const ShapeField& field, bool direction) {
    std::vector<double> column;
    double magnitude = 0;
    for (std::size_t i = 0; i < n; ++i) {
      double scale = direction ? std::sqrt(mass[i]) : 1 / std::sqrt(mass[i]);
      for (double x : field[i]) {
        column.push_back(x * scale);
        magnitude = std::hypot(magnitude, column.back());
      }
    }
    if (!(magnitude > 0 && std::isfinite(magnitude))) throw std::domain_error("bending modes: invalid constraint vector");
    for (auto& x : column)
      x /= magnitude;
    excluded.push_back(std::move(column));
  };
  if (options.preserve.area) add(s.area_gradient(), false);
  if (options.preserve.volume) add(s.volume_gradient(), false);
  if (options.remove_rigid) {
    Vec3 center{};
    for (std::size_t i = 0; i < n; ++i)
      center = center + (mass[i] / s.measures().area) * (p[i] - p.front());
    for (std::size_t j = 0; j < 3; ++j) {
      Vec3 e{};
      e[j] = 1;
      add(ShapeField(n, e), true);
      ShapeField spin(n);
      for (std::size_t i = 0; i < n; ++i)
        spin[i] = cross(e, (p[i] - p.front()) - center);
      add(spin, true);
    }
  }
  auto a = excluded.empty() ? Rectangular(3 * n, 0) : Rectangular::from_columns(excluded);
  auto q = qr(std::move(a));
  if (q.rank != excluded.size()) throw std::domain_error("bending modes: dependent normal or rigid fields");
  auto count = 3 * n - q.rank;
  std::vector<ShapeField> basis;
  for (std::size_t j = 0; j < count; ++j) {
    std::vector<double> unit(3 * n);
    unit[j + q.rank] = 1;
    auto col = apply_q(q, unit);
    ShapeField v(n);
    for (std::size_t i = 0; i < 3 * n; ++i)
      v[i / 3][i % 3] = col[i] / std::sqrt(mass[i / 3]);
    basis.push_back(std::move(v));
  }

  // Apply the Lagrangian Hessian, including curvature of the constraints.
  calx::linalg::Matrix reduced(count);
  for (std::size_t j = 0; j < count; ++j) {
    auto action = s.variation(law, basis[j]).hessian_action;
    for (std::size_t i = 0; i < count; ++i)
      reduced(i, j) = shape_pairing(basis[i], action);
  }
  for (std::size_t i = 0; i < count; ++i)
    for (std::size_t j = 0; j < i; ++j) {
      result.asymmetry = std::max(result.asymmetry, std::abs(reduced(i, j) - reduced(j, i)));
      reduced(i, j) = reduced(j, i) = std::midpoint(reduced(i, j), reduced(j, i));
    }
  auto eig = symmetric_eigen(reduced);
  result.eigenvalues = std::move(eig.values);
  for (std::size_t j = 0; j < count; ++j) {
    bending_detail::checked(result.eigenvalues[j]);
    ShapeField v(n);
    for (std::size_t i = 0; i < count; ++i)
      bending_detail::axpy(v, eig.vectors(i, j), basis[i]);
    bending_detail::check(v, n);
    result.modes.push_back(std::move(v));
  }
  return result;
}
} // namespace physis::geometry
