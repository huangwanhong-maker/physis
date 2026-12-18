// Local error propagation for correlated vertex positions. See bending.md
// for when quadratic Gaussian moments can be misleading.
#pragma once

#include <physis/geometry/circle_bending.hpp>
#include <calx/linalg/dense.hpp>

namespace physis::geometry {

struct ShapeUncertainty {
  double value = 0;               // scalar at the supplied mesh
  std::vector<double> linear;     // F^T gradient
  calx::linalg::Matrix curvature; // F^T Hessian F
  double linear_variance = 0;
  double mean_shift = 0;
  double quadratic_mean = 0;
  double quadratic_variance = 0;
  double max_rms_edge_fraction = 0; // edge-vector error relative to length
  double asymmetry = 0;
};

struct ShapeCovariance {
  double linear;
  double quadratic;
};

// Both variables must use the same independent standard normal coordinates.
// The fields may refer to different meshes if their errors are coupled.
inline ShapeCovariance shape_covariance(const ShapeUncertainty& x, const ShapeUncertainty& y) {
  auto r = x.linear.size();
  if (r != y.linear.size() || x.curvature.n != r || y.curvature.n != r ||
      (r != 0 && r > std::numeric_limits<std::size_t>::max() / r) || x.curvature.a.size() != r * r ||
      y.curvature.a.size() != r * r)
    throw std::invalid_argument("shape covariance: inconsistent factors");
  auto inner = [](const auto& a, const auto& b) {
    long double c = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
      c += static_cast<long double>(a[i]) * b[i];
    return c;
  };
  auto u = inner(x.linear, y.linear);
  auto q = u + .5L * inner(x.curvature.a, y.curvature.a);
  return {bending_detail::checked(static_cast<double>(u)), bending_detail::checked(static_cast<double>(q))};
}

namespace bending_detail {
template <class Variation>
ShapeUncertainty propagate(const BendingSurface& s, std::span<const ShapeField> factors, std::size_t max_factors,
                           Variation vary) {
  auto r = factors.size();
  if (r > max_factors || (r && r > std::numeric_limits<std::size_t>::max() / r))
    throw std::length_error("shape uncertainty: dense order limit");
  for (const auto& f : factors)
    check(f, s.surface().size());
  ShapeUncertainty out;
  out.curvature = calx::linalg::Matrix(r);
  if (!r) out.value = vary({}).energy;
  long double trace = 0;
  for (std::size_t i = 0; i < r; ++i) {
    auto df = vary(factors[i]);
    out.value = df.energy;
    out.linear.push_back(shape_pairing(factors[i], df.gradient));
    for (std::size_t j = 0; j < r; ++j)
      out.curvature(j, i) = shape_pairing(factors[j], df.hessian_action);
    trace += out.curvature(i, i);
    for (std::size_t j = 0; j < i; ++j) {
      auto& q = out.curvature;
      out.asymmetry = std::max(out.asymmetry, checked(std::abs(q(i, j) - q(j, i))));
      q(i, j) = q(j, i) = std::midpoint(q(i, j), q(j, i));
    }
  }
  for (const auto& e : s.hinges()) {
    double rms = 0;
    for (const auto& f : factors)
      rms = std::hypot(rms, norm(f[e.vertices[0]] - f[e.vertices[1]]) / e.length);
    out.max_rms_edge_fraction = std::max(out.max_rms_edge_fraction, checked(rms));
  }
  out.mean_shift = checked(static_cast<double>(.5L * trace));
  out.quadratic_mean = checked(out.value + out.mean_shift);
  auto variance = shape_covariance(out, out);
  out.linear_variance = variance.linear;
  out.quadratic_variance = variance.quadratic;
  return out;
}
} // namespace bending_detail

// F has one column per ShapeField. Coordinate error is F z, z ~ N(0,I).
inline ShapeUncertainty shape_uncertainty(const BendingSurface& s, std::span<const ShapeField> factors, Helfrich law = {},
                                          std::size_t max_factors = 64) {
  return bending_detail::propagate(s, factors, max_factors, [&](std::span<const Vec3> v) { return s.variation(law, v); });
}

inline ShapeUncertainty circle_uncertainty(const BendingSurface& s, std::span<const ShapeField> factors,
                                           std::size_t max_factors = 64) {
  return bending_detail::propagate(s, factors, max_factors,
                                   [&](std::span<const Vec3> v) { return circle_variation(s, v); });
}

} // namespace physis::geometry
