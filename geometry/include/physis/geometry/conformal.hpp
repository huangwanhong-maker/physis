// Positive conformal rescalings g -> exp(2 u) g of either signature.
// Curvature signs and index order follow curvature.hpp.
#pragma once

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>

#include "covariant.hpp"

namespace physis::geometry {

namespace covariant_detail {
inline void check_factor(double scale) {
  if (!(scale > 0) || !std::isfinite(scale) || !std::isfinite(1 / scale))
    throw std::domain_error("physis::geometry: unrepresentable conformal factor");
}
}  // namespace covariant_detail

template <MetricField M, class Field>
struct ConformalMetric {
  static constexpr std::size_t n = M::n;
  M base;
  Field log_scale;

  template <class T>
  Matrix<T, n> operator()(const std::array<T, n>& x) const {
    using std::exp;
    const T factor = exp(2. * log_scale(x));
    covariant_detail::check_factor(calx::differentiation::value(factor));
    auto g = base(x);
    for (auto& row : g)
      for (auto& a : row) a *= factor;
    return g;
  }
};

template <MetricField M, class Field>
inline auto conformal_metric(M metric, Field log_scale) {
  return ConformalMetric<M, Field>{std::move(metric), std::move(log_scale)};
}

// Algebraic transformation at the same point x as the supplied curvature.
// Only u is differentiated. No second evaluation of the base metric.
template <std::size_t n, class Field>
inline Curvature<n> conformal_curvature(const Curvature<n>& k, const Point<n>& x, const Field& log_scale) {
  static_assert(n > 0);
  using namespace covariant_detail;
  const auto u = scalar_differential(k, x, log_scale);
  const auto& du = u.differential;
  const double scale = std::exp(2 * u.value);
  check_factor(scale);
  Curvature<n> h;
  // B = Hess u - du ⊗ du + ½ |du|² g. Its negative is the Schouten
  // tensor change in n >= 3. This formula remains regular in dimension 2.
  const double norm2 = contract(k.ginv, du, du);
  Tensor2<n> B{}, raised{};
  double trace = 0;
  for (std::size_t a = 0; a < n; a++)
    for (std::size_t b = 0; b < n; b++) {
      h.g[a][b] = scale * k.g[a][b];
      h.ginv[a][b] = k.ginv[a][b] / scale;
      B[a][b] = u.hessian[a][b] - du[a] * du[b] + .5 * norm2 * k.g[a][b];
      trace += k.ginv[a][b] * B[a][b];
      for (std::size_t c = 0; c < n; c++) {
        h.dg[c][a][b] = scale * (k.dg[c][a][b] + 2 * du[c] * k.g[a][b]);
        h.Gamma[c][a][b] = k.Gamma[c][a][b] + (c == a ? du[b] : 0)
                         + (c == b ? du[a] : 0) - k.g[a][b] * u.gradient[c];
      }
    }
  h.scalar = (k.scalar - 2 * (n - 1.) * trace) / scale;
  for (std::size_t a = 0; a < n; a++)
    for (std::size_t b = 0; b < n; b++) {
      h.Ricci[a][b] = k.Ricci[a][b] - (n - 2.) * B[a][b] - k.g[a][b] * trace;
      h.Einstein[a][b] = h.Ricci[a][b] - .5 * h.scalar * h.g[a][b];
      for (std::size_t c = 0; c < n; c++) raised[a][b] += k.ginv[a][c] * B[c][b];
    }
  for (std::size_t a = 0; a < n; a++)
    for (std::size_t b = 0; b < n; b++)
      for (std::size_t c = 0; c < n; c++)
        for (std::size_t d = 0; d < n; d++)
          h.Riemann[a][b][c][d] = k.Riemann[a][b][c][d] - (a == c ? B[b][d] : 0)
                               + (a == d ? B[b][c] : 0) + k.g[b][c] * raised[a][d]
                               - k.g[b][d] * raised[a][c];
  check(h.g);
  check(h.ginv);
  check(h.dg);
  check(h.Gamma);
  check(h.Riemann);
  check(h.Ricci);
  check(h.scalar);
  check(h.Einstein);
  return h;
}

// L_g = -Δ_g + (n-2) R_g / (4(n-1)), with Δ_g the Hessian trace.
template <std::size_t n, class Field>
inline double conformal_laplacian(const Curvature<n>& k, const Point<n>& x, const Field& field) {
  static_assert(n >= 2);
  const auto p = scalar_differential(k, x, field);
  const double y = -p.laplacian + (n - 2.) / (4 * (n - 1.)) * k.scalar * p.value;
  covariant_detail::check(y);
  return y;
}

// Trace-free Lie derivative of g. Vanishing at one point is a local
// necessary condition for a conformal Killing field on a chart.
template <std::size_t n>
inline Tensor2<n> conformal_killing_residual(const LeviCivita<n>& c,
                                             const TensorDifferential<n, Index::upper>& v) {
  const double trace = 2. * divergence(v) / n;
  Tensor2<n> residual{};
  for (std::size_t a = 0; a < n; a++)
    for (std::size_t b = 0; b < n; b++) {
      residual[a][b] = -trace * c.g[a][b];
      for (std::size_t i = 0; i < n; i++)
        residual[a][b] += c.g[i][b] * v.first[a][i] + c.g[a][i] * v.first[b][i];
    }
  covariant_detail::check(residual);
  return residual;
}

}  // namespace physis::geometry
