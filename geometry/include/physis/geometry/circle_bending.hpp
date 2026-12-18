// Bobenko's conformal bending energy from intersecting circumcircles.
// The value exists at cocircular hinges, the gradient generally does not.
#pragma once

#include <physis/geometry/bending.hpp>

namespace physis::geometry {

struct CircleBending {
  double energy = 0; // half the sum of vertex excesses
  double min_sine = 1;
  std::vector<double> vertex_excess;
  std::vector<double> edge_angles;
};

namespace bending_detail {
// Invert about i. The two circles become lines through the image of j.
// Their exterior angle is the turning angle from k'->j' to j'->l'.
template <class T> std::array<T, 2> circle_pair(const std::array<V<T>, 4>& x, double length) {
  auto inverted = [&](std::size_t n) {
    auto d = scale(T(1 / length), sub(x[n], x[0]));
    return scale(T(1.) / inner(d, d), d);
  };
  auto q = inverted(1), in = sub(q, inverted(2)), out = sub(inverted(3), q);
  auto c = wedge(in, out);
  auto normalization = magnitude(in) * magnitude(out);
  return {magnitude(c) / normalization, inner(in, out) / normalization};
}
} // namespace bending_detail

inline CircleBending circle_bending(const BendingSurface& s) {
  CircleBending out;
  out.vertex_excess.assign(s.surface().size(), -2 * std::numbers::pi);
  const auto& p = s.surface().mesh().points;
  for (const auto& e : s.hinges()) {
    auto [i, j, k, l] = e.vertices;
    auto [sn, cs] = bending_detail::circle_pair(std::array{p[i], p[j], p[k], p[l]}, e.length);
    double angle = bending_detail::checked(std::atan2(sn, cs));
    out.min_sine = std::min(out.min_sine, sn);
    out.vertex_excess[i] += angle;
    out.vertex_excess[j] += angle;
    out.edge_angles.push_back(angle);
  }
  out.energy = .5 * std::accumulate(out.vertex_excess.begin(), out.vertex_excess.end(), 0.);
  return out;
}

namespace bending_detail {
template <unsigned K> ShapeVariation circle_variation(const BendingSurface& s, double value, std::span<const Vec3> v) {
  auto n = s.surface().size();
  ShapeVariation out{value, ShapeField(n), ShapeField(K == 2 ? n : 0)};
  for (const auto& e : s.hinges()) {
    auto x = variables<K>(s.surface().mesh().points, e.vertices);
    auto [sn, cs] = circle_pair(x, e.length);
    scatter(out, e.vertices, atan2(sn, cs), 1, 0, v);
  }
  check(out.gradient, n);
  if constexpr (K == 2) check(out.hessian_action, n);
  return out;
}
} // namespace bending_detail

inline ShapeVariation circle_variation(const BendingSurface& s, std::span<const Vec3> direction = {}) {
  auto c = circle_bending(s);
  if (c.min_sine <= 1e-9) throw std::domain_error("circle bending: unresolved circumcircle angle derivative");
  if (direction.empty()) return bending_detail::circle_variation<1>(s, c.energy, {});
  bending_detail::check(direction, s.surface().size());
  return bending_detail::circle_variation<2>(s, c.energy, direction);
}

} // namespace physis::geometry
