// Affine charts on complex projective space, with holomorphic transitions.
#pragma once

#include "kahler.hpp"

namespace physis::geometry {

template <std::size_t n>
struct ProjectiveChart {
  static_assert(n > 0);
  std::size_t pivot = 0;       // homogeneous component scaled to 1
  ComplexPoint<n> z{};         // remaining coordinates in original order
};

template <std::size_t n>
inline ComplexPoint<n+1> homogeneous(const ProjectiveChart<n>& p) {
  if (p.pivot > n) throw std::out_of_range("physis::geometry: invalid projective pivot");
  ComplexPoint<n+1> u{};
  for (std::size_t i = 0; i <= n; i++) {
    u[i] = i == p.pivot ? Complex{1.} : p.z[i - (i > p.pivot)];
    kahler_detail::finite(u[i]);
  }
  return u;
}

namespace projective_detail {
// Common real rescaling keeps both components of every coordinate bounded.
template <std::size_t m>
inline ComplexPoint<m> rescale(ComplexPoint<m> u) {
  static_assert(m >= 2);
  double scale = 0;
  for (auto w : u) {
    kahler_detail::finite(w);
    scale = std::max({scale, std::abs(w.real()), std::abs(w.imag())});
  }
  if (scale == 0) throw std::domain_error("physis::geometry: zero homogeneous vector");
  for (auto& w : u) w /= scale;
  return u;
}
}  // namespace projective_detail

template <std::size_t m>
inline ProjectiveChart<m-1> projective_chart(const ComplexPoint<m>& u, std::size_t pivot) {
  if (pivot >= m) throw std::out_of_range("physis::geometry: invalid projective pivot");
  const auto v = projective_detail::rescale(u);
  if (v[pivot] == Complex{}) throw std::domain_error("physis::geometry: outside affine chart");
  ProjectiveChart<m-1> p;
  p.pivot = pivot;
  for (std::size_t i = 0; i < m; i++)
    if (i != pivot) {
      auto& w = p.z[i - (i > pivot)];
      w = v[i]/v[pivot];
      kahler_detail::finite(w);
    }
  return p;
}

template <std::size_t m>
inline ProjectiveChart<m-1> projective_chart(const ComplexPoint<m>& u) {
  const auto v = projective_detail::rescale(u);
  std::size_t pivot = 0;
  for (std::size_t i = 1; i < m; i++)
    if (std::norm(v[i]) > std::norm(v[pivot])) pivot = i;
  return projective_chart(v, pivot);
}

template <std::size_t n>
struct ProjectiveTransition {
  ProjectiveChart<n> target;
  Matrix<Complex, n> jacobian{};       // [a][i] = ∂_i w^a
  Components<Complex, n, 3> hessian{}; // [a][i][j] = ∂_i ∂_j w^a
};

template <std::size_t n>
inline ProjectiveTransition<n> change_chart(const ProjectiveChart<n>& source, std::size_t pivot) {
  const auto u = homogeneous(source);
  ProjectiveTransition<n> t;
  t.target = projective_chart(u, pivot);
  if (source.pivot == pivot) {
    t.target = source;
    for (std::size_t i = 0; i < n; i++) t.jacobian[i][i] = 1.;
    return t;
  }
  // Differentiate u[pivot] w^a = u[index(a)]. Each u is affine in z.
  const std::size_t p = pivot - (pivot > source.pivot);
  for (std::size_t a = 0; a < n; a++) {
    const std::size_t index = a + (a >= pivot);
    auto& J = t.jacobian[a];
    for (std::size_t i = 0; i < n; i++) {
      const double delta = index == i + (i >= source.pivot) ? 1. : 0.;
      J[i] = (delta - (i == p ? t.target.z[a] : Complex{})) / u[pivot];
      kahler_detail::finite(J[i]);
    }
    for (std::size_t i = 0; i < n; i++)
      for (std::size_t j = 0; j < n; j++) {
        auto& h = t.hessian[a][i][j];
        h = -((i == p ? J[j] : Complex{}) + (j == p ? J[i] : Complex{})) / u[pivot];
        kahler_detail::finite(h);
      }
  }
  return t;
}

// Geodesic distance between projective classes. Use the exterior product
// for sin(angle) to avoid subtracting nearly equal squares close to a ray.
template <std::size_t m>
inline double fubini_study_distance(const ComplexPoint<m>& a, const ComplexPoint<m>& b, double scale = 1.) {
  if (!(scale > 0) || !std::isfinite(scale))
    throw std::domain_error("physis::geometry: invalid Fubini-Study scale");
  const auto u = projective_detail::rescale(a);
  const auto v = projective_detail::rescale(b);
  Complex inner{};
  double wedge = 0;
  for (std::size_t i = 0; i < m; i++) {
    inner += std::conj(u[i])*v[i];
    for (std::size_t j = 0; j < i; j++)
      wedge = std::hypot(wedge, std::abs(u[i]*v[j] - u[j]*v[i]));
  }
  return std::sqrt(scale)*std::atan2(wedge, std::abs(inner));
}

}  // namespace physis::geometry
