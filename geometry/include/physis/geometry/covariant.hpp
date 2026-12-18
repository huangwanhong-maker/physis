// Pointwise Levi-Civita derivatives in a coordinate frame. The derivative indices
// precede the tensor indices. See covariant.md for conventions and examples.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

#include "curvature.hpp"

namespace physis::geometry {

enum class Index { upper, lower };

namespace covariant_detail {
template <class T, std::size_t n, std::size_t rank>
struct Array {
  using type = std::array<typename Array<T, n, rank - 1>::type, n>;
};

template <class T, std::size_t n>
struct Array<T, n, 0> { using type = T; };

inline void check(double x) {
  if (!std::isfinite(x)) throw std::domain_error("physis::geometry: nonfinite component or derivative");
}

template <class T, std::size_t n>
inline void check(const std::array<T, n>& x) {
  for (const auto& v : x) check(v);
}

inline void symmetric(double a, double b) {
  constexpr double tol = 64 * std::numeric_limits<double>::epsilon();
  if (std::abs(a - b) > tol * std::max(std::abs(a), std::abs(b)))
    throw std::domain_error("physis::geometry: asymmetric metric or derivative");
}

template <std::size_t slot = 0, class A, std::size_t rank>
inline decltype(auto) at(A& tensor, const std::array<std::size_t, rank>& i) {
  if constexpr (slot == rank) return (tensor);
  else return at<slot + 1>(tensor[i[slot]], i);
}

template <std::size_t n, std::size_t rank, class Action>
inline void components(const Action& action) {
  static_assert(n > 0);
  std::array<std::size_t, rank> i{};
  // Little-endian odometer, including the single component of rank zero.
  for (;;) {
    action(i);
    std::size_t k = 0;
    while (k < rank && ++i[k] == n) i[k++] = 0;
    if (k == rank) return;
  }
}

// For an upper index i the connection acts with +Γ^i_bj, for a lower one
// with -Γ^j_bi. The callback receives (sign, upper, lower, replacement).
template <std::size_t n, Index... slots, class Action>
inline void substitutions(std::array<std::size_t, sizeof...(slots)> i, const Action& apply) {
  constexpr std::array<Index, sizeof...(slots)> variance{slots...};
  for (std::size_t k = 0; k < variance.size(); k++) {
    const auto old = i[k];
    for (std::size_t j = 0; j < n; j++) {
      i[k] = j;
      if (variance[k] == Index::upper) apply(1., old, j, i);
      else apply(-1., j, old, i);
    }
    i[k] = old;
  }
}
}  // namespace covariant_detail

// Nested arrays like Matrix<T,n> and Tensor3<n>, or a scalar when rank == 0.
template <class T, std::size_t n, std::size_t rank>
using Components = typename covariant_detail::Array<T, n, rank>::type;

template <std::size_t n>
struct LeviCivita {
  static_assert(n > 0);
  Point<n> x{};
  Tensor2<n> g{}, ginv{};
  Tensor3<n> Gamma{};
  Tensor4<n> dGamma{};  // [a][i][b][j] = ∂_a Γ^i_bj
};

// Differentiate the first-kind identity g_ki Γ^i_bj = Γ_kbj before solving
// for ∂_a Γ^i_bj. This avoids forming n derivatives of the inverse matrix.
template <MetricField M>
inline LeviCivita<M::n> levi_civita(const M& metric, const Point<M::n>& x) {
  constexpr std::size_t n = M::n;
  using covariant_detail::check;
  using covariant_detail::symmetric;
  check(x);
  const auto G = metric(calx::differentiation::variables(x));
  LeviCivita<n> c;
  c.x = x;
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) {
      const auto& p = G[i][j];
      const auto& q = G[j][i];
      check(p.v);
      check(p.d);
      check(p.h);
      symmetric(p.v, q.v);
      for (std::size_t a = 0; a < n; a++) {
        symmetric(p.d[a], q.d[a]);
        for (std::size_t b = 0; b < n; b++) symmetric(p.h[a][b], q.h[a][b]);
      }
      c.g[i][j] = p.v;
    }
  c.ginv = inverse(c.g);
  check(c.ginv);
  for (std::size_t b = 0; b < n; b++)
    for (std::size_t j = b; j < n; j++) {
      for (std::size_t k = 0; k < n; k++) {
        const double first = .5 * (G[k][j].d[b] + G[k][b].d[j] - G[b][j].d[k]);
        for (std::size_t i = 0; i < n; i++) c.Gamma[i][b][j] += c.ginv[i][k] * first;
      }
      for (std::size_t i = 0; i < n; i++) c.Gamma[i][j][b] = c.Gamma[i][b][j];
      for (std::size_t a = 0; a < n; a++) {
        for (std::size_t k = 0; k < n; k++) {
          double rhs = .5 * (G[k][j].h[a][b] + G[k][b].h[a][j] - G[b][j].h[a][k]);
          for (std::size_t i = 0; i < n; i++) rhs -= G[k][i].d[a] * c.Gamma[i][b][j];
          for (std::size_t i = 0; i < n; i++) c.dGamma[a][i][b][j] += c.ginv[i][k] * rhs;
        }
        for (std::size_t i = 0; i < n; i++) c.dGamma[a][i][j][b] = c.dGamma[a][i][b][j];
      }
    }
  check(c.Gamma);
  check(c.dGamma);
  return c;
}

template <std::size_t n, Index... slots>
struct TensorDifferential {
  static_assert(((slots == Index::upper || slots == Index::lower) && ...));
  static constexpr std::size_t rank = sizeof...(slots);
  Components<double, n, rank> value{};
  Components<double, n, rank + 1> first{};   // [b] = ∇_b T
  Components<double, n, rank + 2> second{};  // [a][b] = ∇_a ∇_b T
};

template <Index... slots, std::size_t n, class Field>
inline TensorDifferential<n, slots...> covariant_differential(const LeviCivita<n>& c, const Field& field) {
  using namespace covariant_detail;
  constexpr std::size_t r = sizeof...(slots);
  using Jet = calx::differentiation::Jet<n>;
  const Components<Jet, n, r> T = field(calx::differentiation::variables(c.x));
  TensorDifferential<n, slots...> d;
  // First form ∇_b T and the partial derivative ∂_a(∇_b T).
  components<n, r>([&](const auto& i) {
    const auto& p = at(T, i);
    at(d.value, i) = p.v;
    for (std::size_t b = 0; b < n; b++) {
      at(d.first[b], i) = p.d[b];
      for (std::size_t a = 0; a < n; a++) at(d.second[a][b], i) = p.h[a][b];
      substitutions<n, slots...>(i, [&](double sign, auto u, auto l, const auto& j) {
        const auto& q = at(T, j);
        const double gamma = c.Gamma[u][b][l];
        at(d.first[b], i) += sign * gamma * q.v;
        for (std::size_t a = 0; a < n; a++)
          at(d.second[a][b], i) += sign * (c.dGamma[a][u][b][l] * q.v + gamma * q.d[a]);
      });
    }
  });
  // The first derivative is now a tensor with an extra covariant slot b.
  components<n, r>([&](const auto& i) {
    for (std::size_t b = 0; b < n; b++)
      for (std::size_t a = 0; a < n; a++) {
        auto& h = at(d.second[a][b], i);
        for (std::size_t k = 0; k < n; k++) h -= c.Gamma[k][a][b] * at(d.first[k], i);
        substitutions<n, slots...>(i, [&](double sign, auto u, auto l, const auto& j) {
          h += sign * c.Gamma[u][a][l] * at(d.first[b], j);
        });
      }
  });
  check(d.value);
  check(d.first);
  check(d.second);
  return d;
}

// Rough Laplacian g^ab ∇_a∇_b. This is the Laplace-Beltrami operator on
// scalars and the corresponding wave operator in Lorentzian signature.
template <std::size_t n, Index... slots>
inline auto laplacian(const LeviCivita<n>& c, const TensorDifferential<n, slots...>& d) {
  using namespace covariant_detail;
  Components<double, n, sizeof...(slots)> result{};
  components<n, sizeof...(slots)>([&](const auto& i) {
    for (std::size_t a = 0; a < n; a++)
      for (std::size_t b = 0; b < n; b++) at(result, i) += c.ginv[a][b] * at(d.second[a][b], i);
  });
  check(result);
  return result;
}

template <std::size_t n>
inline double divergence(const TensorDifferential<n, Index::upper>& v) {
  double div = 0;
  for (std::size_t a = 0; a < n; a++) div += v.first[a][a];
  covariant_detail::check(div);
  return div;
}

// Since the connection is torsion-free, ∇ can replace partial derivatives
// in the Lie derivative. All Γ contributions cancel across the terms.
template <std::size_t n, Index... slots>
inline auto lie_derivative(const TensorDifferential<n, Index::upper>& v,
                           const TensorDifferential<n, slots...>& t) {
  using namespace covariant_detail;
  Components<double, n, sizeof...(slots)> result{};
  components<n, sizeof...(slots)>([&](const auto& i) {
    auto& y = at(result, i);
    for (std::size_t a = 0; a < n; a++) y += v.value[a] * at(t.first[a], i);
    substitutions<n, slots...>(i, [&](double sign, auto u, auto l, const auto& j) {
      y -= sign * v.first[l][u] * at(t.value, j);
    });
  });
  check(result);
  return result;
}

template <std::size_t n>
struct ScalarDifferential {
  double value = 0;
  Point<n> differential{}, gradient{};  // df, then g^{-1} df
  Tensor2<n> hessian{};
  double laplacian = 0;
};

namespace covariant_detail {
template <std::size_t n, class Field>
inline ScalarDifferential<n> scalar(const Point<n>& x, const Tensor2<n>& gi,
                                    const Tensor3<n>& gamma, const Field& f) {
  check(x);
  const calx::differentiation::Jet<n> z = f(calx::differentiation::variables(x));
  ScalarDifferential<n> p;
  p.value = z.v;
  p.differential = z.d;
  p.hessian = z.h;
  for (std::size_t a = 0; a < n; a++)
    for (std::size_t b = 0; b < n; b++) {
      p.gradient[a] += gi[a][b] * z.d[b];
      for (std::size_t i = 0; i < n; i++) p.hessian[a][b] -= gamma[i][a][b] * z.d[i];
      p.laplacian += gi[a][b] * p.hessian[a][b];
    }
  check(p.value);
  check(p.differential);
  check(p.gradient);
  check(p.hessian);
  check(p.laplacian);
  return p;
}
}  // namespace covariant_detail

template <std::size_t n, class Field>
inline ScalarDifferential<n> scalar_differential(const LeviCivita<n>& c, const Field& f) {
  return covariant_detail::scalar(c.x, c.ginv, c.Gamma, f);
}

template <std::size_t n, class Field>
inline ScalarDifferential<n> scalar_differential(const Curvature<n>& k, const Point<n>& x, const Field& f) {
  return covariant_detail::scalar(x, k.ginv, k.Gamma, f);
}

}  // namespace physis::geometry
