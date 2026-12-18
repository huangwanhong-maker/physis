// Four-dimensional characteristic forms and the exact Nieh-Yan differential.
// See cartan.md, (8)-(10). All coefficients multiply dx0 wedge ... wedge dx3.
#pragma once

#include "cartan.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <utility>

namespace physis::geometry::cartan {

// Upper triangular coframe H with H^T H = g. Positive definite charts only.
// The chosen gauge depends on the order of the coordinates.
template <MetricField M>
inline auto positive_chart(M g) {
  return chart<M::n>([g=std::move(g)]<class T>(const std::array<T,M::n>& x) {
    using std::sqrt;
    constexpr std::size_t n = M::n;
    auto a = g(x);
    Matrix<T,n> h{};
    for (std::size_t i=0; i<n; ++i)
      for (std::size_t j=i; j<n; ++j) {
        auto check_pair = [](const T& u, const T& v) {
          using namespace covariant_detail;
          if constexpr (std::is_same_v<T,double>) {
            check(u); check(v); symmetric(u,v);
          } else {
            check(u.v); check(v.v); symmetric(u.v,v.v);
            check(u.d); check(v.d);
            for (std::size_t k=0; k<n; ++k) symmetric(u.d[k],v.d[k]);
            if constexpr (requires { u.h[0]; }) {
              check(u.h); check(v.h);
              for (std::size_t k=0; k<n; ++k)
                for (std::size_t l=0; l<n; ++l) symmetric(u.h[k][l],v.h[k][l]);
            }
          }
        };
        check_pair(a[i][j],a[j][i]);
        auto p = a[i][j];
        for (std::size_t k=0; k<i; ++k) p -= h[k][i]*h[k][j];
        if (i==j) {
          if (!(calx::differentiation::value(p)>0))
            throw std::domain_error("Cartan: metric must be positive definite");
          h[i][j] = sqrt(p);
        } else h[i][j] = p/h[i][i];
      }
    return h;
  });
}

namespace detail {
template <class F>
inline void alternating(F use) {
  std::array<std::size_t,4> p{0,1,2,3};
  do {
    double s=1;
    for (std::size_t i=0; i<4; ++i)
      for (std::size_t j=i+1; j<4; ++j) if (p[i]>p[j]) s=-s;
    use(s,p[0],p[1],p[2],p[3]);
  } while (std::next_permutation(p.begin(),p.end()));
}
} // namespace detail

// Euler form with orientation of the given frame, for a Euclidean metric.
inline double euler(const Structure<4,0>& s) {
  double sum = 0;
  detail::alternating([&](double v, auto i, auto j, auto k, auto l) {
    detail::alternating([&](double w, auto a, auto b, auto c, auto d) {
      sum += v*w*s.curvature[i][j][a][b]*s.curvature[k][l][c][d];
    });
  });
  covariant_detail::check(sum);
  return sum/(128*std::numbers::pi*std::numbers::pi);
}

// First Pontryagin form via the trace in the real tangent representation.
template <std::size_t q>
inline double pontryagin(const Structure<4,q>& s) {
  double sum = 0;
  detail::alternating([&](double v, auto i, auto j, auto k, auto l) {
    for (std::size_t a=0; a<4; ++a)
      for (std::size_t b=0; b<4; ++b)
        sum -= v*s.curvature[i][j][a][b]*s.curvature[k][l][b][a];
  });
  covariant_detail::check(sum);
  return sum/(32*std::numbers::pi*std::numbers::pi);
}

struct NiehYan {
  double torsion_squared{}, curvature_term{}, differential{};
  double value() const { return torsion_squared-curvature_term; }
};

template <std::size_t q>
inline NiehYan nieh_yan(const Structure<4,q>& s) {
  NiehYan r;
  detail::alternating([&](double v, auto i, auto j, auto k, auto l) {
    for (std::size_t a=0; a<4; ++a) {
      const auto z = v*sign<4,q>(a);
      r.torsion_squared += .25*z*s.torsion[i][j][a]*s.torsion[k][l][a];
      r.differential += .5*z*(s.partial[i][a][j]*s.torsion[k][l][a]+
                               s.theta[a][j]*s.d_torsion[i][k][l][a]);
      for (std::size_t b=0; b<4; ++b)
        r.curvature_term += .5*z*s.theta[a][i]*s.theta[b][j]*s.curvature[k][l][a][b];
    }
  });
  covariant_detail::check(r.differential);
  covariant_detail::check(r.torsion_squared);
  covariant_detail::check(r.curvature_term);
  covariant_detail::check(r.value());
  return r;
}
} // namespace physis::geometry::cartan
