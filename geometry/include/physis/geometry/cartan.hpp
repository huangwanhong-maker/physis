// Orthonormal moving frames for smooth charts. Equations (1)-(7) in cartan.md.
// Matrix rows of theta are coframe labels, rows of dual are coordinate labels.
// Units follow the input chart. A coframe on a displacement gives lengths.
#pragma once

#include "covariant.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace physis::geometry::cartan {

template <std::size_t n, std::size_t q = 0>
inline constexpr double sign(std::size_t a) {
  static_assert(n > 0 && q <= n);
  return a < q ? -1. : 1.;
}

template <std::size_t n, std::size_t q = 0>
inline double inner(const Point<n>& x, const Point<n>& y) {
  double s = 0;
  for (std::size_t a = 0; a < n; ++a) s += sign<n,q>(a)*x[a]*y[a];
  covariant_detail::check(s);
  return s;
}

namespace detail {
template <std::size_t n>
inline Tensor2<n> identity() {
  Tensor2<n> r{};
  for (std::size_t i = 0; i < n; ++i) r[i][i] = 1;
  return r;
}

template <std::size_t n>
inline Tensor2<n> product(const Tensor2<n>& a, const Tensor2<n>& b) {
  Tensor2<n> r{};
  for (std::size_t i=0; i<n; ++i)
    for (std::size_t k=0; k<n; ++k)
      for (std::size_t j=0; j<n; ++j) r[i][j] += a[i][k]*b[k][j];
  covariant_detail::check(r);
  return r;
}

// Inverting a coframe may mix coordinate units. Equilibrate the columns first,
// then reject severe numerical degeneracy of the dimensionless matrix.
template <std::size_t n>
inline Tensor2<n> dual(Tensor2<n> a) {
  Point<n> scale{};
  covariant_detail::check(a);
  for (std::size_t i=0; i<n; ++i) {
    for (auto& row : a) scale[i] = std::max(scale[i], std::abs(row[i]));
    if (!(scale[i]>0)) throw std::domain_error("Cartan: singular coframe");
    for (auto& row : a) row[i] /= scale[i];
  }
  auto b = inverse(a);
  covariant_detail::check(b);
  for (std::size_t i=0; i<n; ++i)
    for (auto& x : b[i]) {
      if (std::abs(x)*n*n*std::numeric_limits<double>::epsilon() > 1e-4)
        throw std::domain_error("Cartan: ill-conditioned coframe");
      x /= scale[i];
    }
  covariant_detail::check(b);
  return b;
}
} // namespace detail

// Push forward an arbitrary mixed tensor. The map acts on vectors, so each
// lower slot uses the inverse transpose. For a scalar this is the identity.
template <Index... slots, std::size_t n>
inline auto push(const Tensor2<n>& map, Components<double,n,sizeof...(slots)> t) {
  using namespace covariant_detail;
  static_assert(((slots == Index::upper || slots == Index::lower) && ...));
  check(map);
  check(t);
  constexpr auto rank = sizeof...(slots);
  Tensor2<n> inv{};
  if constexpr (((slots == Index::lower) || ...)) inv = detail::dual(map);
  std::size_t k = 0;
  for (Index v : std::array<Index,rank>{slots...}) {
    auto result = t;
    components<n,rank>([&](auto i) {
      const auto a = i[k];
      auto& x = at(result, i);
      x = 0;
      for (std::size_t b=0; b<n; ++b) {
        i[k] = b;
        x += (v == Index::upper ? map[a][b] : inv[b][a])*at(t,i);
      }
    });
    check(result);
    t = result;
    ++k;
  }
  return t;
}

struct LeviCivitaConnection {}; // Levi-Civita
struct ParallelFrame {};    // chosen dual frame parallel everywhere

template <std::size_t N, std::size_t Q, class Coframe, class Correction>
struct Chart {
  static_assert(N > 0 && Q <= N);
  static constexpr std::size_t n=N, q=Q;
  Coframe coframe;
  Correction correction;
  // The chart also serves as a MetricField for the existing curvature tools.
  template <class T>
  Matrix<T,n> operator()(const std::array<T,n>& x) const {
    Matrix<T,n> g{};
    const auto h = coframe(x);
    for (std::size_t i=0; i<n; ++i)
      for (std::size_t j=i; j<n; ++j) {
        for (std::size_t a=0; a<n; ++a) g[i][j] += sign<n,q>(a)*h[a][i]*h[a][j];
        g[j][i] = g[i][j];
      }
    return g;
  }
};

// A correction is K[i][a][b] in frame components for the coordinate direction
// i. Its first frame slot is raised. Lowering that slot must give skew matrices.
template <std::size_t n, std::size_t q=0, class F, class K=LeviCivitaConnection>
inline auto chart(F coframe, K correction={}) {
  return Chart<n,q,F,K>{std::move(coframe), std::move(correction)};
}

template <std::size_t n, std::size_t q>
struct Frame {
  Point<n> x{};
  Tensor2<n> theta{}, dual{};
  Tensor3<n> partial{}; // [i][a][j] = partial_i theta^a_j
  Tensor3<n> omega{};   // [i][a][b] = omega^a_b(partial_i)

  Tensor3<n> connection() const {
    Tensor3<n> out{};
    for (std::size_t i=0; i<n; ++i) {
      auto m = detail::product(omega[i],theta);
      for (std::size_t a=0; a<n; ++a)
        for (std::size_t j=0; j<n; ++j) m[a][j] += partial[i][a][j];
      auto g = detail::product(dual,m);
      for (std::size_t a=0; a<n; ++a) out[a][i] = g[a];
    }
    return out;
  }
};

template <std::size_t n, std::size_t q>
struct Structure : Frame<n,q> {
  Tensor4<n> derivative{};    // [i][j][a][b] = partial_i omega^a_b(partial_j)
  Tensor3<n> torsion{};       // [i][j][a] = T^a(partial_i,partial_j)
  Tensor4<n> curvature{};     // [i][j][a][b] = Omega^a_b(partial_i,partial_j)
  Tensor4<n> d_torsion{};     // [i][j][k][a] = partial_i T^a(partial_j,partial_k)
  Tensor4<n> first_bianchi{}; // [i][j][k][a] = (D T - Omega wedge theta)^a_ijk

  // All four indices in the orthonormal frame. First index raised.
  Tensor4<n> riemann() const {
    Tensor4<n> t{}, r{};
    for (std::size_t i=0; i<n; ++i)
      for (std::size_t j=0; j<n; ++j)
        for (std::size_t c=0; c<n; ++c)
          for (std::size_t a=0; a<n; ++a)
            for (std::size_t b=0; b<n; ++b)
              t[a][b][c][j] += this->dual[i][c]*curvature[i][j][a][b];
    for (std::size_t j=0; j<n; ++j)
      for (std::size_t c=0; c<n; ++c)
        for (std::size_t d=0; d<n; ++d)
          for (std::size_t a=0; a<n; ++a)
            for (std::size_t b=0; b<n; ++b)
              r[a][b][c][d] += t[a][b][c][j]*this->dual[j][d];
    covariant_detail::check(r);
    return r;
  }
  double scalar() const {
    const auto r = riemann();
    double s = 0;
    for (std::size_t a=0; a<n; ++a)
      for (std::size_t b=0; b<n; ++b) s += sign<n,q>(b)*r[a][b][a][b];
    covariant_detail::check(s);
    return s;
  }
};

namespace detail {
inline void skew(double a, double b) {
  const double tol = 128*std::numeric_limits<double>::epsilon();
  if (std::abs(a+b) > tol*std::max(std::abs(a),std::abs(b)))
    throw std::domain_error("Cartan: incompatible contorsion");
}

// Solve Cartan's first equation in the dual frame, for doubles or first jets.
// The optional contorsion changes the torsion while preserving metricity.
template <std::size_t n, std::size_t q, class T, class K>
inline auto solve(const Matrix<T,n>& h, const Matrix<T,n>& e,
                  const Components<T,n,3>& dh, const K& correction, const std::array<T,n>& x) {
  Components<T,n,3> w{};
  if constexpr (!std::is_same_v<K,ParallelFrame>) {
    Components<T,n,3> t{}, d{};
    for (std::size_t a=0; a<n; ++a)
      for (std::size_t i=0; i<n; ++i)
        for (std::size_t j=0; j<n; ++j)
          for (std::size_t b=0; b<n; ++b)
            t[a][b][j] += sign<n,q>(a)*(dh[i][a][j]-dh[j][a][i])*e[i][b];
    for (std::size_t a=0; a<n; ++a)
      for (std::size_t b=0; b<n; ++b)
        for (std::size_t c=0; c<n; ++c)
          for (std::size_t j=0; j<n; ++j) d[a][b][c] += t[a][b][j]*e[j][c];
    for (std::size_t a=0; a<n; ++a)
      for (std::size_t b=a+1; b<n; ++b)
        for (std::size_t c=0; c<n; ++c) {
          const auto rot = .5*(d[a][b][c]+d[b][c][a]-d[c][a][b]);
          for (std::size_t i=0; i<n; ++i) {
            w[i][a][b] += sign<n,q>(a)*rot*h[c][i];
            w[i][b][a] -= sign<n,q>(b)*rot*h[c][i];
          }
        }
    if constexpr (!std::is_same_v<K,LeviCivitaConnection>) {
      const Components<T,n,3> k = correction(x);
      for (std::size_t i=0; i<n; ++i)
        for (std::size_t a=0; a<n; ++a)
          for (std::size_t b=0; b<n; ++b) {
            const T u = sign<n,q>(a)*k[i][a][b], v = sign<n,q>(b)*k[i][b][a];
            if constexpr (std::is_same_v<T,double>) skew(u,v);
            else {
              skew(u.v,v.v);
              for (std::size_t j=0; j<n; ++j) skew(u.d[j],v.d[j]);
            }
            w[i][a][b] += k[i][a][b];
          }
    }
  }
  return w;
}

template <unsigned order, std::size_t n, std::size_t q, class F, class K>
inline auto evaluate(const Chart<n,q,F,K>& c, const Point<n>& x) {
  using namespace calx::differentiation;
  using covariant_detail::check;
  check(x);
  std::conditional_t<order==1,Frame<n,q>,Structure<n,q>> r;
  r.x = x;
  const Matrix<Taylor<n,order>,n> f = c.coframe(variables<n,order>(x));
  for (std::size_t a=0; a<n; ++a)
    for (std::size_t j=0; j<n; ++j) {
      r.theta[a][j] = f[a][j].v;
      for (std::size_t i=0; i<n; ++i) r.partial[i][a][j] = f[a][j].d[i];
    }
  check(r.partial);
  r.dual = dual(r.theta);
  if constexpr (order==1) {
    r.omega = solve<n,q>(r.theta,r.dual,r.partial,c.correction,x);
  } else {
    Matrix<Dual<n>,n> h{}, e{};
    Components<Dual<n>,n,3> dh{};
    for (std::size_t i=0; i<n; ++i) {
      const auto p = product(product(r.dual,r.partial[i]),r.dual);
      for (std::size_t a=0; a<n; ++a)
        for (std::size_t j=0; j<n; ++j) {
          h[a][j].v = r.theta[a][j];
          h[a][j].d[i] = r.partial[i][a][j];
          e[a][j].v = r.dual[a][j];
          e[a][j].d[i] = -p[a][j];
          dh[i][a][j].v = r.partial[i][a][j];
          dh[i][a][j].d = f[a][j].h[i];
          check(dh[i][a][j].d);
        }
    }
    const auto w = solve<n,q>(h,e,dh,c.correction,variables<n,1>(x));
    for (std::size_t i=0; i<n; ++i)
      for (std::size_t a=0; a<n; ++a)
        for (std::size_t b=0; b<n; ++b) {
          r.omega[i][a][b] = w[i][a][b].v;
          for (std::size_t j=0; j<n; ++j) r.derivative[j][i][a][b] = w[i][a][b].d[j];
        }
    check(r.derivative);
    for (std::size_t i=0; i<n; ++i)
      for (std::size_t j=0; j<n; ++j)
        for (std::size_t a=0; a<n; ++a) {
          auto t = dh[i][a][j]-dh[j][a][i];
          for (std::size_t b=0; b<n; ++b) {
            t += w[i][a][b]*h[b][j]-w[j][a][b]*h[b][i];
            double z = w[j][a][b].d[i]-w[i][a][b].d[j];
            for (std::size_t u=0; u<n; ++u)
              z += r.omega[i][a][u]*r.omega[j][u][b]-r.omega[j][a][u]*r.omega[i][u][b];
            r.curvature[i][j][a][b] = z;
          }
          r.torsion[i][j][a] = t.v;
          for (std::size_t k=0; k<n; ++k) r.d_torsion[k][i][j][a] = t.d[k];
        }
    for (std::size_t i=0; i<n; ++i)
      for (std::size_t j=0; j<n; ++j)
        for (std::size_t k=0; k<n; ++k)
          for (std::size_t a=0; a<n; ++a) {
            auto add = [&](std::size_t u, std::size_t v, std::size_t l) {
              double p = r.d_torsion[u][v][l][a];
              for (std::size_t b=0; b<n; ++b)
                p += r.omega[u][a][b]*r.torsion[v][l][b]-r.curvature[u][v][a][b]*r.theta[b][l];
              return p;
            };
            r.first_bianchi[i][j][k][a] = add(i,j,k)+add(j,k,i)+add(k,i,j);
          }
    check(r.d_torsion);
    check(r.torsion);
    check(r.curvature);
    check(r.first_bianchi);
  }
  check(r.omega);
  return r;
}
} // namespace detail

template <class C>
inline auto frame(const C& c, const Point<C::n>& x) { return detail::evaluate<1>(c,x); }

template <class C>
inline auto structure(const C& c, const Point<C::n>& x) { return detail::evaluate<2>(c,x); }

// First derivatives of frame-valued fields. All slots, including the new
// leftmost derivative index, are returned in the orthonormal frame.
template <Index... slots, std::size_t n, std::size_t q, class Field>
inline auto derivative(const Frame<n,q>& f, const Field& field) {
  using namespace covariant_detail;
  static_assert(((slots == Index::upper || slots == Index::lower) && ...));
  constexpr auto rank = sizeof...(slots);
  const Components<calx::differentiation::Dual<n>,n,rank> t =
    field(calx::differentiation::variables<n,1>(f.x));
  Components<double,n,rank+1> out{};
  components<n,rank>([&](auto i) {
    check(at(t,i).v);
    for (std::size_t j=0; j<n; ++j) {
      double p = at(t,i).d[j];
      substitutions<n,slots...>(i,[&](double s, auto a, auto b, auto k) {
        p += s*f.omega[j][a][b]*at(t,k).v;
      });
      for (std::size_t c=0; c<n; ++c) at(out[c],i) += f.dual[j][c]*p;
    }
  });
  check(out);
  return out;
}

} // namespace physis::geometry::cartan
