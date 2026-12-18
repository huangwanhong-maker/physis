// Positive Kähler geometry in a holomorphic chart. Real input coordinates
// are (x_0,...,x_{n-1}, y_0,...,y_{n-1}) with z_i = x_i + i y_i.
// See kahler.md for normalization and index order.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <stdexcept>
#include <utility>

#include "covariant.hpp"

namespace physis::geometry {

using Complex = std::complex<double>;
template <std::size_t n>
using ComplexPoint = std::array<Complex, n>;

template <std::size_t n>
inline Point<2*n> real_coordinates(const ComplexPoint<n>& z) {
  Point<2*n> p{};
  for (std::size_t i = 0; i < n; i++) {
    p[i] = z[i].real();
    p[n+i] = z[i].imag();
  }
  covariant_detail::check(p);
  return p;
}

namespace kahler_detail {
// Coefficients of 1, ε, δ, εδ with ε² = δ² = 0. Using a Calx jet as
// coefficient gives two more derivatives, up to the fourth order of K.
template <class T>
struct PairJet {
  T v{}, a{}, b{}, ab{};

  PairJet() = default;
  PairJet(double x) : v(x) {}
  PairJet(T value, T da, T db, T dab) : v(value), a(da), b(db), ab(dab) {}

  friend PairJet operator+(const PairJet& x, const PairJet& y) {
    return {x.v+y.v, x.a+y.a, x.b+y.b, x.ab+y.ab};
  }
  friend PairJet operator-(const PairJet& x) { return {-x.v, -x.a, -x.b, -x.ab}; }
  friend PairJet operator-(const PairJet& x, const PairJet& y) { return x + (-y); }
  friend PairJet operator*(const PairJet& x, const PairJet& y) {
    return {x.v*y.v, x.v*y.a+x.a*y.v, x.v*y.b+x.b*y.v,
            x.v*y.ab+x.ab*y.v+x.a*y.b+x.b*y.a};
  }
  static PairJet chain(const PairJet& x, const T& f, const T& d, const T& dd) {
    return {f, d*x.a, d*x.b, d*x.ab + dd*x.a*x.b};
  }
  friend PairJet operator/(const PairJet& x, const PairJet& y) {
    const T r = 1./y.v;
    return x * chain(y, r, -r*r, 2.*r*r*r);
  }
  PairJet& operator+=(const PairJet& y) { return *this = *this + y; }
  PairJet& operator-=(const PairJet& y) { return *this = *this - y; }
  PairJet& operator*=(const PairJet& y) { return *this = *this * y; }
  PairJet& operator/=(const PairJet& y) { return *this = *this / y; }
  friend PairJet exp(const PairJet& x) {
    using std::exp;
    const T y = exp(x.v);
    return chain(x, y, y, y);
  }
  friend PairJet log(const PairJet& x) {
    using std::log;
    const T r = 1./x.v;
    return chain(x, log(x.v), r, -r*r);
  }
  friend PairJet sqrt(const PairJet& x) {
    using std::sqrt;
    const T y = sqrt(x.v);
    return chain(x, y, .5/y, -.25/(x.v*y));
  }
  friend PairJet sin(const PairJet& x) {
    using std::cos;
    using std::sin;
    return chain(x, sin(x.v), cos(x.v), -sin(x.v));
  }
  friend PairJet cos(const PairJet& x) {
    using std::cos;
    using std::sin;
    return chain(x, cos(x.v), -sin(x.v), -cos(x.v));
  }
};

template <class T, std::size_t m, class Potential>
inline Matrix<T, m> hessian(const Potential& K, const std::array<T, m>& p) {
  Matrix<T, m> h{};
  std::array<PairJet<T>, m> z{};
  for (std::size_t i = 0; i < m; i++) z[i].v = p[i];
  for (std::size_t i = 0; i < m; i++)
    for (std::size_t j = i; j < m; j++) {
      z[i].a = 1.;
      z[j].b = 1.;
      const PairJet<T> w = K(std::as_const(z));
      covariant_detail::check(calx::differentiation::value(w.v));
      h[i][j] = h[j][i] = w.ab;
      z[i].a = 0.;
      z[j].b = 0.;
    }
  return h;
}

inline void finite(Complex z) {
  covariant_detail::check(z.real());
  covariant_detail::check(z.imag());
}

// Solve h = L L* by Hermitian Cholesky. Positive pivots are essential.
template <std::size_t n>
inline Matrix<Complex, n> factor(const Matrix<Complex, n>& h) {
  Matrix<Complex, n> L{};
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j <= i; j++) {
      Complex z = h[i][j];
      for (std::size_t k = 0; k < j; k++) z -= L[i][k]*std::conj(L[j][k]);
      finite(z);
      if (i == j) {
        if (!(z.real() > 0.))
          throw std::domain_error("physis::geometry: potential has nonpositive complex Hessian");
        L[i][j] = std::sqrt(z.real());
      } else {
        L[i][j] = z/L[j][j].real();
        finite(L[i][j]);
      }
    }
  return L;
}

template <std::size_t n>
inline Matrix<Complex, n> solve(const Matrix<Complex, n>& L) {
  Matrix<Complex, n> result{};
  for (std::size_t j = 0; j < n; j++) {
    ComplexPoint<n> y{};
    for (std::size_t i = 0; i < n; i++) {
      Complex z = i == j ? 1. : 0.;
      for (std::size_t k = 0; k < i; k++) z -= L[i][k]*y[k];
      y[i] = z/L[i][i].real();
    }
    for (std::size_t i = n; i-- > 0;) {
      Complex z = y[i];
      for (std::size_t k = i+1; k < n; k++) z -= std::conj(L[k][i])*result[k][j];
      result[i][j] = z/L[i][i].real();
      finite(result[i][j]);
    }
  }
  return result;
}

// Real components of (i/2) h_{a bar b} dz^a ∧ dbar z^b.
template <std::size_t n>
inline Tensor2<2*n> form(const Matrix<Complex, n>& h) {
  Tensor2<2*n> a{};
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) {
      a[i][j] = a[i+n][j+n] = -h[i][j].imag();
      a[i][j+n] = h[i][j].real();
      a[i+n][j] = -h[i][j].real();
    }
  return a;
}
}  // namespace kahler_detail

template <std::size_t dimension, class Potential>
struct KahlerMetric {
  static_assert(dimension > 0);
  static constexpr std::size_t n = 2*dimension;
  Potential potential;

  // Real Riemannian metric for this potential. Validation includes
  // positive definiteness at the current point, including on AD paths.
  template <class T>
  Matrix<T, n> operator()(const std::array<T, n>& p) const {
    using calx::differentiation::value;
    for (const auto& x : p) covariant_detail::check(value(x));
    const auto d = kahler_detail::hessian(potential, p);
    constexpr std::size_t m = dimension;
    Matrix<T, n> g{};
    Matrix<Complex, m> h{};
    for (std::size_t i = 0; i < m; i++)
      for (std::size_t j = 0; j < m; j++) {
        const T a = .25*(d[i][j] + d[i+m][j+m]);
        const T b = .25*(d[i][j+m] - d[i+m][j]);
        g[i][j] = g[i+m][j+m] = a;
        g[i][j+m] = b;
        g[i+m][j] = -b;
        h[i][j] = Complex{value(a), value(b)};
      }
    kahler_detail::factor(h);
    return g;
  }
};

template <std::size_t n, class Potential>
inline auto kahler_metric(Potential potential) {
  return KahlerMetric<n, Potential>{std::move(potential)};
}

template <std::size_t n>
struct KahlerGeometry {
  static_assert(n > 0);
  Tensor2<2*n> metric{}, omega{}, ricci_form{};
  Matrix<Complex, n> h{}, hinv{};  // h[i][j] = h_{i bar j}, hinv[j][i] = h^{bar j i}
  Components<Complex, n, 3> Gamma{};    // [p][i][k] = Γ^p_ik
  Components<Complex, n, 4> Riemann{};  // [i][j][k][l] = R_{i bar j k bar l}
  Matrix<Complex, n> Ricci{};
  double log_determinant = 0;  // log det h
  double scalar = 0;           // real Riemannian scalar curvature
};

template <class Potential, std::size_t n>
inline KahlerGeometry<n> kahler_geometry(const Potential& potential, const ComplexPoint<n>& z) {
  using kahler_detail::finite;
  const auto G = kahler_metric<n>(potential)(calx::differentiation::variables(real_coordinates(z)));
  KahlerGeometry<n> k;
  const Complex I{0, 1};
  Components<Complex, n, 3> d{};  // [i][a][b] = ∂_i h_{a bar b}
  for (std::size_t a = 0; a < 2*n; a++)
    for (std::size_t b = 0; b < 2*n; b++) k.metric[a][b] = G[a][b].v;
  for (std::size_t a = 0; a < n; a++)
    for (std::size_t b = 0; b < n; b++) {
      const auto& re = G[a][b];
      const auto& im = G[a][b+n];
      k.h[a][b] = {re.v, im.v};
      for (std::size_t i = 0; i < n; i++) {
        d[i][a][b] = .5*(Complex{re.d[i], im.d[i]} - I*Complex{re.d[i+n], im.d[i+n]});
        finite(d[i][a][b]);
      }
    }
  k.omega = kahler_detail::form(k.h);
  const auto L = kahler_detail::factor(k.h);
  k.hinv = kahler_detail::solve(L);
  for (std::size_t p = 0; p < n; p++) {
    k.log_determinant += 2.*std::log(L[p][p].real());
    for (std::size_t i = 0; i < n; i++)
      for (std::size_t a = 0; a < n; a++) {
        auto& gamma = k.Gamma[p][i][a];
        for (std::size_t b = 0; b < n; b++) gamma += k.hinv[b][p]*d[i][a][b];
        finite(gamma);
      }
  }
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) {
      auto& ric = k.Ricci[i][j];
      for (std::size_t a = 0; a < n; a++)
        for (std::size_t b = 0; b < n; b++) {
          const auto dd = [&](std::size_t r, std::size_t s) {
            return Complex{G[a][b].h[r][s], G[a][b+n].h[r][s]};
          };
          auto& R = k.Riemann[i][j][a][b];
          R = -.25*(dd(i,j) + dd(i+n,j+n) + I*(dd(i,j+n) - dd(i+n,j)));
          for (std::size_t p = 0; p < n; p++) R += k.Gamma[p][i][a]*std::conj(d[j][b][p]);
          finite(R);
          ric += k.hinv[b][a]*R;
        }
      finite(ric);
      k.scalar += 4.*(k.hinv[j][i]*ric).real();
    }
  k.ricci_form = kahler_detail::form(k.Ricci);
  for (auto& row : k.ricci_form)
    for (auto& x : row) x *= 2.;
  covariant_detail::check(k.ricci_form);
  covariant_detail::check(k.scalar);
  return k;
}

// Real sectional curvature of the J-invariant plane determined by v.
template <std::size_t n>
inline double holomorphic_sectional_curvature(const KahlerGeometry<n>& k, ComplexPoint<n> v) {
  double max = 0;
  for (Complex x : v) {
    kahler_detail::finite(x);
    max = std::max({max, std::abs(x.real()), std::abs(x.imag())});
  }
  if (max == 0) throw std::domain_error("physis::geometry: zero holomorphic direction");
  for (auto& x : v) x /= max;
  Complex norm{}, R{};
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) {
      norm += k.h[i][j]*v[i]*std::conj(v[j]);
      for (std::size_t a = 0; a < n; a++)
        for (std::size_t b = 0; b < n; b++)
          R += k.Riemann[i][j][a][b]*v[i]*std::conj(v[j])*v[a]*std::conj(v[b]);
    }
  if (!(norm.real() > 0)) throw std::domain_error("physis::geometry: invalid holomorphic norm");
  kahler_detail::finite(norm);
  kahler_detail::finite(R);
  const double h = 2.*(R.real()/norm.real())/norm.real();
  covariant_detail::check(h);
  return h;
}

// K = scale log(1+|z|²), giving holomorphic sectional curvature 4/scale.
struct FubiniStudy {
  double scale = 1;
  template <class T, std::size_t m>
  T operator()(const std::array<T, m>& p) const {
    static_assert(m > 0 && m % 2 == 0);
    using std::log;
    if (!(scale > 0) || !std::isfinite(scale))
      throw std::domain_error("physis::geometry: invalid Fubini-Study scale");
    T sum = 1.;
    for (const auto& x : p) sum += x*x;
    return scale*log(sum);
  }
};

}  // namespace physis::geometry
