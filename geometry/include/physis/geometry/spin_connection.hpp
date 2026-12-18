// Local spin lift for signature (-+++), in the conventions of symmetry/lorentz.hpp.
// See cartan.md equations (11)-(15) for Clifford signs and the curvature action.
#pragma once

#include "cartan.hpp"

#include <physis/symmetry/lorentz.hpp>

#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <stdexcept>

namespace physis::geometry::cartan {

using SpinMatrix = symmetry::Matrix2c;
using Spinor = std::array<std::complex<double>,4>;

namespace detail {
inline void finite(std::complex<double> z) {
  covariant_detail::check(z.real());
  covariant_detail::check(z.imag());
}

template <class T, std::size_t n>
inline void finite(const std::array<T,n>& a) {
  for (auto& x : a) finite(x);
}

inline void add(Spinor& x, const Spinor& y, double scale=1.) {
  for (std::size_t i=0; i<4; ++i) x[i]+=scale*y[i];
}
} // namespace detail

// Lift a real Lorentz Lie algebra element, including connection one-forms,
// curvature two-forms and the logarithmic step of a Magnus integrator.
inline SpinMatrix lift(const Tensor2<4>& w) {
  covariant_detail::check(w);
  double scale=0, err=0;
  for (std::size_t a=0; a<4; ++a)
    for (std::size_t b=0; b<4; ++b) {
      scale = std::max(scale,std::abs(w[a][b]));
      err = std::max(err,std::abs(sign<4,1>(a)*w[a][b]+sign<4,1>(b)*w[b][a]));
    }
  if (err>1e-11*scale) throw std::domain_error("Cartan: Lorentz generator required");
  SpinMatrix p{};
  for (std::size_t k=0; k<3; ++k) {
    const std::complex<double> z(.5*w[k+1][0],-.5*w[(k+2)%3+1][(k+1)%3+1]);
    for (std::size_t i=0; i<2; ++i)
      for (std::size_t j=0; j<2; ++j) p[i][j] += z*symmetry::pauli()[k][i][j];
  }
  detail::finite(p);
  return p;
}

// Entire sinhc handles the parabolic (nilpotent) case. The lift starts at +I.
inline SpinMatrix spin_exponential(const Tensor2<4>& w) {
  auto a = lift(w);
  const auto t = a[0][0]*a[0][0]+a[0][1]*a[1][0];
  const auto z = std::sqrt(t);
  const auto f = std::abs(t)<1e-6 ? 1.+t*(1./6+t*(1./120+t/5040.)) : std::sinh(z)/z;
  for (auto& row : a) for (auto& x : row) x *= f;
  for (std::size_t i=0; i<2; ++i) a[i][i] += std::cosh(z);
  detail::finite(a);
  return a;
}

// Group representation diag(A,(A^-1)^dagger).
inline Spinor spin_action(const SpinMatrix& a, const Spinor& psi) {
  detail::finite(a);
  const auto d = a[0][0]*a[1][1]-a[0][1]*a[1][0];
  detail::finite(d);
  if (std::abs(d-1.)>1e-10)
    throw std::domain_error("Cartan: expected unit spin determinant");
  Spinor r{};
  for (std::size_t i=0; i<2; ++i)
    for (std::size_t j=0; j<2; ++j) {
      r[i] += a[i][j]*psi[j];
      r[i+2] += (i==j ? 1. : -1.)*std::conj(a[1-i][1-j])*psi[j+2];
    }
  detail::finite(r);
  return r;
}

// Lie algebra representation diag(B,-B^dagger).
inline Spinor spin_derivation(const SpinMatrix& b, const Spinor& psi) {
  Spinor r{};
  for (std::size_t i=0; i<2; ++i)
    for (std::size_t j=0; j<2; ++j) {
      r[i] += b[i][j]*psi[j];
      r[i+2] -= std::conj(b[j][i])*psi[j+2];
    }
  detail::finite(r);
  return r;
}

// Clifford multiplication by a frame vector v, with C(v)^2 = eta(v,v).
inline Spinor clifford(const Point<4>& v, const Spinor& psi) {
  Spinor r{};
  for (std::size_t i=0; i<2; ++i) {
    r[i] = v[0]*psi[i+2];
    r[i+2] = -v[0]*psi[i];
    for (std::size_t k=0; k<3; ++k)
      for (std::size_t j=0; j<2; ++j) {
        const auto a = v[k+1]*symmetry::pauli()[k][i][j];
        r[i] += a*psi[j+2];
        r[i+2] += a*psi[j];
      }
  }
  detail::finite(r);
  return r;
}

// Contravariant frame components. The zeroth component is nonnegative.
inline Point<4> current(const Spinor& psi) {
  Point<4> r{};
  for (auto x : psi) r[0]+=std::norm(x);
  for (std::size_t k=0; k<3; ++k)
    for (std::size_t i=0; i<2; ++i)
      for (std::size_t j=0; j<2; ++j)
        r[k+1] += std::real(symmetry::pauli()[k][i][j]*
          (std::conj(psi[i])*psi[j]-std::conj(psi[i+2])*psi[j+2]));
  covariant_detail::check(r);
  return r;
}

struct Dirac {
  Spinor value{}, slash{}, squared{}, trace{}, curvature_term{};
  std::array<Spinor,4> first{};             // coordinate derivative index
  std::array<std::array<Spinor,4>,4> second{}; // outer, inner derivative indices
};

// A field supplies four pairs {real,imaginary} in the local spin frame.
// No mass, factor of i, physical coupling, or gauge connection is implicit.
template <class Field>
inline Dirac dirac(const Structure<4,1>& f, const Field& field) {
  using namespace detail;
  using namespace calx::differentiation;
  const std::array<std::array<Jet<4>,2>,4> p = field(variables(f.x));
  const auto g = f.connection();
  std::array<SpinMatrix,4> a{};
  std::array<Point<4>,4> raised{};
  std::array<Spinor,4> d{};
  Dirac r;
  for (std::size_t i=0; i<4; ++i) {
    a[i] = lift(f.omega[i]);
    r.value[i] = {p[i][0].v,p[i][1].v};
    for (std::size_t j=0; j<4; ++j) {
      d[i][j] = {p[j][0].d[i],p[j][1].d[i]};
      raised[i][j] = sign<4,1>(j)*f.dual[i][j];
    }
  }
  for (std::size_t i=0; i<4; ++i) {
    r.first[i] = d[i];
    add(r.first[i],spin_derivation(a[i],r.value));
    add(r.slash,clifford(raised[i],r.first[i]));
  }
  for (std::size_t i=0; i<4; ++i)
    for (std::size_t j=0; j<4; ++j) {
      auto& v = r.second[i][j];
      for (std::size_t k=0; k<4; ++k)
        v[k] = {p[k][0].h[i][j],p[k][1].h[i][j]};
      add(v,spin_derivation(lift(f.derivative[i][j]), r.value));
      add(v,spin_derivation(a[j],d[i]));
      add(v,spin_derivation(a[i],r.first[j]));
      for (std::size_t k=0; k<4; ++k) add(v,r.first[k],-g[k][i][j]);
      add(r.trace,v,inner<4,1>(raised[i],raised[j]));
      add(r.squared,clifford(raised[i],clifford(raised[j],v)));
      auto z = spin_derivation(lift(f.curvature[i][j]),r.value);
      add(r.curvature_term,clifford(raised[i],clifford(raised[j],z)),.5);
    }
  finite(r.first);
  finite(r.second);
  finite(r.slash);
  finite(r.trace);
  finite(r.squared);
  finite(r.curvature_term);
  return r;
}

} // namespace physis::geometry::cartan
