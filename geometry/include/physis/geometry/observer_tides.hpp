// Tidal tensors and gravitational principal observers in signature (-+++).
// Wylleman, Costa and Natario, arXiv:2007.15384, (61)-(75), (88).
// See cartan.md for orientation, units and limitations of numerical type tests.
#pragma once

#include "cartan.hpp"

#include <physis/symmetry/lorentz.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>

namespace physis::geometry::cartan {

// The columns are the new, comoving axes in the old orthonormal frame.
// v is a dimensionless ordinary three-velocity (in units of c).
inline Tensor2<4> comoving(const Point<3>& v) {
  covariant_detail::check(v);
  const auto speed=std::hypot(v[0],v[1],v[2]);
  if (speed>=1) throw std::domain_error("Cartan: subluminal velocity required");
  if (speed==0) return detail::identity<4>();
  return symmetry::boost(std::atanh(speed),{v[0]/speed,v[1]/speed,v[2]/speed});
}

struct WeylParts {
  Tensor2<3> electric{}, magnetic{}; // inverse length squared
};

struct Tides {
  Tensor2<3> radial{}; // R_i0j0, includes Ricci. Deviation acceleration = -radial * displacement
  WeylParts free;
};

// Axes are the columns of a chosen tetrad in coordinate components.
// This tetrad fixes both time orientation and volume orientation, eps_0123=+1.
inline Tides tides(const Curvature<4>& k, const Tensor2<4>& axes) {
  covariant_detail::check(axes);
  const auto h=detail::dual(axes);
  using enum Index;
  const auto g=push<lower,lower>(h,k.g);
  for (std::size_t a=0; a<4; ++a)
    for (std::size_t b=0; b<4; ++b)
      if (std::abs(g[a][b]-(a==b ? sign<4,1>(a) : 0.))>1e-9)
        throw std::domain_error("Cartan: observer axes must be orthonormal");
  const auto r=push<lower,lower,lower,lower>(h,lowered_riemann(k));
  const auto w=push<lower,lower,lower,lower>(h,weyl(k));
  Tides t;
  for (std::size_t i=0; i<3; ++i)
    for (std::size_t j=0; j<3; ++j) {
      t.radial[i][j]=r[i+1][0][j+1][0];
      t.free.electric[i][j]=w[i+1][0][j+1][0];
      t.free.magnetic[i][j]=-w[(i+1)%3+1][(i+2)%3+1][j+1][0];
    }
  return t;
}

inline Tides tides(const Curvature<4>& k, const Frame<4,1>& f,
                   const Tensor2<4>& axes=detail::identity<4>()) {
  return tides(k,detail::product(f.dual,axes));
}

// Reassemble the all-lower Weyl tensor from its ten free components using the
// oriented complementary spatial pair for each index. Inputs must be STF.
inline Tensor4<4> reconstruct(const WeylParts& p) {
  Tensor4<4> c{};
  auto set=[&](auto a, auto b, auto d, auto e, double v) {
    c[a][b][d][e]=c[b][a][e][d]=v;
    c[b][a][d][e]=c[a][b][e][d]=-v;
  };
  for (std::size_t i=0; i<3; ++i)
    for (std::size_t j=0; j<3; ++j) {
      const auto a=(i+1)%3+1, b=(i+2)%3+1, d=(j+1)%3+1, e=(j+2)%3+1;
      set(i+1,0,j+1,0,p.electric[i][j]);
      set(a,b,j+1,0,-p.magnetic[i][j]);
      set(j+1,0,a,b,-p.magnetic[i][j]);
      set(a,b,d,e,-p.electric[i][j]);
    }
  covariant_detail::check(c);
  return c;
}

struct WeylReport {
  // tr(Q^2), tr(Q^3), Q=E-iH. Units length^-4 and length^-6.
  std::complex<double> quadratic{}, cubic{};
  double density{};      // length^-4, Bel-Robinson normalization 1/4
  Point<3> flux{};       // same units
  double scale{};        // max coefficient of Q, length^-2
  double stf_defect{};   // symmetry and trace residue / scale
  double square{};       // max coefficient of Q^2 / scale^2
  double cube{};         // max coefficient of Q^3 / scale^3
  std::optional<double> discriminant; // |I^3-6J^2|/(|I|^3+6|J|^2)
  std::optional<double> double_root_residual; // quadratic minimal polynomial, normalized
  std::optional<Point<3>> projected_velocity; // in units of c. Requires type D.
};

// Numerical evidence for algebraic specialness. The tolerance guards the
// projected boost, never certifies a Petrov classification. Check its effect
// by remeasuring the super-Poynting vector in the projected frame.
inline WeylReport diagnose(const WeylParts& p, double tolerance=1e-9) {
  if (!(tolerance>0 && tolerance<1))
    throw std::invalid_argument("Cartan: invalid Weyl tolerance");
  covariant_detail::check(p.electric);
  covariant_detail::check(p.magnetic);
  WeylReport r;
  using Z=std::complex<double>;
  Matrix<Z,3> q{}, s{}, t{};
  for (std::size_t i=0; i<3; ++i)
    for (std::size_t j=0; j<3; ++j) {
      q[i][j]={p.electric[i][j],-p.magnetic[i][j]};
      r.scale=std::max(r.scale,std::abs(q[i][j]));
    }
  covariant_detail::check(r.scale);
  if (r.scale==0) return r;
  for (auto& row : q) for (auto& z : row) z/=r.scale;
  r.stf_defect=std::abs(q[0][0]+q[1][1]+q[2][2]);
  for (std::size_t i=0; i<3; ++i)
    for (std::size_t j=0; j<3; ++j) {
      r.stf_defect=std::max(r.stf_defect,std::abs(q[i][j]-q[j][i]));
      r.density+=.25*std::norm(q[i][j]);
      r.flux[i]+=.5*std::imag(std::conj(q[(i+1)%3][j])*q[(i+2)%3][j]);
      for (std::size_t k=0; k<3; ++k) s[i][j]+=q[i][k]*q[k][j];
    }
  Z i2{},j3{};
  for (std::size_t i=0; i<3; ++i) {
    for (std::size_t j=0; j<3; ++j) {
      for (std::size_t k=0; k<3; ++k) t[i][j]+=s[i][k]*q[k][j];
      r.square=std::max(r.square,std::abs(s[i][j]));
      r.cube=std::max(r.cube,std::abs(t[i][j]));
    }
    i2+=s[i][i]; j3+=t[i][i];
  }
  const double den=std::abs(i2*i2*i2)+6*std::norm(j3);
  if (den>0) r.discriminant=std::abs(i2*i2*i2-6.*j3*j3)/den;
  if (std::abs(i2)>tolerance && std::abs(j3)>tolerance) {
    const Z lambda=-j3/i2;
    double residual=0;
    for (std::size_t i=0; i<3; ++i)
      for (std::size_t j=0; j<3; ++j)
        residual=std::max(residual,std::abs(s[i][j]+lambda*q[i][j]-
                              (i==j ? 2.*lambda*lambda : Z{})));
    r.double_root_residual=residual;
    if (r.stf_defect<=tolerance && r.discriminant && *r.discriminant<=tolerance &&
        residual<=tolerance) {
      const double xi=1.5*std::norm(lambda);
      const double zeta=std::sqrt((1+2*r.density/xi)/3);
      auto v=r.flux;
      for (auto& x : v) x*=2/(3*xi*zeta*(zeta+1));
      if (std::hypot(v[0],v[1],v[2])<1.) r.projected_velocity=v;
    }
  }
  r.quadratic=i2*r.scale*r.scale;
  r.cubic=j3*r.scale*r.scale*r.scale;
  r.density*=r.scale*r.scale;
  for (auto& x : r.flux) x*=r.scale*r.scale;
  covariant_detail::check(r.density);
  covariant_detail::check(r.flux);
  covariant_detail::check(std::abs(r.quadratic));
  covariant_detail::check(std::abs(r.cubic));
  return r;
}
} // namespace physis::geometry::cartan
