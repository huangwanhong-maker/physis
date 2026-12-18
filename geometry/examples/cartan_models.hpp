// Smooth test charts. Radial coordinates have units of length, angles radians.
#pragma once

#include <physis/geometry/development.hpp>
#include <physis/geometry/observer_tides.hpp>

#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace cartan_models {
namespace g = physis::geometry;
namespace c = g::cartan;

inline auto sphere() {
  return c::chart<3>([]<class T>(const std::array<T,3>& x) {
    g::Matrix<T,3> r{};
    for (int i=0; i<3; ++i) r[i][i]=2./(1.+x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);
    return r;
  });
}

inline auto arc = []<class T>(T t) {
  using std::sin;
  using std::cos;
  return std::array<T,3>{.3*cos(2.*t),.4*sin(t),.2*t+.15*sin(3.*t)};
};

inline auto schwarzschild(double length) {
  if (!(length>=0 && std::isfinite(length))) throw std::invalid_argument("invalid mass length");
  return c::chart<4,1>([length]<class T>(const std::array<T,4>& x) {
    using std::sqrt;
    using std::sin;
    if (!(calx::differentiation::value(x[1])>2*length))
      throw std::domain_error("exterior required");
    g::Matrix<T,4> h{};
    h[0][0]=sqrt(1.-2.*length/x[1]);
    h[1][1]=1./h[0][0];
    h[2][2]=x[1];
    h[3][3]=x[1]*sin(x[2]);
    return h;
  });
}

struct Orbit {
  double angle{}, exact{}; // radians per orbit
  double metric_defect{}, spin_defect{};
};

inline Orbit circular(double length, double radius, std::size_t steps) {
  constexpr auto pi=std::numbers::pi;
  if (!(length>0 && radius>3*length && std::isfinite(radius)))
    throw std::invalid_argument("a timelike circular geodesic requires r > 3M > 0");
  const double u=length/radius;
  const auto path=[=]<class T>(T t) {
    return std::array<T,4>{(radius/std::sqrt(u))*t,radius,pi/2,t};
  };
  const auto p=c::transport(schwarzschild(length),path,0.,2*pi,steps);
  const auto axes=c::comoving({0.,0.,std::sqrt(u/(1.-2*u))});
  const auto rest=physis::symmetry::multiply(
      physis::symmetry::lorentz_inverse(axes),physis::symmetry::multiply(p.linear,axes));
  double angle=std::atan2(rest[3][1],rest[1][1]);
  if (angle<0) angle+=2*pi;
  return {angle, 6*pi*u/(1+std::sqrt(1-3*u)), p.metric_defect(), p.spin_defect()};
}

inline constexpr std::array<double,3> rates{.21,-.17,.13};
inline auto anisotropic() {
  return c::chart<4,1>([]<class T>(const std::array<T,4>& x) {
    using std::exp;
    g::Matrix<T,4> h{};
    h[0][0]=1.;
    for (int k=0; k<3; ++k) h[k+1][k+1]=exp(rates[k]*x[0]);
    return h;
  });
}

inline auto accelerating = []<class T>(T t) {
  using std::sin;
  using std::cos;
  return std::array<T,4>{t,.25*cos(t),.19*sin(2.*t),.15*t};
};

inline auto field = []<class T>(const std::array<T,4>& x) {
  using std::sin;
  using std::exp;
  const auto& [t,a,b,d]=x;
  return std::array<std::array<T,2>,4>{{
    {a*b+t*d, t*t}, {exp(d), a*a*b}, {sin(t), d*b}, {t*a+1., t-b}
  }};
};
} // namespace cartan_models
