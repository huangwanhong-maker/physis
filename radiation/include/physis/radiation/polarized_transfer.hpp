// Observer-frame Stokes transfer along a supplied ray. Lengths and
// coefficients are measured in the local fluid frame. See polarized_transfer.md.
#pragma once

#include <calx/linalg/expm.hpp>
#include <physis/radiation/planck.hpp>
#include <physis/units/constants.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>

namespace physis::radiation {

struct Stokes {
  double I=0,Q=0,U=0,V=0;
  double polarized() const { return std::hypot(Q,U,V); }
  double linear() const { return std::hypot(Q,U); }
  double evpa() const {
    if (!(std::isfinite(linear()) && linear()>0)) throw std::domain_error("Stokes: undefined electric vector position angle");
    return .5*std::atan2(U,Q);
  }
};

struct PolarizedCoefficients {
  Stokes j{};                     // emitted specific intensity per proper metre
  Stokes alpha{};                 // absorption and dichroism, per proper metre
  std::array<double,3> rho{};      // dP/dl contains rho cross P for P=(Q,U,V)
};

struct RaySegment {
  double length_m;                // comoving proper path length
  double g=1.;                    // nu_observer / nu_local
  double angle=0.;                // local +Q direction from transported observer axis, radians
};

struct RayTransfer {
  Stokes observed;
  double optical_depth=0.;        // integral alpha_I dl
  double rotation_depth=0.;       // integral rho_V dl, twice EVPA rotation in a pure screen
};

namespace transfer_detail {

using Vector=std::array<long double,3>;

inline double narrow(long double x) {
  if (!std::isfinite(x) || std::abs(x)>std::numeric_limits<double>::max())
    throw std::overflow_error("Stokes: unrepresentable intensity or depth");
  return static_cast<double>(x);
}

inline bool positive(double x) { return std::isfinite(x) && x>0; }

inline void segment(const RaySegment& s) {
  if (!(std::isfinite(s.length_m) && s.length_m>=0 && positive(s.g) && std::isfinite(s.angle)))
    throw std::invalid_argument("Stokes: invalid length, redshift or basis angle");
}

inline void cone(const Stokes& a,double tolerance=1e-10) {
  const double p=a.polarized();
  if (!(std::isfinite(a.I) && std::isfinite(p) && a.I>=0 &&
        p<=static_cast<long double>(a.I)*(1+tolerance)))
    throw std::invalid_argument("Stokes: nonphysical intensity, emission or absorption");
}

inline void coefficients(const PolarizedCoefficients& c) {
  constexpr double tol=64*std::numeric_limits<double>::epsilon();
  cone(c.j,tol);
  cone(c.alpha,tol);
  for (auto r : c.rho) if (!std::isfinite(r))
    throw std::invalid_argument("Stokes: invalid rotation coefficient");
}

inline Vector polarization(Stokes a) { return {a.Q,a.U,a.V}; }

inline Vector to_screen(Vector v,double angle) {
  const long double t=2*std::remainder(static_cast<long double>(angle),std::numbers::pi_v<long double>);
  const long double c=std::cos(t),s=std::sin(t);
  return {c*v[0]-s*v[1],s*v[0]+c*v[1],v[2]};
}

inline long double dot(Vector a,Vector b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }

inline Vector cross(Vector a,Vector b) {
  return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}

inline long double magnitude(Vector v) { return std::hypot(v[0],v[1],v[2]); }

inline Stokes pack(long double i,Vector p) {
  Stokes out{narrow(i),narrow(p[0]),narrow(p[1]),narrow(p[2])};
  cone(out);
  return out;
}

// Integral over fractional distance of exp(-tau s), regular at zero.
inline long double phi(long double tau) { return tau==0 ? 1.L : -std::expm1(-tau)/tau; }

// Isotropic absorption. Exact rotation about the Faraday axis and
// continuous injection of polarized emission throughout the segment.
inline Stokes rotating(long double tau,long double I,Vector p,long double j,Vector q,Vector axis) {
  const auto atten=std::exp(-tau),source=phi(tau);
  const auto angle=magnitude(axis);
  if (angle==0) {
    for (std::size_t i=0; i<3; ++i) p[i]=atten*p[i]+source*q[i];
  } else {
    for (auto& a : axis) a/=angle;
    const auto cosine=std::cos(angle),sine=std::sin(angle),half=std::sin(.5L*angle);
    // phi_1(-tau+i angle). Form exp(z)-1 without cancellation at z=0.
    using C=std::complex<long double>;
    const auto integral=C(std::expm1(-tau)-2*atten*half*half,atten*sine)/C(-tau,angle);
    const auto along=dot(axis,p),emitted=dot(axis,q);
    const auto a=cross(axis,p),b=cross(axis,q);
    for (std::size_t i=0; i<3; ++i) {
      const auto parallel=along*axis[i],bias=emitted*axis[i];
      p[i]=atten*(parallel+cosine*(p[i]-parallel)+sine*a[i])
          +source*bias+integral.real()*(q[i]-bias)+integral.imag()*b[i];
    }
  }
  return pack(atten*I+source*j,p);
}

// Without Faraday terms I +/- P_parallel have independent opacities.
// The transparent eigenmode of an ideal polarizer is allowed.
inline Stokes dichroic(long double tau,long double I,Vector p,long double j,Vector q,Vector axis,
                       long double plus,long double minus) {
  const auto a=magnitude(axis);
  for (auto& x : axis) x/=a;
  const auto x=dot(axis,p),y=dot(axis,q);
  const auto sum=std::exp(-plus)*(I+x)+phi(plus)*(j+y);
  const auto diff=std::exp(-minus)*(I-x)+phi(minus)*(j-y);
  for (std::size_t i=0; i<3; ++i)
    p[i]=.5L*(sum-diff)*axis[i]+std::exp(-tau)*(p[i]-x*axis[i])+phi(tau)*(q[i]-y*axis[i]);
  return pack(.5L*(sum+diff),p);
}

// General noncommuting dichroism and Faraday terms. The fifth component
// integrates a constant source even for singular transfer matrices.
// Scale the source column independently of the absolute intensity units.
inline Stokes coupled(long double tau,long double I,Vector p,long double j,Vector q,Vector alpha,Vector rho) {
  calx::linalg::Matrix a(5);
  for (std::size_t i=0; i<4; ++i) a(i,i)=-narrow(tau);
  a(0,4)=j==0 ? 0. : 1.;
  for (std::size_t i=0; i<3; ++i) {
    a(0,1+i)=a(1+i,0)=-narrow(alpha[i]);
    a(1+i,4)=j==0 ? 0. : narrow(q[i]/j);
    a(1+(i+2)%3,1+(i+1)%3)=narrow(rho[i]);
    a(1+(i+1)%3,1+(i+2)%3)=-narrow(rho[i]);
  }
  if (!std::isfinite(calx::linalg::norm1(a))) throw std::overflow_error("Stokes: transfer norm overflow");
  const auto t=calx::linalg::expm(a);
  std::array<long double,4> out{};
  for (std::size_t i=0; i<4; ++i) {
    out[i]=t(i,0)*I+t(i,4)*j;
    for (std::size_t k=0; k<3; ++k) out[i]+=t(i,k+1)*p[k];
  }
  return pack(out[0],{out[1],out[2],out[3]});
}

}  // namespace transfer_detail

// Metric signature (-,+,+,+). k is covariant, u contravariant, with
// c=1 and dx^mu=k^mu d lambda. Use the same normalisation at the observer.
inline RaySegment affine_segment(const std::array<double,4>& k,const std::array<double,4>& u,
                                 double observer_energy,double affine_length_m,double angle=0.) {
  long double energy=0;
  for (std::size_t i=0; i<4; ++i) energy-=static_cast<long double>(k[i])*u[i];
  if (!(std::isfinite(energy) && energy>0 && transfer_detail::positive(observer_energy) &&
        std::isfinite(affine_length_m) && affine_length_m>=0))
    throw std::invalid_argument("Stokes: invalid local photon energy or affine interval");
  RaySegment out{transfer_detail::narrow(energy*affine_length_m),transfer_detail::narrow(observer_energy/energy),angle};
  transfer_detail::segment(out);
  return out;
}

// Kirchhoff equilibrium at the local frequency. j=K (B_nu,0,0,0)^T.
inline PolarizedCoefficients thermal_coefficients(double frequency_hz,double temperature_k,Stokes alpha,
                                                  std::array<double,3> rho={}) {
  if (!transfer_detail::positive(frequency_hz) || !transfer_detail::positive(temperature_k))
    throw std::invalid_argument("Stokes: invalid thermal inputs");
  const double b=planck_frequency(frequency_hz,temperature_k);
  PolarizedCoefficients c{{b*alpha.I,b*alpha.Q,b*alpha.U,b*alpha.V},alpha,rho};
  transfer_detail::coefficients(c);
  return c;
}

// Isotropic power-law electrons, frequencies well between the low and
// high electron cutoffs. +Q is perpendicular to projected magnetic field.
inline PolarizedCoefficients power_law_synchrotron(double frequency_hz,double reference_hz,double electron_index,
                                                   double j_reference,double alpha_reference) {
  using transfer_detail::positive;
  const double p=electron_index;
  if (!(positive(frequency_hz) && positive(reference_hz) && positive(p) && p>1 &&
        j_reference>=0 && alpha_reference>=0 && std::isfinite(j_reference) && std::isfinite(alpha_reference)))
    throw std::invalid_argument("Stokes: invalid synchrotron inputs");
  const long double ratio=static_cast<long double>(frequency_hz)/reference_hz;
  const auto j=j_reference==0 ? 0. : transfer_detail::narrow(j_reference*std::pow(ratio,-.5L*(p-1)));
  const auto a=alpha_reference==0 ? 0. : transfer_detail::narrow(alpha_reference*std::pow(ratio,-.5L*(p+4)));
  return {{j,j*((p+1)/(p+7./3))},{a,a*((p+2)/(p+10./3))},{}};
}

// Twice the cold-plasma EVPA rotation per proper metre. Density in m^-3,
// signed field in tesla, positive along the ray towards the observer.
inline double cold_faraday_v(double frequency_hz,double electrons_m3,double field_t) {
  if (!(transfer_detail::positive(frequency_hz) && std::isfinite(electrons_m3) && electrons_m3>=0 &&
        std::isfinite(field_t))) throw std::invalid_argument("Stokes: invalid Faraday screen");
  const long double wavelength=static_cast<long double>(units::si::speed_of_light)/frequency_hz;
  return transfer_detail::narrow(2*2.63119247e-13L*electrons_m3*field_t*wavelength*wavelength);
}

// Both input and output are observer-frame specific intensities on the
// transported screen. The local coefficients must be evaluated at nu_obs/g.
inline Stokes through(Stokes input,const RaySegment& s,const PolarizedCoefficients& c) {
  using namespace transfer_detail;
  segment(s);
  cone(input);
  coefficients(c);
  if (s.length_m==0) return input;
  const long double length=s.length_m,g=s.g;
  const auto tau=length*c.alpha.I;
  auto alpha=to_screen(polarization(c.alpha),s.angle);
  auto rho=to_screen({c.rho[0],c.rho[1],c.rho[2]},s.angle);
  auto q=to_screen(polarization(c.j),s.angle);
  const long double j=length*c.j.I*g*g*g;
  for (std::size_t i=0; i<3; ++i) {
    q[i]=length*q[i]*g*g*g;
    alpha[i]*=length;
    rho[i]*=length;
  }
  if (!std::isfinite(tau) || !std::isfinite(j) || !std::isfinite(magnitude(alpha)) ||
      !std::isfinite(magnitude(rho))) throw std::overflow_error("Stokes: segment depth overflow");
  const auto p=polarization(input);
  if (magnitude(alpha)==0) return rotating(tau,input.I,p,j,q,rho);
  if (magnitude(rho)==0) {
    // Compute the weak-mode opacity before rotation or multiplication
    // by a large length so a transparent channel stays transparent.
    const long double a=magnitude(polarization(c.alpha));
    return dichroic(tau,input.I,p,j,q,alpha,length*(c.alpha.I+a),
                     length*std::max(0.L,c.alpha.I-a));
  }
  return coupled(tau,input.I,p,j,q,alpha,rho);
}

// Segments are ordered from source to observer. Provider(index,local_hz)
// returns the comoving coefficients at that segment's midpoint.
template<class Provider>
RayTransfer polarized_transfer(double observer_hz,std::span<const RaySegment> ray,Provider provider,
                                Stokes background={}) {
  if (!transfer_detail::positive(observer_hz)) throw std::invalid_argument("Stokes: invalid frequency");
  transfer_detail::cone(background);
  long double optical=0,rotation=0;
  for (std::size_t k=0; k<ray.size(); ++k) {
    const auto& s=ray[k];
    transfer_detail::segment(s);
    const double local=observer_hz/s.g;
    if (!transfer_detail::positive(local)) throw std::overflow_error("Stokes: invalid local frequency");
    const auto c=provider(k,local);
    background=through(background,s,c);
    optical+=static_cast<long double>(s.length_m)*c.alpha.I;
    rotation+=static_cast<long double>(s.length_m)*c.rho[2];
  }
  return {background,transfer_detail::narrow(optical),transfer_detail::narrow(rotation)};
}

}  // namespace physis::radiation
