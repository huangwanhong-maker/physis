#include <physis/geometry/observer_tides.hpp>

#include "../examples/cartan_models.hpp"
#include "cartan_cases.hpp"

#include <array>
#include <cmath>
#include <complex>

namespace {
using namespace cartan_cases;
namespace c=physis::geometry::cartan;
namespace g=physis::geometry;
namespace m=cartan_models;
namespace sym=physis::symmetry;

void static_field(Suite& s) {
  const auto base=m::schwarzschild(1.);
  const g::Point<4> x{.5,5.,.7,.1};
  const auto f=c::frame(base,x);
  const auto k=g::curvature(base,x);
  const auto t=c::tides(k,f);
  const auto r=c::diagnose(t.free);
  const double l=1./125;
  s.check("radial stretching",t.radial[0][0]+2*l,1e-16);
  s.check("horizontal compression",t.radial[1][1]-l,1e-16);
  s.check("zero magnetic",error(t.free.magnetic),1e-16);
  s.check("no Ricci",error(t.radial,t.free.electric),1e-16);
  s.check("quadratic invariant",std::abs(r.quadratic-6*l*l),1e-17);
  s.check("Kretschmann",8.*r.quadratic.real()-g::kretschmann(k),1e-17);
  s.check("cubic invariant",std::abs(r.cubic+6*l*l*l),1e-18);
  s.check("density",r.density-1.5*l*l,1e-18);
  s.check("no flux",error(r.flux),1e-17);
  s.check("type D minimal polynomial",r.double_root_residual.value_or(1.),1e-14);
  s.check("type D repeated root",r.discriminant.value_or(1.),1e-14);

  for (double v : {.4,-.7,.85}) {
    auto h=c::comoving({0.,v,0.});
    const auto moved=c::tides(k,f,h);
    const auto z=c::diagnose(moved.free);
    s.check("trace free",z.stf_defect,1e-14);
    s.require("increased density",z.density>r.density);
    s.check("boost preserves quadratic invariant",std::abs(z.quadratic/r.quadratic-1.),1e-13);
    s.check("boost preserves cubic invariant",std::abs(z.cubic/r.cubic-1.),1e-12);
    s.require("type D velocity",z.projected_velocity.has_value());
    if (z.projected_velocity) {
      s.check("recover boost",error(*z.projected_velocity,{0.,-v,0.}),1e-13);
      const auto rest=c::tides(k,f,sym::multiply(h,c::comoving(*z.projected_velocity)));
      s.check("restores principal observation",error(rest.free.magnetic),1e-14);
    }
    using enum g::Index;
    const auto w=g::weyl(k);
    const auto coframe=sym::multiply(sym::lorentz_inverse(h),f.theta);
    s.check("reconstruction",error(c::reconstruct(moved.free),
      c::push<lower,lower,lower,lower>(coframe,w)),2e-15);
  }
  const auto radial=c::tides(k,f,c::comoving({.2,0.,0.}));
  s.check("radial family",error(c::diagnose(radial.free).flux),1e-16);
  s.require("reject non-orthonormal basis",rejects([&] {c::tides(k,unit<g::Tensor2<4>>());}));
  s.require("speed of light",rejects([] { c::comoving({.6,.8,0.}); }));
  s.require("bad tolerance",rejects([&] {c::diagnose(t.free,1.);}));
}

void rotating_field(Suite& s) {
  // Carter coframe outside r_+. Both E and H are nonzero.
  constexpr double a=.73;
  auto kerr=c::chart<4,1>([=]<class T>(const std::array<T,4>& x) {
    using std::sin; using std::cos; using std::sqrt;
    const T r=x[1], z=sin(x[2]), w=cos(x[2]);
    const T sigma=r*r+a*a*w*w, delta=r*r-2.*r+a*a;
    g::Matrix<T,4> h{};
    h[0][0]=sqrt(delta/sigma);
    h[0][3]=-a*z*z*h[0][0];
    h[1][1]=1./h[0][0]; h[2][2]=sqrt(sigma);
    h[3][0]=-a*z/h[2][2]; h[3][3]=(r*r+a*a)*z/h[2][2];
    return h;
  });
  const g::Point<4> x{.2,3.4,.9,.3};
  auto k=g::curvature(kerr,x);
  auto f=c::frame(kerr,x);
  auto t=c::tides(k,f);
  auto z=c::diagnose(t.free);
  auto lambda=1./std::pow(std::complex<double>(x[1],a*std::cos(x[2])),3);
  s.check("vacuum",error(k.Ricci),2e-15);
  s.check("Kerr real",t.free.electric[1][1]-lambda.real(),2e-16);
  s.check("Kerr imaginary",std::abs(t.free.magnetic[1][1])-std::abs(lambda.imag()),1e-16);
  s.check("Carter principal",error(z.flux),1e-17);
  const auto v=c::comoving({.23,.16,-.22});
  auto q=c::diagnose(c::tides(k,f,v).free);
  s.require("Kerr type D projection",q.projected_velocity.has_value());
  if (q.projected_velocity) {
    const auto b=sym::multiply(v,c::comoving(*q.projected_velocity));
    auto projected=c::diagnose(c::tides(k,f,b).free);
    s.check("minimum super-energy",projected.density-z.density,1e-16);
    s.check("projected principal",error(projected.flux),1e-16);
    s.check("projected radial plane latitude",b[2][0],1e-14);
    s.check("projected radial plane azimuth",b[3][0],1e-14);
  }
}

struct Wave {
  static constexpr std::size_t n=4;
  template <class T>
  g::Matrix<T,4> operator()(const std::array<T,4>& x) const {
    auto a=unit<g::Matrix<T,4>>();
    auto h=x[1]*x[1]-x[2]*x[2];
    a[0][0]=h-1.; a[3][3]=h+1.; a[0][3]=a[3][0]=-h;
    return a;
  }
};

void special(Suite& s) {
  const auto w=g::curvature(Wave{},{});
  auto t=c::tides(w,unit<g::Tensor2<4>>());
  auto z=c::diagnose(t.free);
  s.check("type N nonzero field",z.scale-1.,0.);
  s.check("nilpotent of order 2",z.square,0.);
  s.check("propagates toward positive z",z.flux[2]-z.density,0.);
  s.require("no principal rest",!z.projected_velocity && !z.discriminant);
  s.check("wave reconstruction",error(c::reconstruct(t.free),g::weyl(w)),0.);
  auto generic=c::diagnose(c::tides(g::curvature(m::anisotropic(),{}),
                           unit<g::Tensor2<4>>()).free);
  s.require("general type",generic.discriminant && *generic.discriminant>1e-4 &&
            !generic.projected_velocity);
  auto zero=c::diagnose({});
  s.require("vanishing field",zero.scale==0. && !zero.discriminant && !zero.projected_velocity);
  // Add a nilpotent symmetric 2x2 block to the repeated eigenvalue.
  c::WeylParts p{};
  p.electric[0][0]=2.; p.electric[2][2]=-2.;
  p.magnetic[0][1]=p.magnetic[1][0]=-1.;
  auto repeated=c::diagnose(p);
  s.require("type II discriminant",repeated.discriminant && *repeated.discriminant<1e-14);
  s.require("type II fails quadratic identity",repeated.double_root_residual &&
     *repeated.double_root_residual>.1 && !repeated.projected_velocity);
}
} // namespace
int main() {
  Suite s; static_field(s); rotating_field(s); special(s); return s.done();
}
