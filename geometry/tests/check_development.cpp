#include <physis/geometry/development.hpp>

#include "../examples/cartan_models.hpp"
#include "cartan_cases.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <numbers>

namespace {
using namespace cartan_cases;
namespace c=physis::geometry::cartan;
namespace g=physis::geometry;
namespace m=cartan_models;
namespace sym=physis::symmetry;
constexpr double pi=std::numbers::pi;
constexpr auto fw=c::Law::fermi_walker;

void surfaces(Suite& s) {
  const auto sphere=c::chart<2>([]<class T>(const std::array<T,2>& x) {
    using std::sin;
    return g::Matrix<T,2>{{{2.,0.},{0.,2.*sin(x[0])}}};
  });
  auto circle=[]<class T>(T t){ return std::array<T,2>{.9,t}; };
  auto loop=c::transport(sphere,circle,0.,2*pi,1);
  const double angle=2*pi*(1-std::cos(.9));
  const auto expected=g::Tensor2<2>{{{std::cos(angle),-std::sin(angle)},
                                    {std::sin(angle),std::cos(angle)}}};
  s.check("sphere cap holonomy",error(loop.linear,expected),1e-14);
  s.check("sphere cap norm drift",loop.metric_defect(),2e-14);
  s.check("sphere circle development",error(loop.developed(),
    {-2*std::tan(.9)*(1-std::cos(angle)),-2*std::tan(.9)*std::sin(angle)}),3e-14);
  auto meridian=[]<class T>(T t){ return std::array<T,2>{t,.1}; };
  auto m=c::transport(sphere,meridian,.7,1.9,3);
  s.check("geodesic develops straight",error(m.developed(),{2.4,0.}),1e-15);
  auto backwards=c::transport(sphere,circle,2*pi,0.,1);
  s.check("reverse linear",error(loop.then(backwards).linear,unit<g::Tensor2<2>>()),2e-14);
  s.check("reverse affine",error(loop.then(backwards).offset),5e-14);
  const auto combined=c::transport(sphere,circle,0.,2.,1).then(c::transport(sphere,circle,2.,2*pi,1));
  s.check("composition order",error(combined.offset,loop.offset),3e-14);
  const auto g0=c::frame(sphere,{.9,0.});
  const auto g1=c::frame(sphere,{.9,2*pi});
  const auto p=loop.coordinates(g0,g1);
  s.check("covectors in a chart",error(c::push<g::Index::lower,g::Index::lower>(p,sphere(g0.x)),
                                       sphere(g1.x)),1e-13);

  // A rectangle detects the sign and normalization of torsion.
  const auto flat=c::chart<2>([]<class T>(const std::array<T,2>& x) {
    return g::Matrix<T,2>{{{1.,0.},{0.,1.+x[0]}}};
  },c::ParallelFrame{});
  c::Transport<2,0> result;
  std::array<g::Point<2>,5> corners{{{0.,0.},{.5,0.},{.5,.6},{0.,.6},{0.,0.}}};
  for (int k=0; k<4; ++k) {
    auto edge=[&]<class T>(T t) {
      return std::array<T,2>{corners[k][0]*(1.-t)+corners[k+1][0]*t,
                             corners[k][1]*(1.-t)+corners[k+1][1]*t};
    };
    result=result.then(c::transport(flat,edge,0.,1.,1));
  }
  s.check("flat torsion monodromy",error(result.linear,unit<g::Tensor2<2>>()),0.);
  s.check("torsion integrated over rectangle",error(result.developed(),{0.,.3}),2e-16);
  s.require("spacelike Fermi-Walker",rejects([&]{c::transport(sphere,circle,0.,1.,4,fw);}));
  s.require("zero steps",rejects([&]{c::transport(sphere,circle,0.,1.,0);}));
  s.require("step too small",rejects([&]{
    c::transport(sphere,circle,1.,std::nextafter(1.,2.),5);
  }));
}

void curved(Suite& s) {
  const auto sphere=m::sphere();
  double previous=1.;
  const g::Point<3> reference{-.11208800299294268,.4557030413675151,1.260800674611705};
  for (auto n : {8,16,32,64,128}) {
    const auto p=c::transport(sphere,m::arc,0.,2.7,n);
    const auto e=error(p.developed(),reference);
    s.check("orthogonal",p.metric_defect(),5e-14);
    s.require("fourth-order refinement",e*10<previous);
    previous=e;
  }
  const auto r=c::refine(sphere,m::arc,0.,2.7,{8,1024,1e-10,1e-10});
  s.require("refined path",r.converged && r.steps>32 && r.steps<=1024);
  s.check("refined endpoint",error(r.value.developed(),reference),4e-10);
  s.require("budget exhausted",!c::refine(sphere,m::arc,0.,2.7,{8,16,1e-13,1e-13}).converged);
  s.require("bad limits",rejects([&]{ c::refine(sphere,m::arc,0.,2.7,{10,18}); }));
  s.require("invalid tolerance",rejects([&]{ c::refine(sphere,m::arc,0.,2.7,{1,8,-1.}); }));
  const auto gauge=[]<class T>(const std::array<T,3>& x) {
    using std::sin; using std::cos;
    const auto a=x[0]+x[1]*x[2];
    return g::Matrix<T,3>{{{cos(a),-sin(a),0.},{sin(a),cos(a),0.},{0.,0.,1.}}};
  };
  const auto changed=c::chart<3>([&](const auto& x) {
    auto h=gauge(x);
    const auto z=sphere.coframe(x);
    for (auto& row : h) for (auto& a : row) a*=z[0][0];
    return h;
  });
  const auto z=c::transport(changed,m::arc,0.,2.7,256);
  const auto x=m::arc(0.), y=m::arc(2.7);
  s.check("gauge covariance of development",error(z.developed(),
           c::push<g::Index::upper>(gauge(x),r.value.developed())),1e-9);
  s.check("coordinate independence of gauge",error(
    z.coordinates(c::frame(changed,x),c::frame(changed,y)),
    r.value.coordinates(c::frame(sphere,x),c::frame(sphere,y))),2e-9);
}

void accelerated(Suite& s) {
  const auto flat=c::chart<4,1>([]<class T>(const std::array<T,4>&) {
    return unit<g::Matrix<T,4>>();
  });
  const auto hyperbola=[]<class T>(T t) {
    using std::exp;
    return std::array<T,4>{.5*(exp(t)-exp(-t)),.5*(exp(t)+exp(-t)),0.,0.};
  };
  const auto f=c::transport(flat,hyperbola,0.,1.2,100,fw);
  s.check("uniform acceleration boost",error(f.linear,sym::boost(1.2,{1.,0.,0.})),1e-13);
  s.check("comoving time axis",error(f.developed(),{1.2,0.,0.,0.}),3e-10);
  s.check("spin on accelerated path",f.spin_defect(),2e-13);
  const auto rate=[]<class T>(T t) {
    using std::cos; using std::sin;
    return std::array<T,4>{t,.6*cos(t),.6*sin(t),0.};
  };
  auto p=c::transport(flat,rate,0.,2*pi,1024,fw);
  auto b=c::comoving({0.,.6,0.});
  auto rest=sym::multiply(sym::lorentz_inverse(b),sym::multiply(p.linear,b));
  s.check("Thomas rotation",error(rest,sym::rotation({0.,0.,1.},-pi/2)),2e-10);
  s.check("Thomas proper time",error(p.developed(),{2*pi,0.,1.2*pi,0.}),6e-10);
  s.check("boost metric",p.metric_defect(),4e-13);
  s.check("Thomas spin",p.spin_defect(),5e-13);
  auto reparam=[&](auto t){ return rate(t+.15*t*(1.-t/(2*pi))); };
  auto q=c::transport(flat,reparam,0.,2*pi,1024,fw);
  s.check("non-affine parameter",error(q.linear,p.linear),2e-10);
  s.check("spin path reversal",error(p.then(c::transport(flat,rate,2*pi,0.,1024,fw)).spin,
          unit<c::SpinMatrix>()),3e-13);
  s.require("null path",rejects([&] {
    c::motion(flat,[]<class T>(T t){return std::array<T,4>{t,t,0.,0.};},0.,fw);
  }));
  s.require("invalid parameter",rejects([&] {
    c::motion(flat,rate,std::numeric_limits<double>::quiet_NaN());
  }));
  s.check("zero interval",error(c::transport(flat,rate,1.,1.,1).linear,unit<g::Tensor2<4>>()),0.);
  for (double r : {3.9,6.,9.,30.,1e8}) {
    auto z=m::circular(1.,r,8);
    s.check("circular geodesic",z.angle-z.exact,1e-14);
    s.check("orbit isometry",z.metric_defect,2e-13);
    s.check("orbit spin",z.spin_defect,2e-13);
  }
  s.require("circular photon orbit",rejects([] { m::circular(1.,3.,8); }));
}
} // namespace
int main() {
  Suite s; surfaces(s); curved(s); accelerated(s); return s.done();
}
