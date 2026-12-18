#include <physis/geometry/spin_connection.hpp>

#include "../examples/cartan_models.hpp"
#include "cartan_cases.hpp"

#include <array>
#include <complex>
#include <numbers>

namespace {
using namespace cartan_cases;
namespace c=physis::geometry::cartan;
namespace g=physis::geometry;
namespace m=cartan_models;
namespace sym=physis::symmetry;

void representations(Suite& s) {
  const c::Spinor z{{{1.,.2},{-.2,-.3},{.3,.4},{.7,.6}}};
  const g::Point<4> x{1.,-3.,.2,-.1};
  const g::Point<4> y{.1,-.7,2.,.1};
  auto xy=c::clifford(x,c::clifford(y,z));
  const auto yx=c::clifford(y,c::clifford(x,z));
  for (int i=0; i<4; ++i) xy[i]+=yx[i];
  s.check("Clifford anticommutator",error(xy,z,2.*c::inner<4,1>(x,y)),1e-15);
  s.check("timelike Clifford square",error(c::clifford({1.,0.,0.,0.},
          c::clifford({1.,0.,0.,0.},z)),z,-1),0.);
  const auto j=c::current(z);
  s.require("future causal",j[0]>0. && c::inner<4,1>(j,j)<0.);
  const auto j0=c::current({1.,2.,0.,0.});
  s.check("Weyl current null",c::inner<4,1>(j0,j0),0.);

  const auto id=unit<c::SpinMatrix>();
  for (int k=0; k<3; ++k) {
    sym::Vector3 axis{};
    axis[k]=1.;
    g::Tensor2<4> a{},b{};
    a[0][k+1]=a[k+1][0]=.43;
    b[(k+2)%3+1][(k+1)%3+1]=.61;
    b[(k+1)%3+1][(k+2)%3+1]=-.61;
    s.check("pure boost",error(sym::cover(c::spin_exponential(a)),sym::boost(.43,axis)),1e-15);
    s.check("pure rotation",error(c::spin_exponential(b),sym::rotation_su2(axis,.61).matrix()),1e-15);
    b[(k+2)%3+1][(k+1)%3+1]=2.*std::numbers::pi;
    b[(k+1)%3+1][(k+2)%3+1]=-2.*std::numbers::pi;
    s.check("2 pi sign",error(c::spin_exponential(b),id,-1.),2e-15);
    s.check("4 pi closes",error(sym::multiply(c::spin_exponential(b),c::spin_exponential(b)),id),2e-15);
  }
  g::Tensor2<4> w{{{0.,.2,-.1,.4},{.2,0.,.3,.5},{-.1,-.3,0.,.1},{.4,-.5,-.1,0.}}};
  const auto a=c::spin_exponential(w);
  const auto l=sym::cover(a);
  const auto transformed=c::spin_action(a,z);
  s.check("boosted vector current",error(c::current(transformed),c::push<g::Index::upper>(l,j)),2e-15);
  s.check("spin covariance",error(c::spin_action(a,c::clifford(x,z)),
          c::clifford(c::push<g::Index::upper>(l,x),transformed)),3e-15);
  auto comm=c::spin_derivation(c::lift(w),c::clifford(x,z));
  const auto other=c::clifford(x,c::spin_derivation(c::lift(w),z));
  for (int i=0; i<4; ++i) comm[i]-=other[i];
  s.check("infinitesimal covariance",error(comm,c::clifford(c::push<g::Index::upper>(w,x),z)),1e-15);
  g::Tensor2<4> nil{};
  nil[1][0]=nil[0][1]=nil[2][1]=1.; nil[1][2]=-1.;
  auto unit_plus=c::lift(nil);
  unit_plus[0][0]+=1.; unit_plus[1][1]+=1.;
  s.check("null rotation",error(c::spin_exponential(nil),unit_plus),0.);
  w[0][1]=-.2;
  s.require("non-Lorentz generator",rejects([&] { c::lift(w); }));
  s.require("invalid determinant",rejects([&] { c::spin_action({},z); }));
}

void field(Suite& s) {
  const g::Point<4> x{.31,-.27,.43,.11};
  const auto c0=c::structure(m::anisotropic(),x);
  auto a=c::dirac(c0,m::field);
  s.check("Bianchi I scalar",c0.scalar()-.1188,2e-16);
  s.check("local curvature",error(a.curvature_term,a.value,-c0.scalar()/4),1e-16);
  for (int i=0; i<4; ++i) a.squared[i]-=a.trace[i];
  s.check("Lorentzian Lichnerowicz identity",error(a.squared,a.curvature_term),2e-15);
  const c::Spinor symbolic{{{-1.741915051645779,.408995035587265},{.076162029996255,-.9898},
      {.4776302503326244,.4106031926223674},{-.5744041237028924,-.2819461131910105}}};
  s.check("symbolic slash",error(a.slash,symbolic),1e-14);
  auto check_commutator=[&](const auto& f) {
    const auto b=c::dirac(f,m::field);
    const auto gamma=f.connection();
    for (int i=0; i<4; ++i)
      for (int j=i+1; j<4; ++j) {
        auto rhs=c::spin_derivation(c::lift(f.curvature[i][j]),b.value);
        for (int k=0; k<4; ++k) {
          rhs[k]+=b.second[j][i][k];
          for (int l=0; l<4; ++l) rhs[k]-=(gamma[l][i][j]-gamma[l][j][i])*b.first[l][k];
        }
        s.check("torsion-corrected spin commutator",error(b.second[i][j],rhs),5e-16);
      }
  };
  check_commutator(c0);
  const auto c1=c::structure(c::chart<4,1>(m::anisotropic().coframe,c::ParallelFrame{}),x);
  check_commutator(c1);
  const auto b=c::dirac(c1,m::field);
  s.check("zero curvature action",error(b.curvature_term),0.);
  s.require("torsion changes square",error(b.trace,b.squared)>.01);
  auto bad=[](const auto& x) {
    auto p=m::field(x);
    p[0][1]=1./x[1]; return p;
  };
  s.require("nonfinite field",rejects([&] { c::dirac(c::structure(m::anisotropic(),{}),bad); }));
}
}
int main() {
  Suite s; representations(s); field(s); return s.done();
}
