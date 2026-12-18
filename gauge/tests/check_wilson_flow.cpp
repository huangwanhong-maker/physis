#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/verification/check.hpp>
#include <morphe/topology/constructions.hpp>
#include <physis/gauge/wilson_flow.hpp>

namespace {
using namespace physis::gauge;
using namespace physis::symmetry;
namespace mt=morphe::topology;
using Field=GaugeField<SU2Group>;
using calx::verification::Suite;
constexpr double pi=std::numbers::pi;

template<class F> bool rejects(F f) {
  try { f(); } catch (const std::logic_error&) { return true; }
  return false;
}

void gradient(Suite& s, const CWComplex& x) {
  calx::random::Stream rng(2029,0,0,0);
  Field u({},x);
  u.randomise(rng);
  std::vector<double> w(x.faces.size());
  for (double& a : w) a=rng.uniform(.1,1.8);
  u.set_couplings(w);
  const auto z=wilson_force(u);
  double worst=0;
  constexpr double h=2e-6;
  for (std::size_t e=0; e<u.links().size(); ++e) for (int i=0; i<3; ++i) {
    const auto original=u.link(e);
    Vector3 axis{};
    axis[i]=1;
    u.set(e,rotation_su2(axis,h)*original);
    const double plus=u.action(1.);
    u.set(e,rotation_su2(axis,-h)*original);
    const double minus=u.action(1.);
    u.set(e,original);
    worst=std::max(worst,std::abs(z[e][i]+4*(plus-minus)/(2*h)));
  }
  s.check("weighted Wilson derivative in every left generator",worst,2e-8);
}

void scalar(Suite& s) {
  const auto x=mt::product(mt::interval(1),mt::interval(1));
  Field u({},x);
  for (std::size_t e=1; e<u.links().size(); ++e) u.freeze(e,SU2{});
  u.set_couplings({1.4});
  const double theta=.7;
  u.set(0,{std::cos(theta),0,0,std::sin(theta)});
  const double time=.58;
  const double exact=2*std::atan(std::exp(-1.4*time)*std::tan(theta/2));
  auto estimate=[&](int steps){
    auto v=u;
    wilson_flow(v,time,steps);
    return std::atan2(v.link(0).a3,v.link(0).a0)-exact;
  };
  s.check("one free link exact solution",estimate(64),1e-7);
  s.check("third-order convergence",estimate(32)/estimate(64)-8,.35);
  wilson_flow(u,time,32);
  bool unchanged=true;
  for (std::size_t e=1; e<u.links().size(); ++e) unchanged &= (u.link(e)-SU2{}).norm()==0;
  s.require("frozen links held exactly",unchanged);
  s.require("reject zero steps",rejects([&]{ wilson_flow(u,time,0); }));
  s.require("reject negative time",rejects([&]{ wilson_flow(u,-time,10); }));
  s.require("reject incorrect geometry",rejects([&]{ clover(u,{2,2,2,2}); }));
  u.set(0,{1,1,0,0});
  s.require("reject nonunit link",rejects([&]{ wilson_force(u); }));
}

void covariance(Suite& s) {
  const auto x=mt::torus_lattice({2,3,2,2});
  constexpr std::array<std::size_t,4> shape{2,3,2,2};
  Field u({},x);
  calx::random::Stream rng(903,0,0,0);
  std::vector<SU2> g(x.vertices);
  for (auto& r : g) r=haar_su2(rng);
  u.transform(g);
  s.check("pure gauge curvature",clover(u,shape).mean_energy,1e-26);
  u.randomise(rng);
  u.freeze(0,u.link(0));
  auto v=u;
  v.transform(g);
  double last=u.action(1), worst=0;
  const double initial=last;
  for (int i=0; i<12; ++i) {
    wilson_flow(u,.02,1);
    worst=std::max(worst,u.action(1)-last);
    last=u.action(1);
  }
  s.require("decreasing action at refined step",last<.65*initial && worst==0);
  wilson_flow(v,.24,12);
  const auto a=clover(u,shape), b=clover(v,shape);
  s.check("clover energy invariant",a.mean_energy-b.mean_energy,1e-13);
  s.check("clover charge invariant",a.charge-b.charge,1e-13);
  s.require("nonzero rough charge",std::abs(a.charge)>1e-7);
  worst=0;
  for (std::size_t i=0; i<x.vertices; ++i) for (int k=0; k<6; ++k) {
    const auto f=a.sites[i].tensor[k], h=b.sites[i].tensor[k];
    const auto diff=g[i]*SU2{0,f[0],f[1],f[2]}*g[i].inverse()-SU2{0,h[0],h[1],h[2]};
    worst=std::max(worst,diff.norm());
  }
  s.check("local clover adjoint covariance",worst,2e-13);
  u.transform(g);
  worst=0;
  double defect=0;
  for (std::size_t e=0; e<x.edges.size(); ++e) {
    worst=std::max(worst,(v.link(e)-u.link(e)).norm());
    defect=std::max(defect,std::abs(v.link(e).norm()-1));
  }
  s.check("flow commutes with local gauge rotations",worst,2e-13);
  s.check("SU(2) norm",defect,2e-15);
}

std::array<int,4> coords(std::size_t x, int n) {
  std::array<int,4> row{};
  for (int i=3; i>=0; --i) {row[i]=static_cast<int>(x%n); x/=n;}
  return row;
}
int axis(const CWComplex& x, std::size_t e, int n) {
  const auto a=coords(x.edges[e][0],n), b=coords(x.edges[e][1],n);
  for (int i=0; i<4; ++i) if (a[i]!=b[i]) return i;
  throw std::logic_error("expected single-axis edge");
}

void external(Suite& s) {
  // Independent complex-matrix evolution using scipy.integrate.solve_ivp
  // (DOP853, rtol 1e-13, atol 1e-14), see wilson_flow.md.
  const auto x=mt::torus_lattice({2,2,2,2});
  Field u({},x);
  const double z=-.4/std::sqrt(3.);
  const std::array<Vector3,4> angle{{{-.6,0,0},{0,-.8,0},{0,0,-1},{z,z,z}}};
  for (std::size_t e=0; e<x.edges.size(); ++e) u.set(e,exp_su2(angle[axis(x,e,2)]));
  wilson_flow(u,.32,256);
  s.check("noncommuting matrix flow vs DOP853, plaquette",u.mean_plaquette()-.9911866942582883,2e-10);
  s.check("noncommuting matrix flow vs DOP853, clover",clover(u,{2,2,2,2}).mean_energy-.17131878148980628,5e-9);
}

double flux(Suite& s, std::size_t n, int sign) {
  const auto x=mt::torus_lattice({n,n,n,n});
  const double phi=2*pi/(n*n);
  Field u({},x);
  for (std::size_t e=0; e<x.edges.size(); ++e) {
    const auto r=coords(x.edges[e][0],n);
    const int j=axis(x,e,n);
    double phase=0;
    if (j%2==0) phase=-phi*r[j+1];
    else if (r[j]==static_cast<int>(n)-1) phase=phi*n*r[j-1];
    if (j>=2) phase*=sign;
    u.set(e,{std::cos(phase),0,0,std::sin(phase)});
  }
  double largest=0;
  for (const auto& f : wilson_force(u)) for (double v : f) largest=std::max(largest,std::abs(v));
  s.check("uniform flux is stationary",largest,1e-13);
  const auto c=clover(u,{n,n,n,n});
  const double expected=2*sign*std::pow(std::sin(phi)/phi,2);
  s.check("signed clover charge on a flux torus",c.charge-expected,1e-12);
  s.check("self-duality bound saturated",x.vertices*c.mean_energy-8*pi*pi*std::abs(c.charge),2e-12);
  return std::abs(c.charge-2*sign);
}
}  // namespace

int main() {
  Suite s;
  gradient(s,mt::polygon_complex("abAB"));
  gradient(s,mt::torus_lattice({3,3}));
  scalar(s);
  covariance(s);
  external(s);
  const double coarse=flux(s,3,1), fine=flux(s,6,-1);
  s.check("fixed-flux charge approaches integer at fourth order",coarse/fine-16,1.1);
  return s.done();
}
