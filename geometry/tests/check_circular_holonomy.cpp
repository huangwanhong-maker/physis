#include <physis/geometry/development.hpp>

#include "cartan_cases.hpp"

#include <array>
#include <cmath>
#include <numbers>

// Furtado et al., arXiv:2611.00568, (12), (19), (26)-(28), (32).
// Som-Raychaudhuri in units of inverse vorticity. Signature reversed as
// a whole from the paper, so the mixed connection and maps are unchanged.
namespace {
using namespace cartan_cases;
namespace c=physis::geometry::cartan;
namespace g=physis::geometry;
constexpr double pi=std::numbers::pi;
auto model=c::chart<4,1>([]<class T>(const std::array<T,4>& x) {
  auto f=unit<g::Matrix<T,4>>();
  f[0][2]=x[1]*x[1];
  f[2][2]=x[1];
  return f;
});

void loops(Suite& s, double x) {
  auto path=[=]<class T>(T phi) { return std::array<T,4>{0.,x,phi,0.}; };
  const auto p=c::transport(model,path,0.,2*pi,3);
  const auto h=c::motion(model,path,0.);
  const double d=(x*x-x-1)*(x*x+x-1);
  const double y=std::sqrt(std::abs(d));
  const auto trace=[](const auto& a){
    auto z=a[0][0];
    for (std::size_t i=1; i<a.size(); ++i) z+=a[i][i];
    return z;
  };
  const auto a=h.generator;
  const auto aa=physis::symmetry::multiply(a,a);
  s.check("generator invariant",-.5*trace(aa)-d,4e-15);
  const double f=d>=0 ? std::cos(pi*y) : std::cosh(pi*y);
  s.check("Weyl trace",std::abs(trace(p.spin)-2*f)/(1+std::abs(f)),3e-13);
  s.check("vector trace",std::abs(trace(p.linear)-4*f*f)/(1+f*f),2e-11);
  const double sine=d>=0 ? std::sin(pi*y) : std::sinh(pi*y);
  const double u=y==0 ? 2*pi : 2*f*sine/y;
  const double v=y==0 ? 2*pi*pi : 2*(sine/y)*(sine/y);
  auto expected=unit<g::Tensor2<4>>();
  for (int i=0; i<4; ++i)
    for (int j=0; j<4; ++j) expected[i][j]+=u*a[i][j]+v*aa[i][j];
  s.check("closed-form monodromy",error(expected,p.linear)/(1+error(expected)),2e-11);
  s.check("lift covers vector path",p.spin_defect()/(1+error(expected)),2e-11);
  if (std::abs(d)<1e-13) s.require("nontrivial parabolic",error(p.linear,unit<g::Tensor2<4>>())>3.);
  if (x==std::sqrt(3.)) {
    s.check("vector returns",error(p.linear,unit<g::Tensor2<4>>()),1e-11);
    s.check("spinor reverses",error(p.spin,unit<c::SpinMatrix>(),-1.),2e-13);
  }
  if (x<=1) {
    s.require("no gyroscope on nontimelike circle",rejects([&]{
      c::transport(model,path,0.,2*pi,1,c::Law::fermi_walker);
    }));
    return;
  }
  const double theta=x*x*x/std::sqrt(x*x-1);
  const auto gyro=c::transport(model,path,0.,2*pi,8,c::Law::fermi_walker);
  s.check("gyro rotates in rest space",trace(gyro.linear)-2.-2.*std::cos(2*pi*theta),3e-12);
  s.check("velocity invariant",error(gyro.carry<g::Index::upper>(h.velocity),h.velocity),2e-12);
  s.check("gyro spin",std::abs(trace(gyro.spin)-2.*std::cos(pi*theta)),2e-12);
}
}
int main() {
  Suite s;
  const auto phi=(1.+std::sqrt(5.))/2.;
  for (double r : {.4, 1./phi, .8, 1., std::sqrt(1.5), phi, std::sqrt(3.), 1.85}) loops(s,r);
  return s.done();
}
