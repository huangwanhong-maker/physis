#include "cartan_models.hpp"

#include <physis/geometry/cartan_forms.hpp>
#include <physis/geometry/kahler.hpp>

#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>

namespace c = physis::geometry::cartan;
namespace g = physis::geometry;
namespace m = cartan_models;

template <class X>
void emit(const X& x) {
  if constexpr (requires { x.begin(); }) for (auto& v : x) emit(v);
  else if constexpr (requires { x.real(); }) { emit(x.real()); emit(x.imag()); }
  else std::cout << ' ' << x;
}

template <class... Values>
void record(const char* name, const Values&... values) {
  std::cout << name;
  (emit(values),...);
  std::cout << '\n';
}

double number(const std::string& s) {
  std::size_t n{};
  const double x = std::stod(s,&n);
  if (n!=s.size() || !(x>0) || !std::isfinite(x))
    throw std::invalid_argument("expected positive finite input");
  return x;
}

int main(int argc, char** argv) try {
  std::cout << std::setprecision(17);
  constexpr auto pi=std::numbers::pi;
  if (argc==3) {
    constexpr double light=299792458., year=365.25*86400., mas=180.*3600.*1000./pi;
    const double mu=number(argv[1]), radius=number(argv[2]);
    const auto r=m::circular(mu/(light*light),radius,8);
    const double period=2*pi*radius*std::sqrt(radius/mu);
    record("orbit",period,r.angle,r.exact,r.angle*mas*year/period,r.exact*mas*year/period,
           r.metric_defect,r.spin_defect);
    return 0;
  }
  if (argc!=1) throw std::invalid_argument("usage: example_physis_cartan [mu_m3_s2 radius_m]");
  for (auto steps : {4,8,16,32,64,128,256}) {
    const auto t=c::transport(m::sphere(),m::arc,0.,2.7,steps);
    record("sphere",steps,t.linear,t.developed(),t.metric_defect());
  }
  const auto chart=m::anisotropic();
  for (auto law : {c::Law::parallel,c::Law::fermi_walker}) {
    const auto t=c::transport(chart,m::accelerating,-.3,2.2,512,law);
    record(law==c::Law::parallel ? "parallel" : "gyroscope",t.linear,t.developed(),t.spin);
  }
  const auto f=c::structure(chart,{.31,-.27,.43,.11});
  const auto d=c::dirac(f,m::field);
  record("dirac",d.slash,d.squared,d.trace,d.curvature_term,f.scalar());
  const auto cp=c::positive_chart(g::kahler_metric<2>(g::FubiniStudy{1.}));
  const auto sphere=c::positive_chart([]{
    // Express the round S4 by a conformal coframe, then recover a coframe
    // from its metric to use the same route as for the Kähler potential.
    return c::chart<4>([]<class T>(const std::array<T,4>& x) {
      T s=1.;
      for (auto& a : x) s+=a*a;
      g::Matrix<T,4> h{};
      for (int i=0; i<4; ++i) h[i][i]=2./s;
      return h;
    });
  }());
  double a=0,b=0,u=0,v=0;
  for (double node : {-1./std::sqrt(3.),1./std::sqrt(3.)}) {
    const auto s=.5*(node+1);
    const auto w=.5*pi*pi*s/std::pow(1.-s,3);
    const g::Point<4> x{std::sqrt(s/(1.-s)),0.,0.,0.};
    const auto cp2=c::structure(cp,x);
    const auto s4=c::structure(sphere,x);
    a+=w*c::euler(cp2); b+=w*c::pontryagin(cp2);
    u+=w*c::euler(s4); v+=w*c::pontryagin(s4);
  }
  record("numbers",a,b,u,v);
} catch (const std::exception& e) {
  std::cerr << e.what() << '\n';
  return 1;
}
