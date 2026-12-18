#include <physis/continuum/vlasov_poisson.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <vector>

namespace {
using namespace physis::continuum::kinetic;
using calx::verification::Suite;
using C=std::complex<double>;
constexpr double pi=std::numbers::pi;
constexpr std::array warm{Maxwellian{1.,0.,1.}};
constexpr std::array beams{Maxwellian{.5,-1.,.2},Maxwellian{.5,1.,.2}};
constexpr C landau{1.415661888604536,-.1533594669096048};
constexpr double jeans=.6872019251127942, two_stream=.3199435093519574;

template<class F> bool rejects(F f) {
  try { f(); } catch (const std::exception&) { return true; }
  return false;
}

double worst(std::span<const double> a,std::span<const double> b) {
  if (a.size()!=b.size()) throw std::runtime_error("inconsistent test dimensions");
  double error=0;
  for (std::size_t j=0; j<a.size(); ++j) error=std::max(error,std::abs(a[j]-b[j]));
  return error;
}

void dispersion(Suite& s) {
  // Roots from the independent SciPy Faddeeva function, see guide.
  s.check("Landau pole",std::abs(dispersion_mode(.5,1,warm,{1.3,-.2}).omega-landau),2e-12);
  s.check("Jeans growth",std::abs(dispersion_mode(.5,-1,warm,{0,.7}).omega-C(0,jeans)),2e-12);
  s.check("two-stream instability",std::abs(dispersion_mode(.5,1,beams,{0,.3}).omega-C(0,two_stream)),2e-12);
  s.check("Jeans threshold",std::abs(response(1.,0.,-1.,warm).value),1e-14);
  // Independent SciPy wofz references in every quadrant and at the switch.
  struct Point { C z, f, df; };
  constexpr Point refs[]{
    {{7.99,.04},{-.00802308468731261,8.233318171463853e-5},{.002058107060072867,-3.1956605532883686e-5}},
    {{-7.99,-.04},{-.00802308468731261,8.233318171463853e-5},{-.002058107060072867,3.1956605532883686e-5}},
    {{0,7.99},{.007654881084752985,0},{0,.0018733881148647047}},
    {{0,-6},{9.169750749395606e16,0},{0,1.1156530078431322e18}},
    {{5.5,-5.7},{212.2322867255422,156.5906415497047},{-4115.397569972157,729.8689676789236}},
    {{1.4,-.01},{-.2855853182092367,.35083832568431506},{-.1273961545695942,-.7440317733560544}},
    {{-1.2,3.1},{.03235720089980221,-.02533755263686488},{.018539564023266758,.012792218171922609}},
    {{8.,0.},{-.008003179320854148,2.2741446312617105e-27},{.002050471718559599,-3.6102046021279653e-26}}};
  double max_value=0,max_slope=0;
  for (const auto& p : refs) {
    const auto result=detail::bracket(p.z);
    max_value=std::max(max_value,std::abs(result.value-p.f)/(1.+std::abs(p.f)));
    max_slope=std::max(max_slope,std::abs(result.derivative-p.df)/(1.+std::abs(p.df)));
  }
  s.check("analytic continuation, SciPy",max_value,3e-14);
  s.check("analytic slope near the asymptotic switch",max_slope,4e-13);
  s.check("exponentially small Landau residue on the real axis",
          detail::bracket({7.999,0}).value.imag()/2.3105324311043986e-27-1.,3e-14);
  const auto fast=dispersion_mode(.064,1,warm,{1.01,0.});
  s.check("large-phase-speed asymptotics",fast.omega.real()-1.006176110583552,2e-12);
  const auto cold=response(.5,1.2,1.,std::array{Maxwellian{1.,0.,1e-8}});
  s.check("cold limit without subtractive cancellation",std::abs(cold.value-(1.-1./1.44)),1e-14);
  const auto shifted=std::array{Maxwellian{1.,-1.7,1.}};
  s.check("Doppler shift",std::abs(response(.5,landau-.85,1.,shifted).value),1e-12);
  constexpr C z{1.27,-.15};
  constexpr double h=1e-5;
  const auto slope=(response(.5,z+h,1.,warm).value-response(.5,z-h,1.,warm).value)/(2*h);
  s.check("complex dielectric slope vs finite difference",std::abs(response(.5,z,1.,warm).derivative-slope),1e-8);
}

void fields_and_streaming(Suite& s) {
  constexpr double length=4*pi;
  VlasovPoisson free(15,33,length,3.,0.);
  const auto shape=[](double x,double v) {return 1.+.12*std::cos(x-.8*v)+.31*std::sin(1.5*x+v);};
  auto f=free.sample(shape);
  constexpr double time=7.3;
  const auto expected=free.sample([&](double x,double v){return shape(x-v*time,v);});
  free.advance(f,time);
  s.check("arbitrary-distance free streaming",worst(f,expected),1e-13);

  VlasovPoisson plasma(16,32,length,4.,1.);
  const auto rho=plasma.sample([](double x,double){return (1.+.1*std::cos(.5*x))/8;});
  const auto field=plasma.field(rho);
  const auto gravity=VlasovPoisson(16,32,length,4.,-1.).field(rho);
  double err=0;
  for (std::size_t i=0; i<plasma.nx(); ++i) {
    const double x=plasma.position(i);
    err=std::max({err,std::abs(field.acceleration[i]-.2*std::sin(.5*x)),
                  std::abs(field.potential[i]-.4*std::cos(.5*x)),
                  std::abs(field.acceleration[i]+gravity.acceleration[i])});
  }
  s.check("Poisson sign and magnitude, both couplings",err,2e-15);
  s.check("Fourier convention",std::abs(field.modes[1]-.05),1e-14);
  s.check("zero-mean background",field.mean_density-1.,1e-14);
  s.check("potential energy",plasma.budget(rho).potential-.01*length,1e-14);
  const auto edge=plasma.field(plasma.sample([](double x,double){return (1.+.2*std::cos(4*x))/8;}));
  s.check("reports omitted even-grid Nyquist density",edge.discarded_nyquist-.2,1e-14);
  s.check("Nyquist cosine produces no resolved derivative",
          worst(edge.acceleration,std::vector<double>(plasma.nx())),1e-14);

  VlasovPoisson odd(15,31,length,4.,1.);
  auto g=odd.perturbed(warm,1,.21);
  const auto original=g;
  const auto before=odd.budget(g);
  odd.advance(g,.11,8);
  const auto after=odd.budget(g);
  s.check("odd-grid quadratic Casimir",after.l2_squared/before.l2_squared-1.,1e-12);
  odd.advance(g,-.11,8);
  s.check("reversible spectral shears on odd grids",worst(g,original),1e-12);
}

double damping_error(int steps_per_unit) {
  const VlasovPoisson mesh(16,128,4*pi,8,1.);
  constexpr double amplitude=1e-4;
  auto f=mesh.perturbed(warm,1,amplitude);
  // Linearised values at t=4,8,12,16 from independent Gauss-Hermite
  // quadrature and a dense matrix exponential on the full velocity line.
  constexpr std::array exact{.1615686298983584,-.04420106596719968,-.08592765981691833,-.06274381471946834};
  double error=0;
  for (const auto reference : exact) {
    mesh.advance(f,1./steps_per_unit,4*steps_per_unit);
    const auto signal=2.*mesh.field(f).modes[1]/amplitude;
    error=std::max(error,std::abs(signal-reference));
  }
  return error;
}

double growth(int g,double sigma,std::span<const Maxwellian> populations) {
  // Seed a growing eigenfunction of the linearised equation. An arbitrary
  // cosine on both beams would excite additional oscillatory modes.
  constexpr double eps=1e-6,k=.5;
  const VlasovPoisson mesh(16,128,4*pi,g==1 ? 4. : 8.,g);
  auto f=mesh.sample([&](double x,double v) {
    double value=0,derivative=0;
    for (const auto& p : populations) {
      const double w=(v-p.drift)/p.sigma, base=p.density*std::exp(-.5*w*w)/p.sigma/std::sqrt(2*pi);
      value+=base;
      derivative-=base*w/p.sigma;
    }
    return value+eps*std::real(std::polar(1.,k*x)*(g*derivative/k)/C(k*v,-sigma));
  });
  const auto initial=mesh.field(f).modes[1];
  mesh.advance(f,.05,80);
  return std::log(std::abs(mesh.field(f).modes[1]/initial))/4.;
}

void convergence(Suite& s) {
  const auto a=damping_error(10),b=damping_error(20);
  s.check("finite-time Landau response vs linear reference",b,2e-4);
  s.check("Landau splitting error ratio",a/b-4.,.025);
  s.check("simulated Jeans growth",growth(-1,jeans,warm)-jeans,1e-4);
  s.check("simulated two-stream growth",growth(1,two_stream,beams)-two_stream,5e-5);
  const VlasovPoisson mesh(32,128,4*pi,8.,1.);
  auto fine=mesh.perturbed(warm,1,.23),coarse=fine;
  const auto first=mesh.budget(fine);
  mesh.advance(coarse,.1,40);
  mesh.advance(fine,.05,80);
  const auto last=mesh.budget(fine);
  s.check("nonlinear mass conservation",last.mass/first.mass-1.,1e-13);
  s.check("nonlinear momentum conservation",last.momentum-first.momentum,1e-11);
  const auto e=last.total_energy()-first.total_energy();
  s.check("nonlinear energy error ratio",(mesh.budget(coarse).total_energy()-first.total_energy())/e-4.,.02);
  s.check("outer velocity tails",last.tail_fraction,1e-12);
  s.require("underresolved velocity box detected",VlasovPoisson(32,128,4*pi,1.,1.).budget(
            VlasovPoisson(32,128,4*pi,1.,1.).perturbed(warm,1,0.)).tail_fraction>.01);
}

void guards(Suite& s) {
  const VlasovPoisson mesh(16,64,4*pi,8.,1.);
  auto f=mesh.perturbed(warm,1,.1);
  s.require("reject zero thermal width",rejects([&]{response(.5,1.,1.,std::array{Maxwellian{1.,0.,0.}});}));
  s.require("reject failed dispersion search",rejects([&]{dispersion_mode(.5,1.,warm,{1.,0.},1e-14,1);}));
  s.require("reject Nyquist perturbation",rejects([&]{mesh.perturbed(warm,8,.1);}));
  s.require("reject invalid dimensions",rejects([&]{VlasovPoisson bad(std::numeric_limits<std::size_t>::max(),8,1.,1.,1.);}));
  s.require("reject zero step",rejects([&]{mesh.advance(f,0.);}));
  f.back()=std::numeric_limits<double>::quiet_NaN();
  s.require("reject nonfinite distribution",rejects([&]{mesh.advance(f,.1);}));
}
}  // namespace

int main() {
  Suite s;
  dispersion(s);
  fields_and_streaming(s);
  convergence(s);
  guards(s);
  return s.done();
}
