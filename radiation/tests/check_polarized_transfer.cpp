#include <physis/radiation/polarized_transfer.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace {
using namespace physis::radiation;
using calx::verification::Suite;
constexpr double pi=std::numbers::pi;

template<class F> bool rejects(F f) {
  try { f(); } catch (const std::exception&) { return true; }
  return false;
}

double error(Stokes a,Stokes b) {
  return std::max({std::abs(a.I-b.I),std::abs(a.Q-b.Q),std::abs(a.U-b.U),std::abs(a.V-b.V)});
}

void propagation(Suite& s) {
  const Stokes incident{2.,-.5,.2,.7};
  s.check("vacuum preserves observer intensity across shifts",
          error(through(incident,{10.,.012,1.2},{}),incident),1e-14);
  const RaySegment slab{.73,1.2,.61};
  const auto thin=through({},slab,{{1.,.6,0.,.2}});
  const double amplitude=slab.length_m*std::pow(slab.g,3);
  s.check("optically thin g cubed and double-angle screen rotation",error(thin,
          {amplitude,.6*amplitude*std::cos(1.22),.6*amplitude*std::sin(1.22),.2*amplitude}),2e-15);
  const auto screen=through(incident,slab,{{},{.45}});
  s.check("redshift leaves scalar optical depth local",screen.I/incident.I-std::exp(-.45*.73),2e-15);
  const auto moving=affine_segment({-1.,1.,0.,0.},{1.25,.75,0.,0.},1.,4.);
  s.check("forward Doppler shift for speed 0.6 c",moving.g-2.,1e-14);
  s.check("moving proper path length",moving.length_m-2.,1e-14);
  const auto scaled=affine_segment({-3.,3.,0.,0.},{1.25,.75,0.,0.},3.,4./3);
  s.check("affine parameter invariance",error(through({},moving,{{.7},{.3}}),
          through({},scaled,{{.7},{.3}})),1e-14);
  const double lapse=std::sqrt(1.-2./6.);
  const auto static_shell=affine_segment({-1.,1/(lapse*lapse),0.,0.},{1/lapse,0.,0.,0.},1.,2.);
  s.check("Schwarzschild static shell redshift",static_shell.g-lapse,1e-14);
  s.check("Schwarzschild proper length",static_shell.length_m-2/lapse,1e-14);
  constexpr double frequency=2.3e11,temperature=38.;
  const auto black=polarized_transfer(frequency,std::array{static_shell},[&](std::size_t,double local) {
    return thermal_coefficients(local,temperature,{40.});
  });
  s.check("redshifted black body",black.observed.I/planck_frequency(frequency,lapse*temperature)-1.,3e-14);
  s.check("integrated optical depth",black.optical_depth-80/lapse,2e-14);
  const auto eq=thermal_coefficients(frequency/slab.g,temperature,{.37,.1,-.05,.03},{.7,.2,-.9});
  const Stokes lte{planck_frequency(frequency,temperature*slab.g)};
  s.check("Kirchhoff equilibrium in dichroic rotating medium",error(through(lte,slab,eq),lte)/lte.I,1e-13);
}

void polarization(Suite& s) {
  constexpr RaySegment unit{1.};
  const PolarizedCoefficients rotation{{},{},{0.,0.,pi/2}};
  const PolarizedCoefficients convert{{},{},{pi/2,0.,0.}};
  const Stokes linear{1.,1.};
  const auto u=through(linear,unit,rotation);
  s.check("positive rotation maps Q to U",error(u,{1.,0.,1.}),1e-14);
  s.check("EVPA half angle",u.evpa()-pi/4,1e-14);
  const auto v=through(u,unit,convert);
  s.check("Faraday conversion maps U to V",error(v,{1.,0.,0.,1.}),1e-14);
  const auto reversed=through(through(linear,unit,convert),unit,rotation);
  s.require("noncommuting screens retain path order",error(reversed,v)>.9);
  const auto thick=through({1.,.2,-.5,.3},{1e6},{{},{},{.7,-.4,.9}});
  s.check("strong Faraday rotation preserves polarized intensity",thick.polarized()-std::sqrt(.38),1e-13);
  const auto internal=through({},{3.},{{1.,.7},{},{0.,0.,.9}});
  s.check("uniform emitting slab depolarisation",internal.linear()/internal.I-.7*std::sin(1.35)/1.35,2e-14);
  s.check("uniform slab EVPA",internal.evpa()-.675,2e-14);
  const auto weak=through({},unit,{{1.,.8},{},{0.,0.,1e-12}});
  s.check("small rotation mixed into emission",weak.U/4e-13-1.,1e-13);

  // ipole section 4.2 source test 2. Add decoupled I to make a physical
  // emissivity. Independent DOP853 reference for the Q/U/V equations.
  const auto source=through({},{2.},{{1.,.1,.1,.1},{},{10.,0.,-4.}});
  s.check("ipole emission and rotation test vs DOP853",error(source,
          {2.,.11195242876927622,-.01889121611109179,-.02011892807680946}),2e-13);
  const double pc=3.0856775814913673e16, hz=physis::units::si::speed_of_light;
  const auto faraday=polarized_transfer(hz,std::array{RaySegment{pc}},[](std::size_t,double local) {
    return PolarizedCoefficients{{},{},{0.,0.,cold_faraday_v(local,1e6,1e-10)}};
  },linear);
  s.check("one parsec, one microgauss, one electron per cubic cm",faraday.observed.evpa()-.8119011614,1e-8);
  s.check("rotation-depth sign and scale",faraday.rotation_depth-2*faraday.observed.evpa(),1e-13);
  const double shifted=pc*cold_faraday_v(2*hz,1e6,1e-10);
  s.check("redshift reduces local wavelength squared",shifted/faraday.rotation_depth-.25,1e-14);
}

void synchrotron(Suite& s) {
  const auto coeff=power_law_synchrotron(1e9,1e9,3.,2.,1.);
  const auto thin=through({},{1e-10},coeff);
  const auto thick=through({},{1000.},coeff);
  s.check("thin synchrotron polarization",thin.Q/thin.I-.75,1e-10);
  s.check("thick polarization flips EVPA by 90 degrees",thick.Q/thick.I+3./31,1e-14);
  const auto other=power_law_synchrotron(2e9,1e9,3.,2.,1.);
  s.check("self-absorbed spectral index",std::log2(through({},{1e5},other).I/thick.I)-2.5,1e-13);
  const auto polarizer=through({1.},{1e19,1.,.31},{{},{1.,1.}});
  s.check("exactly transparent mode of a rotated thick polarizer",
          error(polarizer,{.5,-.5*std::cos(.62),-.5*std::sin(.62),0.}),1e-14);
}

RaySegment segment_at(double x,double length) {
  return {length,.73+.2*std::sin(1.1*x),.4*std::cos(1.7*x)-.23*x};
}
PolarizedCoefficients profile(double x,double hz) {
  const double r=hz/2.3e11;
  const double j=std::pow(r,-.65)*(1+.2*std::cos(2*x)), a=std::pow(r,-2.2);
  return {{.7*j,.23*j,-.08*j,.02*j},{.35*a,.11*a,.02*a,-.015*a},{.27/r/r,-.19/r/r,(1.2+.1*x)/r/r}};
}
void independent(Suite& s) {
  const Stokes input{1.2,-.33,.17,.04};
  const auto slab=segment_at(.83,1.7);
  const auto coeff=profile(.83,2.3e11/slab.g);
  const auto fixed=through(input,slab,coeff);
  s.check("fully coupled constant slab vs DOP853",error(fixed,
          {1.3891453282056714,.00632718859994791,-.2734541594680735,-.02267257471043813}),1e-13);
  const auto half=segment_at(.83,.85);
  s.check("constant slab semigroup",error(fixed,through(through(input,half,coeff),half,coeff)),1e-13);
  const Stokes reference{1.340167763841286,-.00367779943981244,-.2422280715948157,.04538411662001605};
  const auto profile_error=[&](std::size_t n) {
    std::vector<RaySegment> ray;
    for (std::size_t i=0; i<n; ++i) ray.push_back(segment_at((i+.5)*2/n,2./n));
    const auto integrated=polarized_transfer(2.3e11,ray,[&](std::size_t i,double hz){
      return profile((i+.5)*2/n,hz);
    },input);
    return error(integrated.observed,reference);
  };
  const auto a=profile_error(32),b=profile_error(64);
  s.check("varying relativistic ray vs DOP853",b,8e-6);
  s.check("midpoint convergence",a/b-4.,.01);
}

void guards(Suite& s) {
  s.require("zero linear polarization has no EVPA",rejects([]{Stokes{1.}.evpa();}));
  s.require("reject overpolarized input",rejects([]{through({1.,0.,0.,1.2},{1.},{});}));
  s.require("reject nonphysical emissivity",rejects([]{through({},{1.},{{1.,1.,1.}});}));
  s.require("reject gain eigenmode",rejects([]{through({},{1.},{{},{1.,1.2}});}));
  s.require("reject nonfinite coefficients",rejects([]{
    through({},{1.},{{},{},{0.,0.,std::numeric_limits<double>::quiet_NaN()}});
  }));
  s.require("reject nonpositive g",rejects([]{through({},{1.,0.},{});}));
  s.require("reject past-directed photon",rejects([]{affine_segment({1.,0.,0.,1.},{1.,0.,0.,0.},1.,1.);}));
  s.require("reject invalid frequency",rejects([]{cold_faraday_v(0.,1.,1.);}));
}
}  // namespace

int main() {
  Suite s;
  propagation(s);
  polarization(s);
  synchrotron(s);
  independent(s);
  guards(s);
  return s.done();
}
