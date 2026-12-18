#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/integrators/symplectic.hpp>
#include <calx/verification/check.hpp>
#include <morphe/topology/constructions.hpp>
#include <physis/field_theory/scalar_hmc.hpp>
#include <physis/field_theory/statistics.hpp>

namespace {
using namespace physis::field_theory;
using calx::verification::Suite;
namespace mt=morphe::topology;
using Vec=std::vector<double>;
constexpr double pi=std::numbers::pi;

template<class F> bool rejects(F f) {
  try { f(); } catch (const std::logic_error&) { return true; }
  return false;
}

void gaussian(Suite& s) {
  const auto x=mt::circle(6);
  const double m2=.7;
  const Vec source{.25,-.48,.81,.03,-.14,.02};
  const GaussianField field(x,m2,source);
  const auto& mu=field.mean();
  const auto& g=field.covariance();
  double worst=0;
  double expected=3*std::log(2*pi);
  for (int i=0; i<6; ++i) {
    const double mode=std::sin(pi*i/6);
    expected+=.5*(source[i]*mu[i]-std::log(m2+4*mode*mode));
    double mean_from_sum=0;
    for (int j=0; j<6; ++j) {
      const double entry=lattice_propagator({6},m2,{i-j});
      worst=std::max(worst,std::abs(g(i,j)-entry));
      mean_from_sum+=entry*source[j];
    }
    worst=std::max(worst,std::abs(mu[i]-mean_from_sum));
  }
  s.check("mean and covariance vs Fourier propagator",worst,1e-13);
  s.check("log partition function and source shift",field.log_partition()-expected,1e-12);
  Vec plus=source, minus=source;
  const double step=1e-5;
  plus[2]+=step;
  minus[2]-=step;
  s.check("one insertion from generating functional",
          (GaussianField(x,m2,plus).log_partition()-GaussianField(x,m2,minus).log_partition())/(2*step)-mu[2],1e-9);
  using Index=std::size_t;
  const std::array<Index,3> sites{3,1,1};
  s.check("noncentered three-point contraction",
          field.moment(sites)-mu[3]*(mu[1]*mu[1]+g(1,1))-2*mu[1]*g(3,1),1e-13);
  const GaussianField free(x,m2);
  s.require("empty insertion and odd moment",free.moment({})==1 && free.moment(sites)==0);
  s.check("sixth moment with distinct external legs",
          free.moment(std::array<Index,6>{0,0,0,2,2,2})-9*g(0,0)*g(2,2)*g(0,2)-6*std::pow(g(0,2),3),1e-13);
  double twentieth=1;
  for (int i=1; i<20; i+=2) twentieth*=i*g(4,4);
  s.check("20 insertions at one vertex",free.moment(std::vector<Index>(20,4))/twentieth-1.,1e-13);
  s.require("invalid site",rejects([&]{ field.moment(std::array<Index,1>{6}); }));
  s.require("unfixed zero mode",rejects([&]{ GaussianField(x,0); }));
  s.require("unresolved mass scale",rejects([&]{ GaussianField(x,1e-25); }));
  // 2 + m² differs from 2, yet rounding m² and the Cholesky pivots
  // distorts the constant mode. For this source its exact mean is one.
  constexpr double tiny=1e-15;
  s.require("biased constant mode rejected despite nonzero pivots",rejects([&]{
    GaussianField(mt::circle(8),tiny,Vec(8,tiny));
  }));
  CWComplex isolated;
  isolated.vertices=2;
  const GaussianField small(isolated,tiny,{tiny,tiny});
  s.check("resolved tiny masses on disconnected vertices",small.mean()[1]-1.,1e-14);

  const ScalarHmc exact(x,{m2,0},source,m2);
  calx::random::Stream z1(201,0,0,0),z2(201,0,0,0);
  Vec phi={.8,-.2,-.7,1.1,.1,-1.};
  double max_delta=0;
  worst=0;
  Vec insertions;
  for (int i=0; i<12000; ++i) {
    const auto direct=field.draw(z1);
    Vec p(6);
    for (auto& v : p) v=z2.normal();
    const auto out=exact.trajectory(phi,p,pi/2,1);
    for (int j=0; j<6; ++j) worst=std::max(worst,std::abs(direct[j]-out.field[j]));
    max_delta=std::max(max_delta,std::abs(out.delta_h));
    phi=out.field;
    insertions.push_back((phi[1]-mu[1])*(phi[2]-mu[2]));
  }
  s.check("quarter-turn equals an independent Gaussian draw",worst,1e-12);
  s.check("exact Gaussian rotation conserves energy",max_delta,1e-11);
  const auto sample=estimate(insertions);
  s.check("sample two-point function", (sample.mean-g(1,2))/sample.error,4.5,"standard errors");
}

void integrators(Suite& s) {
  // A linear source shifts the Gaussian minimum but leaves the centered
  // trajectory and acceptance ratio unchanged. One step sends (0,1) to
  // (1,1/2) with ΔH=1/8, tiny relative to the additive -J²/2.
  CWComplex site;
  site.vertices=1;
  constexpr double J=1e10;
  const ScalarHmc shifted(site,{1.,0.},{J});
  const auto out=shifted.trajectory({J},{1.},1.,1);
  s.require("large-source Verlet endpoint",out.field[0]==J+1. && out.momentum[0]==.5);
  s.check("large-source acceptance energy",out.delta_h-.125,1e-15);
  const auto rev=shifted.trajectory(out.field,{-.5},1.,1);
  s.check("large-source reverse acceptance energy",rev.delta_h+.125,1e-15);

  const auto x=mt::circle(3);
  const ScalarTheory model{.74,1.63};
  const Vec phi{.21,-.7,.31}, p{.4,-.9,.53}, j{.3,.2,-.1};
  const ScalarHmc sparse(x,model,j);
  auto gradient=[&](const auto& q, auto& g){
    for (int i=0; i<3; ++i)
      g[i]=(2+model.m2)*q[i]-q[(i+1)%3]-q[(i+2)%3]+model.lambda*q[i]*q[i]*q[i]/6-j[i];
  };
  std::array<double,3> q0{phi[0],phi[1],phi[2]}, p0{p[0],p[1],p[2]};
  for (int i=0; i<11; ++i) calx::integrators::stormer_verlet<3>({1,1,1},gradient,q0,p0,.05);
  const auto proposal=sparse.trajectory(phi,p,.55,11);
  double worst=0;
  for (int i=0; i<3; ++i)
    worst=std::max({worst,std::abs(q0[i]-proposal.field[i]),std::abs(p0[i]-proposal.momentum[i])});
  s.check("sparse trajectory vs calx Stormer-Verlet",worst,1e-13);

  for (const auto& sim : {sparse,ScalarHmc(x,model,j,.92)}) {
    auto forward=sim.trajectory(phi,p,.94,12);
    for (auto& v : forward.momentum) v=-v;
    const auto back=sim.trajectory(forward.field,forward.momentum,.94,12);
    double defect=std::abs(forward.delta_h+back.delta_h);
    for (int i=0; i<3; ++i)
      defect=std::max({defect,std::abs(back.momentum[i]+p[i]),std::abs(back.field[i]-phi[i])});
    s.check("time reversal with momentum flip",defect,1e-12);
    const double ratio=sim.trajectory(phi,p,.94,32).delta_h/sim.trajectory(phi,p,.94,64).delta_h;
    s.check("second-order Hamiltonian error",ratio-4.,.04);
  }
  calx::random::Stream rng(102,0,0,0);
  Vec state=phi;
  const auto rejected=sparse.update(state,rng,20.,2);
  s.require("rejected trajectory restores state",!rejected.accepted && !rejected.divergent && state==phi);
  const auto overflow=sparse.update(state,rng,1e160,3);
  s.require("overflow rejects without mutation",overflow.divergent && !overflow.accepted && state==phi);
  s.require("invalid target coupling",rejects([&]{ ScalarHmc(x,{1,-.25}); }));
  s.require("invalid reference mass",rejects([&]{ ScalarHmc(x,model,j,-1.); }));
  s.require("invalid length",rejects([&]{ sparse.update(state,rng,0.,1); }));
}

// Independent transfer integral for an eight-site ring (see scalar_hmc.md).
// V(x)=-x²/4+x⁴/8-.13x. Tr(K^8) and insertions use Gauss-Legendre nodes.
void interacting(Suite& s,bool accelerated) {
  const auto x=mt::circle(8);
  const ScalarTheory model{-.5,3.};
  const ScalarHmc sim(x,model,Vec(8,.13),accelerated ? std::optional<double>(.52) : std::nullopt);
  calx::random::Stream rng(9184,accelerated,0,0);
  Vec phi(8), one, two, far, four, sd, exp_delta;
  int accepted=0;
  constexpr int draws=65536;
  for (int run=-1200; run<draws; ++run) {
    // Independent jitter avoids a fixed resonance of an oscillator.
    const auto update=sim.update(phi,rng,rng.uniform(1.0,1.9),accelerated ? 6 : 9);
    if (run<0) continue;
    accepted+=update.accepted;
    exp_delta.push_back(std::exp(-update.delta_h));
    one.push_back(magnetisation(phi)/8.);
    two.push_back(mean_square(phi));
    double corr=0, quartic=0, identity=0;
    for (int i=0; i<8; ++i) {
      const double v=phi[i];
      corr+=v*phi[(i+4)%8];
      quartic+=v*v*v*v;
      identity+=v*(1.5*v-phi[(i+1)%8]-phi[(i+7)%8]+.5*v*v*v-.13);
    }
    far.push_back(corr/8);
    four.push_back(quartic/8);
    sd.push_back(identity/8);
  }
  s.require("mix of accepted and rejected proposals",accepted>.75*draws && accepted<draws);
  auto compare=[&](const char* label,const Vec& x,double ref){
    const auto e=binned(x,128);
    s.check(label,(e.mean-ref)/e.error,4.5,"batch standard errors");
  };
  compare("mean field vs transfer integral",one,.3327625917969927);
  compare("local variance plus squared mean",two,.8438034796106312);
  compare("opposite-site correlator",far,.23112385526676843);
  compare("local fourth moment",four,1.5883287631081127);
  compare("Schwinger-Dyson relation",sd,1.);
  compare("volume preservation, mean exp(-delta H)",exp_delta,1.);
}
}  // namespace

int main() {
  Suite s;
  gaussian(s);
  integrators(s);
  interacting(s,false);
  interacting(s,true);
  return s.done();
}
