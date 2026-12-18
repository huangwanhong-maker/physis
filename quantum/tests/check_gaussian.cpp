#include <physis/quantum/gaussian.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace {
namespace q=physis::quantum;
using namespace q::gaussian;
using q::Complex;
using calx::verification::Suite;
using calx::verification::max_difference;
constexpr double pi=std::numbers::pi;

template<class F> bool rejects(F f) {
  try { f(); } catch (const std::exception&) { return true; }
  return false;
}

double difference(const State& s,const State& t) {
  return std::max(max_difference(s.covariance().a,t.covariance().a),max_difference(s.mean(),t.mean()));
}

void moments(Suite& s) {
  auto coherent=State::thermal({0.},{1e12,-2e12});
  s.check("coherent energy",coherent.photons(0)/2.5e24-1.,1e-15);
  s.check("coherent shot noise at large displacement",coherent.photon_covariance(0,0)/2.5e24-1.,1e-15);
  s.check("vacuum purity",coherent.purity()-1.,1e-14);
  auto product=State::thermal({.25,1.25},{.1,.45,.13,-.5});
  s.check("reordered reduction",difference(product.keep({1,0}),State::thermal({1.25,.25},{.13,-.5,.1,.45})),0.);
  s.check("thermal purity",product.purity()-1./(1.5*3.5),1e-14);
  s.check("thermal photon variance",State::thermal({.25}).photon_covariance(0,0)-.25*1.25,1e-14);
  s.check("product photon covariance",product.photon_covariance(1,0),1e-14);
  s.check("product log negativity",product.log_negativity({1}),1e-14);
  Matrix v(2);
  v(0,0)=5e12;
  v(1,1)=5e-14;
  s.check("squeezed vacuum disparate variance scales",State(v).purity()-1.,1e-14);
}

void squeezing(Suite& s) {
  constexpr double r=.7;
  Matrix h(4);
  h(0,3)=h(3,0)=h(1,2)=h(2,1)=1.;
  const auto source=lindblad(h).channel(r);
  const auto state=source(State::thermal({0.,0.}));
  const auto n=std::pow(std::sinh(r),2),v=n+.5,c=.5*std::sinh(2*r);
  s.check("two-mode squeezed photons",state.photons(1)-n,1e-14);
  s.check("two-mode squeezed q covariance",state.covariance()(0,2)-c,1e-14);
  s.check("two-mode squeezed p covariance",state.covariance()(1,3)+c,1e-14);
  s.check("twin-beam photon covariance",state.photon_covariance(0,1)-n*(1+n),1e-14);
  s.check("pair purity",state.purity()-1.,1e-14);
  s.check("marginal entropy in nats",state.keep({1}).entropy()-(n+1.)*std::log(n+1.)+n*std::log(n),1e-14);
  s.check("pair log negativity in bits",state.log_negativity({0})-2*r/std::log(2.),1e-13);
  const auto q0=homodyne(state,0,0.,.45);
  s.check("homodyne conditional displacement",q0.conditional.mean()[0]-.45*c/v,1e-14);
  s.check("homodyne conditional variance",q0.conditional.covariance()(0,0)-.25/v,1e-14);
  s.check("homodyne conditional purity",q0.conditional.purity()-1.,1e-14);
  s.check("homodyne log density",q0.log_density+.5*(std::log(2*pi*v)+.45*.45/v),1e-14);
  const auto p1=homodyne(state,1,pi/2,.1,.64);
  s.check("inefficient p measurement sign",p1.conditional.mean()[1]+.08*c/(.64*v+.18),1e-14);
  s.check("total variance after averaging outcomes",
          p1.conditional.covariance()(1,1)+.64*c*c/p1.variance-v,1e-14);
  s.check("blind detector gives reduced state",difference(homodyne(state,0,.2,3.,0.).conditional,state.keep({1})),0.);
}

void resonator(Suite& s) {
  constexpr double rate=.83,w=1.13,n=.22,t=.61;
  const auto model=lindblad(w*Matrix::identity(2),
             {ladder(1,0,std::sqrt(rate*(n+1.))),ladder(1,0,0.,std::sqrt(rate*n))});
  const auto eq=model.stationary();
  s.check("damping rate of first moments",eq.margin-rate/2.,1e-14);
  s.check("thermal occupation",eq.state.photons(0)-n,1e-14);
  const auto initial=State::thermal({.77},{1.,-.2});
  const auto transient=model.channel(t)(initial);
  s.check("free rotation with loss",transient.mean()[0]-std::exp(-rate*t/2.)*(std::cos(w*t)-.2*std::sin(w*t)),1e-14);
  s.check("thermalizing variance",transient.covariance()(0,0)-(.5+n+(.77-n)*std::exp(-rate*t)),1e-14);
  s.check("zero duration identity",difference(initial,model.channel(0)(initial)),0.);
  s.check("long stiff slab saturates",difference(eq.state,model.channel(1e5)(initial)),1e-13);
  auto lag=model.ordered_lag(eq.state,t);
  const auto analytic=std::exp(-rate*t/2.)*Complex((n+.5)*std::cos(w*t),-.5*std::sin(w*t));
  s.check("ordered autocorrelation",std::abs(lag(0,0)-analytic),1e-14);
  s.check("equal-time commutator sign",model.ordered_lag(initial,0.)(0,1).imag()-.5,1e-14);
  auto expected=[](double f) {
    const double half=rate/2.;
    return half*((1.+n)/(half*half+(f-w)*(f-w))+n/(half*half+(f+w)*(f+w)));
  };
  s.check("positive frequency sideband",model.spectrum({1.,0.},w)-expected(w),1e-13);
  s.check("negative frequency sideband",model.spectrum({0.,1.},-w)-expected(-w),1e-13);

  const auto brown=lindblad(Matrix(2),{ladder(1,0,1.),ladder(1,0,0.,1.)},{-.45,.3});
  const auto drift=brown.channel(7.)(State::thermal({0.}));
  s.check("singular drift integrated force",drift.mean()[1]-7.*.45,1e-14);
  s.check("singular drift integrated noise",drift.covariance()(0,0)-7.5,1e-14);
  s.require("no stationary state for free diffusion",rejects([&]{brown.stationary();}));
  const auto gain=lindblad(Matrix(2),{ladder(1,0,0.,.8)});
  s.check("amplifier spontaneous emission",gain.channel(1.)(State::thermal({0.})).photons(0)-std::expm1(.64),1e-14);
  s.require("amplifier has no attracting covariance",rejects([&]{gain.stationary();}));

  const auto slow=lindblad(Matrix(2),{ladder(1,0,1e-25)});
  s.check("very small rate Lyapunov scaling",slow.stationary().state.purity()-1.,1e-14);
  s.check("very small rate finite loss",slow.channel(1e50).linear()(0,0)-std::exp(-.5),1e-14);
}

void cycle(Suite& s) {
  const auto loss=Channel(.5*Matrix::identity(2),.375*Matrix::identity(2),{.15,0.});
  auto x=Matrix::identity(2);
  x(0,0)=1.4;
  x(1,1)=1./1.4;
  const auto squeeze=Channel(x,Matrix(2));
  const auto period=loss.then(squeeze);
  auto fp=period.stationary();
  s.check("period map contraction",fp.margin-.3,1e-14);
  s.check("periodic displacement",fp.state.mean()[0]-.15*1.4/(1.-.7),1e-14);
  s.check("periodic variance",fp.state.covariance()(0,0)-.375*1.4*1.4/(1.-.49),1e-14);
  s.check("fixed point at chosen stroboscopic phase",difference(squeeze(loss(fp.state)),fp.state),1e-14);
  s.require("unstable cycle rejected",rejects([&]{squeeze.stationary();}));
}

void published(Suite& s) {
  // Equal squeezed thermal baths, phase locked. Ayoub et al. (2026)
  // equations 11-15. Exercise both sides of the entanglement threshold.
  double worst=0,best=0,least=1.;
  for (double t : {0.,.17,.3,.7,1.}) for (double n : {0.,.02,.22}) {
    constexpr double J=.7,g=.5;
    Matrix h(4);
    h(0,2)=h(2,0)=h(1,3)=h(3,1)=J;
    std::vector<LinearJump> jumps;
    for (int i=0; i<2; ++i) {
      const double c=std::cosh(t),d=std::sinh(t);
      jumps.push_back(ladder(2,i,std::sqrt(g*(n+1))*c,std::sqrt(g*(n+1))*d));
      jumps.push_back(ladder(2,i,std::sqrt(g*n)*d,std::sqrt(g*n)*c));
    }
    const auto eq=lindblad(h,jumps).stationary();
    const double mu=g*g/(g*g+4*J*J),chi=2*g*J/(g*g+4*J*J);
    const double K=std::cosh(2*t),S=std::sinh(2*t);
    const double expected=std::max(0.,-std::log2((2*n+1)*(std::sqrt(K*K-mu*mu*S*S)-chi*S)));
    const double en=eq.state.log_negativity({1});
    worst=std::max(worst,std::abs(en-expected));
    best=std::max(best,en);
    least=std::min(least,en);
  }
  s.check("phase-locked reservoir entanglement vs Ayoub et al.",worst,1e-13);
  s.require("reservoir sweep spans the threshold",best>.05 && least<1e-14);
}

void scipy(Suite& s) {
  // Independent DOP853 and Bartels-Stewart solutions in gaussian.md.
  Matrix h(4),v(4);
  h.a={.70,.15,.18,.03, .15,.55,.04,.16, .18,.04,.82,-.06, .03,.16,-.06,.67};
  const Complex i(0.,1.);
  auto model=lindblad(h,{{.7,.6*i,.12-.04*i,-.1*i},{.06*i,.08,.49,.66*i},
                           {.15,-.15*i,0.,0.},{0.,0.,.24,-.24*i}},{.13,-.07,.05,.2});
  v(0,0)=.45; v(1,1)=.63; v(2,2)=1.1; v(3,3)=.55;
  const State initial(v,{.1,-.35,.09,.5});
  const auto channel=model.channel(1.47);
  const auto result=channel(initial);
  const Vector m{-.1820512308342574,-.281260822045379,.4494455150090387,.0216995734217589};
  const Vector a{.6215011784058844,-.0608634947563271,-.0606445681815082,.0978085777935748,
               -.0608634947563271,.5456764013193076,-.0199583615380087,.0678384705050106,
               -.0606445681815082,-.0199583615380087,.6717219018268132,-.1518142032042188,
               .0978085777935748,.0678384705050106,-.1518142032042188,.9590206251224634};
  s.check("driven two-mode mean vs DOP853",max_difference(result.mean(),m),5e-14);
  s.check("nonlocal bath covariance vs DOP853",max_difference(result.covariance().a,a),5e-14);
  const auto eq=model.stationary();
  const Vector meq{-.2866839203325212,.0976891603398116,.0655546097966213,-.2406460438820835};
  const Vector veq{.6415696826540384,-.1089972237570625,.0084266271217762,.1009261612519554,
                  -.1089972237570625,.6304585178981591,-.0447723490363747,.0578172760382007,
                  .0084266271217762,-.0447723490363747,.7075217613404063,-.0382428928162078,
                  .1009261612519555,.0578172760382007,-.0382428928162078,.8141061223518979};
  s.check("steady-state force balance",max_difference(eq.state.mean(),meq),5e-14);
  s.check("steady covariance vs Bartels-Stewart",max_difference(eq.state.covariance().a,veq),5e-14);
  s.check("steady-state moment residual",eq.residual,1e-14);
  s.check("small symplectic eigenvalue",eq.state.symplectic_spectrum()[0]-.5863021885363022,5e-14);
  s.check("large symplectic eigenvalue",eq.state.symplectic_spectrum()[1]-.7958640027218314,5e-14);
  s.check("stationary states of map and generator agree",difference(eq.state,channel.stationary().state),5e-14);
  s.check("semigroup across different duration splits",
          difference(result,model.channel(.2).then(model.channel(1.27))(initial)),5e-14);
}

void fock(Suite& s) {
  // Independent density-matrix GKSL reference. H=w n + i g/2(a^dag^2-a^2)+b.q+c.p.
  constexpr double w=.73,g=.22,b=.14,c=-.21,k=.62,t=.74;
  Matrix h=w*Matrix::identity(2);
  h(0,1)=h(1,0)=g;
  const auto model=lindblad(h,{ladder(1,0,std::sqrt(k))},{b,c});
  const auto vacuum=State::thermal({0.});
  const auto target=model.channel(t)(vacuum);
  const auto lag=model.ordered_lag(vacuum,t);
  auto errors=[&](std::size_t levels) {
    const auto a=q::annihilation(levels),ad=q::dagger(a),n=ad*a;
    const auto x=(1./std::sqrt(2.))*(a+ad),p=Complex(0.,-1./std::sqrt(2.))*(a-ad);
    const auto ham=w*n+Complex(0.,.5*g)*(ad*ad-a*a)+b*x+c*p;
    const auto P=q::propagator(q::lindbladian(ham,{std::sqrt(k)*a}),t);
    const auto rho0=q::basis_state(levels,0),rho=q::stepped(P,rho0);
    const double u=q::expectation(rho,x).real(),v=q::expectation(rho,p).real();
    const double photons=q::expectation(rho,n).real();
    return Vector{
      std::abs(target.mean()[0]-u),
      std::abs(target.covariance()(0,1)-(q::expectation(rho,x*p).real()-u*v)),
      std::abs(target.photons(0)-photons),
      std::abs(target.photon_covariance(0,0)-(q::expectation(rho,n*n).real()-photons*photons)),
      std::abs(lag(0,1)-q::expectation(q::stepped(P,p*rho0),x))
    };
  };
  const auto coarse=errors(5),fine=errors(12);
  s.require("Fock truncation convergence",*std::max_element(fine.begin(),fine.end())<
                                          .01*(*std::max_element(coarse.begin(),coarse.end())));
  s.check("mean vs Fock Lindblad",fine[0],1e-8);
  s.check("qp covariance vs Fock Lindblad",fine[1],1e-8);
  s.check("occupation vs Fock Lindblad",fine[2],1e-8);
  s.check("photon number variance vs Fock Lindblad",fine[3],1e-8);
  s.check("regression correlation vs Fock Lindblad",fine[4],1e-8);
}

void guards(Suite& s) {
  const auto id=Matrix::identity(2);
  s.require("uncertainty principle",rejects([&]{State(.49*id);}));
  auto v=.6*Matrix::identity(4);
  v(0,2)=v(2,0)=v(1,3)=v(3,1)=.2;
  s.require("collective uncertainty beyond all 2x2 principal minors",rejects([&]{(void)State(v);}));
  v=1e20*Matrix::identity(4);
  v(0,0)=v(1,1)=.4;
  s.require("hot ancilla cannot hide cold violation",rejects([&]{(void)State(v);}));
  auto p=id;
  p(1,1)=-1.;
  s.require("transpose is not completely positive",rejects([&]{Channel(p,Matrix(2));}));
  s.require("attenuation requires vacuum noise",rejects([&]{Channel(.5*id,.374*id);}));
  s.require("reject inconsistent channel dimensions",rejects([&]{Channel(id,Matrix(4));}));
  s.require("reject incompatible input state",rejects([&]{Channel(id,id)(State::thermal({.25,.25}));}));
  s.require("reject classical friction without fluctuations",rejects([&]{Dynamics(-.1*id,Matrix(2));}));
  s.require("reject undamped oscillator steady state",rejects([&]{lindblad(id).stationary();}));
  s.require("short jump",rejects([&]{lindblad(id,{{1.}});}));
  s.require("short drift offset",rejects([&]{lindblad(id,{},{1.});}));
  s.require("odd matrix dimension",rejects([&]{lindblad(Matrix(3));}));
  auto malformed=id;
  malformed.a.pop_back();
  s.require("reject inconsistent matrix storage",rejects([&]{Channel(malformed,id);}));
  malformed.n=std::numeric_limits<std::size_t>::max();
  s.require("reject overflowing matrix dimension",rejects([&]{lindblad(malformed);}));
  s.require("reject overflowing mode count",rejects([&]{omega(malformed.n);}));
  s.require("incompatible channel composition",rejects([&]{Channel(id,id).then(Channel(Matrix(4),Matrix::identity(4)));}));
  s.require("invalid quadrature dimension",rejects([&]{lindblad(id).spectrum({1.},0.);}));
  s.require("invalid time",rejects([&]{lindblad(id).channel(-.1);}));
  const auto state=State::thermal({1.,0.});
  s.require("empty reduction",rejects([&]{state.keep({});}));
  s.require("repeated mode",rejects([&]{state.keep({0,0});}));
  s.require("oversized mode index",rejects([&]{state.photons(malformed.n);}));
  s.require("reject measuring the last retained mode",
            rejects([&]{homodyne(state.keep({1}),0,0.,0.);}));
  s.require("negative detection efficiency",rejects([&]{homodyne(state,1,0.,.1,-.1);}));
  s.require("finite jump coefficients",rejects([&]{ladder(1,0,std::numeric_limits<double>::infinity());}));
}

}  // namespace

int main() {
  Suite s;
  moments(s);
  squeezing(s);
  resonator(s);
  cycle(s);
  published(s);
  scipy(s);
  fock(s);
  guards(s);
  return s.done();
}
