#include <physis/quantum/gaussian_monitoring.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace {
using namespace physis::quantum::gaussian;
using calx::verification::Suite;
using calx::verification::max_difference;
constexpr double pi=std::numbers::pi;

template<class F> bool rejects(F f) {
  try { f(); } catch (const std::exception&) { return true; }
  return false;
}

void nondemolition(Suite& s) {
  constexpr double k=.64,t=.8,y=.45;
  const auto probe=LinearJump{std::sqrt(k),0.};
  const auto initial=State::thermal({0.},{.4,-.2});
  const Monitor q(Matrix(2),{probe},{{0}});
  const auto prediction=q.bin(t).predict(initial);
  const auto update=prediction.condition({y});
  const double expected=.4*2*std::sqrt(k)*t;
  const double variance=t+2*k*t*t;
  const double v=1/(2+4*k*t);
  s.check("integrated readout mean",prediction.mean()[0]-expected,1e-14);
  s.check("shot noise plus unknown conserved q",prediction.covariance()(0,0)-variance,1e-14);
  s.check("conditional q precision",update.state.covariance()(0,0)-v,1e-14);
  s.check("backaction on p",update.state.covariance()(1,1)-.5-k*t,1e-14);
  s.check("measurement record updates the mean",update.state.mean()[0]-v*(.8+2*std::sqrt(k)*y),1e-14);
  s.check("ideal QND posterior is pure",update.state.purity()-1.,1e-14);
  s.check("integrated record log density",update.log_density+.5*(std::log(2*pi*variance)+
          (y-expected)*(y-expected)/variance),1e-14);
  s.check("integrated QND record is sufficient",
          max_difference(q.continuous(initial,t).a,update.state.covariance().a),1e-14);
  const auto bin=q.bin(t/2);
  const auto first=bin.predict(initial).condition({.13});
  const auto second=bin.predict(first.state).condition({y-.13});
  s.check("splitting conserved-variable record",max_difference(second.state.mean(),update.state.mean()),1e-14);
  constexpr double drift=.3;
  auto controlled=q.bin(t,{drift,0.}).predict(initial);
  s.check("constant actuator integrated over detector exposure",
          controlled.mean()[0]-expected-std::sqrt(k)*drift*t*t,1e-14);
  s.check("held actuator endpoint",controlled.condition(controlled.mean()).state.mean()[0]-.4-drift*t,1e-14);

  // Measuring the orthogonal phase reveals the kick instead of q.
  const Monitor kick(Matrix(2),{probe},{{0,pi/2,.81}});
  auto record=kick.bin(t).predict(initial).condition({y});
  s.check("quadrature kick sign",record.state.mean()[1]+.2+.9*std::sqrt(k)*y,1e-14);
  s.check("unobserved part of the kick",record.state.covariance()(1,1)-.5-.19*k*t,1e-14);
  const Monitor off(Matrix(2),{probe},{{0,0.,0.}});
  auto blind=off.bin(t).predict(initial);
  s.check("blind readout has only shot noise",blind.covariance()(0,0)-t,1e-14);
  s.check("blind conditioning is unconditional evolution",
          max_difference(blind.condition({2.}).state.covariance().a,off.model().channel(t)(initial).covariance().a),1e-14);
}

void loss(Suite& s) {
  constexpr double rate=1.2,t=.92,phase=.59,eta=.63;
  const auto initial=State::thermal({0.},{.62,-.24});
  const auto loss=ladder(1,0,std::sqrt(rate));
  const Monitor measured(Matrix(2),{loss},{{0,phase,eta}});
  const auto prediction=measured.bin(t).predict(initial);
  const double r=std::exp(-.5*rate*t),F=(1-r)/(.5*rate);
  const double mean=std::sqrt(2*rate*eta)*F*(.62*std::cos(phase)-.24*std::sin(phase));
  s.check("emission readout phase",prediction.mean()[0]-mean,1e-14);
  s.check("coherent emission shot noise",prediction.covariance()(0,0)-t,1e-14);
  s.check("coherent emission does not randomize the conditional mean",
          max_difference(prediction.condition({2.5}).state.mean(),Vector{r*.62,-r*.24}),1e-14);
  s.check("vacuum fluctuation cancellation",prediction.innovation_gain()(0,0),1e-14);
  s.check("steady emission gain vanishes",measured.stationary().gain(0,0),1e-14);

  constexpr double n=.78;
  const auto thermal=State::thermal({n});
  const auto a=ladder(1,0,std::sqrt(.5*rate));
  const Monitor both(Matrix(2),{a,a},{{0},{1,pi/2}});
  const auto pair=both.bin(t).predict(thermal);
  const double variance=t+rate*F*F*n;
  s.check("balanced dual-phase readout variance",pair.covariance()(0,0)-variance,1e-14);
  s.check("orthogonal phases decorrelate in thermal light",pair.covariance()(0,1),1e-14);
  s.check("heterodyne posterior variance",pair.conditional_covariance()(1,1)-.5-r*r*n*t/variance,1e-14);

  const Monitor split(Matrix(2),{a,a},{{0},{1}});
  const Monitor whole(Matrix(2),{loss},{{0}});
  const auto pred=split.bin(t).predict(thermal);
  const auto two=pred.condition({.31,-.14});
  const auto one=whole.bin(t).predict(thermal).condition({.17/std::sqrt(2.)});
  s.check("correlated outputs retain off-diagonal noise",pred.covariance()(0,1)-rate*F*F*n,1e-14);
  s.check("recombined posterior mean",max_difference(two.state.mean(),one.state.mean()),1e-14);
  s.check("recombined posterior variance",max_difference(two.state.covariance().a,one.state.covariance().a),1e-14);
  s.check("orthogonal vacuum port in joint log density",two.log_density-one.log_density+
          .5*(std::log(2*pi*t)+.45*.45/(2*t)),1e-14);

  calx::random::Stream rng(124,3,1,0);
  constexpr int count=10000;
  double z=0,corr=0,m=0,sq=0;
  for (int k=0; k<count; ++k) {
    const auto sample=pred.draw(rng);
    z+=sample.whitened[0];
    corr+=sample.whitened[0]*sample.whitened[1];
    m+=sample.state.mean()[0];
    sq+=sample.state.mean()[0]*sample.state.mean()[0];
  }
  s.check("sampled innovation mean",z/std::sqrt(count),5.,"standard errors");
  s.check("sampled whitened cross term",corr/std::sqrt(count),5.,"standard errors");
  const double total=pred.conditional_covariance()(0,0)+sq/count-std::pow(m/count,2);
  s.check("law of total variance recovers unconditional state",total-.5-r*r*n,.015);
}

void collective(Suite& s) {
  // Joint monitoring of the commuting QND pair (q1-q2)/sqrt(2),
  // (p1+p2)/sqrt(2) creates conditional entanglement.
  constexpr double k=.57,t=.86;
  const double c=std::sqrt(k/2.);
  const Monitor bell(Matrix(4),{{c,0.,-c,0.},{0.,c,0.,c}},{{0},{1}});
  const auto pair=State::thermal({0.,0.});
  const auto joint=bell.bin(t).predict(pair).condition({.13,-.34});
  const auto& v=joint.state.covariance();
  const double narrow=.5/(1+2*k*t),broad=.5+k*t;
  s.check("conditioned collective q",v(0,0)-v(0,2)-narrow,1e-14);
  s.check("conditioned collective p",v(1,1)+v(1,3)-narrow,1e-14);
  s.check("collective anti-squeezed variance",v(0,0)+v(0,2)-broad,1e-14);
  s.check("measurement-induced entanglement",joint.state.log_negativity({1})-std::log2(1+2*k*t),1e-13);
  s.check("discarding collective records removes entanglement",
          bell.model().channel(t)(pair).log_negativity({1}),1e-13);
  s.check("joint QND conditional purity",joint.state.purity()-1.,1e-13);
  s.check("simultaneous integrated outcomes are sufficient QND statistics",
          max_difference(bell.continuous(pair,t).a,v.a),1e-14);

  // Split a gain bath for ideal heterodyne measurement. The bare means
  // grow exponentially, but their conditional error has a steady state.
  constexpr double rate=.8;
  const auto gain=ladder(1,0,0.,std::sqrt(.5*rate));
  const Monitor amp(Matrix(2),{gain,gain},{{0},{1,pi/2}});
  s.require("amplifier without feedback runs away",rejects([&]{amp.model().stationary();}));
  const auto I=Matrix::identity(2);
  const auto closed=amp.regulate(Rectangular::from_square(I),I,I);
  const double margin=std::hypot(1.,.5*rate);
  s.check("observable unstable mode has steady conditional error",closed.filter.covariance(0,0)-.5,1e-14);
  s.check("gain-bath feedback stability margin",closed.margin-margin,1e-14);
  s.check("stabilized amplifier occupation",closed.unconditional.photons(0)-rate/(2*margin),1e-14);
}

void feedback(Suite& s) {
  const auto initial=State::thermal({0.});
  const Monitor m(Matrix(2),{ladder(1,0,1.),{.8,0.}},{{1,0.,.75}});
  const auto filter=m.stationary();
  constexpr double v=.3125;
  s.check("conditional steady Riccati solution",filter.covariance(0,0)-v,1e-14);
  s.check("unmonitored backaction heating",filter.covariance(1,1)-1.14,1e-14);
  s.check("conditional gain",filter.gain(0,0)-v*std::sqrt(1.92),1e-14);
  s.check("estimator stability margin",filter.margin-.5,1e-14);
  s.check("Riccati residual",filter.residual,1e-14);
  const double minus=-3.2/3.84,u=((.5-v)/(.5-minus))*std::exp(-2.2);
  const double exact=(v-minus*u)/(1-u);
  s.check("finite continuous Riccati flow",m.continuous(initial,1.)(0,0)-exact,1e-14);
  s.check("long-time conditional covariance",
          max_difference(m.continuous(initial,40.,20).a,filter.covariance.a),1e-13);
  auto extra=[&](int n) {
    auto state=initial;
    const auto bin=m.bin(1./n);
    for (int i=0; i<n; ++i) state=bin.predict(state).condition({0.}).state;
    return state.covariance()(0,0)-exact;
  };
  s.require("finite binning loses information",extra(1)>.005 && extra(16)>0.);
  s.check("binned filter approaches continuous filter",extra(16)/extra(32)-4.,.02);

  Matrix q(2);
  q(0,0)=1.;
  const auto b=Rectangular::from_rows({{1.},{0.}});
  const auto solution=m.regulate(b,q,Matrix::identity(1));
  const double force=(std::sqrt(5.)-1.)/2.;
  const double spread=.1875/(1+2*force);
  s.check("optimal feedback coefficient",solution.gain(0,0)-force,1e-14);
  s.check("feedback-controlled mean spread",solution.mean_covariance(0,0)-spread,1e-14);
  s.check("unconditional squeezing from feedback",solution.unconditional.covariance()(0,0)-v-spread,1e-14);
  s.check("conditional uncertainty and control cost",solution.cost-v-spread*(1+force*force),1e-14);
  auto free=m.regulate(b,Matrix(2),Matrix::identity(1));
  s.check("zero gain returns unmonitored thermal covariance",
          max_difference(free.unconditional.covariance().a,m.model().stationary().state.covariance().a),1e-14);
}

void independent(Suite& s) {
  const auto a=ladder(1,0,std::sqrt(.58*1.07)),b=ladder(1,0,0.,std::sqrt(.58*.07));
  Matrix g=.81*Matrix::identity(2);
  g(0,1)=g(1,0)=.19;
  const Monitor model(g,{a,b},{{0,.37,.73}},{.16,-.22});
  const auto pred=model.bin(.92).predict(State::thermal({0.}));
  const auto result=pred.condition({.24});
  // Independent 24-level tilted Fock master equation in the guide.
  s.check("integrated mean vs tilted Fock evolution",pred.mean()[0]+.10213335461031849,5e-14);
  s.check("integrated variance vs tilted Fock evolution",pred.covariance()(0,0)-.9430900697010343,5e-14);
  s.check("posterior mean vs tilted Fock moments",max_difference(result.state.mean(),
          Vector{-.2039740266800501,-.0649308704786778}),8e-14);
  s.check("posterior covariance vs tilted Fock moments",max_difference(result.state.covariance().a,
          Vector{.647246325463296,-.0775918305298006,-.0775918305298006,.4432995629933394}),8e-14);

  const auto B=Rectangular::from_rows({{0.},{1.}});
  auto q=Matrix::identity(2);
  q(1,1)=.4;
  const auto fb=model.regulate(B,q,.38*Matrix::identity(1));
  s.check("conditional CARE vs SciPy",max_difference(fb.filter.covariance.a,
          Vector{.6366240900024179,-.1215872350330704,-.1215872350330704,.5403460422077996}),5e-14);
  s.check("correlated gain vs SciPy",max_difference(fb.filter.gain.a,
          Vector{.079396859169255,-.0940165955248673}),5e-14);
  s.check("regulator CARE vs SciPy",max_difference(fb.gain.a,
          Vector{.8343918744460674,1.1431901969732317}),5e-14);
  s.check("controlled mean vs constrained static optimum",max_difference(fb.unconditional.mean(),
          Vector{-.0845382332415541,.2611681193528946}),5e-14);
  auto command=multiply(fb.gain,fb.unconditional.mean());
  s.check("optimal constant input", -command[0]-fb.offset[0]-.2168847283637306,5e-14);
  s.check("Lyapunov mean spread vs SciPy",max_difference(fb.mean_covariance.a,
          Vector{.0023688869899916,-.003598817190089,-.003598817190089,.0063685856908936}),5e-14);
  s.check("combined performance vs independent cost",fb.cost-.9111643957652863,5e-14);
}

void guards(Suite& s) {
  const auto loss=ladder(1,0,1.);
  const auto v=State::thermal({0.});
  const auto I=Matrix::identity(2);
  const Monitor m(I,{loss},{{0}});
  s.require("require measured channel",rejects([&]{Monitor(I,{loss},{});}));
  s.require("no reused output",rejects([&]{Monitor(I,{loss,loss},{{0},{0}});}));
  s.require("valid detector index",rejects([&]{Monitor(I,{loss},{{1}});}));
  s.require("physical efficiency",rejects([&]{Monitor(I,{loss},{{0,0.,1.1}});}));
  s.require("positive bin duration",rejects([&]{m.bin(0.);}));
  s.require("known drift shape",rejects([&]{m.bin(.1,{1.});}));
  s.require("initial mode count",rejects([&]{m.bin(.1).predict(State::thermal({1.,0.}));}));
  s.require("one integral per output",rejects([&]{m.bin(.1).predict(v).condition({});}));
  s.require("finite readout",rejects([&]{m.bin(.1).predict(v).condition({std::numeric_limits<double>::quiet_NaN()});}));
  s.require("zero Riccati substeps",rejects([&]{m.continuous(v,1.,0);}));
  s.require("no attracting solution",rejects([&]{Monitor(Matrix(2),{{1.,0.}},{{0}}).stationary();}));
  auto b=Rectangular::from_rows({{0.},{1.}});
  s.require("incompatible input cost",rejects([&]{m.regulate(b,I,I);}));
  s.require("indefinite state penalty",rejects([&]{m.regulate(b,-1.*I,Matrix::identity(1));}));
  s.require("singular actuator cost",rejects([&]{m.regulate(b,I,Matrix(1));}));
  b.a.clear();
  s.require("malformed actuator matrix",rejects([&]{m.regulate(b,I,Matrix::identity(1));}));
}
}  // namespace

int main() {
  Suite s;
  nondemolition(s);
  loss(s);
  collective(s);
  feedback(s);
  independent(s);
  guards(s);
  return s.done();
}
