#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <vector>
#include <calx/verification/check.hpp>
#include <physis/quantum_gravity/causal_dynamics.hpp>

namespace {
using namespace physis::quantum_gravity;
using namespace physis::spacetime;
using calx::verification::Suite;
using Vec = std::vector<double>;
constexpr double pi = std::numbers::pi;
template<class F> bool rejects(F f) {
  try { f(); } catch (const std::logic_error&) { return true; }
  return false;
}

template<std::size_t d>
void exact(Suite& s) {
  constexpr double rho=4., p=.37;
  std::vector<Event<d>> points(6);
  for (int i=0;i<6;++i) {
    points[i][0] = i;
    points[i][1] = i == 2 ? 1.6 : 0.;
  }
  const CausalSet<d> order(points);
  const CausalDynamics<d> local(order,rho), smooth(order,rho,p);
  const auto n = order.interval_abundances(3);
  const double expected = d == 2 ? 2*(6.-2.*n[0]+4.*n[1]-2.*n[2]) :
                         (4/std::sqrt(6.*rho))*(6.-n[0]+9.*n[1]-16.*n[2]+8.*n[3]);
  s.check("local action from interval counts", local.action()-expected, 1e-12);
  const auto curvature = smooth.curvature();
  s.check("integrated scalar curvature", std::accumulate(curvature.begin(),curvature.end(),0.)/(2*rho)-smooth.action(),1e-12);
  const Vec f{.25,-1.,.7,.6,1.,-.8};
  const auto b = smooth.box(f);
  // Average the local action over every induced suborder, and average B
  // at each retained point conditional on retaining that point.
  Vec average(6);
  double action=0;
  for (unsigned mask=0;mask<64;++mask) {
    std::vector<Event<d>> subset;
    Vec phi;
    double mass=1;
    for (unsigned i=0;i<6;++i) {
      const bool present = (mask>>i)&1U;
      mass *= present ? p : 1-p;
      if (present) {subset.push_back(points[i]);phi.push_back(f[i]);}
    }
    const CausalDynamics<d> thin(CausalSet<d>(subset),rho*p);
    action += mass*thin.action();
    auto applied=thin.box(phi);
    for (unsigned i=0,j=0;i<6;++i) if ((mask>>i)&1U) average[i] += mass*applied[j++]/p;
  }
  s.check("smeared action against all induced suborders", smooth.action()-action, 1e-12);
  double worst=0;
  for (unsigned i=0;i<6;++i) worst=std::max(worst,std::abs(average[i]-b[i]));
  s.check("conditional thinning operator",worst,1e-12);

  const auto x = smooth.solve(f,1.25), bx = smooth.box(x);
  worst=0;
  for (unsigned i=0;i<6;++i) worst=std::max(worst,std::abs(-bx[i]+1.25*1.25*x[i]-f[i]));
  s.check("triangular massive source solve",worst,1e-12);
  const auto g = smooth.propagate(f,1.4);
  const auto zero = smooth.propagate(f), iter = smooth.propagate(g);
  worst=0;
  for (unsigned i=0;i<6;++i) worst=std::max(worst,std::abs(g[i]-zero[i]+1.4*1.4/rho*iter[i]));
  s.check("retarded resolvent identity",worst,1e-12);
  const auto j = smooth.commutator(f,1.4), k = smooth.commutator(x,1.4);
  s.check("antisymmetric causal propagator",
          std::inner_product(f.begin(),f.end(),k.begin(),0.)+std::inner_product(x.begin(),x.end(),j.begin(),0.),1e-12);
  const auto response = smooth.commutator(std::array{0.,0.,1.,0.,0.,0.},1.4);
  s.require("commutator vanishes at spacelike separation",response[1]==0 && response[3]==0);
  s.require("source dimension checked",rejects([&] { smooth.solve(Vec(2)); }));
  s.require("retention range",rejects([&] { CausalDynamics<d>(order,rho,1.01); }));
  s.require("nonnegative mass",rejects([&] { smooth.propagate(f,-1.); }));
}

void ensembles(Suite& s) {
  constexpr int trials=4096;
  double propagator=0, link=0, action=0, volume=0, ordering=0;
  for (int run=0;run<trials;++run) {
    calx::random::Stream rng(81277,run,0,0);
    // Unit proper-time diamond, mean count 20. Add fixed endpoints only
    // to the propagator experiment. They are external source and receiver.
    auto points=sprinkle_diamond<2>(1.,40.,rng);
    const CausalSet<2> order(points);
    action += CausalDynamics<2>(order,40.,.1).action();
    ordering += points.size() >= 2 ? order.ordering_fraction() : .5;
    points.push_back({-.5,0.});
    points.push_back({.5,0.});
    const CausalDynamics<2> flat(CausalSet<2>(points),40.);
    Vec source(points.size());
    source.front()=1.;
    propagator += flat.propagate(source,2.).back();
    auto four=sprinkle_diamond<4>(1.,8.,rng);
    four.push_back({-.5,0.,0.,0.});
    four.push_back({.5,0.,0.,0.});
    const CausalDynamics<4> d4(CausalSet<4>(four),8.);
    source.assign(four.size(),0.);
    source.front()=1.;
    link += d4.propagate(source).back();

    // a(t)=1/(1-t), coordinate diamond -1/2<t<1/2.
    volume += sprinkle_conformal<2>(1.,30.,2.,[](auto event) { return 1/(1-event[0]); },rng).size();
  }
  s.check("Minkowski diamond ordering fraction",ordering/trials-.5,.012);
  s.check("2D massive response vs continuum Bessel kernel",propagator/trials-.5*std::cyl_bessel_j(0.,2.),.008);
  s.check("4D link response vs Poisson void probability",link/trials-std::sqrt(8./6)/(2*pi)*std::exp(-pi/3),.006);
  s.check("2D geometric action vs finite-volume expectation",action/trials-2*(1-std::exp(-2.)),.04);
  s.check("de Sitter conformal volume",volume/(trials*30.)+2*std::log(.75),.012);
}

void covariance(Suite& s) {
  calx::random::Stream rng(323,0,0,0);
  auto points=sprinkle_diamond<4>(2.,40.,rng);
  const CausalSet<4> original(points);
  const double rho=40;
  const CausalDynamics<4> dynamics(original,rho,.35);
  for (auto& p : points) {
    const auto q=p;
    p[0]=1.25*q[0]-.75*q[1];
    p[1]=1.25*q[1]-.75*q[0];
  }
  const CausalDynamics<4> boosted(CausalSet<4>(points),rho,.35);
  s.check("Lorentz boost with spacelike relabelings",boosted.action()-dynamics.action(),1e-11);
  s.check("geometric scaling in four dimensions",
          CausalDynamics<4>(original,rho/16.,.35).action()-4*dynamics.action(),1e-11);
}
}  // namespace

int main() {
  Suite s;
  exact<2>(s);
  exact<4>(s);
  ensembles(s);
  covariance(s);
  return s.done();
}
