#include <physis/gauge/wilson_fermion.hpp>
#include <calx/verification/check.hpp>
#include <morphe/topology/constructions.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace {
using namespace physis::gauge;
namespace topology=morphe::topology;
using calx::verification::Suite;
using C=std::complex<double>;
constexpr double pi=std::numbers::pi;
using Sides=std::array<std::size_t,4>;

template<class F> bool rejects(F f) {
  try { f(); } catch (const std::exception&) { return true; }
  return false;
}

double error(const SpinorField& a,const SpinorField& b) {
  if (a.size()!=b.size()) throw std::runtime_error("mismatched test data");
  double result=0;
  for (std::size_t i=0; i<a.size(); ++i) result=std::max(result,std::abs(a[i]-b[i]));
  return result;
}

C inner(const SpinorField& x,const SpinorField& y) {
  C result{};
  for (std::size_t i=0; i<x.size(); ++i) result+=std::conj(x[i])*y.at(i);
  return result;
}

std::array<int,4> coordinate(std::size_t x,const Sides& side) {
  std::array<int,4> pos{};
  for (int a=3; a>=0; --a) {
    pos[a]=static_cast<int>(x%side[a]);
    x/=side[a];
  }
  return pos;
}

void free_fermion(Suite& s) {
  constexpr Sides sides{2,3,2,5};
  constexpr WilsonParameters p{.31,.97,{.19,-.21,.13,pi}};
  auto box=topology::torus_lattice({2,3,2,5});
  GaugeField<U1Group> field({},box);
  WilsonDirac d(field,sides,p);
  const auto point=d.point_source(7,3,0);
  const auto sol=d.solve(point,{1e-12,500});
  s.require("CGLS free propagator convergence",sol.converged && sol.relative_residual<=1e-12);
  // Independent Fourier sum of the last column of the free propagator.
  SpinorField wanted(d.dimension());
  const auto from=coordinate(7,sides);
  for (std::size_t mode=0; mode<d.sites(); ++mode) {
    const auto k=coordinate(mode,sides);
    std::array<double,4> momentum{},sine{};
    double mass=p.mass, norm2=0;
    for (int mu=0; mu<4; ++mu) {
      momentum[mu]=(2*pi*k[mu]+p.twist[mu])/sides[mu];
      sine[mu]=std::sin(momentum[mu]);
      mass+=p.r*(1.-std::cos(momentum[mu]));
      norm2+=sine[mu]*sine[mu];
    }
    for (std::size_t x=0; x<d.sites(); ++x) {
      const auto to=coordinate(x,sides);
      double phase=0;
      for (int mu=0; mu<4; ++mu) phase+=(to[mu]-from[mu])*momentum[mu];
      const auto weight=std::polar(1.,phase)/(d.sites()*(mass*mass+norm2));
      wanted[4*x]+=weight*C(-sine[0],sine[1]);
      wanted[4*x+1]+=weight*C(sine[2],-sine[3]);
      wanted[4*x+3]+=weight*mass;
    }
  }
  s.check("free propagator vs Fourier inversion with four twists",error(sol.field,wanted),2e-12);
  s.require("reject odd extent in parity reduction",rejects([&]{d.solve(point,{1e-12,500,true});}));
  s.require("short solve exposes nonconvergence",!d.solve(point,{1e-13,1}).converged);
  s.require("observables require convergence",rejects([&]{d.pseudoscalar(0,{1e-13,1});}));
  auto tiny=point;
  for (auto& z : tiny) z*=1e-250;
  auto solved=d.solve(tiny,{1e-12,500});
  for (auto& z : solved.field) z/=1e-250;
  s.check("tiny source retains relative accuracy",error(solved.field,wanted),2e-12);
}

void doublers(Suite& s) {
  auto box=topology::torus_lattice({2,2,2,2});
  constexpr Sides sides{2,2,2,2};
  GaugeField<U1Group> u({},box);
  WilsonDirac naive(u,sides,{0.,0.,{}}), wilson(u,sides,{0.,1.,{}});
  SpinorField mode(wilson.dimension(),1.);
  const SpinorField empty(mode.size());
  const auto singular=wilson.solve(mode);
  s.require("massless periodic zero mode not solved",!singular.converged && singular.relative_residual>=.99);
  s.require("zero source solved",wilson.solve(empty).converged);
  for (std::size_t site=0; site<box.vertices; ++site) {
    const auto x=coordinate(site,sides);
    if ((x[0]+x[1]+x[3])%2) for (int a=0; a<4; ++a) mode[4*site+a]=-1.;
  }
  s.check("naive three-corner doubler",error(naive.apply(mode),empty),1e-14);
  const auto lifted=wilson.apply(mode);
  for (auto& z : mode) z*=6.;
  s.check("Wilson term raises doubler by 2 r per pi direction",error(lifted,mode),1e-14);
  s.require("reject singular even-odd diagonal",rejects([&]{naive.solve(mode,{1e-8,200,true});}));
}

void dense_reference(Suite& s) {
  auto box=topology::torus_lattice({2,2,2,4});
  constexpr Sides sides{2,2,2,4};
  GaugeField<U1Group> u({},box);
  for (std::size_t e=0; e<box.edges.size(); ++e) {
    const auto [x,y]=box.edges[e];
    const auto a=coordinate(x,sides),b=coordinate(y,sides);
    int mu=0;
    while (mu<4 && a[mu]==b[mu]) ++mu;
    u.set(e,physis::symmetry::U1::from_angle(.3*std::sin(.17*(x+1)*(mu+1))+.21*std::cos(.4*(x+2)-mu)));
  }
  WilsonDirac d(u,sides,{.23,.9,{.22,-.16,.57,pi}});
  const auto rhs=d.point_source(5,1,0);
  const auto full=d.solve(rhs,{1e-12,500});
  const auto reduced=d.solve(rhs,{1e-12,500,true});
  s.require("full and Schur solves meet true residual",full.converged && reduced.converged);
  s.check("odd site reconstruction vs full solve",error(full.field,reduced.field),2e-12);
  // Dense shifted matrices and four simultaneous right sides, SciPy.
  const std::array<std::size_t,5> which{0,3,21,97,120};
  const std::array<C,5> expected{
    C(.00336402648779051,-.0022773559235979182),C(-.05490123881929893,.014113403076629378),
    C(.28106765710657344,0.),C(-.00116035844038228,-.0010743119185568826),
    C(-.00132990698788549,.00021799707366715402)};
  double worst=0;
  for (std::size_t i=0; i<which.size(); ++i)
    worst=std::max(worst,std::abs(full.field[which[i]]-expected[i]));
  s.check("complex propagator components vs dense SciPy",worst,1e-12);
  const auto measurement=d.pseudoscalar(5,{1e-12,500,true});
  const std::array<double,4> correlator{.4012032189704712,.06377459995916623,.03825905506304852,.0624894407212993};
  worst=0;
  for (std::size_t t=0; t<4; ++t)
    worst=std::max(worst,std::abs(measurement.correlator.at(t)-correlator[t]));
  s.check("point-source correlator vs dense SciPy",worst,1e-12);
  s.require("reported worst column residual",measurement.worst_residual<=1e-12);
}

template<class G> void nonabelian(Suite& s,G group) {
  auto box=topology::torus_lattice({2,2,2,4});
  constexpr Sides sides{2,2,2,4};
  constexpr WilsonParameters p{.17,1.,{.1,-.2,.3,pi}};
  calx::random::Stream rng(903,0,0,0);
  GaugeField<G> u(group,box);
  u.randomise(rng);
  WilsonDirac d(u,sides,p);
  SpinorField a(d.dimension()),b(d.dimension());
  for (auto& z : a) z=C(rng.uniform()-.5,rng.uniform()-.5);
  for (auto& z : b) z=C(rng.uniform()-.5,rng.uniform()-.5);
  const auto expected=d.apply(a);
  const auto adjoint=d.apply(b,true);
  s.check("adjoint inner product",std::abs(inner(b,expected)-inner(adjoint,a)),2e-12);
  s.check("gamma5 Hermiticity",error(d.gamma5(d.apply(d.gamma5(b))),adjoint),1e-13);
  const auto propagator=d.solve(a,{1e-11,500,true});
  s.require("non-Abelian solve converged",propagator.converged);
  std::vector<typename G::Element> g;
  for (std::size_t i=0; i<d.sites(); ++i) g.push_back(group.random(rng));
  u.transform(g);
  WilsonDirac transformed(u,sides,p);
  const auto rotate=[&](const SpinorField& x) {
    SpinorField result(x.size());
    for (std::size_t i=0; i<d.sites(); ++i) for (std::size_t spin=0; spin<4; ++spin)
      for (std::size_t c=0; c<d.colours(); ++c) for (std::size_t j=0; j<d.colours(); ++j) {
        const auto entry=[&](const auto& element) {
          if constexpr (requires {element.matrix();}) return element.matrix()[c][j];
          else return element(c,j);
        };
        result[d.index(i,spin,c)]+=entry(g[i])*x[d.index(i,spin,j)];
      }
    return result;
  };
  s.check("site-local gauge covariance",error(transformed.apply(rotate(a)),rotate(expected)),2e-13);
  s.check("operator snapshots its links",error(d.apply(a),expected),1e-15);
  const auto after=transformed.solve(rotate(a),{1e-11,500,true});
  s.require("transformed solve converged",after.converged);
  s.check("covariance of the solved spinor",error(after.field,rotate(propagator.field)),2e-11);
  const auto left=d.pseudoscalar(3,{1e-11,500,true}).correlator;
  const auto right=transformed.pseudoscalar(3,{1e-11,500,true}).correlator;
  double worst=0;
  for (std::size_t i=0; i<left.size(); ++i) worst=std::max(worst,std::abs(left[i]-right[i]));
  s.check("gauge invariance after sum over source colours",worst,1e-11);
}

void guards(Suite& s) {
  auto box=topology::torus_lattice({2,2,2,2});
  constexpr Sides sides{2,2,2,2};
  GaugeField<SUNGroup> u(SUNGroup{3},box);
  const WilsonDirac d(u,sides,{.1});
  s.require("reject malformed spinor",rejects([&]{d.apply(SpinorField(4));}));
  s.require("reject invalid solver parameters",rejects([&]{d.solve(SpinorField(d.dimension()),{0.,5});}));
  s.require("reject invalid source colour",rejects([&]{d.point_source(1,1,3);}));
  s.require("reject wrong extents",rejects([&]{WilsonDirac other(u,{2,2,2,3},{.1});}));
  s.require("reject invalid mass",rejects([&]{WilsonDirac other(u,sides,{std::numeric_limits<double>::infinity()});}));
  u.links()[0](0,0)=-1;
  s.require("reject unitary links of determinant minus one",rejects([&]{WilsonDirac other(u,sides,{.1});}));
  u.links()[0].a.clear();
  s.require("reject malformed link storage",rejects([&]{WilsonDirac other(u,sides,{.1});}));
  u.links().clear();
  s.require("reject truncated link list",rejects([&]{WilsonDirac other(u,sides,{.1});}));
}
}  // namespace

int main() {
  Suite s;
  free_fermion(s);
  doublers(s);
  dense_reference(s);
  nonabelian(s,SU2Group{});
  nonabelian(s,SUNGroup{3});
  guards(s);
  return s.done();
}
