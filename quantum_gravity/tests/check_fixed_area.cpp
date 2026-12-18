#include <physis/quantum_gravity/fixed_area.hpp>
#include <physis/statistical_mechanics/ising.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace physis::quantum_gravity::cdt;
using calx::verification::Suite;
namespace sm=physis::statistical_mechanics;
constexpr Ising matter{.45,1.1,.75,.09};

template<class F> bool rejects(F f) {
  try { f(); } catch (const std::exception&) { return true; }
  return false;
}

void counts(Suite& s) {
  const FixedArea tiny(2,3,3,13);
  s.require("independent strip enumeration",tiny.count()==68);
  std::set<std::vector<std::string>> geometries;
  std::vector<int> multiplicities(4);
  bool area=true;
  for (int rank=0; rank<68; ++rank) {
    const auto words=tiny.words(rank);
    geometries.insert(words);
    const Cylinder c(words);
    c.complex().validate();
    area&=c.complex().faces.size()==13 && c.complex().vertices==9 && c.length(0)==2 && c.length(3)==3;
    ++multiplicities.at(c.length(1));
  }
  s.require("rank identifies a unique cylinder",geometries.size()==68);
  s.require("common area and boundaries",area);
  s.require("slice multiplicities include all edge orderings",multiplicities==std::vector<int>{0,20,36,12});
  s.require("one strip",FixedArea(3,4,1,7).count()==15);
  s.require("single intermediate length",FixedArea(3,4,2,13).count()==150);
  const FixedArea big(2,3,6,95);
  s.require("count beyond 64 bits",big.count()==Integer("2863564752861963845411214"));
  s.check("log of exact count",big.log_count()-56.31410949764054,2e-14);
  s.require("large final rank",big.at(big.count()-1).complex().faces.size()==95);
  Stream rng(171,2,0,0);
  bool valid=true;
  for (int i=0; i<15; ++i) {
    auto c=big.draw(rng);
    c.complex().validate();
    valid&=c.complex().faces.size()==95 && c.length(0)==2 && c.length(6)==3;
  }
  s.require("multiword random ranks preserve fixed area",valid);
  s.check("log count past floating-point range",FixedArea(600,600,1,1200).log_count()-827.3124313875323,2e-13);
  // The marked propagator is the generating function of the integer counts.
  double z=0,mean=0,second=0;
  for (int n=8; n<=42; n+=2) {
    double w=FixedArea(2,2,3,n).count().to_double()*std::pow(.2,n);
    z+=w; mean+=n*w; second+=n*n*w;
  }
  const Bridge exact(2,2,3,.2);
  s.check("area sum against grand-canonical propagator",std::log(z)-exact.log_amplitude(),1e-13);
  s.check("weighted area sum",mean/z-exact.volume().mean,1e-12);
  s.check("weighted area second cumulant",second/z-std::pow(mean/z,2)-exact.volume().variance,1e-11);
}

// Independent enumeration in the existing dense Ising model, including
// the constant contribution of loops and the sum over parallel edges.
SpinLaw enumerate(const Cylinder& c,Ising p) {
  const auto& x=c.complex();
  sm::IsingModel m(x.vertices);
  std::fill(m.h.begin(),m.h.end(),p.field);
  double offset=0;
  for (std::size_t k=0; k<x.edges.size(); ++k) {
    const auto [i,j]=x.edges[k];
    const auto coupling=k<x.vertices ? p.spatial : p.temporal;
    if (i==j) offset-=coupling;
    else m.couple(i,j,m.J(i,j)+coupling);
  }
  const auto law=sm::exact_law(m,p.beta);
  double mean=0,ve=0,vm=0;
  for (std::size_t k=0; k<law.energy.size(); ++k) {
    const double total=2.*std::popcount(k)-x.vertices;
    mean+=law.probability[k]*total;
    vm+=law.probability[k]*total*total;
    ve+=law.probability[k]*std::pow(law.energy[k]-law.mean_energy,2);
  }
  return {law.log_partition-p.beta*offset,{law.mean_energy+offset,ve},{mean,vm-mean*mean}};
}

void rows(Suite& s) {
  const FixedArea tiny(2,3,3,13);
  double partition=0,first=0,second=0;
  for (int i=0; i<68; ++i) {
    const auto c=tiny.at(i);
    for (const auto p : {matter,Ising{.7,-.32,.66,-.071}}) {
      const auto a=ising(c,p),b=enumerate(c,p);
      partition=std::max(partition,std::abs(a.log_partition-b.log_partition));
      first=std::max({first,std::abs(a.energy.mean-b.energy.mean),
                            std::abs(a.magnetization.mean-b.magnetization.mean)});
      second=std::max({second,std::abs(a.energy.variance-b.energy.variance),
                              std::abs(a.magnetization.variance-b.magnetization.variance)});
    }
  }
  s.check("all 68 cylinders, two models vs dense Ising log Z",partition,5e-13);
  s.check("mean energy and total spin vs dense Ising",first,2e-12);
  s.check("thermal variances vs dense Ising",second,1e-11);

  const auto frozen=ising(Cylinder({"UD"}),{1000.});
  s.check("cold log Z retains two aligned ground states",frozen.log_partition-4000.-std::log(2.),5e-13);
  s.check("two loop and two timelike bonds",frozen.energy.mean+4.,1e-14);
  s.check("cold spin variance",frozen.magnetization.variance-4.,1e-14);

  const auto baseline=ising(Cylinder({"UD"}),{.9,0.,.2,.3});
  const auto shifted=ising(Cylinder({"UD"}),{.9,1e24,.2,.3});
  s.check("loop offsets preserve field response",shifted.magnetization.mean-baseline.magnetization.mean,1e-14);
  s.check("loop offsets preserve thermal variance",shifted.energy.variance-baseline.energy.variance,1e-14);

  // Free-boundary chain after removing the constant loop contribution.
  constexpr int t=80;
  const auto long_chain=ising(Cylinder(std::vector<std::string>(t,"UD")),{.7,.8,.2});
  const double q=std::tanh(.28);
  double var=t+1.;
  for (int k=1; k<=t; ++k) var+=2*(t+1-k)*std::pow(q,k);
  s.check("81 spins, open-chain log Z",long_chain.log_partition-(t+1)*(.56+std::log(2.))-t*std::log(std::cosh(.28)),1e-12);
  s.check("open-chain mean energy",long_chain.energy.mean+(t+1)*.8+t*.4*q,1e-12);
  s.check("open-chain susceptibility cumulant",long_chain.magnetization.variance-var,1e-11);
}

void averages(Suite& s) {
  const FixedArea area(2,3,3,13);
  const auto exact=exact_matter(area,matter,68);
  // Independent Python enumeration of strip words and every spin, see guide.
  s.check("fully summed partition",exact.log_joint_partition-14.325173554148718,2e-13);
  s.check("quenched mean log Z",exact.quenched.log_partition-10.10522831749808,2e-13);
  s.check("annealed log mean Z",exact.annealed.log_partition-10.105665848972611,2e-13);
  s.check("pure slice profile",exact.pure_profile[1]-32./17,1e-14);
  s.check("matter-weighted slice profile",exact.annealed_profile[1]-1.8791395121823584,2e-13);
  s.require("strict Jensen inequality",exact.annealed.log_partition>exact.quenched.log_partition);
  s.require("nonuniform geometry weights",exact.effective_geometries<67.99 && exact.effective_geometries>67.9);
  for (bool joint : {false,true}) {
    auto stats=[&](double db,double dh) {
      auto p=matter;
      p.beta+=db;
      p.field+=dh;
      const auto sample=exact_matter(area,p,68);
      return joint ? sample.annealed : sample.quenched;
    };
    const auto base=stats(0.,0.);
    constexpr double h=1.e-5;
    const auto plus=stats(h,0.),minus=stats(-h,0.);
    const std::string label=joint ? "annealed" : "quenched";
    s.check(label+" energy derivative",(plus.log_partition-minus.log_partition)/(2*h)+base.energy.mean,1e-7);
    s.check(label+" variance derivative",(plus.energy.mean-minus.energy.mean)/(2*h)+base.energy.variance,1e-6);
    s.check(label+" susceptibility derivative",(stats(0.,h).magnetization.mean-stats(0.,-h).magnetization.mean)/
            (2*h*matter.beta)-base.magnetization.variance,1e-6);
  }
  const auto hot=exact_matter(area,{0.},68);
  s.check("infinite-temperature degeneracy",hot.log_joint_partition-std::log(68.)-9*std::log(2.),1e-14);
  s.check("infinite-temperature magnetization variance",hot.annealed.magnetization.variance-9.,1e-14);
  s.check("infinite-temperature geometry weights",hot.effective_geometries-68.,1e-12);
  s.check("infinite-temperature log gap",hot.annealed.log_partition-hot.quenched.log_partition,1e-14);
  // Each spatial ring is independently aligned at this temperature.
  // The absolute log weights swamp all O(1) degeneracies in floating point.
  const auto cold=exact_matter(area,{1e20,1.,0.,0.},68);
  s.check("aligned rings have equal geometry weights",cold.effective_geometries-68.,1e-12);
  s.check("cold geometry retains pure length profile",cold.annealed_profile[1]-32./17,1e-14);
  s.check("independent aligned-ring spin variance",cold.annealed.magnetization.variance-(13.+608./68),1e-13);
  // Antiferromagnetic frustration suppresses every length pair except
  // (2,2), which has 36 marked realizations. The odd exit carries |M|=1.
  const auto frustrated=exact_matter(area,{1e20,-1.,0.,0.},68);
  s.check("frustrated ground-state degeneracy",frustrated.effective_geometries-36.,1e-12);
  s.check("frustrated geometry selects even interior rings",frustrated.annealed_profile[1]-2.,1e-14);
  s.check("odd exit spin variance",frustrated.annealed.magnetization.variance-1.,1e-14);
  const auto biased=ising(Cylinder({"UDUDUD"}),{.8,1e24,0.,.09});
  const double local=std::tanh(3*.8*.09);
  s.check("small field survives dominant ring coupling",biased.magnetization.mean-6*local,1e-14);
  s.check("weak field energy fluctuations",biased.energy.variance-18*.09*.09*(1-local*local),1e-14);
  Stream rng(78,1,1,0);
  const auto sampled=sampled_matter(area,matter,6000,rng);
  s.check("importance sampling annealed log Z",sampled.annealed.log_partition-exact.annealed.log_partition,.0025);
  s.check("uniform sampling quenched log Z",sampled.quenched.log_partition-exact.quenched.log_partition,.0025);
  s.check("importance sampling profile",sampled.annealed_profile[1]-exact.annealed_profile[1],.05);
}

void guards(Suite& s) {
  const FixedArea area(2,3,3,13);
  s.require("area parity",rejects([]{FixedArea(2,3,3,12);}));
  s.require("minimum area",rejects([]{FixedArea(2,3,3,7);}));
  s.require("single strip exact area",rejects([]{FixedArea(2,3,1,7);}));
  s.require("zero steps",rejects([]{FixedArea(2,3,0,5);}));
  s.require("oversized table",rejects([]{FixedArea(2,3,3,std::numeric_limits<std::size_t>::max());}));
  s.require("negative rank",rejects([&]{area.at(-1);}));
  s.require("past-end rank",rejects([&]{area.at(area.count());}));
  s.require("geometry budget",rejects([&]{exact_matter(area,matter,67);}));
  s.require("row budget",rejects([&]{ising(area.at(0),matter,1);}));
  s.require("row mask overflow",rejects([&]{ising(Cylinder({"U"+std::string(64,'D')}),matter);}));
  s.require("invalid temperature",rejects([&]{ising(area.at(0),{-1.});}));
  s.require("nonfinite coupling",rejects([&]{ising(area.at(0),{.5,1.,std::numeric_limits<double>::infinity()});}));
  s.require("empty geometry sample",rejects([&]{Stream rng(1,1,1,1); sampled_matter(area,matter,0,rng);}));
}
}  // namespace

int main() {
  Suite s;
  counts(s);
  rows(s);
  averages(s);
  guards(s);
  return s.done();
}
