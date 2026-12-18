#include <physis/quantum_gravity/causal_triangulation.hpp>
#include <physis/spacetime/dimensions.hpp>
#include <physis/spacetime/regge.hpp>
#include <morphe/algebra/chain_complex.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
namespace space=physis::spacetime;
using namespace physis::quantum_gravity::cdt;
using calx::verification::Suite;

template<class F> bool rejects(F f) {
  try { f(); } catch (const std::exception&) { return true; }
  return false;
}

void strips(Suite& s) {
  double error=0;
  bool topology=true,orientation=true;
  for (std::size_t l=1; l<=4; ++l) for (std::size_t m=1; m<=4; ++m) {
    std::string word="U"+std::string(m,'D')+std::string(l-1,'U');
    int count=0;
    do {
      ++count;
      const Cylinder c({word});
      const auto& x=c.complex();
      x.validate();
      topology&=x.euler_characteristic()==0 && c.length(0)==l && c.length(1)==m;
      std::vector<int> sign(x.edges.size());
      for (const auto& f : x.faces) for (auto edge : f.boundary) sign[edge.edge]+=edge.sign;
      for (std::size_t i=0; i<sign.size(); ++i)
        orientation&=sign[i]==(i<l ? 1 : i<l+m ? -1 : 0);
    } while (std::next_permutation(word.begin()+1,word.end()));
    const Bridge one(l,m,1,.39);
    error=std::max({error,std::abs(std::exp(one.log_amplitude())/std::pow(.39,l+m)-count),
                    std::abs(one.volume().mean-l-m),std::abs(one.volume().variance)});
  }
  s.check("marked strip weights by exhaustive word enumeration",error,5e-14);
  s.require("oriented boundary and opposite interior incidences",orientation);
  s.require("all enumerated strips validate, including loops",topology);
  Stream rng(321,0,0,0);
  std::map<std::string,int> frequency;
  for (int i=0; i<30000; ++i) ++frequency[draw_strip(3,3,rng)];
  double chi2=0.;
  for (const auto& [word,n] : frequency) chi2+=(n-3000.)*(n-3000.)/3000.;
  s.require("uniform conditional strip sampler",frequency.size()==10 && chi2<42.);
}

void geometry(Suite& s) {
  const Cylinder regular({"UDUDUDUD","UDUDUDUD"});
  s.require("directed timelike reachability",regular.future(0)==std::vector<std::size_t>{4,7,8,10,11});
  s.require("no return from final boundary",regular.future(8).empty());
  s.require("flat interior and boundary angles",std::all_of(regular.deficit_angles().begin(),
            regular.deficit_angles().end(),[](double x){return x==0.;}));
  const Cylinder c({"UUDDUDUD","UDUUDDUD"});
  const auto& x=c.complex();
  x.validate();
  const auto betti=morphe::algebra::betti(x.chain_complex(),2);
  s.require("cylinder Betti numbers over F2",betti==std::vector<std::size_t>{1,1,0});
  // This cylinder has distinct vertex triples and so also admits a
  // simplicial Regge description. Compare every boundary and bulk hinge.
  std::vector<space::Vertices> triangles;
  for (const auto& f : x.faces) {
    space::Vertices v;
    for (auto step : f.boundary) v.push_back(x.edges[step.edge][step.sign==1 ? 0 : 1]);
    triangles.push_back(v);
  }
  const space::ReggeComplex regge(triangles);
  const auto angles=regge.deficits([](std::size_t,std::size_t){return 1.;});
  double worst=0.,largest=0.;
  for (std::size_t i=0; i<angles.size(); ++i) {
    worst=std::max(worst,std::abs(angles[i]-c.deficit_angles()[regge.hinges()[i][0]]));
    largest=std::max(largest,std::abs(angles[i]));
  }
  s.require("nontrivial curvature",largest>1.);
  s.check("Wick-rotated defects vs simplicial Regge geometry",worst,3e-15);
  const auto graph=space::dual_graph(x);
  s.require("dual spacetime diffusion graph",graph.vertices()==x.faces.size() &&
            graph.neighbour.size()==3*graph.vertices()-c.length(0)-c.length(2));

  Stream rng(71,2,0,0);
  const Bridge bridge(1,3,5);
  bool valid=true;
  double max_angle=0.;
  for (int k=0; k<50; ++k) {
    const auto path=bridge.draw(rng);
    const auto& mesh=path.complex();
    mesh.validate();
    valid&=path.length(0)==1 && path.length(5)==3 && mesh.euler_characteristic()==0;
    valid&=mesh.faces.size()==2*mesh.vertices-4 && mesh.edges.size()==mesh.vertices+mesh.faces.size();
    max_angle=std::max(max_angle,std::abs(std::accumulate(path.deficit_angles().begin(),
                                                         path.deficit_angles().end(),0.)));
  }
  s.require("assembled sampled cylinders preserve topology and boundaries",valid);
  s.check("Gauss-Bonnet including boundary turning angles",max_angle,3e-14);
}

void kernels(Suite& s) {
  const Bridge path(3,4,4,.4);
  // Independent 60-digit transfer matrix products in the guide.
  s.check("log partition vs direct transfer",path.log_amplitude()+8.474091561478360332,5e-14);
  s.check("volume mean vs weighted matrix multiplication",path.volume().mean-19.50228583893881126,5e-14);
  s.check("volume variance vs weighted matrix multiplication",path.volume().variance-24.56166766941945543,8e-14);
  s.check("two-slice joint law",std::exp(path.log_joint(1,2,3,5))-.01266278460845084953,1e-15);
  s.check("marked reversal factor",path.log_amplitude()-Bridge(4,3,4,.4).log_amplitude()-std::log(.75),1e-14);

  const Bridge bridge(2,5,5);
  double sum_lengths=0,error=0,total=0;
  for (std::size_t t=0; t<=5; ++t) {
    double mass=0,m=0,v=0;
    for (std::size_t i=1; i<=150; ++i) {
      const auto p=std::exp(bridge.log_probability(t,i));
      mass+=p;
      m+=i*p;
      v+=i*i*p;
    }
    auto stats=bridge.slice(t);
    sum_lengths+=stats.mean*(t==0 || t==5 ? 1 : 2);
    error=std::max({error,std::abs(mass-1.),std::abs(m-stats.mean),std::abs(v-m*m-stats.variance)});
  }
  s.check("analytic profiles vs directly summed marginals",error,1e-13);
  s.check("mean volume from sliced lengths",sum_lengths-bridge.volume().mean,1e-13);
  for (std::size_t i=1; i<=150; ++i)
    total+=std::exp(Bridge(2,i,2).log_amplitude()+Bridge(i,5,3).log_amplitude());
  s.check("marked composition has no extra gluing length",std::log(total)-bridge.log_amplitude(),5e-15);
  s.require("boundary and simultaneous constraints",bridge.log_probability(0,2)==0. &&
            bridge.log_probability(5,1)==-std::numeric_limits<double>::infinity() &&
            bridge.log_joint(2,3,2,2)==-std::numeric_limits<double>::infinity());
}

void critical(Suite& s) {
  constexpr std::size_t t=1000;
  const Bridge b(1,1,t);
  s.check("critical unit-loop amplitude",b.log_amplitude()+2*std::log(t+1.),3e-13);
  const auto v=b.volume();
  s.check("quadratic critical volume growth",v.mean/(2.*t*(t+2)/3)-1.,5e-13);
  s.check("critical volume fluctuations",v.variance/(4.*t*(t-1)*(t+2)*(t+3)/45)-1.,5e-13);
  constexpr double r=341.,a=r*(t-r)/(t+1.);
  s.check("critical slice height",b.slice(341).mean/(1+2*a)-1.,1e-12);
  s.check("critical slice variance",b.slice(341).variance/(2*a*(1+a))-1.,1e-12);
  const auto cold=Bridge(1,1,1000,1e-20);
  s.require("tiny partition handled in log space",std::isfinite(cold.log_amplitude()) && cold.log_amplitude()<-90000.);
  s.check("minimum volume in strong suppression limit",cold.volume().mean-2000.,1e-12);
  s.check("limiting unit-length profile",cold.slice(500).mean-1.,1e-14);
}

void sampling(Suite& s) {
  constexpr int count=30000;
  double largest_pull=0.,worst_ratio=0.,profile=0.;
  Stream rng(493,3,2,1);
  for (const auto& b : {Bridge(2,5,5),Bridge(5,2,5,.46),Bridge(1,1,5,.42)}) {
    const auto stats=b.volume();
    double sum=0.,sum2=0.,mid=0.;
    for (int draw=0; draw<count; ++draw) {
      const auto history=b.draw_lengths(rng);
      double volume=0.;
      for (std::size_t i=1; i<history.size(); ++i) volume+=history[i-1]+history[i];
      sum+=volume;
      sum2+=volume*volume;
      mid+=history[2];
    }
    const auto slice=b.slice(2);
    largest_pull=std::max(largest_pull,std::abs(sum/count-stats.mean)/std::sqrt(stats.variance/count));
    worst_ratio=std::max(worst_ratio,std::abs((sum2/count-std::pow(sum/count,2))/stats.variance-1.));
    profile=std::max(profile,std::abs(mid/count-slice.mean)/std::sqrt(slice.variance/count));
  }
  s.check("independent unbounded bridge volume",largest_pull,5.,"standard errors");
  s.check("independent unbounded bridge slice",profile,5.,"standard errors");
  s.check("sampled volume variance relative error",worst_ratio,.06);
}

void continuum(Suite& s) {
  const auto exact=log_continuum(2,3,1,.6);
  s.check("positive Lambda vs mpmath",exact+3.582881825957595427,2e-14);
  s.check("critical continuum vs mpmath",log_continuum(2,3,1,0)+2.1036066770570634,2e-14);
  s.check("large time underflow protection",log_continuum(2,3,1500,1)+3002.92055845832016,1e-12);
  s.check("short time diagonal cancellation",log_continuum(1,1,1e-10,0)-10.247413341466833,1e-13);
  auto error=[&](std::size_t n) {
    const double g=.5/std::cosh(std::sqrt(.6)/n);
    return Bridge(2*n,3*n,n,g).log_amplitude()+std::log(static_cast<double>(n))-exact;
  };
  s.check("second-order lattice approach to marked continuum propagator",error(20)/error(40)-4.,.001);
  s.check("continuum normalization per unit exit length",error(160),6e-6);
}

void guards(Suite& s) {
  s.require("empty slice",rejects([]{Bridge(1,0,1);}));
  s.require("supercritical fugacity",rejects([]{Bridge(1,1,1,.51);}));
  s.require("nonfinite fugacity",rejects([]{Bridge(1,1,1,std::numeric_limits<double>::quiet_NaN());}));
  s.require("zero steps",rejects([]{Bridge(1,1,0);}));
  s.require("oversized interval",rejects([]{Bridge(1,1,std::numeric_limits<std::size_t>::max());}));
  s.require("overflowing strip",rejects([]{Bridge(1,std::numeric_limits<std::size_t>::max(),1);}));
  s.require("backward observations",rejects([]{Bridge(1,1,4).log_joint(3,1,2,1);}));
  s.require("out-of-bounds observation",rejects([]{Bridge(1,1,4).slice(5);}));
  s.require("unmarked word",rejects([]{Cylinder({"DU"});}));
  s.require("nontriangle symbol",rejects([]{Cylinder({"UxD"});}));
  s.require("empty exit",rejects([]{Cylinder({"UUU"});}));
  s.require("incompatible seam",rejects([]{Cylinder({"UDD","UD"});}));
  s.require("invalid vertex",rejects([]{Cylinder({"UD"}).future(2);}));
  s.require("invalid continuum parameters",rejects([]{log_continuum(1,1,0.,1.);}));
}
}  // namespace

int main() {
  Suite s;
  strips(s);
  geometry(s);
  kernels(s);
  critical(s);
  sampling(s);
  continuum(s);
  guards(s);
  return s.done();
}
