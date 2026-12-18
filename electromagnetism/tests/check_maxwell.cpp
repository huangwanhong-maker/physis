#include <physis/electromagnetism/maxwell.hpp>
#include <physis/electromagnetism/magnetisation.hpp>
#include <physis/units/constants.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace {
using namespace physis::electromagnetism;
using calx::verification::Suite;
namespace disc = physis::discretisation;
using disc::Cochain;

template<class F> bool rejects(F f) {
  try { f(); } catch (const std::exception&) { return true; }
  return false;
}

double maximum(const Cochain& x) {
  double result=0.;
  for (double a : x) result=std::max(result,std::abs(a));
  return result;
}

double cavity(Suite& s,int n) {
  // TM_110 standing wave in a 1 m x 1 m x 0.2 m perfectly conducting
  // vacuum cavity. E_z is normal to the two remaining z walls.
  constexpr double c=physis::units::si::speed_of_light, mu=si::vacuum_permeability;
  constexpr double pi=std::numbers::pi;
  const auto box=disc::uniform_box({0,0,0},{1,1,.2},{n,n,2});
  const auto& x=box.complex.topology;
  const auto pec=pec_box_edges(box);
  MaxwellSystem system(x,box_medium(box,{1/(mu*c*c),mu}),pec);
  const double h=1./n, dt=.3*h/c;
  Cochain e(x.edges.size());
  for (int i=1; i<n; ++i) for (int j=1; j<n; ++j) for (int k=0; k<2; ++k)
    e.at(box.find(1,4,{i,j,k}))=.1*std::sin(pi*i*h)*std::sin(pi*j*h);
  auto u=system.initial(dt,e);
  const double initial_energy=system.energy(u);
  for (int i=0; i<n; ++i) system.advance(u);
  // Maxwell dispersion on a staggered lattice, k_x=k_y=pi, k_z=0.
  const double phase=2*n*std::asin(std::sqrt(2.)*c*dt/h*std::sin(.5*pi*h));
  double err=0;
  for (std::size_t k=0; k<e.size(); ++k)
    err=std::max(err,std::abs(u.electric[k]-e[k]*std::cos(phase))/.1);
  s.check("3D cavity mode vs discrete dispersion",err,1e-13);
  s.check("staggered energy in a lossless cavity",system.energy(u)/initial_energy-1,1e-13);
  s.check("magnetic Gauss law in Wb",maximum(system.magnetic_imbalance(u)),1e-23);
  const auto centre=box.find(1,4,{n/2,n/2,0});
  return u.electric.at(centre)/.1-std::cos(pi*std::sqrt(2.)*c*n*dt);
}

void source_and_loss(Suite& s) {
  const auto box=disc::uniform_box({0,0,0},{2,1,1},{4,3,2});
  const auto& x=box.complex.topology;
  std::vector<Dielectric> materials(x.cells(3));
  for (std::size_t i=0; i<materials.size(); ++i)
    materials[i]={.7+.2*(i%3),.8+.1*(i%7),.1+.05*(i%5)};
  auto m=box_medium(box,materials);
  const auto pec=pec_box_edges(box,{true,false,true,false,false,true});
  MaxwellSystem system(x,m,pec);
  Cochain electric(x.edges.size()), potential(x.edges.size()), drive(x.edges.size());
  for (std::size_t i=0; i<drive.size(); ++i) {
    electric[i]=.5*std::sin(.13*i);
    potential[i]=.4*std::cos(.16*i);
  }
  for (auto i : pec) electric[i]=potential[i]=0;
  const auto magnetic=disc::d1(x,potential);
  auto u=system.initial(.91*system.cfl_limit(),electric,magnetic);
  auto q=system.charge(u);
  auto q0=disc::d0_transpose(x,[&]{
    Cochain d=electric;
    for (std::size_t i=0; i<d.size(); ++i) d[i]*=m.capacitance[i];
    return d;
  }());
  double gauss=0., divergence=0., work=0., reaction=0., wall=0.;
  for (std::size_t i=0; i<q.size(); ++i) gauss=std::max(gauss,std::abs(q[i]+q0[i]));
  double energy=system.energy(u);
  const double start=energy;
  double dissipated=0, supplied=0;
  for (int j=0; j<250; ++j) {
    for (std::size_t i=0; i<drive.size(); ++i)
      drive[i]=j<100 ? .07*std::cos(.9*i-.1*j) : 0;
    const auto before=u.electric;
    const auto report=system.advance(u,drive);
    auto flow=disc::d0_transpose(x,report.current);
    for (std::size_t i=0; i<q.size(); ++i) q[i]+=u.dt*flow[i];
    const auto actual=system.charge(u);
    for (std::size_t i=0; i<q.size(); ++i) gauss=std::max(gauss,std::abs(q[i]-actual[i]));
    divergence=std::max(divergence,maximum(system.magnetic_imbalance(u)));
    for (auto i : pec) {
      wall=std::max(wall,std::abs(u.electric[i]));
      reaction=std::max(reaction,std::abs(report.current[i]-drive[i]));
    }
    double loss=0, input=0;
    for (std::size_t i=0; i<drive.size(); ++i) {
      const double mid=.5*(before[i]+u.electric[i]);
      loss+=u.dt*mid*mid*m.conductance[i];
      input-=u.dt*mid*drive[i];
    }
    const auto after=system.energy(u);
    work=std::max({work,std::abs(after-energy+loss-input),std::abs(report.ohmic_loss-loss),
                       std::abs(report.supplied-input)});
    energy=after;
    dissipated+=report.ohmic_loss;
    supplied+=report.supplied;
  }
  s.check("charge follows signed total-current continuity",gauss,2e-13);
  s.check("magnetic Gauss law in heterogeneous medium",divergence,1e-13);
  s.check("PEC tangential voltage",wall,0.);
  s.require("PEC reaction current is resolved",reaction>.1);
  s.check("per-step field, work and loss balance",work/start,1e-14);
  s.check("integrated energy budget",(energy-start+dissipated-supplied)/start,1e-13);
  s.require("loss and source are both active",dissipated>0 && std::abs(supplied)>1e-4);
}

double scipy_reference(Suite& s,int steps) {
  disc::CWComplex x;
  x.vertices=4;
  x.edges={{0,1},{1,2},{2,0},{2,3},{3,0}};
  x.faces={{0,{{0,1},{1,1},{2,1}}},{0,{{2,-1},{3,1},{4,1}}}};
  MaxwellSystem system(x,{{1.,1.7,.6,1.2,1.3},{.7,1.4},{.17,.05,.12,0.,.23}});
  auto u=system.initial(.85/steps,{.3,-.7,.9,.4,-.8},{.2,-.3});
  const Cochain current{.01,.02,-.04,.03,-.07};
  for (int i=0; i<steps; ++i) system.advance(u,current);
  auto b=system.centred_magnetic(u);
  s.require("a 2-complex has no closed volume constraints",system.magnetic_imbalance(u).empty());
  const Cochain expected{.23967118836725804,-.6988309325139215,.3359214202459642,.6127358524004771,
                         -.4351407681672001,-.13745028592932457,.597656261355253};
  Cochain result=u.electric;
  result.insert(result.end(),b.begin(),b.end());
  for (std::size_t i=0; i<result.size(); ++i) result[i]-=expected[i];
  return maximum(result);
}

void stiff_loss(Suite& s) {
  disc::CWComplex x;
  x.vertices=3;
  x.edges={{0,1},{1,2},{2,0}};
  x.faces={{0,{{0,1},{1,1},{2,1}}}};
  MaxwellSystem system(x,{{1,1,1},{1},{1e20,1e20,1e20}});
  auto free=system.initial(1.,{1,-1,0});
  const auto loss=system.advance(free);
  s.check("stiff conductor retains midpoint current",loss.current[0]-2.,1e-14);
  s.check("stiff conductor retains dissipation",loss.ohmic_loss/8e-20-1.,1e-14);
  auto driven=system.initial(1.);
  const auto report=system.advance(driven,Cochain{1e20,-1e20,0});
  s.check("total current after strong cancellation",report.current[0]-2.,1e-14);
  s.check("charge follows net current in stiff limit",system.charge(driven)[0]+report.current[0],1e-14);
}

void geometry_and_guards(Suite& s) {
  auto box=disc::box_complex({{{0,.5,2},{0,1},{0,2}}});
  const auto& x=box.complex.topology;
  const auto m=box_medium(box,std::array{Dielectric{2,4,.1},Dielectric{6,2,.5}});
  const auto edge=box.find(1,2,{1,0,0}), face=box.find(2,6,{1,0,0});
  s.check("nonuniform clipped edge capacitance",m.capacitance.at(edge)-5.,1e-14);
  s.check("conductivity on boundary half-dual",m.conductance.at(edge)-.4,1e-14);
  s.check("interface inverse permeability",m.reluctance.at(face)-.21875,1e-14);
  MaxwellSystem system(x,m);
  s.require("reject equality at CFL limit",rejects([&]{system.initial(system.cfl_limit());}));
  s.require("reject zero step",rejects([&]{system.initial(0);}));
  s.require("reject missing cells",rejects([&]{box_medium(box,std::span<const Dielectric>{});}));
  s.require("reject gain",rejects([&]{box_medium(box,{1,1,-1});}));
  s.require("reject zero star",rejects([&]{auto bad=m; bad.reluctance[0]=0; MaxwellSystem other(x,bad);}));
  s.require("reject malformed current",rejects([&]{auto u=system.initial(.01); system.advance(u,Cochain{1});}));
  s.require("reject invalid incidence",rejects([&]{
    auto y=x; y.faces[0].boundary.pop_back(); MaxwellSystem other(y,m);
  }));
  MaxwellSystem wall(x,m,{edge});
  s.require("reject nonzero constrained voltage",rejects([&]{
    Cochain v(x.edges.size()); v[edge]=.1; wall.initial(.01,v);
  }));
  const auto torus=morphe::topology::torus_lattice({3,3,3});
  const auto size=torus.edges.size();
  MaxwellSystem periodic(torus,{Cochain(size,1),Cochain(torus.faces.size(),1),Cochain(size,0)});
  s.check("3D periodic sufficient CFL bound h/(2c)",periodic.cfl_limit()-.5,1e-14);
  auto u=periodic.initial(.4);
  Cochain pulse(size);
  pulse[0]=1.;
  periodic.advance(u,pulse);
  const auto charge=periodic.charge(u);
  s.check("positive impressed current depletes tail",charge[torus.edges[0][0]]+.4,1e-15);
  s.check("positive impressed current charges head",charge[torus.edges[0][1]]-.4,1e-15);
  pulse.back()=std::numeric_limits<double>::infinity();
  const auto old=u;
  s.require("failed step is atomic",rejects([&]{periodic.advance(u,pulse);}) &&
            old.electric==u.electric && old.magnetic==u.magnetic);
}
}  // namespace

int main() {
  Suite s;
  const double coarse=cavity(s,8), fine=cavity(s,16);
  s.check("joint mesh and time refinement vs continuum TM110",coarse/fine-4.,.04);
  source_and_loss(s);
  const double a=scipy_reference(s,128), b=scipy_reference(s,256);
  s.check("driven lossy two-face system vs SciPy exponential",b,1e-5);
  s.check("second-order time convergence",a/b-4.,.002);
  stiff_loss(s);
  geometry_and_guards(s);
  return s.done();
}
