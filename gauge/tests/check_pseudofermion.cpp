#include <physis/gauge/pseudofermion.hpp>
#include <calx/verification/check.hpp>
#include <morphe/topology/constructions.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <stdexcept>

namespace {
using namespace physis::gauge;
using namespace physis::symmetry;
using calx::verification::Suite;
using Field=GaugeField<SU2Group>;
constexpr std::array<std::size_t,4> sides{2,2,2,2};
constexpr FermionSolver solve{1e-13,500,true};

template<class F> bool rejects(F f) {
  try { f(); } catch (const std::exception&) { return true; }
  return false;
}

double link_error(const Field& a,const Field& b) {
  double worst=0;
  for (std::size_t e=0; e<a.links().size(); ++e) worst=std::max(worst,(a.link(e)-b.link(e)).norm());
  return worst;
}

void determinant(Suite& s,const CWComplex& grid) {
  Field u({},grid);
  const auto e=flow_detail::Periodic4(grid,sides).links[0][0];
  u.set(e,exp_su2({0.,0.,-1.26}));
  for (std::size_t i=0; i<grid.edges.size(); ++i) if (i!=e) u.freeze(i,{});
  TwoFlavourHmc model(sides,{.25},0.,solve);
  WilsonDirac d(u,sides,{.25});
  SpinorField phi(d.dimension());
  for (std::size_t j=0; j<phi.size(); ++j) phi[j]={.3*std::sin(.7*j),.15*std::cos(.27*j)};
  const auto potential=model.potential(u,phi);
  s.check("pseudofermion action vs dense SciPy inversion",potential.fermion-.4499596554667573,1e-12);
  s.check("fermion force vs dense action derivative",potential.force[e][2]+.0018741501632326314,1e-10);
  // Sum over a complete eta basis instead of a stochastic expectation.
  // phi_i=D^dagger eta_i, fixed inside each derivative.
  double force=0, error=0;
  for (std::size_t i=0; i<phi.size(); ++i) {
    SpinorField eta(phi.size());
    eta[i]=1.;
    const auto sample=model.potential(u,d.apply(eta,true));
    force+=sample.force[e][2];
    error=std::max(error,std::abs(sample.fermion-1.));
  }
  s.check("heat-bath quadratic form on a complete basis",error,1e-12);
  s.check("basis-summed force vs dense log determinant derivative",force+.27360864149272857,1e-8);

  // Stationary one-link distribution with all other links fixed.
  // Independent Haar quadrature of the exact determinant, see guide.
  TwoFlavourHmc sampler(sides,{.25},.21,{1e-11,500,true});
  calx::random::Stream rng(14003,0,0,0);
  AcceptanceDiagnostics diagnostics;
  constexpr int draws=512;
  double mean=0,second=0,exp_dh=0,rejected=0;
  for (int j=-16; j<draws; ++j) {
    const auto old=u.link(e);
    auto result=sampler.update(u,rng,2.2,3);
    if (!result.accepted) rejected=std::max(rejected,(u.link(e)-old).norm());
    if (j<0) continue;
    const double t=u.link(e).a0;
    mean+=t/draws;
    second+=t*t/draws;
    diagnostics.add(result);
    exp_dh+=std::exp(-result.proposal.delta_h)/draws;
  }
  s.check("one-link class coordinate vs exact Haar mean",mean-.10047166391293705,.10);
  s.check("one-link second moment vs exact Haar quadrature",second-.25228884081006314,.065);
  s.check("equilibrium mean exp(-delta H)",exp_dh-1.,.06);
  s.require("sample covers accepted and rejected updates",diagnostics.count()==draws &&
            diagnostics.accepted()>draws/2 && diagnostics.accepted()<draws);
  s.check("rejection leaves the gauge field unchanged",rejected,0.);
  s.check("empirical vs predicted acceptance",diagnostics.fraction()-diagnostics.mean_probability(),.06);
  s.require("Hamiltonian and solver diagnostics",diagnostics.rms_delta_h()>0 &&
            diagnostics.rms_delta_h()>=std::abs(diagnostics.mean_delta_h()) && diagnostics.worst_residual()<=1e-11);
}

void dynamics(Suite& s,const CWComplex& grid) {
  Field field({},grid);
  calx::random::Stream rng(8716,0,0,0);
  field.randomise(rng);
  field.freeze(1,field.link(1));
  auto weights=std::vector<double>(grid.faces.size());
  for (std::size_t f=0; f<weights.size(); ++f) weights[f]=.8+.1*(f%5);
  field.set_couplings(weights);
  const WilsonParameters params{.51,.87,{.09,.17,-.58,2.86}};
  const TwoFlavourHmc model(sides,params,1.92,solve);
  const auto aux=model.refresh(field,rng);
  const auto& phi=aux.phi;
  const auto at=model.potential(field,phi);
  s.require("frozen links have zero momentum and force",at.force[1]==Vector3{} && aux.momentum[1]==Vector3{});
  // Differentiate along independent Lie algebra directions, including
  // backwards hops and links through all four twisted seams.
  double worst=0;
  const flow_detail::Periodic4 layout(grid,sides);
  for (std::size_t base : {0u,15u}) for (auto e : layout.links[base]) for (int j=0; j<3; ++j) {
    const auto action=[&](double h) {
      Vector3 v{};
      v[j]=h;
      auto moved=field;
      moved.set(e,exp_su2(v)*field.link(e));
      const auto eval=model.potential(moved,phi);
      return eval.gauge+eval.fermion;
    };
    constexpr double h=1e-3;
    const double derivative=(action(-2*h)-8*action(-h)+8*action(h)-action(2*h))/(12*h);
    worst=std::max(worst,std::abs(derivative+at.force[e][j]));
  }
  s.check("gauge plus fermion force vs central Lie differences",worst,2e-7);
  auto transformed=field;
  std::vector<SU2> g;
  for (std::size_t x=0; x<grid.vertices; ++x) g.push_back(haar_su2(rng));
  transformed.transform(g);
  auto rotated=phi;
  for (std::size_t i=0; i<phi.size(); i+=2) {
    const auto a=g[i/8].matrix();
    for (int c=0; c<2; ++c) rotated[i+c]=a[c][0]*phi[i]+a[c][1]*phi[i+1];
  }
  const auto after=model.potential(transformed,rotated);
  s.check("pseudofermion gauge invariance",after.fermion-at.fermion,1e-10);
  worst=0;
  for (std::size_t e=0; e<grid.edges.size(); ++e) {
    const auto& a=at.force[e];
    const auto& b=after.force[e];
    const auto w=g[grid.edges[e][0]];
    worst=std::max(worst,(w*SU2{0,a[0],a[1],a[2]}*w.inverse()-SU2{0,b[0],b[1],b[2]}).norm());
  }
  s.check("Lie force covariance at every link tail",worst,1e-10);

  auto u=field;
  auto p=aux.momentum;
  const auto forward=model.integrate(u,phi,p,.23,5);
  s.check("fixed link held during molecular dynamics",(u.link(1)-field.link(1)).norm(),0.);
  const auto reverse=model.integrate(u,phi,p,-.23,5);
  s.check("reversible link trajectory",link_error(field,u),1e-10);
  worst=0;
  for (std::size_t e=0; e<p.size(); ++e) for (std::size_t j=0; j<3; ++j)
    worst=std::max(worst,std::abs(p[e][j]-aux.momentum[e][j]));
  s.check("reversible momentum trajectory",worst,1e-10);
  s.check("reverse energy defect",forward.delta_h+reverse.delta_h,1e-9);
  auto drift=[&](std::size_t n) {
    auto links=field;
    auto momenta=aux.momentum;
    return model.integrate(links,phi,momenta,.23,n).delta_h;
  };
  s.check("leapfrog energy defect refinement",drift(5)/drift(10)-4.,.15);

  auto trial=field;
  const auto fail=TwoFlavourHmc(sides,params,1.92,{1e-13,1,true});
  s.require("failed solves do not commit",rejects([&]{fail.update(trial,rng,.4,3);}) && link_error(trial,field)==0.);
  s.require("reject zero duration",rejects([&]{model.integrate(trial,phi,p,0,3);}));
  s.require("reject no steps",rejects([&]{model.integrate(trial,phi,p,.2,0);}));
  s.require("reject invalid mass",rejects([&]{TwoFlavourHmc invalid(sides,{0.},1.);}));
  s.require("reject malformed pseudofermion",rejects([&]{model.potential(trial,SpinorField(2));}));
  p[1][2]=.01;
  s.require("reject momentum on frozen link",rejects([&]{model.integrate(trial,phi,p,.1,1);}));
}
}  // namespace

int main() {
  Suite s;
  const auto grid=morphe::topology::torus_lattice({2,2,2,2});
  determinant(s,grid);
  dynamics(s,grid);
  return s.done();
}
