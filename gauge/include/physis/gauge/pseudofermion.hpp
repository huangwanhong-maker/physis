// SU(2) hybrid Monte Carlo with a pair of mass-degenerate Wilson flavours.
// Left link velocities T_a = -i sigma_a/2. See pseudofermion.md.
#pragma once

#include <physis/gauge/wilson_fermion.hpp>
#include <calx/random/stream.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <numbers>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::gauge {

using LinkMomenta=std::vector<symmetry::Vector3>;

struct AuxiliaryFields {
  SpinorField phi;
  LinkMomenta momentum;
};

struct HmcPotential {
  double gauge=0;
  double fermion=0;
  LinkMomenta force;               // -dS/d(left algebra displacement), including gauge force
  double worst_residual=0;
  std::size_t iterations=0;
};

struct HmcProposal {
  double initial=0,final=0,delta_h=0;
  double worst_residual=0;
  std::size_t iterations=0;       // sum over both solves and all force calls
};

struct TwoFlavourUpdate {
  HmcProposal proposal;
  double probability;
  bool accepted;
};

class AcceptanceDiagnostics {
  std::size_t count_=0,accepted_=0;
  long double probability_=0,energy_=0;
  double rms_=0,residual_=0;

public:
  void add(const TwoFlavourUpdate& u) {
    if (!(u.probability>=0 && u.probability<=1) || !std::isfinite(u.proposal.delta_h) ||
        !(std::isfinite(u.proposal.worst_residual) && u.proposal.worst_residual>=0))
      throw std::invalid_argument("HMC: invalid diagnostics");
    ++count_;
    accepted_+=u.accepted;
    probability_+=(u.probability-probability_)/count_;
    energy_+=(u.proposal.delta_h-energy_)/count_;
    const double w=1./count_;
    rms_=std::hypot(std::sqrt(1.-w)*rms_,std::sqrt(w)*u.proposal.delta_h);
    residual_=std::max(residual_,u.proposal.worst_residual);
  }
  std::size_t count() const { return count_; }
  std::size_t accepted() const { return accepted_; }
  double fraction() const { return count_ ? static_cast<double>(accepted_)/count_ : 0.; }
  double mean_probability() const { return static_cast<double>(probability_); }
  double mean_delta_h() const { return static_cast<double>(energy_); }
  double rms_delta_h() const { return rms_; }
  double worst_residual() const { return residual_; }
};

namespace pseudofermion_detail {

using C=std::complex<double>;
using Pair=std::array<C,2>;
using Field=GaugeField<SU2Group>;

inline Pair transport(const symmetry::Matrix2c& u,const Pair& x) {
  return {u[0][0]*x[0]+u[0][1]*x[1],u[1][0]*x[0]+u[1][1]*x[1]};
}

inline Pair generator(std::size_t k,const Pair& v) {
  constexpr C c{0,-.5};
  if (k==0) return {c*v[1],c*v[0]};
  if (k==1) return {-.5*v[1],.5*v[0]};
  return {c*v[0],-c*v[1]};
}

inline double real_dot(const Pair& a,const Pair& b) {
  return std::real(std::conj(a[0])*b[0]+std::conj(a[1])*b[1]);
}

// X=(D†D)^-1 phi, Y=D X. Contract both ends of each link with
// 2 Re Y† (delta D) X. The twist belongs to the link transport.
inline void add_force(LinkMomenta& out,const Field& field,const flow_detail::Periodic4& grid,
                      const WilsonParameters& p,const SpinorField& X,const SpinorField& Y) {
  for (std::size_t x=0; x<grid.links.size(); ++x) for (std::size_t mu=0; mu<4; ++mu) {
    const auto e=grid.links[x][mu],y=grid.next(x,mu);
    if (field.frozen(e)) continue;
    auto link=field.link(e).matrix();
    if (y<x) {
      const auto theta=p.twist[mu];
      const auto phase=std::abs(theta)==std::numbers::pi ? C(-1.) : std::polar(1.,theta);
      for (auto& row : link) for (auto& z : row) z*=phase;
    }
    for (std::size_t spin=0; spin<4; ++spin) {
      const auto t=spin^(mu<2 ? 3u : 2u);
      const auto gamma=fermion_detail::gamma[mu][spin];
      Pair forward,backward,left,right;
      for (std::size_t c=0; c<2; ++c) {
        const auto i=8*x+c, j=8*y+c;
        left[c]=Y[i+2*spin];
        right[c]=Y[j+2*spin];
        forward[c]=p.r*X[j+2*spin]-gamma*X[j+2*t];
        backward[c]=p.r*X[i+2*spin]+gamma*X[i+2*t];
      }
      forward=transport(link,forward);
      right=transport(link,right);
      for (std::size_t k=0; k<3; ++k)
        out[e][k]+=real_dot(right,generator(k,backward))-real_dot(left,generator(k,forward));
    }
  }
}

inline long double kinetic(const Field& field,const LinkMomenta& p) {
  if (p.size()!=field.links().size()) throw std::invalid_argument("HMC: invalid momentum count");
  long double total=0;
  for (std::size_t e=0; e<p.size(); ++e) for (double v : p[e]) {
    if (!std::isfinite(v) || (field.frozen(e) && v!=0))
      throw std::invalid_argument("HMC: invalid momentum on a link");
    total+=static_cast<long double>(v)*v;
  }
  if (!std::isfinite(total)) throw std::overflow_error("HMC: kinetic energy overflow");
  return total/2;
}

inline double finite(long double value) {
  if (!std::isfinite(value) || std::abs(value)>std::numeric_limits<double>::max())
    throw std::overflow_error("HMC: energy or force overflow");
  return static_cast<double>(value);
}

}  // namespace pseudofermion_detail

class TwoFlavourHmc {
  using Field=GaugeField<SU2Group>;
  using View=fermion_detail::View;
  std::array<std::size_t,4> sides_;
  WilsonParameters parameters_;
  double beta_;
  FermionSolver solver_;

  void validate(const Field& field) const {
    flow_detail::validate(field);
    for (const auto& face : field.complex().faces)
      if (face.base>=field.complex().vertices || field.complex().walk(face.base,face.boundary)!=face.base)
        throw std::invalid_argument("HMC: nonclosed gauge face");
  }

  HmcPotential evaluate(const Field& field,const flow_detail::Periodic4& grid,View phi) const {
    WilsonDirac d(field,sides_,parameters_);
    auto y=d.solve(d.gamma5(phi),solver_);
    if (!y.converged) throw std::runtime_error("HMC: failed adjoint Dirac solve");
    y.field=d.gamma5(y.field);
    const auto x=d.solve(y.field,solver_);
    if (!x.converged) throw std::runtime_error("HMC: failed Dirac solve");
    HmcPotential result;
    result.iterations=x.iterations+y.iterations;
    result.worst_residual=std::max(x.relative_residual,y.relative_residual);
    const auto norm=fermion_detail::norm(y.field);
    result.fermion=pseudofermion_detail::finite(static_cast<long double>(norm)*norm);
    result.gauge=pseudofermion_detail::finite(field.action(beta_));
    result.force=wilson_force(field);
    for (auto& v : result.force) for (double& a : v) a*=beta_/4;
    pseudofermion_detail::add_force(result.force,field,grid,parameters_,x.field,y.field);
    for (const auto& v : result.force) for (double a : v) pseudofermion_detail::finite(a);
    return result;
  }

  HmcProposal leapfrog(Field& field,View phi,LinkMomenta& momentum,double duration,std::size_t steps) const {
    using pseudofermion_detail::finite;
    if (!steps || !std::isfinite(duration) || duration/steps==0)
      throw std::invalid_argument("HMC: invalid trajectory length or step count");
    validate(field);
    const flow_detail::Periodic4 grid(field.complex(),sides_);
    const double dt=duration/steps;
    HmcProposal report;
    const auto kick=[&](const HmcPotential& v,double fraction) {
      report.worst_residual=std::max(report.worst_residual,v.worst_residual);
      report.iterations+=v.iterations;
      for (std::size_t e=0; e<momentum.size(); ++e) for (std::size_t k=0; k<3; ++k)
        momentum[e][k]=finite(std::fma(dt*fraction,v.force[e][k],momentum[e][k]));
    };
    auto potential=evaluate(field,grid,phi);
    const long double before=pseudofermion_detail::kinetic(field,momentum)+potential.gauge+potential.fermion;
    report.initial=finite(before);
    kick(potential,.5);
    for (std::size_t step=0; step<steps; ++step) {
      for (std::size_t e=0; e<momentum.size(); ++e) if (!field.frozen(e)) {
        auto v=momentum[e];
        for (auto& a : v) a*=dt;
        finite(flow_detail::dot(v,v));
        field.set(e,(symmetry::exp_su2(v)*field.link(e)).reprojected());
      }
      potential=evaluate(field,grid,phi);
      kick(potential,step+1==steps ? .5 : 1.);
    }
    const long double after=pseudofermion_detail::kinetic(field,momentum)+potential.gauge+potential.fermion;
    report.final=finite(after);
    report.delta_h=finite(after-before);
    return report;
  }

public:
  // Positive bare mass and nonnegative Wilson parameter give a strictly
  // positive Hermitian part for D, including at arbitrary gauge links.
  TwoFlavourHmc(std::array<std::size_t,4> sides,WilsonParameters parameters,double beta,
                FermionSolver solver={1e-12,2000,false})
    : sides_(sides),parameters_(parameters),beta_(beta),solver_(solver) {
    if (!(std::isfinite(beta) && beta>=0 && parameters.mass>0 && parameters.r>=0 &&
          std::isfinite(parameters.mass+4*parameters.r) && solver.tolerance>0 &&
          solver.tolerance<1 && solver.max_iterations))
      throw std::invalid_argument("HMC: invalid parameters, solver or mass");
    for (auto n : sides_) if (n<2 || (solver_.even_odd && n%2))
      throw std::invalid_argument("HMC: invalid lattice extent for solver");
    for (auto a : parameters_.twist) if (!std::isfinite(a))
      throw std::invalid_argument("HMC: invalid boundary twist");
  }

  // Conditional heat bath. Each complex eta has E |eta|² = 1.
  AuxiliaryFields refresh(const Field& field,calx::random::Stream& stream) const {
    validate(field);
    WilsonDirac d(field,sides_,parameters_);
    SpinorField eta(d.dimension());
    const double sigma=std::sqrt(.5);
    for (auto& z : eta) z={sigma*stream.normal(),sigma*stream.normal()};
    LinkMomenta p(field.links().size());
    for (std::size_t e=0; e<p.size(); ++e) if (!field.frozen(e))
      for (auto& a : p[e]) a=stream.normal();
    return {d.apply(eta,true),std::move(p)};
  }

  HmcPotential potential(const Field& field,View phi) const {
    validate(field);
    return evaluate(field,flow_detail::Periodic4(field.complex(),sides_),phi);
  }

  // Deterministic trajectory for diagnostics. No accept/reject step.
  // Negative duration reverses the integration.
  HmcProposal integrate(Field& field,View phi,LinkMomenta& p,double duration,std::size_t steps) const {
    auto trial=field;
    auto momenta=p;
    auto result=leapfrog(trial,phi,momenta,duration,steps);
    field.links().swap(trial.links());
    p.swap(momenta);
    return result;
  }

  TwoFlavourUpdate update(Field& field,calx::random::Stream& stream,double duration,std::size_t steps) const {
    auto trial=field;
    auto aux=refresh(field,stream);
    auto proposal=leapfrog(trial,aux.phi,aux.momentum,duration,steps);
    const auto log_p=std::min(0.,-proposal.delta_h);
    const bool accepted=std::log(stream.uniform())<=log_p;
    if (accepted) field.links().swap(trial.links());
    return {proposal,std::exp(log_p),accepted};
  }
};

}  // namespace physis::gauge
