#include <physis/quantum/process_tensor.hpp>
#include <physis/quantum/non_markovian.hpp>
#include <calx/verification/check.hpp>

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
using namespace physis::quantum;
using namespace physis::quantum::open;
using calx::verification::Suite;
const Operator id=Operator::identity(2);
const Operator zero=.5*(id+pauli_z()), one=.5*(id-pauli_z());

template<class F> bool rejects(F f) {
  try { f(); } catch (const std::exception&) { return true; }
  return false;
}

Operator unit(std::size_t d,std::size_t i,std::size_t j) {
  Operator x(d);
  x(i,j)=1;
  return x;
}

Operator exchange(double angle) {
  Operator u=Operator::identity(4);
  u(1,1)=u(2,2)=std::cos(angle);
  u(2,1)=u(1,2)=Complex(0,-std::sin(angle));
  return u;
}

Intervention reset(std::size_t bit) {
  return {unit(2,bit,0),unit(2,bit,1)};
}

void coherent_memory(Suite& s) {
  // A partially damped memory, initially entangled with the system.
  const auto u=exchange(.47);
  MemoryChannel channel(2,2,{kron(id,zero+std::sqrt(.82)*one)*u,
                             kron(id,std::sqrt(.18)*unit(2,0,1))*u});
  auto joint=.6*unit(4,0,0)+.4*unit(4,3,3);
  joint(3,0)=std::polar(std::sqrt(.24),.7);
  joint(0,3)=std::conj(joint(3,0));
  const auto rotate=std::cos(.22)*id+Complex(0,-std::sin(.22))*pauli_y();
  const std::vector<Intervention> controls{{rotate},{.5*(id+pauli_y())},{zero+Complex(0,.8)*one}};
  const auto process=channel.process(joint,3);
  const auto exact=channel.response(joint,controls);
  const auto linked=process.response(controls);
  // Independent density propagation, see process_tensor.md.
  Operator reference(2);
  reference(0,0)=.28638512456812143;
  reference(0,1)=Complex(-.19600020610553323,.05581388143033312);
  reference(1,0)=std::conj(reference(0,1));
  reference(1,1)=.2099063181421283;
  s.check("direct correlated collisions vs independent reference",operator_frobenius_norm(exact-reference),2e-14);
  s.check("three Choi links vs direct evolution",operator_frobenius_norm(linked-exact),2e-14);
  s.check("retained outcome probability",std::abs(trace(linked)-.4962914427102497),2e-14);
  s.check("trace d^slots",std::abs(trace(process.choi())-8.),2e-13);
  s.check("causal prefix reduction",process.audit(false).causality_error,1e-13);
  const auto shorter=channel.process(joint,2);
  s.check("partial trace vs shorter process",
          operator_frobenius_norm(partial_trace_b(process.choi(),64,2)-kron(shorter.choi(),id)),1e-13);
  const auto audit=shorter.audit();
  s.require("normalised Choi state is positive and correlated",audit.minimum_eigenvalue.value()>=-1e-12 &&
            audit.product_defect>1e-3 && audit.hermiticity_error<1e-13);
  std::vector<Operator> outputs;
  const auto probes=tomography_branches(2);
  for (const auto& first : probes) for (const auto& second : probes)
    outputs.push_back(channel.response(joint,std::array{Intervention{first},Intervention{second}}));
  const auto estimate=ProcessTensor::reconstruct(2,2,outputs);
  s.check("two-slot tomography from 256 physical branches",
          operator_frobenius_norm(estimate.choi()-shorter.choi()),3e-13);
  const std::vector<Intervention> held{{rotate},{.5*(id+pauli_y())}};
  s.check("held-out rotation and complex projector",operator_frobenius_norm(
          estimate.response(held)-channel.response(joint,held)),1e-13);

  const auto unobserved=channel.process(joint,0);
  s.check("zero-slot marginal",operator_frobenius_norm(unobserved.response({})-(.6*zero+.4*one)),1e-14);
  auto bad=shorter.choi();
  bad(0,0)+=.5;
  bad(31,31)-=.5;
  const auto violations=ProcessTensor(2,2,bad).audit();
  s.require("audit detects acausality at correct trace",violations.trace_error<1e-14 &&
            violations.causality_error>.01 && violations.minimum_eigenvalue.value()<-.01);
}

void hidden_memory(Suite& s) {
  // Measure each joint basis state (a,b), then prepare (a AND b,a).
  // When b starts at zero, every unperturbed reduced map resets to zero.
  Intervention ops;
  for (std::size_t a=0; a<2; ++a) for (std::size_t b=0; b<2; ++b)
    ops.push_back(unit(4,2*a*b+a,2*a+b));
  MemoryChannel hidden(2,2,ops), fresh(2,1,reset(0));
  const auto maps=hidden.maps(zero,5);
  const auto independent=fresh.maps(Operator::identity(1),5);
  double error=0;
  for (std::size_t i=0; i<maps.size(); ++i)
    error=std::max(error,operator_frobenius_norm(maps[i]-independent[i]));
  s.check("unperturbed maps exactly indistinguishable",error,1e-14);
  TransferTensors fit(2,maps);
  s.check("vanishing second transfer tensor",operator_frobenius_norm(fit.kernel(2)),1e-14);
  const auto h=hidden.process(kron(.5*id,zero),2);
  const auto f=fresh.process(.5*id,2);
  const auto do_zero=std::array{reset(0),reset(1)};
  const auto do_one=std::array{reset(1),reset(1)};
  s.check("reset reveals a full bit from the past",trace_distance(h.response(do_zero),h.response(do_one))-1.,1e-13);
  s.check("fresh environment loses the first preparation",trace_distance(f.response(do_zero),f.response(do_one)),1e-13);
  s.check("factorised reference process",f.audit().product_defect,1e-14);
  s.require("memory detected despite identical channels",h.audit().product_defect>.1);
  s.check("impossible measurement branch is zero",operator_frobenius_norm(
          h.response(std::array{reset(0),Intervention{one}})),1e-14);
}

void transfer(Suite& s) {
  constexpr double angle=std::numbers::pi/4;
  MemoryChannel coherent(2,2,{exchange(angle)});
  const auto maps=coherent.maps(zero,8);
  const auto plus=.5*(id+pauli_x()), minus=.5*(id-pauli_x());
  OpenQuantumTrajectory left{{0},{plus}},right{{0},{minus}};
  double error=0;
  for (std::size_t i=0; i<maps.size(); ++i) {
    const double a=(i+1)*angle;
    const auto exact=kraus_to_choi({zero+std::cos(a)*one,std::sin(a)*unit(2,0,1)});
    error=std::max(error,operator_frobenius_norm(maps[i]-exact));
    left.states.push_back(choi_apply(maps[i],plus));
    right.states.push_back(choi_apply(maps[i],minus));
    left.times.push_back(i+1);
    right.times.push_back(i+1);
  }
  s.check("exact coherent exchange signed amplitudes",error,1e-13);
  s.check("equatorial trace-distance revivals",blp_information_backflow(left,right).backflow-2.,1e-13);
  TransferTensors t(2,maps);
  const auto recovered=t.maps(8);
  error=0;
  for (std::size_t i=0; i<maps.size(); ++i)
    error=std::max(error,operator_frobenius_norm(recovered[i]-maps[i]));
  s.check("kernel inversion including noninvertible time slices",error,1e-13);
  const auto truncated=t.maps(3,2).back();
  s.check("two-lag forecast retains negative excited population",choi_apply(truncated,one)(1,1).real()+.125,1e-13);
  s.require("truncation can break complete positivity",!certify_cptp(truncated,2).completely_positive);

  const auto swap=unit(4,0,0)+unit(4,1,2)+unit(4,2,1)+unit(4,3,3);
  MemoryChannel memory(2,2,{swap});
  const auto initial=.5*(id+.7*pauli_y());
  const auto known=memory.maps(initial,48);
  const TransferTensors two(2,std::span(known).first(2));
  const auto predicted=two.maps(48);
  error=0;
  for (std::size_t i=0; i<known.size(); ++i)
    error=std::max(error,operator_frobenius_norm(known[i]-predicted[i]));
  s.check("SWAP exact two-lag forecast for 46 held-out steps",error,1e-13);
}

void tomography_and_guards(Suite& s) {
  Operator u(3);
  u(2,0)=1.; u(0,1)=std::polar(1.,.37); u(1,2)=std::polar(1.,1.96);
  std::vector<Operator> observed;
  for (const auto& x : tomography_preparations(3)) observed.push_back(u*x*dagger(u));
  s.check("qutrit channel reconstruction",operator_frobenius_norm(reconstruct_map(3,observed)-kraus_to_choi({u})),2e-14);
  const MemoryChannel system(3,1,{u});
  const auto rho=observed[6];
  std::vector<Operator> responses;
  for (const auto& k : tomography_branches(3))
    responses.push_back(system.response(rho,std::array{Intervention{k}}));
  const auto estimate=ProcessTensor::reconstruct(3,1,responses);
  s.check("qutrit factor order and complex response",operator_frobenius_norm(
          estimate.choi()-kron(rho,kraus_to_choi({u}))),5e-14);
  s.require("reject incomplete probe table",rejects([&]{ProcessTensor::reconstruct(3,2,responses);}));
  s.require("reject a nonphysical memory step",rejects([&]{MemoryChannel invalid(2,1,{.5*id});}));
  s.require("reject gain in intervention",rejects([&]{estimate.response(std::array{Intervention{2.*u}});}));
  s.require("reject invalid state",rejects([&]{system.process(Operator::identity(3),1);}));
  s.require("reject malformed storage",rejects([&]{auto x=u; x.a.pop_back(); MemoryChannel invalid(3,1,{x});}));
  s.require("reject excess slots before allocating",rejects([&]{
    system.process(rho,std::numeric_limits<std::size_t>::max());
  }));
  s.require("reject excessive dimension",rejects([&]{MemoryChannel invalid(
           std::numeric_limits<std::size_t>::max(),2,{id});}));
  s.require("reject invalid map for training",rejects([&]{
    auto j=kraus_to_choi({id});
    j(0,1)=.1;
    TransferTensors invalid(2,std::array{j});
  }));
}
}  // namespace

int main() {
  Suite s;
  coherent_memory(s);
  hidden_memory(s);
  transfer(s);
  tomography_and_guards(s);
  return s.done();
}
