#include "relaxation_cases.hpp"
#include <physis/quantum/susceptibility.hpp>

static void damped_population(Suite& s) {
  const auto e = basis_state(2,0);
  const auto direction = r::Direction{Operator(2), {lowering()}};
  for (double amplitude : {.1, .8, 2.}) {
    auto d = damped(amplitude*amplitude);
    for (double t : {.1, .7, 2.2}) {
      auto rate = r::step_response(d,e,t,direction);
      double p = std::exp(-t*amplitude*amplitude), dp = -2*amplitude*t*p;
      auto binary = r::binary(rate,e);
      auto info = r::information(rate);
      s.check("amplitude decay", binary.probability-p, 3e-15);
      s.check("amplitude derivative", binary.slope-dp, 3e-15);
      s.check("classical information", *binary.fisher - dp*dp/(p*(1-p)), 2e-12);
      s.check("optimal population readout", info.fisher - *binary.fisher, 2e-12);
      s.require("mixed support", info.rank == 2);
    }
    auto tangent = r::step_response(d,e,.51,{Operator(2), {Complex{0,1}*lowering()}});
    s.check("jump phase gauge", open::detail::norm(tangent.tangent), 1e-15);
  }
}

static void driven(Suite& s) {
  const auto e = basis_state(2,0);
  const r::Direction drive{pauli_x()};
  for (double j : {.1, .525-1e-7, .525, .525+1e-7, 1.8}) {
    auto d = transmon(j);
    const auto dc = r::harmonic(d,0.,drive).susceptibility(e);
    double ab = 2.3 * 4.4;
    s.check("stationary response", std::abs(dc - 4*j*ab/std::pow(ab + 4*j*j,2)), 3e-14);
    auto r1 = r::step_response(d,e,30.,drive);
    s.check("long time limit", std::abs(dc-r::binary(r1,e).slope), 3e-14);
    auto signal = r::step_response(d,e,.65,drive);
    auto readout = r::binary(signal,e);
    auto q = r::information(signal);
    s.check("SLD equation", q.residual, 3e-14);
    s.check("SLD variance", expectation(signal.state,q.score*q.score).real()-q.fisher, 3e-14);
    s.require("regular Fisher ordering at EP", *readout.fisher <= q.fisher && q.fisher <= 4*.65*.65);
    auto high = transmon(j+1e-5).evolve(e,.65), low = transmon(j-1e-5).evolve(e,.65);
    s.check("centered variation across EP", error(signal.tangent, 5e4*(high-low)), 8e-11);
    auto pos = r::harmonic(d,3.,drive), neg = r::harmonic(d,-3.,drive);
    s.check("conjugate susceptibility", std::abs(pos.susceptibility(e)-std::conj(neg.susceptibility(e))), 3e-14);
    auto ss = d.steady();
    auto source = Complex(0,-1)*(pauli_x()*ss - ss*pauli_x());
    s.check("in-phase balance", error(-3.*pos.imaginary, d.model().apply(pos.cosine)+source), 1e-14);
    s.check("quadrature balance", error(3.*pos.cosine, d.model().apply(pos.imaginary)), 1e-14);
  }
  auto atom = r::Dynamics(lindbladian(.7*pauli_x(),{}));
  auto pure = r::step_response(atom,e,.4,drive);
  auto pure_info = r::information(pure);
  s.require("support-aware derivative", pure_info.rank == 1);
  s.check("pure-state QFI", pure_info.fisher-4*.4*.4, 1e-14);
  auto initial = r::step_response(atom,e,0.,drive);
  s.require("boundary probability", !r::binary(initial,e).fisher);
  s.check("fixed initial information", r::information(initial).fisher, 0.);
  auto d = transmon(.525);
  for (double scale : {1e-60,1e60}) {
    auto resp = r::step_response(d,e,.6,{scale * pauli_x()});
    auto regular = r::step_response(d,e,.6,drive);
    s.check("parameter unit", error((1/scale)*resp.tangent, regular.tangent), 1e-14);
    auto scaled = r::step_response(transmon(.525,0.,scale),e,.6/scale,{scale*pauli_x()});
    s.check("time unit", error(scaled.tangent, regular.tangent), 1e-14);
  }
}

int main() {
  Suite s;
  damped_population(s);
  driven(s);
  auto d = transmon(.3);
  auto e = basis_state(2,0);
  rejects(s,"non-Hermitian direction",[&] { r::step_response(d,e,1.,{lowering()}); });
  rejects(s,"missing jump derivative",[&] { r::step_response(d,e,1.,{Operator(2),{lowering()}}); });
  rejects(s,"negative effect",[&] { r::binary({e,pauli_x()},pauli_z()); });
  rejects(s,"nonfinite frequency",[&] { r::harmonic(d,NAN,{pauli_x()}); });
  rejects(s,"trace-changing tangent",[&] { r::information({e,e}); });
  rejects<std::domain_error>(s,"inconsistent support",[&] { r::information({e,pauli_z()}); });
  return s.done();
}
