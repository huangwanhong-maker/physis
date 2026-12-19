#include "relaxation_cases.hpp"
#include <physis/quantum/metastability.hpp>
#include <random>

static void exact_exchange(Suite& s) {
  auto jump = lowering();
  auto d = r::Dynamics(lindbladian(Operator(2), {std::sqrt(3.)*jump, std::sqrt(2.)*dagger(jump),
                                                 std::sqrt(5.)*pauli_z()}));
  auto e = basis_state(2,0), g = basis_state(2,1);
  auto m = r::TwoPhase(d, {-5.,1.}, e);
  s.check("decay rate", m.slow_decay()-5., 2e-14);
  s.check("fast coherence", m.next_decay()-12.5, 2e-14);
  s.check("upward rate", m.to_plus()-2, 1e-14);
  s.check("downward rate", m.to_minus()-3, 1e-14);
  s.check("equilibrium weight", m.stationary_plus()-.4, 1e-14);
  s.check("physical plus endpoint", error(m.plus().state,e), 1e-14);
  s.check("physical minus endpoint", error(m.minus().state,g), 1e-14);
  s.check("readout", error(m.effect(),e), 1e-14);
  for (double t : {0., .13, 1., 2.4}) {
    s.check("classical population", m.probability(e,t) - (.4+.6*std::exp(-5*t)), 1e-14);
    s.check("exact for diagonal inputs", error(d.evolve(g,t),m.predict(g,t)), 1e-14);
    s.check("discarded transverse gain", m.error(t).discarded_gain - std::exp(-12.5*t), 2e-14);
    auto coherent = pure_state({1.,Complex(0,1)});
    s.check("discarded coherence", distance(m.predict(coherent,t),d.evolve(coherent,t)) - .5*std::exp(-12.5*t), 2e-14);
  }
  rejects<std::domain_error>(s,"wrong time ordering",[&] {
    auto d2 = r::Dynamics(lindbladian(Operator(2),{std::sqrt(3.)*jump, std::sqrt(2.)*dagger(jump)}));
    r::TwoPhase fast(d2, {-5.,1.}, e);
  });
  rejects<std::domain_error>(s,"empty orientation",[&] { r::TwoPhase bad(d, {-5.,1.},pauli_y()); });
  rejects<std::domain_error>(s,"multidimensional sector",[&] { r::TwoPhase bad(d, {-12.5,1.},e); });
}

static void shelving(Suite& s) {
  auto d = shelved();
  auto dark = basis_state(3,2);
  r::TwoPhase m(d,{0.,.1},dark), swap(d,{0.,.1},(-1.)*dark);
  s.require("separated times", m.next_decay()/m.slow_decay() > 100.);
  s.require("unphysical raw endpoint detected", m.plus().correction > .001 && m.plus().correction < .002);
  s.check("classical stationary flux", m.to_minus()*m.stationary_plus() - m.to_plus()*(1-m.stationary_plus()), 1e-17);
  s.check("orientation swaps rates", m.to_minus()-swap.to_plus(), 1e-17);
  s.check("orientation swaps states", error(m.plus().state,swap.minus().state), 1e-14);
  auto eig = open::detail::eigen(m.effect());
  s.check("effect lower edge", eig.values.front(), 1e-14);
  s.check("effect upper edge", eig.values.back()-1., 1e-14);
  s.require("plateau with small error", m.error(40.).uniform_bound < .002 &&
            m.probability(dark,40.) > .9 && m.probability(dark,5000.) < .11);

  std::mt19937_64 engine(72144);
  std::normal_distribution<double> normal;
  for (double t : {0.,1.,10.,40.,500.,4000.}) {
    double max_excess = 0, bias = 0, inversion = 0;
    auto bound = m.error(t).uniform_bound;
    for (int j = 0; j < 20; ++j) {
      std::vector<Complex> v(3);
      for (auto& z : v) z = {normal(engine),normal(engine)};
      auto x = pure_state(v), y = m.predict(x,t), exact = d.evolve(x,t);
      open::detail::state(d.model(),y);
      max_excess = std::max(max_excess, distance(exact,y)-bound);
      bias = std::max(bias, std::abs(m.probability(x,t)-expectation(exact,m.effect()).real()));
      inversion = std::max(inversion,error(y,swap.predict(x,t)));
    }
    s.check("uniform prediction bound", max_excess, 5e-12);
    s.check("left mode predicts readout", bias, 4e-12);
    s.check("orientation leaves mixture invariant", inversion, 3e-14);
  }
  rejects(s,"negative time",[&] { m.predict(dark,-1.); });
  rejects(s,"dimension mismatch",[&] { m.probability(basis_state(2,0),1.); });
  rejects<std::domain_error>(s,"unresolved alternative orientation",[&] {
    r::TwoPhase same(d,{0.,.1},Operator::identity(3));
  });
}

int main() {
  Suite s;
  exact_exchange(s);
  shelving(s);
  return s.done();
}
