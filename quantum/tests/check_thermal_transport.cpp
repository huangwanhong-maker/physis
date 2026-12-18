#include "thermal_cases.hpp"
#include "../examples/thermal_models.hpp"
#include <physis/quantum/rare.hpp>

using open::currents::Monitor;
using thermal_examples::vee;

static void transport(Suite& s) {
  // Independent stationary and noise references in thermal_reference.py.
  auto m = vee(.03, -.5, false);
  Monitor monitor(m.generator(), m.detector());
  auto& rho = monitor.dynamics().steady;
  auto ss = t::balance(m, rho);
  auto hot = ss.reservoirs[0];
  s.check("V current", hot.heat - 1.50312661706051e-6, 2.e-15);
  s.check("V coherent real part", rho(1, 2).real() - 7.42633318657939e-5, 2.e-14);
  s.check("V coherent imaginary part", rho(1, 2).imag() - 3.03524407697374e-5, 2.e-14);
  s.check("V variance", monitor.spectrum(0)(0, 0).real() - .00479798024164381, 1.e-10);
  s.check("heat into system", hot.heat - monitor.mean()[0], 1.e-14);
  s.check("stationary first law", hot.heat + ss.reservoirs[1].heat, 1.e-14);
  s.check("stationary Clausius", ss.production.value() - hot.heat * (1 / 3.99 - 1 / 4.), 1.e-15);
  s.require("different energies", std::abs(hot.coherent_energy - hot.heat) > 5.e-8);
  s.check("coherent energy also conserved", hot.coherent_energy + ss.reservoirs[1].coherent_energy, 1.e-14);

  auto resolved = vee(.03, -.5, true);
  Monitor reference(resolved.generator(), resolved.detector());
  s.check("resolved V heat", reference.mean()[0] - 5.77693799888070e-6, 1.e-15);
  s.check("resolved V coherence", std::abs(reference.dynamics().steady(1, 2)), 1.e-14);

  auto state = .4 * Operator::identity(3) + (-.2) * basis_state(3, 0);
  state(1, 2) = Complex(.06, .18);
  state(2, 1) = std::conj(state(1, 2));
  auto instant = t::balance(m, state);
  s.check("transient first law", instant.first_law_residual, 1.e-14);
  s.check("transient coherent balance", instant.coherent_residual, 1.e-14);
  double total = 0;
  for (auto& flux : instant.reservoirs) {
    s.check("transient counting equality", flux.counted - flux.heat, 2.e-14);
    s.require("positive Spohn production", flux.production.value() > 0.);
    total += *flux.production;
  }
  s.check("additive Spohn production", total - instant.production.value(), 2.e-14);
  auto drho = m.generator().apply(state);
  auto rate = (von_neumann_entropy(state + 1.e-4 * drho) - von_neumann_entropy(state - 1.e-4 * drho)) / 2.e-4;
  s.check("transient entropy derivative", rate - instant.entropy_rate.value(), 5.e-11);
  auto singular = t::balance(m, basis_state(3, 0));
  s.require("singular entropy derivative declined", !singular.entropy_rate && !singular.production &&
                                                        !singular.reservoirs[0].production &&
                                                        singular.reference_rate > 0.);
  rejects(s, "invalid density", [&] { t::balance(m, Operator(3)); });
  rejects(s, "nonisothermal conductance", [&] { t::conductance(m); });
}

static void fluctuation(Suite& s) {
  double temperature = 4;
  auto m = vee(.03, -.5, false, temperature, temperature);
  auto g = t::conductance(m);
  Monitor mon(m.generator(), m.detector());
  auto noise = mon.spectrum(0);
  double step = 1.e-4;
  auto plus = vee(.03, -.5, false, temperature + step, temperature);
  auto minus = vee(.03, -.5, false, temperature - step, temperature);
  Monitor f(plus.generator(), plus.detector()), b(minus.generator(), minus.detector());
  s.check("equilibrium steady state", error(mon.dynamics().steady, t::gibbs(m.reference(), temperature).state), 1.e-14);
  s.check("equilibrium heat", mon.mean()[0], 2.e-15);
  s.check("response equation", g.residual, 1.e-14);
  s.check("conductance finite differences", (f.mean()[0] - b.mean()[0]) / (2 * step) - g.matrix(0, 0), 1.e-12);
  s.check("response finite differences",
          error(g.state_rates[0], (.5 / step) * (f.dynamics().steady - b.dynamics().steady)), 1.e-10);
  s.check("common temperature shift", g.matrix(0, 0) + g.matrix(0, 1), 1.e-14);
  s.check("current conservation", g.matrix(0, 0) + g.matrix(1, 0), 1.e-14);
  for (auto i : {0, 1})
    for (auto j : {0, 1})
      s.check("equilibrium noise and response",
              noise(i, j).real() - temperature * temperature * (g.matrix(i, j) + g.matrix(j, i)), 1.e-13);

  // Finite counting fields, real time-reversal invariant couplings,
  // convention E[exp(s Q_hot)]. Check both branches of the symmetry.
  for (bool resolved : {false, true}) {
    auto v = vee(.03, -.5, resolved, 2., .8);
    auto bias = [&](double field) { return open::rare::point(v.generator(), v.detector(), t::Vector{1., 0.}, field); };
    auto a = bias(.14), r = bias(-(1 / .8 - .5) - .14);
    s.require("nontrivial bias", a.theta > 1.e-5);
    s.check("heat fluctuation symmetry", a.theta - r.theta, 1.e-12);
    s.check("tilted currents reverse", a.current + r.current, 1.e-12);
  }

  // Identical couplings at degeneracy leave a dark state.
  rejects<std::domain_error>(s, "nonunique response", [&] { t::conductance(vee(0., 1., false, 1., 1.)); });
  auto trivial = t::davies(Operator(1), {t::ohmic(1., Operator::identity(1), .1)});
  s.check("one state", t::conductance(trivial).matrix(0, 0), 0.);
}

static void exchange_chain(Suite& s) {
  auto id = Operator::identity(2), x = pauli_x(), n = basis_state(2, 1), l = lowering();
  auto a = kron(n, id), b = kron(id, n);
  auto h0 = a + b;
  auto exchange = kron(l, dagger(l)) + kron(dagger(l), l);
  double delta = .025, tc = .53, th = 1.3;
  auto occupation = [](double temp) { return 1. / (1 + std::exp(1 / temp)); };
  double left = .012 / std::tanh(.5 / th), right = .027 / std::tanh(.5 / tc);
  double gamma = (left + right) / 2;
  for (double g : {.001, .01, .025}) {
    auto h = h0 + .5 * delta * (a - b) + g * exchange;
    auto m = t::clustered(h, h0, {t::ohmic(th, kron(x, id), .012), t::ohmic(tc, kron(id, x), .027)});
    Monitor probe(m.generator(), m.detector());
    // Eliminating coherence at stationarity gives an effective exchange
    // rate k. Occupation differences add across the three interfaces.
    double k = 2 * g * g * gamma / (gamma * gamma + delta * delta);
    double j = (occupation(th) - occupation(tc)) / (1 / left + 1 / right + 1 / k);
    s.check("two-site analytic current", probe.mean()[0] - j, 2.e-14);
    // The exchange part of d<n_left>/dt is 2g Im rho_{01,10}.
    s.check("two-site coherence", probe.dynamics().steady(1, 2).imag() + j / (2 * g), 2.e-13);
  }
}

int main() {
  Suite s;
  transport(s);
  fluctuation(s);
  exchange_chain(s);
  return s.done();
}
