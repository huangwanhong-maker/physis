#include "thermal_cases.hpp"
#include "../examples/thermal_models.hpp"

static void compare_dense(Suite& s) {
  // Compare a fully secular population calculation with the coherent
  // solver on a rotated Hamiltonian with repeated transition frequencies.
  auto a = annihilation(3);
  auto h = dagger(a) * a;
  auto x = a + dagger(a), y = Complex{0, 1} * (dagger(a) - a);
  auto u = Operator::identity(3);
  u(1, 1) = u(2, 2) = .6;
  u(1, 2) = u(2, 1) = Complex{0, .8};
  auto rotate = [&](const Operator& v) { return u * v * dagger(u); };
  auto spectrum = [](double w) { return (.1 + w) * (.3 * Operator::identity(2) + .1 * pauli_y()); };
  auto energy = rotate(h);
  std::vector<t::Reservoir> baths{
      {1.5, {rotate(x), rotate(y)}, spectrum}, t::ohmic(.45, rotate(x), .17), t::ohmic(.6, rotate(x * x), .031)};
  auto p = t::populations(energy, baths);
  auto m = t::davies(energy, baths);
  open::currents::Monitor monitor(m.generator(), m.detector());
  auto noise = monitor.spectrum(0);
  s.check("population and full steady state", error(p.state, monitor.dynamics().steady), 1.e-13);
  s.check("complex correlated rate", p.rates[0](0, 1) - .88, 2.e-14);
  s.check("thermal detailed balance", p.rates[0](1, 0) / p.rates[0](0, 1) - std::exp(-1. / 1.5), 2.e-14);
  s.check("repeated frequency separation", p.minimum_bohr_separation - 1., 2.e-14);
  s.check("stationarity residual", p.residual, 2.e-14);
  s.require("positive dissipation", p.production > 1.e-4);
  double sum = 0;
  for (int j = 0; j < 3; ++j) {
    s.check("full counts", p.currents[j] - monitor.mean()[j], 1.e-13);
    sum += p.currents[j];
    double column = 0, pooled = 0;
    for (int i = 0; i < 3; ++i) {
      column += p.generator(i, j);
      pooled += p.noise(i, j);
      s.check("zero-frequency cross noise", p.noise(i, j) - noise(i, j).real(), 2.e-13);
    }
    s.check("conservative generator", column, 1.e-14);
    s.check("bounded total heat", pooled, 1.e-13);
  }
  s.check("zero total current", sum, 1.e-14);
}

static void scale_invariance(Suite& s) {
  auto h = basis_state(2, 1), x = pauli_x();
  double gap = 1.7, left = .8, right = 2.7;
  double u = std::exp(-gap / left), v = std::exp(-gap / right);
  double down_a = .35, down_b = .75, total = down_a * (1 + u) + down_b * (1 + v);
  double current = gap * down_a * down_b * (u - v) / total;
  // Quadratic characteristic equation of a two-state tilted generator.
  double noise = (gap * gap * down_a * down_b * (u + v) - 2 * current * current) / total;
  for (double strength : {1.e-50, 1., 1.e40}) {
    auto p = t::populations(gap * h, {t::scalar_bath(left, x, [&](double) { return down_a * strength; }),
                                      t::scalar_bath(right, x, [&](double) { return down_b * strength; })});
    s.check("analytic spin heat", p.currents[0] / strength - current, 1.e-14);
    s.check("analytic spin noise", p.noise(0, 0) / strength - noise, 1.e-14);
    s.check("analytic spin occupation", p.probabilities[1] - (down_a * u + down_b * v) / total, 1.e-14);
  }
  auto eq = t::populations(h, {t::ohmic(.71, x, 1.)});
  s.check("single bath Gibbs", error(eq.state, t::gibbs(h, .71).state), 1.e-14);
  s.check("single bath heat fluctuations are bounded", eq.noise(0, 0), 1.e-14);
}

static void truncation(Suite& s) {
  using thermal_examples::retained;
  using thermal_examples::weak;
  auto coarse = retained(4);
  auto mid = retained(16);
  auto a = retained(24);
  auto b = retained(32);
  auto& p = b.flows;
  s.require("four levels insufficient",
            std::abs(coarse.sensor.equilibrium.excess.heat_capacity - b.sensor.equilibrium.excess.heat_capacity) > .08);
  s.require("heat capacity still changes at 16",
            std::abs(mid.sensor.equilibrium.excess.heat_capacity - b.sensor.equilibrium.excess.heat_capacity) > 1.e-8);
  s.check("cutoff equilibrium coherence", error(a.sensor.equilibrium.reduced, b.sensor.equilibrium.reduced), 2.e-12);
  s.check("cutoff excess capacity", a.sensor.equilibrium.excess.heat_capacity - b.sensor.equilibrium.excess.heat_capacity,
          2.e-12);
  s.check("cutoff current", (a.flows.currents[0] - p.currents[0]) / weak, 2.e-12);
  s.check("cutoff noise", (a.flows.noise(0, 0) - p.noise(0, 0)) / weak, 2.e-12);
  s.check("independent eigenvector heat", p.currents[0] / weak - .132556669153110, 2.e-12);
  s.check("independent tilted noise", p.noise(0, 0) / weak - .339217944751409, 2.e-8);
  s.check("retained first law", (p.currents[0] + p.currents[1]) / weak, 2.e-12);
  s.check("retained heat covariance", (p.noise(0, 0) + p.noise(0, 1)) / weak, 1.e-11);
  s.require("well separated frequencies", p.minimum_bohr_separation > 800 * p.maximum_exit_rate);
  s.require("distinct levels", p.minimum_level_spacing > p.minimum_bohr_separation);
  s.require("positive reservoir entropy change", p.production > 0.);
}

int main() {
  Suite s;
  compare_dense(s);
  scale_invariance(s);
  truncation(s);
  auto bath = t::ohmic(.8, pauli_x(), 1.);
  rejects(s, "one level", [&] { t::populations(Operator(1), {bath}); });
  rejects(s, "large model", [&] { t::populations(Operator(129), {bath}); });
  rejects(s, "invalid tolerance", [&] { t::populations(pauli_z(), {bath}, 0.); });
  rejects<std::domain_error>(s, "degenerate levels", [&] { t::populations(Operator(2), {bath}); });
  rejects<std::domain_error>(s, "no transfer", [&] { t::populations(pauli_x(), {bath}); });
  auto h = basis_state(3, 1) + 2. * basis_state(3, 2);
  Operator q(3);
  q(0, 1) = q(1, 0) = 1.;
  rejects<std::domain_error>(s, "disconnected", [&] { t::populations(h, {t::ohmic(.8, q, 1.)}); });
  return s.done();
}
