#include "thermal_cases.hpp"

static void gibbs_and_response(Suite& s) {
  auto id = Operator::identity(2), z = pauli_z(), x = pauli_x();
  double temperature = .73;
  double r = std::tanh(1 / temperature);
  auto canonical = t::gibbs(z, temperature);
  auto& a = canonical.properties;
  s.check("spin populations", error(canonical.state, .5 * (id - r * z)), 1.e-14);
  s.check("partition", a.log_partition - std::log(2 * std::cosh(1 / temperature)), 1.e-14);
  s.check("energy", a.energy + r, 1.e-14);
  s.check("Gibbs identity", a.free_energy - a.energy + temperature * a.entropy, 1.e-14);
  s.check("Schottky heat capacity", a.heat_capacity - (1 - r * r) / temperature / temperature, 1.e-14);
  auto shift = t::gibbs(z + 1.e14 * id, temperature);
  s.check("gauge invariance of Gibbs state", error(shift.state, canonical.state), 1.e-14);
  s.check("gauge invariance of heat capacity", shift.properties.heat_capacity - a.heat_capacity, 1.e-14);
  auto cold = t::gibbs(z, 1.e-50);
  s.check("cold energy", cold.properties.energy + 1, 0.);
  s.check("cold entropy", cold.properties.entropy, 0.);
  s.check("cold capacity", cold.properties.heat_capacity, 0.);
  auto transverse = t::response(z, temperature, x);
  s.check("transverse susceptibility", error(transverse.state_rate, -.5 * r * x), 2.e-15);
  s.check("curvature from exact split", transverse.free_energy_curvature + r, 1.e-14);
  auto degenerate = t::response(Operator(2), temperature, x);
  s.check("degenerate Kubo response", error(degenerate.state_rate, (-.5 / temperature) * x), 1.e-14);
  auto gauge = t::response(x, temperature, id);
  s.check("identity direction state", error(gauge.state_rate, Operator(2)), 0.);
  s.check("identity direction free energy", gauge.free_energy_rate - 1, 0.);

  auto h = .3 * pauli_y() + .7 * z - .2 * x;
  auto v = .75 * id - .4 * pauli_y() + .2 * z + .6 * x;
  auto response = t::response(h, temperature, v);
  double step = 1.e-5;
  auto plus = t::gibbs(h + step * v, temperature), minus = t::gibbs(h - step * v, temperature);
  auto& f = plus.properties;
  auto& b = minus.properties;
  s.check("noncommuting response", error(response.state_rate, (.5 / step) * (plus.state - minus.state)), 2.e-10);
  s.check("directional free energy", response.free_energy_rate - (f.free_energy - b.free_energy) / (2 * step), 1.e-10);
  s.check("directional energy", response.energy_rate - (f.energy - b.energy) / (2 * step), 1.e-10);
  s.check("directional entropy", response.entropy_rate - (f.entropy - b.entropy) / (2 * step), 2.e-10);
  s.require("concavity of free energy", response.free_energy_curvature < 0);
  s.check("trace tangent", std::abs(trace(response.state_rate)), 1.e-14);
}

static void partition_ratios(Suite& s) {
  auto id = Operator::identity(2), x = pauli_x(), z = pauli_z();
  auto h = .45 * z + .32 * pauli_y();
  auto b = .3 * x;
  auto base = kron(h, id) + kron(id, b);
  auto free = t::mean_force(base, b, .5);
  s.check("decoupled mean force", error(free.hamiltonian.value(), h), 1.e-13);
  s.check("decoupled correlations", free.mutual_information, 1.e-13);
  auto negative = t::mean_force(Operator(4), b, .5);
  s.check("signed excess capacity", negative.excess.heat_capacity + t::gibbs(b, .5).properties.heat_capacity, 1.e-14);
  auto cold = t::mean_force(kron(z, id), Operator(2), .001);
  s.require("cold singular logarithm omitted", !cold.hamiltonian.has_value());
  s.check("cold entropy available", cold.reduced_entropy, 1.e-14);

  // Completing the square in each common eigenstate of H and Q.
  auto q = .5 * (id + z);
  for (bool counterterm : {false, true}) {
    auto data = t::reaction_coordinate(.42 * z, q, 1.8, .74, 20, counterterm);
    auto mean = t::mean_force(data.total, data.bare_bath, .5);
    auto expected = .42 * z - (counterterm ? 0. : .74 * .74 / 1.8) * q;
    s.check("displaced oscillator limit", error(mean.hamiltonian.value(), expected), 2.e-12);
  }

  // QuTiP full matrix exponential and SciPy logm at cutoff 16.
  auto model = t::reaction_coordinate(.58 * z + .28 * x, x, 1.6, .92, 16);
  auto mean = t::mean_force(model.total, model.bare_bath, .73);
  auto a = mean.excess;
  s.check("partition ratio", a.free_energy + 1.22433708912541, 2.e-12);
  s.check("thermodynamic energy", a.energy + .83773239245992, 2.e-12);
  s.check("thermodynamic entropy", a.entropy - .52959547488423, 2.e-12);
  s.check("thermodynamic capacity", a.heat_capacity - .20233973124739, 2.e-12);
  s.check("reduced entropy", mean.reduced_entropy - .52858074291172, 2.e-12);
  s.check("mutual information", mean.mutual_information - .35052136034109, 2.e-12);
  s.check("log matrix off-diagonal", mean.hamiltonian.value()(0, 1).real() - .27047547248492, 2.e-12);
  auto canonical = t::gibbs(*mean.hamiltonian, .73);
  s.check("mean-force marginal", error(canonical.state, mean.reduced), 1.e-12);
  s.check("mean-force normalization", a.log_partition - canonical.properties.log_partition, 1.e-12);
  s.require("temperature dependence matters for energy", std::abs(a.energy - canonical.properties.energy) > 1.e-4);
  double step = 1.e-5;
  auto f = t::mean_force(model.total, model.bare_bath, .73 + step).excess;
  auto bwd = t::mean_force(model.total, model.bare_bath, .73 - step).excess;
  s.check("excess heat capacity from dU/dT", (f.energy - bwd.energy) / (2 * step) - a.heat_capacity, 2.e-9);
  s.check("excess entropy from -dF/dT", (f.free_energy - bwd.free_energy) / (2 * step) + a.entropy, 2.e-9);
}

int main() {
  Suite s;
  gibbs_and_response(s);
  partition_ratios(s);
  auto z = pauli_z();
  rejects(s, "invalid T", [&] { t::gibbs(z, 0); });
  rejects(s, "invalid H", [&] { t::gibbs(lowering(), 1); });
  rejects(s, "empty H", [&] { t::gibbs(Operator(), 1); });
  rejects(s, "invalid response shape", [&] { t::response(z, 1, Operator(1)); });
  rejects(s, "incompatible partition", [&] { t::mean_force(Operator(3), z, 1); });
  rejects(s, "zero frequency mode", [&] { t::reaction_coordinate(z, z, 0, 1., 4); });
  rejects(s, "invalid cutoff", [&] { t::reaction_coordinate(z, z, 1., 1., 1); });
  rejects<std::length_error>(s, "overflowing product",
                             [&] { t::reaction_coordinate(z, z, 1., 1., std::numeric_limits<std::size_t>::max()); });
  return s.done();
}
