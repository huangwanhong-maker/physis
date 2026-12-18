#include "thermal_cases.hpp"
#include <physis/quantum/thermometry.hpp>

static void independent_spin(Suite& s) {
  double temp = .82;
  auto z = .71 * pauli_z(), b = .44 * pauli_y(), id = Operator::identity(2);
  auto total = kron(z, id) + kron(id, b);
  auto probe = t::thermometry(total, b, temp);
  auto score = (1. / temp / temp) * (z - probe.equilibrium.excess.energy * id);
  s.check("uncoupled score", error(probe.symmetric_logarithmic_derivative, score), 1.e-13);
  s.check("uncoupled energy observable", error(probe.effective_energy, z), 1.e-13);
  s.check("uncoupled Hamiltonian independent of T", error(probe.hamiltonian_rate, Operator(2)), 1.e-13);
  s.check("uncoupled local information", probe.local_fisher - t::gibbs(z, temp).properties.heat_capacity / temp / temp,
          1.e-13);
  s.check("additive global information",
          probe.global_fisher - probe.local_fisher - t::gibbs(b, temp).properties.heat_capacity / temp / temp, 1.e-13);
  s.check("classical Kubo-Mori variance", probe.kubo_mori_variance - probe.energy_variance, 1.e-13);
  auto transverse = probe.readout({.5 * (id + pauli_x()), .5 * (id - pauli_x())});
  s.check("transverse readout insensitive", transverse.fisher, 1.e-14);
  auto blind = t::thermometry(kron(id, b), b, temp);
  s.check("degenerate uninformative probe", blind.local_fisher, 1.e-14);
  s.check("zero score measurement", blind.readout(blind.optimal_readout()).fisher, 1.e-14);
  rejects<std::domain_error>(s, "numerically singular", [&] { t::thermometry(total, b, .001); });
  rejects(s, "incomplete POVM", [&] { probe.readout({basis_state(2, 0)}); });
  rejects(s, "negative POVM element", [&] { probe.readout({pauli_z(), id - pauli_z()}); });
}

static void interacting(Suite& s) {
  // A local phase rotation makes the observables complex while preserving
  // the qubit Bloch-vector oracle of tests/thermal_reference.py.
  auto id = Operator::identity(2);
  auto model = t::reaction_coordinate(.58 * pauli_z() + .28 * pauli_y(), pauli_y(), 1.6, .92, 16);
  double temp = .73;
  auto probe = t::thermometry(model.total, model.bare_bath, temp);
  auto& score = probe.symmetric_logarithmic_derivative;
  auto& rho = probe.equilibrium.reduced;
  s.check("score equation", error(.5 * (rho * score + score * rho), probe.state_rate), 2.e-13);
  s.check("centered score", std::abs(trace(rho * score)), 1.e-13);
  s.check("score variance", trace(rho * score * score).real() - probe.local_fisher, 1.e-13);
  s.check("energy from H* derivative",
          error(*probe.equilibrium.hamiltonian - temp * probe.hamiltonian_rate, probe.effective_energy), 1.e-13);
  s.check("energy expectation", trace(rho * probe.effective_energy).real() - probe.equilibrium.excess.energy, 1.e-13);
  s.check("entropy shift",
          probe.equilibrium.reduced_entropy - trace(rho * probe.hamiltonian_rate).real() -
              probe.equilibrium.excess.entropy,
          1.e-13);
  s.require("loss under partial trace", probe.local_fisher < probe.global_fisher);
  s.require("Miller-Anders bound", std::pow(temp, 4) * probe.local_fisher < probe.kubo_mori_variance);
  s.require("positive averaged skew information", probe.kubo_mori_variance < probe.energy_variance);
  s.check("local Bloch-vector QFI", probe.local_fisher - .278081435981146, 1.e-11);
  auto z = probe.readout({basis_state(2, 0), basis_state(2, 1), Operator(2)});
  s.check("fixed Z readout", z.fisher - .097347986157052, 1.e-11);
  s.check("optimal local projectors", probe.readout(probe.optimal_readout()).fisher - probe.local_fisher, 1.e-13);
  s.check("zero outcome derivative", z.derivatives[2], 0.);
  // Coarse-graining via readout flips reduces classical information.
  auto confused = probe.readout({.5 * (id + .8 * pauli_z()), .5 * (id - .8 * pauli_z())});
  s.require("readout data processing", confused.fisher > 0 && confused.fisher < z.fisher);
  double dt = 1.e-5;
  auto forward = t::mean_force(model.total, model.bare_bath, temp + dt);
  auto back = t::mean_force(model.total, model.bare_bath, temp - dt);
  s.check("matrix logarithm derivative",
          error(probe.hamiltonian_rate, (.5 / dt) * (*forward.hamiltonian - *back.hamiltonian)), 1.e-9);
  s.check("thermal marginal derivative", error(probe.state_rate, (.5 / dt) * (forward.reduced - back.reduced)), 1.e-9);
}

int main() {
  Suite s;
  independent_spin(s);
  interacting(s);
  return s.done();
}
