// Two finite-system experiments for examples/thermal.cpp and the tests.
#pragma once

#include <physis/quantum/heat_transport.hpp>
#include <physis/quantum/thermometry.hpp>
#include <physis/quantum/thermal_populations.hpp>

namespace thermal_examples {
using namespace physis::quantum;
namespace t = thermal;

// Gerry and Segal, Phys. Rev. E 107, 054115 (2023). Units of nu=1.
inline t::Transport vee(double splitting, double alpha, bool resolved, double left_temperature = 4.,
                        double right_temperature = 3.99) {
  Operator h0(3), left(3), right(3);
  h0(1, 1) = h0(2, 2) = 1;
  left(0, 1) = left(1, 0) = left(0, 2) = left(2, 0) = 1;
  right(0, 1) = right(1, 0) = 1;
  right(0, 2) = right(2, 0) = alpha;
  auto h = h0;
  h(1, 1) -= splitting;
  return t::clustered(h, resolved ? h : h0,
                      {t::ohmic(left_temperature, left, .01), t::ohmic(right_temperature, right, .01)});
}

// The retained oscillator is strongly coupled. The remaining reservoirs
// are much weaker and their overall strength sets the unit of time.
constexpr double weak = 1.e-10;
struct Retained {
  t::Thermometer sensor;
  t::Populations flows;
};

inline Retained retained(std::size_t levels) {
  auto model = t::reaction_coordinate(.58 * pauli_z() + .28 * pauli_x(), pauli_x(), 1.6, .92, levels);
  auto hot = t::ohmic(1.1, kron(pauli_x(), Operator::identity(levels)), weak);
  auto cold = t::ohmic(.55, model.residual_coupling, weak);
  return {t::thermometry(model.total, model.bare_bath, .73), t::populations(model.total, {hot, cold})};
}
} // namespace thermal_examples
