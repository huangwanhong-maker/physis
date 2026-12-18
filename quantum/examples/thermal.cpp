#include "thermal_models.hpp"
#include <iomanip>
#include <iostream>

int main() {
  using namespace thermal_examples;
  std::cout << std::setprecision(16) << "# model splitting heat_hot Re(rho12) Im(rho12) variance_rate_hot\n";
  for (double splitting : {0., .003, .03, .3})
    for (bool resolved : {false, true}) {
      auto model = vee(splitting, -.5, resolved);
      open::currents::Monitor monitor(model.generator(), model.detector());
      auto& state = monitor.dynamics().steady;
      auto rates = t::balance(model, state);
      auto variance = monitor.cumulants(t::Vector{1, 0}, 2)[1];
      std::cout << (resolved ? "resolved " : "clustered ") << splitting << ' ' << rates.reservoirs[0].heat << ' '
                << state(1, 2).real() << ' ' << state(1, 2).imag() << ' ' << variance << '\n';
    }
  std::cout
      << "# model levels F* U* C* Re(rho01) P(top) QFI_total QFI_spin FI_Z heat_hot/strength variance_rate_hot/strength\n";
  for (std::size_t n : {4, 6, 8, 12, 16, 24, 32}) {
    auto [sensor, p] = retained(n);
    auto& mean = sensor.equilibrium;
    auto z = sensor.readout({basis_state(2, 0), basis_state(2, 1)});
    std::cout << "coordinate " << n << ' ' << mean.excess.free_energy << ' ' << mean.excess.energy << ' '
              << mean.excess.heat_capacity << ' ' << mean.reduced(0, 1).real() << ' ' << mean.bath(n - 1, n - 1).real()
              << ' ' << sensor.global_fisher << ' ' << sensor.local_fisher << ' ' << z.fisher << ' '
              << p.currents[0] / weak << ' ' << p.noise(0, 0) / weak << '\n';
  }
}
