#pragma once
#include <physis/quantum/relaxation.hpp>

namespace relaxation_examples {
using namespace physis::quantum;
namespace r = open::relaxation;

inline Operator transition(std::size_t d, std::size_t to, std::size_t from) {
  Operator x(d);
  x(to,from) = 1;
  return x;
}

// Fig. 1 theory parameters of Chen et al., PRL 128, 110402 (2022).
// Basis [excited, ground], time in microseconds and hbar = 1.
inline r::Dynamics transmon(double drive, double detuning = 0, double scale = 1) {
  return r::Dynamics(lindbladian(scale * (drive * pauli_x() + (.5 * detuning) * pauli_z()),
                                  {std::sqrt(scale*4.4)*lowering(), std::sqrt(scale*.05)*pauli_z()}));
}

// Three-level optical shelving. The 0-1 transition radiates, 2 is dark.
// The Hamiltonian entries here are half the resonant Rabi frequencies.
inline r::Dynamics shelved(double weak = .04) {
  auto h = transition(3,0,1) + weak * transition(3,0,2);
  return r::Dynamics(lindbladian(h + dagger(h), {transition(3,0,1)}));
}

// Fast merging of two populations and weak depolarization of all three.
inline r::Dynamics merger(double reset = .01) {
  open::Basis jumps{transition(3,0,1)};
  for (std::size_t i = 0; i < 3; ++i)
    for (std::size_t j = 0; j < 3; ++j)
      jumps.push_back(std::sqrt(reset/3) * transition(3,i,j));
  return r::Dynamics(lindbladian(Operator(3), jumps));
}
} // namespace relaxation_examples
