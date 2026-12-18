// A driven ancillary qubit retains correlations between observations.
// Each tomography trial starts from a fresh product preparation.
#pragma once

#include <physis/quantum/divisibility_data.hpp>
#include <array>
#include <random>

namespace divisibility_example {
using namespace physis::quantum;
namespace dv = physis::quantum::divisibility;
using dv::Channel;
inline constexpr std::array<double, 5> times{0., .77, 1.5, 2.35, 3.08};

inline Channel observed(double t) {
  auto x = pauli_x(), y = pauli_y(), z = pauli_z(), i = Operator::identity(2);
  auto h = .5 * (kron(x, x) + kron(y, y)) + .11 * kron(z, i) + .18 * kron(i, x) + .07 * kron(y, z);
  auto joint = lindbladian(h, {std::sqrt(.14) * kron(i, annihilation(2)), std::sqrt(.015) * kron(z, i)});
  auto env = .5 * (i + .84 * z);
  auto step = propagator(joint, t);
  open::Basis outputs;
  for (auto& input : open::tomography_preparations(2))
    outputs.push_back(partial_trace_b(stepped(step, kron(input, env)), 2, 2));
  return Channel::from_choi(2, open::reconstruct_map(2, outputs));
}

inline Channel pauli(double px, double py, double pz) {
  auto x = kraus_to_choi({pauli_x()}), y = kraus_to_choi({pauli_y()}), z = kraus_to_choi({pauli_z()});
  auto id = Channel::identity(2);
  return Channel::from_choi(2, (1. - px - py - pz) * id.choi() + px * x + py * y + pz * z);
}

inline std::uint64_t trials(double p, std::uint64_t shots, std::mt19937_64& random) {
  std::uint64_t hits = 0;
  for (std::uint64_t i = 0; i < shots; ++i)
    hits += (random() >> 11) * 0x1.p-53 < p;
  return hits;
}

inline tomography::Experiment sample(const Channel& c, std::uint64_t shots, std::mt19937_64& random) {
  auto space = tomography::Space::channel(2);
  std::vector<tomography::Setting> settings;
  auto id = Operator::identity(2);
  open::Basis axes{pauli_x(), pauli_y(), pauli_z()};
  for (auto& a : axes)
    for (double sign : {1., -1.})
      for (auto& b : axes) {
        auto input = .5 * (id + sign * a);
        auto effects = tomography::channel_tester(input, open::Basis{.5 * (id + b), .5 * (id - b)});
        auto p = tomography::probabilities(space, c.state(), effects)[0];
        auto hits = trials(p, shots, random);
        settings.push_back({std::move(effects), {hits, shots - hits}});
      }
  return tomography::Experiment(space, std::move(settings));
}
} // namespace divisibility_example
