// Each data line starts with its series name. See quantum/relaxation.md.
#include "relaxation_models.hpp"
#include <physis/quantum/metastability.hpp>
#include <physis/quantum/susceptibility.hpp>
#include <physis/quantum/transient.hpp>

#include <iomanip>
#include <iostream>

using namespace relaxation_examples;

static void row(const char* name, auto... data) {
  std::cout << name;
  ((std::cout << ' ' << data), ...);
  std::cout << '\n';
}

int main() {
  std::cout << std::setprecision(17);
  const auto excited = basis_state(2,0);
  const r::Direction drive{pauli_x()};
  for (double j : {.1, .525, 1.8}) {
    auto d = transmon(j);
    for (int i = 0; i <= 100; ++i) {
      double t = i/50.;
      auto rate = r::step_response(d, excited, t, drive);
      auto readout = r::binary(rate, excited);
      row("pulse", j, t, readout.probability, readout.slope, readout.fisher.value_or(-1),
          r::information(rate).fisher);
    }
    for (double omega : {0., .2, 1., 2.4, 4., 7., 10., 20.}) {
      auto x = r::harmonic(d, omega, drive).susceptibility(excited);
      row("harmonic", j, omega, x.real(), x.imag());
    }
  }
  for (int i = 0; i <= 160; ++i) {
    double j = .125 + i/200.;
    auto d = transmon(j);
    auto poles = d.poles();
    poles.erase(std::min_element(poles.begin(), poles.end(), [](Complex a, Complex b) {
      return std::abs(a + 2.3) < std::abs(b + 2.3);
    }));
    auto rate = r::step_response(d, excited, .65, drive);
    auto readout = r::binary(rate, excited);
    row("scan", j, std::min(poles[0].real(), poles[1].real()), std::max(poles[0].real(), poles[1].real()),
        std::abs(poles[0].imag()), readout.probability, readout.slope, *readout.fisher, r::information(rate).fisher);
  }
  for (int order : {2,3}) {
    auto d = order == 2 ? transmon(.525) : transmon(2.1*std::sqrt(2./27), 2.1/std::sqrt(27.));
    auto contour = order == 2 ? r::Circle{-3.35,.5} : r::Circle{-3.,1.};
    auto profile = r::power_profile(d, contour);
    row("cluster", profile.modes.multiplicity, *profile.modes.centroid,
        profile.ranks[0], profile.ranks[1], profile.ranks[2]);
    for (double y : {.001, .002, .005, .01, .02, .05, .1, .2, .5, 1.})
      row("pseudo", order, y, r::pseudospectrum(d, {contour.center,y}).epsilon);
  }

  auto m = merger();
  auto d = shelved();
  auto dark = basis_state(3,2);
  auto phases = r::TwoPhase(d, {0.,.1}, dark);
  row("phases", phases.slow_decay(), phases.next_decay(), phases.stationary_plus(),
      phases.to_plus(), phases.to_minus(), phases.plus().correction, phases.minus().correction);
  for (int k = 0; k <= 120; ++k) {
    double t = std::pow(10., k/20.-2.);
    auto g = r::gain(m,t);
    row("gain", t, g.hilbert_schmidt, g.singular_pair.distance, g.best_pair.distance, g.contraction_upper);
    auto exact = d.evolve(dark,t), reduced = phases.predict(dark,t);
    auto err = phases.error(t);
    auto delta = open::detail::eigen(exact-reduced);
    double distance = 0;
    for (auto x : delta.values) distance += .5 * std::abs(x);
    row("dark", t, exact(2,2).real(), reduced(2,2).real(), distance, err.uniform_bound, err.discarded_gain);
  }
}
