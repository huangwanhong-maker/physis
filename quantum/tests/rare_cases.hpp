#pragma once
#include <physis/quantum/rare.hpp>
#include <physis/quantum/rare_information.hpp>
#include <physis/quantum/rare_paths.hpp>
#include <physis/quantum/rare_response.hpp>
#include <array>
#include <iomanip>
#include <iostream>

namespace rare_examples {
using namespace physis::quantum;
namespace rare = open::rare;
using rare::Detector;
using rare::Vector;

struct System {
  Lindbladian l;
  Detector d;
};

inline System marked() {
  auto h = .48 * pauli_x() + .23 * pauli_z() + .11 * pauli_y();
  return {lindbladian(h, {std::sqrt(1.2) * lowering(), std::sqrt(.35) * dagger(lowering()), std::sqrt(.19) * pauli_z()}),
          Detector{2,
                   {{{.68, {1, .25}}, {.18, {-.4, 1}}}, {{.83, {-1, .3}}}, {{.2, {0, 1}}}},
                   {{.13, {.25, 2}}, {.07, {-.4, 0}}}}};
}

inline System blink(double coupling) {
  Operator h(3), jump(3);
  h(0, 1) = h(1, 0) = 1;
  h(0, 2) = h(2, 0) = coupling;
  jump(0, 1) = 2;
  return {lindbladian(h, {jump}), open::currents::counters(std::array{1.})};
}

inline System reservoirs(double a = .8, double b = 1.3, double c = .2, double d = 1.1) {
  const auto down = lowering(), up = dagger(down);
  return {lindbladian(.5 * pauli_z(), {std::sqrt(a) * up, std::sqrt(b) * down, std::sqrt(c) * up, std::sqrt(d) * down}),
          Detector{1, {{{1, {1}}}, {{1, {-1}}}, {}, {}}}};
}

inline System resonance() { return {lindbladian(.5 * pauli_x(), {lowering()}), open::currents::counters(std::array{1.})}; }

inline void print(const char* label, const Vector& x) {
  std::cout << label;
  for (double v : x)
    std::cout << ' ' << v;
  std::cout << '\n';
}
inline void matrix(const char* label, const Operator& x) {
  std::cout << label;
  for (auto z : x.a)
    std::cout << ' ' << z.real() << ' ' << z.imag();
  std::cout << '\n';
}

inline void report(const System& model, const Vector& field) {
  const rare::Driven tilted(model.l, model.d, field);
  const auto& s = tilted.diagnostics();
  std::cout << "growth " << tilted.theta() << ' ' << s.gap << ' ' << s.effect_condition << ' ' << tilted.cost() << '\n';
  matrix("right", tilted.right());
  matrix("left", tilted.left());
  matrix("steady", tilted.steady());
  matrix("H", tilted.model().hamiltonian);
  for (const auto& op : tilted.model().jumps)
    matrix("jump", op);
  print("gradient", tilted.gradient());
  print("curvature", tilted.hessian().a);
  const auto measure = rare::window(tilted, basis_state(model.l.n, 0), 2.3);
  std::cout << "window " << measure.log_mgf << '\n';
  matrix("state", measure.final);
}
inline std::array<rare::Tangent, 3> controls(const System& model) {
  const auto& [l, d] = model;
  rare::Tangent speed{l.hamiltonian, {}, Vector(d.background.size(), 1.)};
  rare::Tangent mix{Operator(l.n), {}, Vector(d.background.size(), -.2)};
  rare::Tangent phase{Operator(l.n), {}, Vector(d.background.size())};
  mix.hamiltonian(0, 1) = Complex(.1, .3);
  mix.hamiltonian(1, 0) = Complex(.1, -.3);
  for (const auto& j : l.jumps) {
    speed.jumps.push_back(.5 * j);
    mix.jumps.push_back(Complex(.17, .26) * dagger(j) - .15 * j);
    phase.jumps.push_back(Complex(0, 1) * j);
  }
  return {speed, mix, phase};
}

inline void sensitivity(const System& model) {
  const auto response = rare::response(model.l, model.d);
  std::cout << "activity " << response.activity << ' ' << response.speed_information() << '\n';
  print("rates", response.rates);
  print("response", response.derivative.a);
  print("floor", response.floor.a);
  const auto info = rare::information(model.l, model.d, controls(model));
  print("gradient_controls", info.derivative.a);
  print("quantum", info.quantum.a);
  print("imaginary", info.imaginary.a);
  print("optimized", info.floor.a);
  print("from_means", info.from_means.a);
}

inline int reference() {
  std::cout << std::setprecision(17);
  const auto model = marked();
  for (const auto& f : {Vector{-.9, .25}, Vector{0, 0}, Vector{.4, -.2}, Vector{.6, .5}})
    report(model, f);
  sensitivity(model);
  report(reservoirs(), {-.6});
  sensitivity(reservoirs());
  for (double e : {.2, .1, .05}) {
    const auto x = blink(e);
    for (double s : {-.05, -.02, 0., .02, .05})
      report(x, {s});
    sensitivity(x);
  }
  return 0;
}

inline int tails(std::size_t n) {
  const auto model = resonance();
  const rare::Driven proposal(model.l, model.d, Vector{5.2});
  calx::random::Stream rng(1321, 17, 0, 0);
  std::vector<rare::Hit> hits;
  hits.reserve(n);
  for (std::size_t i = 0; i < n; ++i) {
    const auto path = rare::sample(proposal, {0, 1}, 4, rng);
    hits.push_back({path.log_weight, path.totals.front() >= 6});
  }
  const auto e = rare::estimate(hits);
  if (!e.log_probability) return 3;
  std::cout << std::setprecision(17) << "tail " << e.trials << ' ' << e.hits << ' ' << *e.log_probability << ' '
            << *e.relative_standard_error << ' ' << e.effective_hits << ' ' << e.effective_paths << ' '
            << e.log_mean_weight << '\n';
  return 0;
}
} // namespace rare_examples
