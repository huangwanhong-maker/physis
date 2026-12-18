#include "thermal_cases.hpp"
#include <physis/quantum/thermal_generator.hpp>
#include <random>

static void ladder(Suite& s) {
  auto a = annihilation(3);
  Operator h(3);
  h(1, 1) = 1;
  h(2, 2) = 2;
  auto q = a + dagger(a);
  auto lines = t::transitions(h, {q});
  s.require("equal gaps form one block", lines.size() == 1 && lines[0].frequency == 1);
  s.check("coherently summed lowering", error(lines.at(0).lowering[0], a), 1.e-14);
  auto reservoir = t::ohmic(.7, q, .41, 3.);
  double down = .41 * std::exp(-1. / 3) / (1 - std::exp(-1 / .7));
  s.check("zero-frequency Ohmic limit", reservoir.emission(0)(0, 0).real() - .7 * .41, 1.e-15);
  auto model = t::davies(h, {reservoir});
  s.require("one pair of jump records", model.events().size() == 2);
  Operator off(3);
  off(1, 2) = 1;
  s.check("transfer between coherences", model.generator().apply(off)(0, 1).real() - std::sqrt(2.) * down, 2.e-14);
  s.check("reverse coherence transfer",
          model.generator().apply(dagger(a))(2, 1).real() -
              lindbladian(h, {std::sqrt(down) * a, std::sqrt(down * std::exp(-1 / .7)) * dagger(a)})
                  .apply(dagger(a))(2, 1)
                  .real(),
          2.e-14);
  s.check("thermal stationarity", error(model.generator().apply(t::gibbs(h, .7).state), Operator(3)), 2.e-14);
  auto shifted = t::davies(h + 1.e14 * Operator::identity(3), {reservoir});
  s.check("large scalar gauge", error(shifted.generator().apply(q), model.generator().apply(q)), 2.e-14);
  auto dark = t::davies(h, {t::ohmic(1, h, .75)});
  s.require("single dephasing channel", dark.events().size() == 1 && dark.events()[0].heat == 0);
  s.check("dephasing linewidth", dark.generator().apply(off)(1, 2).real() + .375, 1.e-14);

  // Do not silently coarse-grain a physically small positive splitting.
  h(1, 1) = 2. - 1.e-8;
  lines = t::transitions(h, {q});
  s.require("small nonzero splitting preserved", lines.size() == 2 && lines.front().frequency > 0);
  h(1, 1) = 2.;
  lines = t::transitions(h, {q});
  s.require("degenerate manifold", lines.size() == 2 && lines.front().frequency == 0);
  auto zero = lines.at(0).lowering.at(0);
  s.check("zero block Hermitian", error(zero, dagger(zero)), 1.e-14);
  s.check("zero block off-diagonal", zero(1, 2).real() - std::sqrt(2.), 1.e-14);
}

static void correlations(Suite& s) {
  // Isolate the off-diagonal recycling entry by starting in the single
  // excited level. KMS fixes the relative phase of the reverse jumps.
  auto h = basis_state(3, 2);
  Operator x(3), y(3);
  x(0, 2) = x(2, 0) = 1.;
  y(1, 2) = y(2, 1) = 1.;
  Complex phase{.3, .7};
  auto spectrum = [&](double) {
    Operator c(2);
    c(0, 0) = 1.;
    c(1, 1) = .8;
    c(0, 1) = phase;
    c(1, 0) = std::conj(phase);
    return c;
  };
  auto correlated = t::davies(h, {{.6, {x, y}, spectrum}});
  auto forward = correlated.generator().apply(h);
  s.check("complex recycling convention", std::abs(forward(0, 1) - phase), 1.e-13);
  auto reverse = correlated.generator().apply(basis_state(3, 0) + basis_state(3, 1));
  s.check("KMS transpose", std::abs(reverse(0, 1) + phase * std::exp(-1. / .6)), 1.e-13);
  s.check("cluster Gibbs balance", error(correlated.generator().apply(t::gibbs(h, .6).state), Operator(3)), 1.e-13);
  auto audit = open::diagnose_generator(open::generator_choi(correlated.generator()), 3);
  s.require("conditional Choi positivity", audit.gksl);
  auto rotation = .6 * pauli_z() + .8 * pauli_x();
  auto rotated = t::davies(
      h, {{.6, {.6 * x + .8 * y, .8 * x - .6 * y}, [&](double w) { return rotation * spectrum(w) * rotation; }}});
  s.check("change of coupling basis",
          error(open::generator_choi(rotated.generator()), open::generator_choi(correlated.generator())), 1.e-13);
  rejects(s, "complex spectrum at zero", [&] { t::davies(Operator(3), {{.6, {x, y}, spectrum}}); });
  phase = Complex{0, 1};
  rejects(s, "indefinite spectrum", [&] { t::davies(h, {{.6, {x, y}, spectrum}}); });
}

static void mixed_spectra(Suite& s) {
  std::mt19937_64 rng(7721);
  std::uniform_real_distribution<double> draw(-1., 1.);
  auto matrix = [&] {
    Operator a(4);
    for (auto& z : a.a)
      z = {draw(rng), draw(rng)};
    return .5 * (a + dagger(a));
  };
  double thermal = 0, reconstruction = 0, defect = 0;
  for (int i = 0; i < 24; ++i) {
    auto h = matrix(), q = matrix();
    double temp = 1.2 + .8 * draw(rng);
    auto model = t::davies(h, {t::ohmic(temp, q, .2)});
    thermal = std::max(thermal, error(model.generator().apply(t::gibbs(h, temp).state), Operator(4)));
    for (auto& ev : model.events())
      defect = std::max(defect, ev.defect);
    Operator reconstructed(4);
    for (auto& line : t::transitions(h, {q})) {
      auto& v = line.lowering[0];
      reconstructed = reconstructed + v;
      if (line.frequency > 0) reconstructed = reconstructed + dagger(v);
    }
    reconstruction = std::max(reconstruction, error(q, reconstructed));
  }
  s.check("random Hermitian models satisfy Gibbs balance", thermal, 2.e-12);
  s.check("random transition reconstruction", reconstruction, 2.e-12);
  s.check("energy quanta certified by commutator", defect, 2.e-12);
}

int main() {
  Suite s;
  ladder(s);
  correlations(s);
  mixed_spectra(s);
  auto x = pauli_x(), z = pauli_z();
  auto bath = t::ohmic(.4, x, .1);
  rejects(s, "noncommuting reference", [&] { t::clustered(x, z, {bath}); });
  rejects(s, "wrong coupling shape", [&] { t::transitions(z, {Operator(4)}); });
  rejects(s, "non-Hermitian coupling", [&] { t::transitions(z, {lowering()}); });
  rejects(s, "absent spectrum", [&] { t::davies(z, {{1, {x}, {}}}); });
  rejects(s, "absent reservoirs", [&] { t::davies(z, {}); });
  rejects(s, "empty coupling list", [&] { t::transitions(z, {}); });
  rejects(s, "wrong spectral shape", [&] { t::davies(z, {{1, {x}, [](double) { return Operator(2); }}}); });
  rejects(s, "negative emission", [&] { t::davies(z, {t::scalar_bath(1, x, [](double) { return -.1; })}); });
  rejects(s, "invalid cutoff", [&] { t::ohmic(1, x, .1, 0); });
  rejects(s, "oversized model", [&] { t::davies(Operator(13), {bath}); });
  rejects<std::domain_error>(s, "nonfinite spectrum",
                             [&] { t::davies(z, {t::scalar_bath(1, x, [](double) { return NAN; })}); });
  return s.done();
}
