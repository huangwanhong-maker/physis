#include <physis/quantum/heom.hpp>
#include <calx/verification/check.hpp>

#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace {
using namespace physis::quantum;
using namespace physis::quantum::heom;
using calx::verification::Suite;
constexpr double pi = std::numbers::pi;
constexpr double nan_value = std::numeric_limits<double>::quiet_NaN();

template <class F> bool rejects(F f) {
  try {
    f();
  } catch (const std::logic_error&) {
    return true;
  }
  return false;
}

Operator plus_state() { return Complex(.5) * (Operator::identity(2) + pauli_x()); }
Operator hamiltonian() { return Complex(.31) * pauli_x() + Complex(.18) * pauli_z(); }

void baths(Suite& s) {
  auto q = pauli_z();
  auto b = drude_lorentz(q, .13, .7, .85, 2);
  s.check("QuTiP Drude residue", std::abs(b.poles()[0].forward - Complex(.20836630386204053, -.091)), 1e-14);
  s.check("QuTiP second Matsubara pole", std::abs(b.poles()[2].rate - 10.681415022205297), 1e-13);
  s.check("QuTiP first Matsubara coefficient", std::abs(b.poles()[1].forward - .058945017162710965), 1e-14);
  s.check("integrated Matsubara tail", b.white() - .004287678355071681, 1e-14);
  s.check("preserved zero-frequency weight", b.spectrum(0) - 4 * .13 * .85 / .7, 1e-14);
  s.check("negative-time symmetry", std::abs(b.correlation(-.25) - std::conj(b.correlation(.25))), 1e-14);
  auto p = drude_lorentz(q, .13, .7, .85, 2, Expansion::pade);
  s.check("QuTiP first Pade pole", std::abs(p.poles()[1].rate - 5.360048272591088), 1e-13);
  s.check("QuTiP second Pade pole", std::abs(p.poles()[2].rate - 16.574675939984267), 1e-13);
  s.check("QuTiP first Pade coefficient", std::abs(p.poles()[1].forward - .06065252821096828), 1e-14);
  s.check("QuTiP second Pade coefficient", std::abs(p.poles()[2].forward - .11158849288673005), 1e-14);
  s.check("Pade white correction", p.white() - 4.69119968565801e-12, 1e-15);
  auto converged = drude_lorentz(q, .13, .7, .85, 8, Expansion::pade);
  for (double w : {.01, .7, 2.1, 4.8}) {
    const double j = 2 * .13 * .7 * w / (w * w + .7 * .7);
    s.check("Drude commutator spectrum", b.spectrum(w) - b.spectrum(-w) - 2 * j, 1e-13);
    s.check("thermal detailed balance", converged.spectrum(-w) - std::exp(-w / .85) * converged.spectrum(w), 1e-13);
    s.check("thermal spectrum", converged.spectrum(w) + 2 * j / std::expm1(-w / .85), 1e-13);
  }
  auto hot = drude_lorentz(q, .3, 1, 1e9, 0);
  s.check("high-temperature area without cancellation", hot.white() - 5e-11, 1e-22);
  s.require("terminator optional", drude_lorentz(q, .13, .7, .85, 2, Expansion::pade, false).white() == 0);
  s.require("uncoupled bath", drude_lorentz(q, 0, 1, 2, 2).poles().empty());
  auto oscillator = damped_mode(q, .23, 1.15, .66, .15);
  const double t = .36;
  Complex expected = .23 * .23 * std::exp(-.33 * t) * Complex(1.3 * std::cos(1.15 * t), -std::sin(1.15 * t));
  s.check("damped oscillator correlation", std::abs(oscillator.correlation(t) - expected), 1e-15);
  auto vacuum = damped_mode(q, .2, 1, .5);
  s.require("vacuum keeps conjugate partner", vacuum.poles().size() == 2 && vacuum.poles()[1].forward == Complex{} &&
                                                  vacuum.poles()[1].backward != Complex{});
  Bath test(q);
  test.pair(.75, .21, {.3, .4}, {.19, -.34});
  Complex reverse{};
  for (auto term : test.poles())
    reverse += term.backward * std::exp(-t * term.rate);
  s.check("complex amplitudes have conjugate reverse expansion", std::abs(reverse - std::conj(test.correlation(t))),
          1e-14);
  Bath nonphysical(q);
  nonphysical.decay(1, -.2);
  s.require("negative spectrum retained", nonphysical.spectrum(0) < 0);

  s.require("reject non-Hermitian coupling", rejects([] { Bath invalid(lowering()); }));
  s.require("reject singular Matsubara pole", rejects([&] { drude_lorentz(q, .3, 2 * pi, 1, 2); }));
  s.require("reject singular Pade pole", rejects([&] { drude_lorentz(q, .3, std::sqrt(60.), 1, 1, Expansion::pade); }));
  s.require("negative residual", rejects([&] { drude_lorentz(q, .3, 8, 1, 0); }));
  s.require("positive temperature required", rejects([&] { drude_lorentz(q, .3, 1, 0, 1); }));
  s.require("positive damping", rejects([&] { test.pair(0, 1., .5, .5); }));
  s.require("nonfinite amplitude", rejects([&] { test.decay(1, nan_value); }));
  s.require("nonfinite spectrum", rejects([&] { test.spectrum(nan_value); }));
  s.require("negative occupation", rejects([&] { damped_mode(q, .2, 1, .5, -.1); }));
}

void dephasing(Suite& s) {
  constexpr double t = .8, c = .11, gamma = 1.2;
  Bath bath(pauli_z());
  bath.decay(gamma, c);
  const auto root = plus_state();
  const Operator zero(2);
  Hierarchy h(zero, {bath}, 10);
  auto start = h.prepare(root);
  auto y = h.advance(start, t, 90);
  auto integral = [](Complex rate, double time) { return (rate * time - 1. + std::exp(-rate * time)) / (rate * rate); };
  const double f = integral(gamma, t).real();
  s.check("Gaussian pure dephasing", std::abs(y.reduced()(0, 1) - .5 * std::exp(-4 * c * f)), 2e-10);
  s.check("constant population", std::abs(y.reduced()(0, 0) - .5), 1e-14);
  const auto echo = h.advance(h.intervene(y, {pauli_x()}), t, 90);
  const double cross = std::pow(-std::expm1(-gamma * t) / gamma, 2);
  s.check("Hahn echo through all tiers", std::abs(echo.reduced()(0, 1) - .5 * std::exp(-4 * c * (2 * f - cross))), 3e-10);
  const auto reset = h.advance(h.prepare(y.reduced()), t, 90);
  s.check("factorized reset erases echo", std::abs(reset.reduced()(0, 1) - .5 * std::exp(-8 * c * f)), 3e-10);
  s.require("echo exceeds reset", echo.reduced()(0, 1).real() > reset.reduced()(0, 1).real() + .03);
  s.check("selected operation probability", std::abs(trace(h.intervene(y, {basis_state(2, 1)}).reduced()) - .5), 1e-14);
  s.check("equal-time ordered product",
          std::abs(h.correlation(y, pauli_y(), pauli_z(), 0, 1) - expectation(y.reduced(), pauli_y() * pauli_z())), 1e-14);

  // Q=|0><0| makes both real and imaginary parts of the influence observable.
  const auto mode = damped_mode(basis_state(2, 0), .24, .94, .83, .25);
  Hierarchy projected(zero, {mode}, 7);
  const auto z = projected.advance(projected.prepare(root), t, 70);
  Complex cumulant{};
  for (auto p : mode.poles())
    cumulant += p.forward * integral(p.rate, t);
  s.check("complex Gaussian phase shift", std::abs(z.reduced()(0, 1) - .5 * std::exp(-cumulant)), 3e-10);

  Bath other(pauli_z(), .023);
  other.decay(.3, .07);
  Hierarchy pair(zero, {bath, other}, 8);
  const auto paired = pair.advance(pair.prepare(root), t, 96);
  const double expected = .5 * std::exp(-4 * (c * f + .07 * integral(.3, t).real() + .023 * t));
  s.check("independent baths and white remainder", std::abs(paired.reduced()(0, 1) - expected), 3e-10);
  s.require("two-pole topology",
            pair.size() == 45 && pair.edge_count() == 72 && pair.depth() == 8 && pair.pole_count() == 2);
  auto diagnostic = pair.diagnose(paired);
  s.check("trace residual", diagnostic.trace_error, 1e-13);
  s.check("Hermiticity", diagnostic.hermiticity_error, 1e-13);
  s.check("minimum eigenvalue", diagnostic.minimum_eigenvalue - (.5 - expected), 3e-10);
  s.require("scaled tier norms", diagnostic.scaled_tier_norm.size() == 9 &&
                                     diagnostic.scaled_tier_norm.back() < diagnostic.scaled_tier_norm[1]);

  auto error = [&](int steps) { return std::abs(h.advance(start, t, steps).reduced()(0, 1) - .5 * std::exp(-4 * c * f)); };
  s.require("ETDRK4 step refinement", error(8) > 12 * error(16) && error(16) > 12 * error(32));
}

void channels(Suite& s) {
  Bath noise(pauli_z());
  noise.decay(1.2, .11);
  Hierarchy h(Operator(2), {noise}, 6);
  const auto maps = h.maps(.2, 4, 18);
  for (const auto& map : maps) {
    const auto audit = certify_cptp(map, 2);
    s.require("physical dephasing Choi matrix", audit.completely_positive && audit.trace_preserving && audit.unital);
  }
  const auto direct = h.advance(h.prepare(plus_state()), .8, 72);
  s.check("cumulative maps preserve memory", trace_distance(choi_apply(maps.back(), plus_state()), direct.reduced()),
          1e-12);
  open::TransferTensors transfer(2, maps);
  s.require("nonzero second kernel", operator_frobenius_norm(transfer.kernel(2)) > 1e-3);
  auto restored = transfer.maps(4);
  for (std::size_t i = 0; i < maps.size(); ++i)
    s.check("transfer reconstruction", operator_frobenius_norm(restored[i] - maps[i]), 1e-13);
  Bath invalid(pauli_z());
  invalid.decay(1., -.2);
  const auto unphysical = Hierarchy(Operator(2), {invalid}, 3).maps(.2, 1, 20);
  s.require("nonphysical spectral fit fails CP audit", !certify_cptp(unphysical[0], 2).completely_positive);
  s.require("invalid channel grid", rejects([&] { h.maps(.2, 1, 0); }));
}

void benchmarks(Suite& s) {
  const auto rho = basis_state(2, 0);
  for (auto method : {Expansion::matsubara, Expansion::pade}) {
    const bool m = method == Expansion::matsubara;
    const auto bath = drude_lorentz(pauli_z(), .13, .7, .85, 2, method);
    const std::vector<Operator> jumps{Complex(std::sqrt(.071)) * lowering()};
    Hierarchy h(hamiltonian(), {bath}, 4, jumps);
    s.require("tier cutoff cardinality", h.size() == 35 && h.edge_count() == 60);
    auto y = h.advance(h.prepare(rho), 1.25, 192);
    s.check("QuTiP population", std::abs(y.reduced()(0, 0) - (m ? .80120797616691 : .80112852412239)), 1e-10);
    s.check("QuTiP coherence",
            std::abs(y.reduced()(0, 1) -
                     (m ? Complex(.03686905074516, .24716897254126) : Complex(.03689635104111, .2473362749841))),
            1e-10);
    s.require("first ADO label", h.label(1) == Label{{0, 1}});
    auto ado = h.unscaled(y, 1);
    s.check("QuTiP first ADO population", std::abs(ado(0, 0) - (m ? -.12413011663905 : -.12411989354126)), 2e-10);
    s.check("QuTiP first ADO coherence",
            std::abs(ado(0, 1) -
                     (m ? Complex(.04646421219358, -.03022944059394) : Complex(.04649853917481, -.03025076886338))),
            2e-10);
    const auto ss = h.stationary();
    s.check("QuTiP stationary population", std::abs(ss.reduced()(0, 0) - (m ? .35317912509506 : .35320931159719)), 1e-10);
    s.check("QuTiP stationary coherence",
            std::abs(ss.reduced()(0, 1) -
                     (m ? Complex(-.15922281373955, -.04044470626089) : Complex(-.15934818260888, -.04044816310226))),
            1e-10);
    s.check("full stationary state persists", trace_distance(ss.reduced(), h.advance(ss, .1, 48).reduced()), 1e-11);
    s.require("stationarity does not erase bath memory", open::detail::norm(ss.auxiliary(1)) > .01);
  }

  const auto mode = damped_mode(pauli_z(), .23, 1.15, .66, .15);
  const Complex target{.04298036180496419, -.9025724691604934};
  double previous = 1;
  for (std::size_t depth : {2, 4, 6}) {
    Hierarchy h(hamiltonian(), {mode}, depth);
    auto first = h.advance(h.prepare(rho), 1.25, 120);
    const auto corr = h.correlation(first, pauli_z(), pauli_x(), .81, 96);
    const double error = std::abs(corr - target);
    s.require("convergence toward explicit oscillator", error < previous * .02);
    previous = error;
    if (depth == 6) {
      s.check("independent 18-level oscillator population", std::abs(first.reduced()(0, 0) - .86349703794632), 2e-10);
      s.check("independent 18-level oscillator coherence",
              std::abs(first.reduced()(0, 1) - Complex(.06538640540194, .320447708833958)), 2e-10);
      s.check("independent 18-level ordered correlation", error, 2e-10);
      const auto reset = h.correlation(h.prepare(first.reduced()), pauli_z(), pauli_x(), .81, 96);
      s.require("reset biases two-time correlator", std::abs(reset - target) > 1e-3);
    }
  }
}

void solvers(Suite& s) {
  auto rho = plus_state();
  auto h = hamiltonian();
  std::vector<Operator> jumps{Complex(.37) * lowering()};
  Hierarchy local(h, {}, 7, jumps);
  auto state = local.prepare(rho);
  s.require("no hierarchy without colored poles", local.size() == 1 && local.depth() == 0 && local.edge_count() == 0);
  auto expected = evolved(lindbladian(h, jumps), rho, 1.7);
  s.check("Markov limit versus dense exponential", trace_distance(expected, local.advance(state, 1.7, 96).reduced()),
          1e-10);
  s.check("zero duration identity", trace_distance(rho, local.advance(state, 0, 1).reduced()), 1e-15);

  Bath stiff(pauli_z());
  stiff.decay(7., .45);
  Hierarchy hierarchy(h, {stiff}, 3);
  auto v = hierarchy.prepare(rho);
  calx::integrators::RadauOptions opts;
  opts.absolute = 1e-12;
  opts.relative = 1e-10;
  auto adaptive = hierarchy.advance_radau(v, .7, opts);
  auto fixed = hierarchy.advance(v, .7, 220);
  for (std::size_t i = 0; i < hierarchy.size(); ++i)
    s.check("Calx Radau against ETDRK4 on every tier", open::detail::norm(adaptive.auxiliary(i) - fixed.auxiliary(i)),
            1e-9);

  constexpr double omega = .64, kappa = .82;
  Hierarchy emission(Complex(omega / 2) * pauli_z(), {}, 0, {Complex(std::sqrt(kappa)) * lowering()});
  const auto ss = emission.stationary();
  s.check("amplitude damping steady state", trace_distance(ss.reduced(), basis_state(2, 1)), 1e-14);
  auto observable = pauli_x() + Complex(.7) * Operator::identity(2);
  std::array<double, 4> frequencies = {0., omega, -omega, 3.1};
  for (double eta : {0., .19}) {
    auto values = emission.connected_transform(observable, observable, frequencies, eta);
    for (std::size_t i = 0; i < values.size(); ++i)
      s.check("connected Lorentzian including DC",
              std::abs(values[i] - 1. / Complex(kappa / 2 + eta, omega - frequencies[i])), 1e-12);
  }
}

void guards(Suite& s) {
  auto h = hamiltonian();
  Bath b(pauli_z());
  b.decay(1., .2);
  Hierarchy m(h, {b}, 3);
  auto v = m.prepare(plus_state());
  s.require("non-Hermitian Hamiltonian", rejects([&] { Hierarchy bad(lowering(), {b}, 2); }));
  s.require("incompatible bath", rejects([&] { Hierarchy bad(Operator(3), {b}, 2); }));
  s.require("incompatible jumps", rejects([&] { Hierarchy bad(h, {b}, 2, {Operator(3)}); }));
  s.require("ADO budget", rejects([&] { Hierarchy bad(h, {b}, 6, {}, Limits{6, 500}); }));
  s.require("edge budget", rejects([&] { Hierarchy bad(h, {b}, 6, {}, Limits{12, 5}); }));
  s.require("invalid initial state", rejects([&] { m.prepare(pauli_x()); }));
  s.require("negative eigenvalue", rejects([&] { m.prepare(Complex(.5) * Operator::identity(2) + pauli_z()); }));
  s.require("foreign state even at equal size", rejects([&] {
              Hierarchy other(h, {b}, 3);
              other.advance(v, 1, 1);
            }));
  s.require("trace increasing intervention", rejects([&] { m.intervene(v, {pauli_x(), pauli_z()}); }));
  s.require("invalid operator insertion", rejects([&] { m.insert(v, Operator(4), pauli_x()); }));
  s.require("invalid lag", rejects([&] { m.correlation(v, pauli_x(), pauli_x(), -1, 10); }));
  s.require("step count", rejects([&] { m.advance(v, 1, 0); }));
  s.require("nonfinite duration", rejects([&] { m.advance(v, nan_value, 1); }));
  s.require("invalid adaptive tolerance", rejects([&] {
              calx::integrators::RadauOptions opts;
              opts.absolute = 0;
              m.advance_radau(v, 1, opts);
            }));
  s.require("small dense cap", rejects([&] { m.advance_radau(v, 1, {}, 31); }));
  s.require("small stationary cap", rejects([&] { m.stationary(31); }));
  s.require("nonunique steady state", rejects([&] {
              Hierarchy closed(pauli_z(), {}, 0);
              closed.stationary();
            }));
  s.require("invalid frequency", rejects([&] { m.connected_transform(pauli_x(), pauli_y(), std::array{nan_value}); }));
  s.require("negative line broadening",
            rejects([&] { m.connected_transform(pauli_x(), pauli_y(), std::array{1.}, -.5); }));
}
} // namespace
int main() {
  Suite s;
  baths(s);
  dephasing(s);
  channels(s);
  benchmarks(s);
  solvers(s);
  guards(s);
  return s.done();
}
