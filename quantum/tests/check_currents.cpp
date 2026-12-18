#include <physis/quantum/currents.hpp>
#include <calx/verification/check.hpp>
#include <array>
#include <iomanip>
#include <iostream>
#include <string>

using namespace physis::quantum;
namespace c = physis::quantum::open::currents;
using c::Detector;
using c::Monitor;
using c::Vector;
using calx::verification::Suite;

static Lindbladian transport(double in, double out) {
  return lindbladian(Operator(2), {std::sqrt(in) * dagger(lowering()), std::sqrt(out) * lowering()});
}

static void transport_checks(Suite& s) {
  const auto l = transport(2, 2);
  Monitor probe(l, c::counters(Vector{1, 1}));
  const auto noise = probe.spectrum(0);
  s.check("mean entry", probe.mean()[0] - 1., 1e-14);
  s.check("noise exit", noise(1, 1).real() - .5, 1e-14);
  const auto cumulants = probe.cumulants(Vector{1, 0}, 8);
  const auto net = probe.cumulants(Vector{1, -1}, 8);
  const auto total = probe.cumulants(Vector{1, 1}, 8);
  for (unsigned r = 0; r < 8; ++r) {
    s.check("single contact", cumulants[r] - std::ldexp(1., -int(r)), 1e-12);
    s.check("alternating current", net[r], 1e-11);
    s.check("pooled Poisson", total[r] - 2., 1e-11);
  }
  constexpr double a = 1.2, b = 3.1, w = a + b, j = a * b / w;
  const auto asym = transport(a, b);
  Monitor detector(asym, c::counters(Vector{1, 1}));
  s.check("occupation", detector.dynamics().steady(0, 0).real() - a / w, 1e-14);
  s.check("coherence sets gap", detector.dynamics().gap - w / 2, 1e-13);
  s.require("three relaxation modes", detector.dynamics().poles.size() == 3);
  s.check("dc statistical balance", detector.mean()[1] - j, 1e-14);
  for (double delay : {0., 1.e-10, .005, .2, 2., 20.}) {
    const auto correlation = detector.correlation(delay);
    const auto decay = std::exp(-w * delay);
    s.check("autocorrelation", correlation(0, 0) + j * j * decay, 1e-13);
    s.check("entry after exit", correlation(0, 1) - j * a * a / w * decay, 1e-13);
    s.check("exit after entry", correlation(1, 0) - j * b * b / w * decay, 1e-13);
    auto earlier = detector.between(.21, delay, .54);
    const auto factor = std::expm1(-.21 * w) * std::expm1(-.54 * w) / (w * w);
    s.check("two disjoint gates", earlier(0, 1) - factor * correlation(0, 1), 1e-13);
    s.check("opposite order", earlier(1, 0) - factor * correlation(1, 0), 1e-13);
    const auto integrated = detector.covariance(delay);
    const auto k = (w * delay + std::expm1(-w * delay)) / (w * w);
    s.check("windowed current", integrated(1, 1) - j * delay + 2 * j * j * k, 5e-13);
    s.check("windowed cross current", integrated(0, 1) - j * (a * a + b * b) / w * k, 5e-13);
    auto joint = detector.covariance(delay + .21 + .54);
    auto first = detector.covariance(delay + .21), last = detector.covariance(.54);
    auto overlap = detector.between(delay + .21, 0, .54);
    s.check("variance under concatenation", joint(0, 1) - (first(0, 1) + last(0, 1) + overlap(0, 1) + overlap(1, 0)),
            1e-12);
  }
  for (double omega : {0., 1.e-15, -1.7, 4., 1000., 1e60}) {
    const auto z = detector.spectrum(omega);
    const auto k = 1. / Complex(w, omega);
    s.check("two-sided noise", z(0, 0).real() - (j - 2 * j * j * k.real()), 2e-14);
    s.check("ordered phase", std::abs(z(0, 1) - j / w * (a * a * k + b * b * std::conj(k))), 2e-14);
    s.check("Hermitian", std::abs(z(0, 1) - std::conj(z(1, 0))), 2e-14);
  }
  s.check("long interval", detector.covariance(1.e12)(0, 0) / 1.e12 - detector.spectrum(0)(0, 0).real(), 2e-12);
  s.check("small interval", detector.covariance(1.e-12)(0, 0) / 1.e-12 - j, 2e-12);
}

static void reporting_checks(Suite& s) {
  // The physical jump itself is a Poisson process with independent report marks.
  auto single = lindbladian(Operator(1), {2. * Operator::identity(1)});
  const Detector d{2, {{{.21, {1, 1}}, {.34, {1, -1}}}}, {{.2, {1, 2}}}};
  Monitor m(single, d);
  s.require("one-state pole set", m.dynamics().poles.empty() && std::isinf(m.dynamics().gap));
  s.check("marked mean", m.mean()[0] - (4 * .55 + .2), 1e-14);
  s.check("signed mean", m.mean()[1] - (4 * (.21 - .34) + .4), 1e-14);
  s.check("mark correlation", m.shot()(0, 1) - (4 * (.21 - .34) + .4), 1e-14);
  s.check("white noise", std::abs(m.spectrum(3)(1, 1) - 3.), 1e-14);
  s.check("covariance", m.covariance(5)(0, 1) - 5 * m.shot()(0, 1), 1e-14);
  s.check("distinct intervals", m.between(5, 0, 5)(0, 0), 0.);
  auto values = m.cumulants(Vector{.25, -.5}, 8);
  for (int i = 1; i <= 8; ++i)
    s.check("compound Poisson moments",
            values[i - 1] - 4 * (.21 * std::pow(-.25, i) + .34 * std::pow(.75, i)) - .2 * std::pow(-.75, i), 1e-14);
  auto dark = lindbladian(Operator(1), {});
  Monitor only(dark, {1, {}, {{3., {-.5}}}});
  s.check("pure background", only.mean()[0] + 1.5, 1e-14);
  Monitor silent(transport(.1, .2), c::counters(Vector{0, 0}));
  s.check("unseen jumps", silent.covariance(10)(1, 1), 0.);
  s.check("zero noise", std::abs(silent.spectrum(0)(0, 0)), 0.);
}

static void coherent_checks(Suite& s) {
  // Resonance fluorescence, H=Omega X/2, radiative decay at rate gamma.
  constexpr double gamma = 1.5, omega = 2.7, eta = .73;
  const auto l = lindbladian((.5 * omega) * pauli_x(), {std::sqrt(gamma) * lowering()});
  const auto full = Monitor(l, c::counters(Vector{1.}));
  Monitor weak(l, c::counters(Vector{eta}));
  const auto& rho = full.dynamics().steady;
  const auto flux = gamma * omega * omega / (gamma * gamma + 2 * omega * omega);
  s.check("steady fluorescence", full.mean()[0] - flux, 2e-14);
  s.check("weak detector", weak.mean()[0] - eta * flux, 2e-14);
  s.check("short time antibunching", full.correlation(0)(0, 0) + flux * flux, 2e-14);
  s.check("resonant gap", full.dynamics().gap - .5 * gamma, 5.e-13);
  auto nu = std::sqrt(omega * omega - gamma * gamma / 16);
  for (double t : {0., .001, .12, 1., 2.7, 12., 80.}) {
    const auto v = full.correlation(t)(0, 0);
    const auto exact =
        -flux * flux * std::exp(-.75 * gamma * t) * (std::cos(nu * t) + .75 * gamma / nu * std::sin(nu * t));
    s.check("damped Rabi correlations", v - exact, 2e-13);
    s.check("counting comparison", v - flux * flux * (open::intensity_correlation(l, rho, t) - 1), 2e-12);
    s.check("thinned correlation", weak.correlation(t)(0, 0) - eta * eta * v, 2e-13);
    const auto raw = open::count_moments(l, rho, t, Vector{eta});
    s.check("finite integrated variance", weak.covariance(t)(0, 0) - raw.variance, 5e-11);
    s.check("thinning noise",
            std::abs(weak.spectrum(t)(0, 0) - eta * eta * full.spectrum(t)(0, 0) - eta * (1 - eta) * flux), 2e-13);
  }
  const auto x = omega * omega / (gamma * gamma);
  s.check("Mandel parameter", full.spectrum(0)(0, 0).real() / flux - 1 + 6 * x / std::pow(1 + 2 * x, 2), 3e-14);
  // The exceptional point of the optical Bloch block needs no diagonalization
  // of the correlation function.
  auto critical = lindbladian((gamma / 8) * pauli_x(), {std::sqrt(gamma) * lowering()});
  Monitor coalescing(critical, c::counters(Vector{1}));
  auto r = coalescing.mean()[0];
  for (double t : {.2, 1., 4.})
    s.check("Jordan limit", coalescing.correlation(t)(0, 0) / (r * r) + std::exp(-.75 * gamma * t) * (1 + .75 * gamma * t),
            3e-12);
}

static Monitor switching(double speed, double low, double high) {
  auto read = Operator(2);
  read(0, 0) = std::sqrt(low);
  read(1, 1) = std::sqrt(high);
  auto l = lindbladian(Operator(2), {std::sqrt(speed) * lowering(), std::sqrt(speed) * dagger(lowering()), read});
  return Monitor(l, Detector{1, {{}, {}, {{1., {1.}}}}});
}

static void switching_checks(Suite& s) {
  for (double speed : {.1, .01, .001, .0001}) {
    auto signal = switching(speed, 1., 4.), blind = switching(speed, 2.5, 2.5);
    const double g = 2 * speed;
    s.check("slow switching gap", signal.dynamics().gap - g, 2e-14);
    s.check("same observed rate", signal.mean()[0] - blind.mean()[0], 2e-13);
    s.check("telegraph excess", g * (signal.spectrum(0)(0, 0).real() - 2.5) - 4.5, 2e-11);
    s.check("invisible", blind.spectrum(0)(0, 0).real() - 2.5, 1e-12);
    for (double w : {.05, .7, 4.}) {
      s.check("Lorentzian", signal.spectrum(w)(0, 0).real() - (2.5 + 4.5 * g / (g * g + w * w)), 2e-12);
      s.check("no colored term", blind.correlation(w)(0, 0), 1e-14);
    }
  }
}

static void gate_units(Suite& s) {
  // Change the time unit by ten orders in either direction without
  // changing a count distribution or the phase between repeated gates.
  auto counters = c::counters(Vector{.43, .79});
  Monitor unit(transport(2.1, .31), counters);
  for (double f : {1.e-10, 1.e-5, 1.e5, 1.e10}) {
    Monitor scaled(transport(f * 2.1, f * .31), counters);
    s.check("pole scaling", scaled.dynamics().gap / f - unit.dynamics().gap, 1e-13);
    s.check("variance scaling", scaled.covariance(5 / f)(0, 1) - unit.covariance(5)(0, 1), 1e-12);
    s.check("spectrum scaling", std::abs(scaled.spectrum(f)(0, 1) / f - unit.spectrum(1)(0, 1)), 1e-12);
    s.check("sample scaling",
            open::detail::norm(scaled.gate_spectrum(.83 / f, 2. / f, .34) - unit.gate_spectrum(.83, 2., .34)), 1e-12);
    s.check("cumulant scaling", scaled.cumulants(Vector{1., -.5}, 6)[5] / f - unit.cumulants(Vector{1., -.5}, 6)[5],
            1e-11);
  }
  // A scalar stationary detector with a known Lorentzian spectrum. Sum
  // its alias images, treating the white term analytically.
  const auto m = switching(.41, 1., 4.);
  for (double width : {.25, 1.25}) {
    const double period = 1.25;
    for (double phase : {0., .73, .99 * std::numbers::pi}) {
      long double aliased = 2.5 * width;
      for (int k = -1800; k <= 1800; ++k) {
        auto freq = (phase + 2 * std::numbers::pi * k) / period;
        auto box = freq == 0 ? width : 2 * std::sin(.5 * width * freq) / freq;
        aliased += box * box * 4.5 * .82 / (.82 * .82 + freq * freq) / period;
      }
      s.check("alias sum", std::abs(m.gate_spectrum(width, period, phase)(0, 0) - double(aliased)), 2e-11);
    }
  }
  // Unique steady state on the boundary of the density cone.
  Monitor ground(lindbladian(Operator(2), {lowering()}), c::counters(Vector{1.}));
  s.check("dark state", ground.mean()[0], 1e-15);
  s.check("dark fluctuations", ground.covariance(1.5)(0, 0), 1e-15);
  auto observed = switching(.1, 1., 4.);
  s.check("Nyquist real", observed.gate_spectrum(1., 1.2, std::numbers::pi)(0, 0).imag(), 0.);
}

static void guard_checks(Suite& s) {
  auto reject = [&](std::string name, auto f) {
    try {
      f();
      s.require(name, false);
    } catch (const std::logic_error&) {
      s.require(name, true);
    } catch (const std::range_error&) {
      s.require(name, true);
    }
  };
  const auto l = transport(1., 1.);
  const auto d = c::counters(Vector{1., 1.});
  Monitor m(l, d);
  reject("invalid dimensions", [&] { Monitor(l, c::counters(Vector{1.})); });
  reject("zero outputs", [&] { Monitor(l, {0, {{}, {}}}); });
  reject("bad efficiency", [&] { c::counters(Vector{1.1}); });
  reject("bad probability", [&] {
    auto x = d;
    x.jumps[0].push_back({.1, {1., 1.}});
    Monitor(l, x);
  });
  reject("negative report rate", [&] {
    auto x = d;
    x.background.push_back({-.1, {1., 0.}});
    Monitor(l, x);
  });
  reject("bad increment", [&] {
    auto x = d;
    x.jumps[0][0].increments[0] = std::nan("");
    Monitor(l, x);
  });
  reject("malformed increment", [&] {
    auto x = d;
    x.jumps[1][0].increments.clear();
    Monitor(l, x);
  });
  reject("zero tolerance", [&] { Monitor(l, d, 0); });
  reject("no decay", [] { Monitor(lindbladian(pauli_x(), {}), {1, {}}); });
  reject("stationary families", [] { Monitor(lindbladian(Operator(2), {pauli_z()}), c::counters(Vector{1.})); });
  reject("nearly fixed sector", [] { switching(1e-12, 1., 4.); });
  reject("zero order", [&] { m.cumulants(Vector{1., 0.}, 0); });
  reject("order budget", [&] { m.cumulants(Vector{1., 0.}, 9); });
  reject("weight count", [&] { m.cumulants(Vector{1.}, 2); });
  reject("nonfinite frequency", [&] { m.spectrum(std::nan("")); });
  reject("nonfinite duration", [&] { m.covariance(std::numeric_limits<double>::infinity()); });
  reject("negative lag", [&] { m.correlation(-1.); });
  reject("overlapping repeated gates", [&] { m.gate_spectrum(.41, .4, 2.); });
  reject("negative period", [&] { m.gate_spectrum(.2, -.5, 0.); });
  reject("unsupported phase", [&] { m.gate_spectrum(.2, .4, 4.); });
  reject("overlapping gates", [&] { m.between(1., -.1, 1.); });
  reject("overflow", [&] { m.cumulants(Vector{1.e150, .5}, 7); });
}

static Monitor three() {
  Operator h(3);
  h(0, 1) = h(1, 0) = .62;
  h(0, 2) = {0., -.11};
  h(2, 0) = {0., .11};
  h(1, 1) = .34;
  h(2, 2) = -.6;
  h(1, 2) = {.25, .13};
  h(2, 1) = {.25, -.13};
  std::vector<Operator> jumps(4, Operator(3));
  jumps[0](1, 0) = std::sqrt(1.3);
  jumps[1](0, 1) = std::sqrt(.88);
  jumps[2](1, 2) = std::sqrt(.42);
  jumps[3](0, 1) = .25;
  jumps[3](0, 2) = {0., -.31};
  Detector d{3,
             {{{.6, {1, 0, 1}}, {.25, {0, 1, 1}}}, {{.82, {0, 1, -1}}}, {{.93, {1, 0, 0}}}, {{.6, {1, 1, 0}}}},
             {{.04, {1, 1, -1}}, {.14, {0, 0, 1}}}};
  return Monitor(lindbladian(h, jumps), d);
}

static void gate_checks(Suite& s) {
  auto m = three();
  for (double angle : {0., .21, 1.5, -1.5, std::numbers::pi}) {
    const auto result = m.gate_spectrum(.73, 1.41, angle);
    const auto reference = m.covariance(.73);
    Operator sum(3);
    for (std::size_t j = 0; j < 9; ++j)
      sum.a[j] = reference.a[j];
    auto factor = Complex(1.);
    for (int k = 1; k <= 48; ++k) {
      factor *= std::polar(1., -angle);
      auto pair = m.between(.73, k * 1.41 - .73, .73);
      for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
          sum(i, j) += factor * pair(i, j) + std::conj(factor) * pair(j, i);
    }
    s.check("geometric sum of gates", open::detail::norm(sum - result), 1e-12);
    s.require("gate positivity", open::detail::eigen(result).values.front() >= -1e-12);
    const auto spectrum = m.spectrum(angle);
    s.require("spectral positivity", open::detail::eigen(spectrum).values.front() >= -1e-12);
    s.check("Hermitian spectrum", open::detail::norm(spectrum - dagger(spectrum)), 1.e-14);
  }
  const auto dc = m.spectrum(0);
  const auto gate = m.gate_spectrum(.7, .7, 0.);
  s.check("contiguous DC", open::detail::norm(gate - .7 * dc), 1e-14);
  for (const auto& w : {Vector{1, 1, 1}, Vector{1, -.6, .8}, Vector{-.1, 1., -.14}}) {
    const auto cumulants = m.cumulants(w, 8);
    s.check("first cumulant", cumulants[0] - c::impl::dot(m.mean(), w), 1e-14);
    Complex sum = 0.;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        sum += dc(i, j) * w[i] * w[j];
    s.check("second cumulant", std::abs(cumulants[1] - sum), 1e-13);
  }
}

static int reference() {
  const auto m = three();
  std::cout << std::setprecision(17);
  const auto line = [](const std::string& key, double parameter, const auto& data) {
    std::cout << key << ' ' << parameter;
    for (auto x : data)
      std::cout << ' ' << std::real(x) << ' ' << std::imag(x);
    std::cout << '\n';
  };
  line("steady", m.dynamics().gap, m.dynamics().steady.a);
  line("mean", 0, m.mean());
  line("shot", 0, m.shot().a);
  for (double w : {-30., -2., -.13, 0., .1, .43, 1.2, 2., 1000.})
    line("spectrum", w, m.spectrum(w).a);
  for (double t : {0., 1.e-6, .3, 1.3, 6., 18.}) {
    line("correlation", t, m.correlation(t).a);
    line("gate", t, m.covariance(t).a);
    line("between", t, m.between(.8, t, .6).a);
  }
  for (double phi : {-.9, 0., .12, 1.7, std::numbers::pi})
    line("sampled", phi, m.gate_spectrum(.42, .91, phi).a);
  int i = 0;
  for (auto weights : {Vector{1., 0., 0.}, Vector{1., -.5, .23}, Vector{0., 0., -1.}})
    line("cumulants", i++, m.cumulants(weights, 8));
  return 0;
}

int main(int argc, char** argv) {
  if (argc == 2 && std::string(argv[1]) == "--reference") return reference();
  Suite s;
  transport_checks(s);
  reporting_checks(s);
  coherent_checks(s);
  switching_checks(s);
  gate_checks(s);
  gate_units(s);
  guard_checks(s);
  return s.done();
}
