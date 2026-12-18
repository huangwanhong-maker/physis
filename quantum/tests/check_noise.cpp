#include <physis/quantum/noise.hpp>
#include <physis/quantum/lindblad.hpp>
#include <calx/verification/check.hpp>

#include <array>
#include <string_view>

namespace {
using namespace physis::quantum::noise;
using calx::verification::Suite;
constexpr double pi = std::numbers::pi;
constexpr double nan_value = std::numeric_limits<double>::quiet_NaN();

template <class E = std::invalid_argument, class F> void rejects(Suite& s, std::string_view msg, F function) {
  bool caught = false;
  try {
    function();
  } catch (const E&) {
    caught = true;
  }
  s.require(msg, caught);
}

void controls(Suite& s) {
  const double T = 3.4;
  const Sequence ramsey(T);
  const auto echo = cpmg(T, 1);
  s.check("Ramsey DC", std::abs(filter(ramsey, 0) - T), 0);
  s.check("echo DC", line(echo, 0), 0);
  s.check("static Ramsey variance", line(ramsey, 0) - T * T / 2, 1e-14);
  s.check("static sign time", filter(Sequence(5, {.5, 3}), 0).real(), 0);
  s.check("CPMG no pulses", std::abs(filter(cpmg(T, 0), -.42) - filter(ramsey, -.42)), 0);
  s.check("Uhrig one pulse", std::abs(filter(uhrig(T, 1), .2) - filter(echo, .2)), 2e-15);
  const auto code = binary(8, std::array{1, 1, -1, 1, -1, -1, -1, 1});
  s.require("binary runs give sorted sign changes", std::ranges::equal(code.pulses(), std::array{2., 3., 4., 7.}));
  const std::complex<double> i{0, 1};
  for (double w : {-.1, .7, 5., 13.}) {
    s.check("free precession phase", std::abs(filter(ramsey, w) - (std::exp(i * w * T) - 1.) / (i * w)), 2e-14);
    s.check("echo transfer squared", std::norm(filter(echo, w)) - 16 * std::pow(std::sin(w * T / 4), 4) / (w * w), 2e-14);
    s.check("real modulation Hermitian symmetry", std::abs(filter(code, w) - std::conj(filter(code, -w))), 1e-14);
    s.check("echo time reversal", std::abs(filter(echo, w) + std::exp(i * w * T) * filter(echo, -w)), 2e-14);
  }
  for (std::size_t n = 1; n <= 8; ++n) {
    auto seq = uhrig(1, n);
    double err = 0;
    for (std::size_t j = 1; j <= n; ++j) {
      double moment = 0;
      seq.segments([&](double a, double b, double y) { moment += y * (std::pow(b, j) - std::pow(a, j)) / j; });
      err = std::max(err, std::abs(moment));
    }
    s.check("UDD annihilates first n moments", err, 4e-15);
    const auto cp = cpmg(T, n);
    s.check("CPMG response on resonance", std::abs(filter(cp, n * pi / T)) - 2 * T / pi, 4e-15);
  }
}

void repetitions(Suite& s) {
  const auto hahn = cpmg(1., 1);
  for (std::size_t n : {1, 2, 3, 12, 31}) {
    const Repeated odd(hahn, n), even(cpmg(2., 2), n);
    double err = 0;
    for (double w : {0., -.3, pi, pi + 1e-7, 2 * pi, 3 * pi, 10.}) {
      err = std::max({err, std::abs(filter(odd, w) - filter(cpmg(n, n), w)),
                      std::abs(filter(even, w) - filter(cpmg(2 * n, 2 * n), w))});
    }
    s.check("phase and parity of repeated CP train", err, 7e-13);
  }
  const Repeated alternating(Sequence(1., {.25}), 2);
  s.check("opposite DC offsets cancel", line(alternating, 0), 0);
  s.check("unbalanced odd DC survives once", filter(Repeated(Sequence(1., {.25}), 3), 0).real() + .5, 0);
  const Repeated many(hahn, 1'000'000);
  s.check("resonant enhancement without explicit pulse list", std::abs(filter(many, pi)) / many.duration() - 2 / pi,
          2e-14);
  s.check("nearby comb null", std::abs(filter(many, pi + 2 * pi / 1e6)) / many.duration(), 8e-11);
  const auto a = bands(Repeated(hahn, 5), std::array{0., 3., 9.});
  const auto b = bands(cpmg(5, 5), std::array{0., 3., 9.});
  s.check("quadrature uses train duration", std::abs(a[0] - b[0]) + std::abs(a[1] - b[1]), 2e-14);
}

void spectra(Suite& s) {
  const auto seq = cpmg(3, 4);
  const double tau = .8, sigma = .65;
  const auto S = [&](double w) { return 2 * sigma * sigma * tau / (1 + tau * tau * w * w); };
  const double exact = ornstein_uhlenbeck(seq, sigma, tau);
  const double low = integrate(seq, 0, 32, S);
  const double high = integrate(seq, 0, 1024, S);
  s.require("Lorentzian tail is resolved", low < high && high < exact);
  s.check("OU from positive frequencies", high - exact, 2e-9);
  s.check("panel refinement", integrate(seq, 0, 1024, S, 2000) - high, 2e-14);
  s.check("Parseval white", white(seq) - 1.5, 0);
  const auto flat = [](double) { return 1.; };
  const double power = integrate(seq, 0, 4096, flat);
  s.require("Parseval approaches from below with resolved cutoff", power < white(seq) && white(seq) - power < .001);
  const auto response = bands(seq, std::array{0., 1., 2., 3., 25.});
  s.check("contiguous bands partition spectrum",
          std::accumulate(response.begin(), response.end(), 0.) - integrate(seq, 0, 25, flat), 4e-15);
  s.check("narrow band approximates a normalized line",
          integrate(seq, 2. - 1e-5, 2. + 1e-5, [](double) { return pi / 2e-5; }) - line(seq, 2), 4e-11);
  // Scaling all times by a and all angular frequencies by 1/a preserves chi for S'(w)=S(a*w)/a.
  const double a = 1e-6;
  s.check("angular spectrum time conversion",
          integrate(cpmg(3 * a, 4), 0, 32 / a, [&](double w) { return S(w * a) / a; }) - low, 1e-14);
  s.check("OU time conversion", ornstein_uhlenbeck(cpmg(3 * a, 4), sigma / a, a * tau) - exact, 5e-16);
  for (double x : {.0001, .1, .1249, .125, .1251, .25, 1., 80.}) {
    s.check("OU Ramsey", ornstein_uhlenbeck(Sequence(x), 1, 1) - (x + std::expm1(-x)), 3e-15);
    const double echo = x - 3 + 4 * std::exp(-x / 2) - std::exp(-x);
    s.check("OU Hahn echo", ornstein_uhlenbeck(cpmg(x, 1), 1, 1) - echo, 3e-15);
  }
  // For T/tau tiny the direct Hahn expression loses the entire answer.
  s.check("slow OU T^3 echo asymptote", ornstein_uhlenbeck(cpmg(1, 1), 1, 1e13) * 12e13 - 1, 6e-14);
  s.check("quasi-static OU", ornstein_uhlenbeck(Sequence(3), 1, 1e15) - 4.5, 6e-15);
  s.check("white OU limit", ornstein_uhlenbeck(seq, std::sqrt(.5e12), 1e-12) - white(seq), 1e-11);
}

// Independent embedding. A two-level ancilla flips incoherently at rate gamma. The sign of
// the qubit Z rotation is the ancilla Z eigenvalue. Apply physical X pulses between channels.
double embedded(const Sequence& seq, double a, double gamma) {
  using namespace physis::quantum;
  const auto id = Operator::identity(2), X = kron(pauli_x(), id);
  const auto coupling = (.5 * a) * kron(pauli_z(), pauli_z());
  const auto down = std::sqrt(gamma) * kron(id, lowering());
  const auto L = lindbladian(coupling, {down, dagger(down)});
  auto state = .25 * kron(id + pauli_x(), id);
  seq.segments([&](double begin, double end, double) {
    if (begin > 0) state = X * state * X;
    state = evolved(L, state, end - begin);
  });
  return expectation(state, X).real();
}

void fluctuator(Suite& s) {
  const Sequence seq(2.75, {.2, .9, 1.1, 2.48});
  for (double a : {.02, .89, 1., 1.000000001, 2.7}) {
    s.check("qubit and flipping ancilla", telegraph(seq, a, 1) - embedded(seq, a, 1), 2e-13);
  }
  const Sequence free(1.4);
  s.check("critical decay", telegraph(free, 2, 2) - std::exp(-2.8) * 3.8, 1e-15);
  s.check("static fluctuator", telegraph(seq, 1.2, 0) - std::cos(1.2 * filter(seq, 0).real()), 1e-15);
  s.check("slow overdamped mode", telegraph(Sequence(1.e14), 1, 1.e14) - std::exp(-.5), 3e-15);
  s.check("zero coupling", telegraph(seq, 0, .5) - 1, 0);
  const double t = 1e-4;
  s.check("weak coupling second cumulant", (1 - telegraph(seq, t, 1)) / (t * t) - ornstein_uhlenbeck(seq, 1, .5), 2e-8);
  const auto tele = telegraph(free, 2.5, .3);
  const auto gauss = std::exp(-ornstein_uhlenbeck(free, 2.5, .5 / .3));
  s.require("equal autocovariance allows opposite signs", tele < -.5 && gauss > 0);
}

void invalid(Suite& s) {
  const Sequence free(1);
  rejects(s, "zero duration", [] { Sequence x(0); });
  rejects(s, "coincident pulses", [] { Sequence x(1, {.4, .4}); });
  rejects(s, "unordered pulses", [] { Sequence x(1, {.8, .5}); });
  rejects(s, "zero repeats", [&] { Repeated r(free, 0); });
  rejects(s, "pulse at end", [] { Sequence x(1, {.1, 1.}); });
  rejects(s, "non-finite pulse", [] { Sequence x(1, {nan_value}); });
  rejects(s, "empty modulation", [] { binary(1, {}); });
  rejects(s, "starting phase", [] { binary(1, std::array{-1, 1}); });
  rejects(s, "non-binary waveform", [] { binary(1, std::array{1, 0, 1}); });
  rejects(s, "non-finite frequency", [&] { filter(free, nan_value); });
  rejects(s, "negative spectrum", [&] { integrate(free, 0, 1, [](double) { return -1.e-10; }); });
  rejects(s, "band ordering", [&] { bands(free, std::array{0., 1., .9}); });
  rejects(s, "too few edges", [&] { bands(free, std::array{1.}); });
  rejects(s, "zero panels", [&] { bands(free, std::array{0., 1.}, 0); });
  rejects<std::length_error>(s, "quadrature budget", [&] { bands(free, std::array{0., 1e9}); });
  rejects<std::range_error>(s, "unresolved interval", [&] { bands(free, std::array{1., std::nextafter(1., 2.)}); });
  rejects(s, "invalid correlation", [&] { ornstein_uhlenbeck(free, 1, 0); });
  rejects(s, "negative amplitude", [&] { telegraph(free, -1, 0); });
  rejects(s, "non-finite rate", [&] { telegraph(free, 1, nan_value); });
}
} // namespace

int main() {
  Suite s;
  controls(s);
  repetitions(s);
  spectra(s);
  fluctuator(s);
  invalid(s);
  return s.done();
}
