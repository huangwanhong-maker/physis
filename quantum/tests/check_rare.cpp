#include "rare_cases.hpp"
#include <calx/verification/check.hpp>
#include <string_view>

namespace {
using namespace rare_examples;
using calx::verification::Suite;
using open::currents::Monitor;
using open::detail::norm;

template <class E = std::invalid_argument, class F> void rejects(Suite& s, std::string_view name, F f) {
  bool rejected = false;
  try {
    f();
  } catch (const E&) {
    rejected = true;
  }
  s.require(name, rejected);
}

double error(const Vector& a, const Vector& b) {
  if (a.size() != b.size()) return INFINITY;
  double result = 0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (!std::isfinite(a[i] - b[i])) return INFINITY;
    result = std::max(result, std::abs(a[i] - b[i]));
  }
  return result;
}

void poisson(Suite& s) {
  const auto id = Operator::identity(1);
  const auto source = lindbladian(Operator(1), {std::sqrt(2.) * id});
  const Detector detector{2, {{{.4, {1, 1}}, {.3, {-1, 2}}}}, {{.4, {2, -1}}}};
  const rare::Driven y(source, detector, Vector{.7, -.1});
  const double a = .8 * std::exp(.6), b = .6 * std::exp(-.9), c = .4 * std::exp(1.5), rate = .6 + a + b;
  s.check("marked compound Poisson growth", y.theta() - (a + b + c - 1.8), 1e-13);
  s.check("Poisson gradient", error(y.gradient(), {a - b + 2 * c, a + 2 * b - c}), 1e-13);
  s.check("correlated mark Hessian",
          error(y.hessian().a, {a + b + 4 * c, a - 2 * b - 2 * c, a - 2 * b - 2 * c, a + 4 * b + c}), 1e-13);
  s.check("physical rate includes unreported jumps", std::norm(y.model().jumps[0](0, 0)) - rate, 1e-13);
  s.check("first report conditional on jump", y.detector().jumps[0][0].probability - a / rate, 1e-14);
  s.check("second report conditional on jump", y.detector().jumps[0][1].probability - b / rate, 1e-14);
  s.check("independent background rescaled", y.detector().background[0].rate - c, 1e-14);
  s.require("no transient poles for one level", std::isinf(y.diagnostics().gap));
  s.check("unbounded exponential handled in log space", rare::window(y, id, 1e5).log_mgf - 1.e5 * y.theta(), 1e-8);
  s.check("relative entropy rate for independent Poisson marks", y.cost() - (.6 * a - .9 * b + 1.5 * c - y.theta()),
          1e-13);

  const Vector direction{1};
  const auto counter = open::currents::counters(std::array{1.});
  const auto x = rare::target(source, counter, direction, .4, -8, 28);
  s.check("Poisson inverse, wide initial bracket", x.bias - std::log(.2), 2e-9);
  s.check("Poisson rate function", x.cost - (.4 * std::log(.2) + 1.6), 4e-9);
  s.check("Poisson current and curvature", x.susceptibility - .4, 1e-9);
  s.check("weak tilt keeps first-order growth", rare::point(source, counter, direction, 1e-16).theta / 2e-16 - 1, 1e-14);
  s.check("strong negative tilt keeps events",
          rare::point(source, counter, direction, -40).current / (2 * std::exp(-40.)) - 1, 1e-14);
  const auto kinetics = rare::response(source, counter);
  const auto p = kinetics.precision(direction);
  s.check("Poisson activity", kinetics.activity - 2, 1e-14);
  s.check("Poisson speed information", kinetics.speed_information() - 2, 1e-14);
  s.check("resolved bound saturated by perfect counting", p.variance - p.resolved_floor, 1e-14);
  const auto hidden = rare::response(source, open::currents::counters(std::array{.25})).precision(direction);
  s.check("efficiency information loss", hidden.resolved_floor - .125, 1e-14);
  s.check("thinned variance", hidden.variance - .5, 1e-14);
}

void two_baths(Suite& s) {
  const auto [l, d] = reservoirs();
  const Vector one{1};
  const double ab = .8 * 1.1, ba = 1.3 * .2, rate = 3.4, affinity = std::log(ab / ba);
  const double j = (ab - ba) / rate, var = (ab + ba - 2 * j * j) / rate;
  const auto zero = rare::point(l, d, one, 0);
  s.check("bath current", zero.current - j, 1e-13);
  s.check("bath noise", zero.susceptibility - var, 1e-13);
  s.check("zero cost for typical current", zero.cost, 1e-14);
  s.require("classical thermodynamic inequality in the population model", affinity * var >= 2 * j);
  s.check("vanishing steady flux under time-symmetric bias", rare::point(l, d, one, -affinity / 2).current, 1e-12);
  double cg = 0, symmetry = 0, odd = 0, dual = 0;
  for (double k : {-1., -.2, 0., .5, 1.}) {
    const auto x = rare::point(l, d, one, k);
    const auto reverse = rare::point(l, d, one, -affinity - k);
    const auto exact = .5 * (std::sqrt(rate * rate + 4 * (ab * std::expm1(k) + ba * std::expm1(-k))) - rate);
    cg = std::max(cg, std::abs(x.theta - exact));
    symmetry = std::max(symmetry, std::abs(x.theta - reverse.theta));
    odd = std::max(odd, std::abs(x.current + reverse.current));
    dual = std::max(dual, std::abs(reverse.cost - x.cost - affinity * x.current));
  }
  s.check("thermal tilted eigenvalue", cg, 1e-12);
  s.check("fluctuation symmetry", symmetry, 1e-12);
  s.check("symmetric fields reverse the current", odd, 1e-12);
  s.check("antisymmetric part of the current rate function", dual, 1e-12);
  const auto inverse = rare::target(l, d, one, -j, -2, 1);
  s.check("field needed to reverse the flux", inverse.bias + affinity, 4e-9);
  s.check("reverse flux cost is entropy production rate", inverse.cost - affinity * j, 4e-9);
  const auto kinetics = rare::response(l, d);
  const auto precision = kinetics.precision(one);
  s.check("common rate scaling gives current in a classical chain", precision.common_response - j, 1e-12);
  s.check("common bound reduces to activity formula", precision.common_floor - j * j / kinetics.activity, 1e-12);
  s.require("channel-resolved bound improves on common scaling",
            precision.common_floor < precision.resolved_floor && precision.resolved_floor <= var + 1e-12);
  const auto [el, ed] = reservoirs(.5, 1, .75, 1.5);
  const auto equilibrium = rare::response(el, ed).precision(one);
  s.check("balanced reservoirs carry zero net current", equilibrium.current, 1e-13);
  s.require("independent reservoir perturbations remain informative at equilibrium", equilibrium.resolved_floor > 0);
}

void quantum(Suite& s) {
  const auto [l, d] = resonance();
  const Vector one{1};
  double eq = 0, derivative = 0;
  for (double k : {-1., 0., 1., 2., 5.2}) {
    const auto x = rare::point(l, d, one, k);
    const double z = x.theta;
    // Characteristic polynomial of the resonant optical Bloch block.
    eq = std::max(eq, std::abs((z + .5) * (z * z + z + 1) - .5 * std::exp(k)));
    derivative = std::max(derivative, std::abs(x.current - .5 * std::exp(k) / (3 * z * z + 3 * z + 1.5)));
  }
  s.check("fluorescence tilted cubic", eq, 1e-9);
  s.check("fluorescence tilted derivative", derivative, 1e-12);
  const auto info = rare::response(l, d);
  const auto p = info.precision(one);
  s.check("resonant emission rate", p.current - 1. / 3, 1e-13);
  s.check("antibunched variance", p.variance - 1. / 9, 1e-13);
  s.check("fixed-drive response to decay rate", p.common_response - 1. / 9, 1e-13);
  s.check("joint speed Fisher information", info.speed_information() - 3, 1e-13);
  s.check("rate response floor", p.resolved_floor - 1. / 27, 1e-13);
  s.check("clock response floor", p.speed_floor - 1. / 27, 1e-13);
  s.require("naive classical activity floor fails for coherent drive", p.current * p.current / info.activity > p.variance);
  const rare::Driven high(l, d, Vector{5.2});
  const double growth = high.theta(), gamma = 1 + 2 * growth, omega = std::sqrt(1 + growth + growth * growth);
  const auto& jump = high.model().jumps[0];
  const auto ground = (1 / gamma) * (jump * dagger(jump));
  s.check("driven atom linewidth", trace(dagger(jump) * jump).real() - gamma, 1e-12);
  s.check("driven Rabi frequency", norm(high.model().hamiltonian - .5 * omega * pauli_x()), 1e-12);
  s.check("transformed initial state resets after a photon",
          norm(pure_state(open::detail::act(high.gauge(), std::vector<Complex>{0., 1.})) - ground), 1e-12);
  s.check("driven ground lies in the yz plane", trace(ground * pauli_x()).real(), 1e-12);
  const auto faster = lindbladian(.5 * omega * pauli_x(), {std::sqrt(gamma) * lowering()});
  s.check("equivalent resonant atom after basis change", Monitor(faster, d).mean()[0] - high.gradient()[0], 1e-12);
  const rare::Driven low(l, d, Vector{-.8});
  s.require("genuinely noncommuting positive effect", norm(low.left() * pauli_z() - pauli_z() * low.left()) > .05);
  s.require("driven Hamiltonian changes", norm(low.model().hamiltonian - l.hamiltonian) > .001);
  const auto init = basis_state(2, 1);
  const auto short_time = rare::window(low, init, 1.2);
  s.check("finite generating function against counting module",
          std::exp(short_time.log_mgf) - open::count_generating(l, init, 1.2, std::exp(-.8)).real(), 1e-12);
  auto long_time = rare::window(low, init, 1e5);
  s.check("long window log growth", long_time.log_mgf / 1e5 - low.theta(), 1e-5);
  s.check("tilted terminal state tends to right eigenstate", norm(long_time.final - low.right()), 1e-10);
  s.require("terminal state differs from bulk", norm(low.steady() - low.right()) > .01);

  const auto loss = lindbladian(Operator(2), {lowering()});
  const rare::Driven one_jump(loss, d, Vector{.6});
  s.check("rank-deficient right state allowed", norm(one_jump.right() - basis_state(2, 1)), 1e-13);
  s.check("absorbing process cannot sustain positive count rate", one_jump.gradient()[0], 1e-14);
  s.check("effect retains information about transient counts", one_jump.left()(0, 0).real() - std::exp(.6), 1e-13);
  auto transient = rare::window(one_jump, basis_state(2, 0), .8);
  s.check("terminal factor for transient one-photon process",
          std::exp(transient.log_mgf) - (std::exp(-.8) + std::exp(.6) * (1 - std::exp(-.8))), 1e-12);
  s.check("one-photon excited population after tilting", transient.final(0, 0).real() - std::exp(-.8 - transient.log_mgf),
          1e-12);
  s.check("no time to accumulate bias", rare::window(one_jump, init, 0).log_mgf, 0);
  s.check("steady state without events has zero clock information", rare::response(loss, d).speed_information(), 1e-13);
}

void geometry(Suite& s) {
  const auto light = std::sqrt(2.) * Operator::identity(1);
  const auto laser = lindbladian(Operator(1), {light});
  const auto d = open::currents::counters(std::array{1.});
  const rare::Tangent power{Operator(1), {.5 * light}, {}}, phase{Operator(1), {Complex(0, 1) * light}, {}},
      energy{Operator::identity(1), {Operator(1)}, {}};
  const auto amplitude = rare::information(laser, d, std::array{power, phase, energy});
  s.check("coherent intensity and phase metric", error(amplitude.quantum.a, {2, 0, 0, 0, 8, 0, 0, 0, 0}), 1e-13);
  s.check("conjugate intensity and phase quadratures", error(amplitude.imaginary.a, {0, 4, 0, -4, 0, 0, 0, 0, 0}), 1e-13);
  s.check("counts lose phase sensitivity", error(amplitude.from_means.a, {2, 0, 0, 0, 0, 0, 0, 0, 0}), 1e-13);
  s.require("global energy shift remains unobservable", amplitude.parameters.rank == 2 && amplitude.currents.rank == 1);
  s.check("power estimation attains full information", amplitude.floor(0, 0) - 2, 1e-13);

  const auto dual = Detector{2, {{{1, {1, -2}}}}};
  const auto repeated = rare::information(laser, dual, std::array{power, power});
  s.require("duplicate signal and duplicated control", repeated.parameters.rank == 1 && repeated.currents.rank == 1);
  s.check("redundant observations do not add information", error(repeated.from_means.a, {2, 2, 2, 2}), 1e-13);
  s.check("redundant perturbations do not increase floor", error(repeated.floor.a, {2, -4, -4, 8}), 1e-13);

  const auto x = marked();
  const auto& [l, marks] = x;
  const auto directions = controls(x);
  const auto info = rare::information(l, marks, directions);
  const auto reference = rare::response(l, marks);
  s.check("clock information by horizontal projection", info.quantum(0, 0) - reference.speed_information(), 1e-12);
  s.check("speed derivative of steady currents", error(info.derivative.column(0), reference.mean), 1e-12);
  s.check("phase derivative invisible to counts", error(info.derivative.column(2), {0, 0}), 1e-13);
  const auto ideal = open::currents::counters(std::array{1., 1., 1.});
  const auto counts = Monitor(l, ideal).cumulants(Vector{1, 1, 1}, 2);
  s.check("common emission phase probes four times total variance", info.quantum(2, 2) - 4 * counts[1], 1e-12);

  // A change of system basis rotates both the Hamiltonian and every
  // channel. With an unknown initial state it leaves no extensive signal.
  const auto a = .25 * pauli_x() - .4 * pauli_z();
  auto rotation = [&](const Operator& op) { return Complex(0, -1) * (a * op - op * a); };
  rare::Tangent frame{rotation(l.hamiltonian), {}, Vector(marks.background.size())};
  for (const auto& op : l.jumps)
    frame.jumps.push_back(rotation(op));
  auto gauge = rare::information(l, marks, std::array{frame});
  s.require("basis rotation alone has zero rank", gauge.parameters.rank == 0);
  s.check("vanishing Fisher metric of pure gauge", gauge.quantum(0, 0), 1e-27);
  s.check("basis rotation is invisible to measured totals", error(gauge.derivative.a, {0, 0}), 1e-12);
  auto mixed = directions;
  mixed[1].hamiltonian = mixed[1].hamiltonian + frame.hamiltonian;
  for (std::size_t j = 0; j < frame.jumps.size(); ++j)
    mixed[1].jumps[j] = mixed[1].jumps[j] + frame.jumps[j];
  const auto shifted = rare::information(l, marks, mixed);
  s.check("gauge-independent metric", error(shifted.quantum.a, info.quantum.a), 1e-12);
  s.check("gauge-independent antisymmetric form", error(shifted.imaginary.a, info.imaginary.a), 1e-12);
  s.check("gauge-independent derivatives", error(shifted.derivative.a, info.derivative.a), 1e-12);

  std::vector<rare::Tangent> rates;
  for (std::size_t i = 0; i < reference.rates.size(); ++i) {
    rare::Tangent r{Operator(l.n), std::vector<Operator>(l.jumps.size(), Operator(l.n)), Vector(marks.background.size())};
    if (i < l.jumps.size())
      r.jumps[i] = .5 * l.jumps[i];
    else
      r.background[i - l.jumps.size()] = 1.;
    rates.push_back(r);
  }
  const auto independent = rare::information(l, marks, rates);
  rare::Matrix diagonal(reference.rates.size());
  for (std::size_t j = 0; j < diagonal.n; ++j)
    diagonal(j, j) = reference.rates[j];
  s.check("log-rate quantum metric", error(independent.quantum.a, diagonal.a), 1e-12);
  s.check("log-rate Jacobian", error(independent.derivative.a, reference.derivative.a), 1e-12);
  s.check("log-rate floor", error(independent.floor.a, reference.floor.a), 1e-12);
  const auto augmented = rare::information(l, marks, std::array{directions[0], directions[1]});
  const auto diff = augmented.floor - rare::information(l, marks, std::array{directions[0]}).floor;
  s.require("nuisance-aware precision from a second control", diff(0, 0) > 0 && diff(1, 1) > 0);
  const auto positive = calx::linalg::symmetric_eigen(info.quantum - info.from_means);
  s.require("mean responses use at most the full quantum information", positive.values.front() > -1.e-12);
  const auto passive = lindbladian(Operator(2), {lowering()});
  const rare::Driven virtual_model(passive, d, Vector{.6});
  const auto v = rare::response(virtual_model.model(), virtual_model.detector()).precision(Vector{1});
  s.check("dark log-rate gradient", v.common_response, 1e-13);
  s.check("dark rate floor", v.resolved_floor, 1e-13);

  rejects(s, "empty parameterization", [&] { rare::information(laser, d, {}); });
  rejects(s, "wrong tangent channels", [&] { rare::information(l, marks, std::array{power}); });
  auto invalid = directions;
  invalid[0].hamiltonian(0, 1) = Complex(0, .3);
  rejects(s, "non-Hermitian perturbation", [&] { rare::information(l, marks, invalid); });
  invalid[0] = directions[0];
  invalid[0].background[1] = NAN;
  rejects(s, "nonfinite dark-rate perturbation", [&] { rare::information(l, marks, invalid); });
}

void composition(Suite& s) {
  const auto [l, d] = marked();
  const Vector first{-.7, .2}, second{.4, .3};
  const rare::Driven a(l, d, first), b(a.model(), a.detector(), second), direct(l, d, Vector{-.3, .5});
  s.check("composition adds fields and shifts the growth rate", a.theta() + b.theta() - direct.theta(), 1e-12);
  s.check("composition preserves mean marks", error(b.gradient(), direct.gradient()), 1e-12);
  s.check("composition preserves marked covariances", error(b.hessian().a, direct.hessian().a), 1e-11);
  s.check("left/right overlap", std::abs(trace(a.left() * a.right()) - 1.), 1e-12);
  s.check("positive gauge", norm(a.gauge() * a.gauge() - a.left()), 1e-12);
  s.check("inverse gauge", norm(a.gauge() * a.inverse_gauge() - Operator::identity(2)), 1e-12);
  s.check("Doob stationary state", norm(a.model().apply(a.steady())), 1e-11);
  s.check("spectral gap of the auxiliary generator", Monitor(a.model(), a.detector()).dynamics().gap - a.diagnostics().gap,
          1e-11);
  s.require("resolved tilted eigenvectors", a.diagnostics().right_error < 1.e-11 && a.diagnostics().left_error < 1.e-11 &&
                                                a.diagnostics().effect_condition > 1 &&
                                                a.diagnostics().eigen_condition >= 1);
  s.check("basis-by-basis similarity", a.diagnostics().similarity_error, 1e-11);
  const auto id = Operator::identity(2);
  const auto shifted = lindbladian(l.hamiltonian + 1.e4 * id, l.jumps);
  s.check("energy origin cancels", rare::Driven(shifted, d, first).theta() - a.theta(), 1e-11);
  s.check("clock information independent of energy origin",
          rare::response(shifted, d).speed_information() - rare::response(l, d).speed_information(), 1e-10);
  for (double scale : {1.e-7, 1.e7}) {
    auto jumps = l.jumps;
    for (auto& jump : jumps)
      jump = std::sqrt(scale) * jump;
    auto detector = d;
    for (auto& dark : detector.background)
      dark.rate *= scale;
    const auto new_l = lindbladian(scale * l.hamiltonian, jumps);
    const rare::Driven changed(new_l, detector, first);
    s.check("time units preserve scaled cumulants", changed.theta() / scale - a.theta(), 1e-11);
    s.check("time units preserve effect", norm(changed.left() - a.left()), 1e-11);
    s.check("time units preserve information rate",
            rare::response(new_l, detector).speed_information() / scale - rare::response(l, d).speed_information(), 1e-10);
  }

  const Monitor counts(l, d);
  const Vector direction{.6, -.7};
  const auto cumulants = counts.cumulants(direction, 2);
  const auto unbiased = rare::point(l, d, direction, 0);
  s.check("existing current mean", unbiased.current - cumulants[0], 1e-13);
  s.check("existing current variance", unbiased.susceptibility - cumulants[1], 1e-13);
  const auto stats = rare::response(l, d);
  const auto residual = stats.covariance - stats.floor;
  s.require("positive semidefinite residual after channel bound",
            residual(0, 0) > 0 && residual(1, 1) > 0 &&
                residual(0, 0) * residual(1, 1) >= residual(0, 1) * residual(1, 0));
  const auto k = stats.precision(direction);
  s.require("directional precision floors",
            k.resolved_floor >= k.common_floor && k.variance >= k.resolved_floor && k.variance >= k.speed_floor);
  s.check("background partial susceptibility", stats.derivative(1, 3) - .26, 1e-14);
  auto measure = [&](double x) {
    auto jumps = l.jumps;
    jumps[0] = std::exp(.5 * x) * jumps[0];
    return Monitor(lindbladian(l.hamiltonian, jumps), d).mean()[0];
  };
  s.check("fixed-Hamiltonian response by finite difference",
          (measure(1e-5) - measure(-1e-5)) / 2e-5 - stats.derivative(0, 0), 1e-9);
}

// Compute the probability density of the exact same marked path in
// either law, including the last interval without a jump. This calculation
// only uses the supplied H, jumps, report probabilities and event times.
struct Density {
  double log;
  Operator final;
};
Density density(const Lindbladian& l, const Detector& d, const rare::Path& path, std::vector<Complex> psi, double end) {
  open::detail::normalize(psi);
  auto generator = Complex(0, -1) * l.hamiltonian;
  for (const auto& jump : l.jumps)
    generator = generator - .5 * dagger(jump) * jump;
  double t = 0, labels = 0;
  auto flight = [&](double until) {
    auto propagator = exponential((until - t) * generator);
    psi = open::detail::act(propagator, psi);
    t = until;
  };
  for (std::size_t i = 0; i < path.driven.jumps.size(); ++i) {
    const auto jump = path.driven.jumps[i];
    flight(jump.time);
    psi = open::detail::act(l.jumps[jump.channel], psi);
    const auto& channel = d.jumps[jump.channel];
    double p = 1;
    if (path.reports[i])
      p = channel[*path.reports[i]].probability;
    else
      for (const auto& outcome : channel)
        p -= outcome.probability;
    labels += std::log(p);
  }
  flight(end);
  for (std::size_t i = 0; i < d.background.size(); ++i) {
    const double r = d.background[i].rate;
    labels += path.background_times[i].size() * std::log(r) - r * end;
  }
  return {labels + std::log(open::detail::squared(psi)), pure_state(psi)};
}

void trajectories(Suite& s) {
  const auto [l, d] = marked();
  const rare::Driven model(l, d, Vector{-.7, .4});
  const std::vector<Complex> psi{.67, Complex{.2, .79}};
  calx::random::Stream rng(4812, 1, 9, 17);
  int misses = 0, recorded = 0, dark = 0, empty = 0;
  double weight = 0, terminal = 0, path_end = 0, totals = 0;
  for (int k = 0; k < 56; ++k) {
    const auto x = rare::sample(model, psi, 1.5, rng);
    const auto prior = density(l, d, x, psi, 1.5);
    const auto driven = density(model.model(), model.detector(), x, open::detail::act(model.gauge(), psi), 1.5);
    weight = std::max(weight, std::abs(prior.log - driven.log - x.log_weight));
    terminal = std::max(terminal, norm(prior.final - pure_state(x.original_final)));
    path_end = std::max(path_end, norm(driven.final - pure_state(x.driven.states.back())));
    Vector sum(d.outputs);
    if (x.reports.empty()) ++empty;
    for (std::size_t j = 0; j < x.reports.size(); ++j) {
      if (!x.reports[j]) {
        ++misses;
        continue;
      }
      ++recorded;
      const auto& report = d.jumps[x.driven.jumps[j].channel][*x.reports[j]];
      for (std::size_t i = 0; i < d.outputs; ++i)
        sum[i] += report.increments[i];
    }
    for (std::size_t j = 0; j < d.background.size(); ++j) {
      const auto& times = x.background_times[j];
      if (!std::is_sorted(times.begin(), times.end())) totals = INFINITY;
      for (double t : times) {
        if (!(t >= 0 && t <= 1.5)) totals = INFINITY;
        ++dark;
        for (std::size_t i = 0; i < d.outputs; ++i)
          sum[i] += d.background[j].increments[i];
      }
    }
    totals = std::max(totals, error(x.totals, sum));
  }
  s.require("test paths include misses, reports, backgrounds and no jumps", misses && recorded && dark && empty);
  s.check("exact trajectory log density ratio", weight, 1e-10);
  s.check("recover original pure state from terminal gauge", terminal, 1e-10);
  s.check("independent driven trajectory state", path_end, 1e-10);
  s.check("reconstruct marks from jump labels", totals, 1e-12);
  const auto instant = rare::sample(model, psi, 0, rng);
  s.check("zero-duration weight", instant.log_weight, 1e-13);
  s.check("identity on normalized initial state", norm(pure_state(psi) - pure_state(instant.original_final)), 1e-13);

  const Detector quiet{1, {}, {{1., {1.}}}};
  const rare::Driven tilted(lindbladian(Operator(1), {}), quiet, Vector{std::log(8.)});
  std::vector<rare::Hit> results;
  for (int i = 0; i < 1500; ++i) {
    const auto path = rare::sample(tilted, {1}, 1., rng);
    results.push_back({path.log_weight, path.totals[0] >= 8});
  }
  const auto est = rare::estimate(results);
  const double prob = std::exp(*est.log_probability);
  s.check("rare Poisson tail by importance sampling", prob - 1.02491966746417e-5, 6 * prob * *est.relative_standard_error);
  s.require("rare Poisson event well sampled", est.hits > 500 && est.effective_hits > 100);
  const auto huge = rare::estimate(std::array{rare::Hit{800, true}, rare::Hit{800, false}});
  s.check("log-space estimate without exponent overflow", *huge.log_probability - 800 + std::log(2.), 1e-13);
  s.check("relative error of a two-sample estimate", *huge.relative_standard_error - 1., 1e-14);
  s.check("effective sample size", huge.effective_paths - 2., 1e-14);
  auto none = rare::estimate(std::array{rare::Hit{-2, false}, rare::Hit{2, false}});
  s.require("unobserved events leave probability unresolved",
            !none.log_probability && !none.relative_standard_error && none.effective_hits == 0);
}

void intermittence(Suite& s) {
  auto sample = [](double e, double k) {
    const auto [l, d] = blink(e);
    return rare::point(l, d, Vector{1}, k);
  };
  const auto broad = sample(.2, 0), sharp = sample(.05, 0);
  s.require("narrowing real-part gap", broad.gap > 20 * sharp.gap && sharp.gap > 0);
  s.require("growing susceptibility at zero field", sharp.susceptibility > 10 * broad.susceptibility);
  s.require("inactive and active sides of a finite crossover",
            sample(.05, -.05).current < .05 && sample(.05, .05).current > .6);
  const auto [frozen, d] = blink(0);
  rejects<std::domain_error>(s, "degenerate stationary sectors", [&] { rare::point(frozen, d, Vector{1}, 0); });
  rejects<std::domain_error>(s, "singular left effect in the active sector",
                             [&] { rare::point(frozen, d, Vector{1}, .2); });
  rejects<std::domain_error>(s, "singular left effect in the inactive sector",
                             [&] { rare::point(frozen, d, Vector{1}, -.2); });
}

void invalid(Suite& s) {
  using rare::Driven;
  const auto [l, d] = resonance();
  const Vector one{1};
  rejects(s, "wrong number of fields", [&] { Driven bad(l, d, Vector{1, 2}); });
  rejects(s, "nonfinite field", [&] { Driven bad(l, d, Vector{NAN}); });
  rejects(s, "invalid tolerance", [&] { Driven bad(l, d, one, 0); });
  rejects(s, "invalid mark probability", [&] {
    auto bad = d;
    bad.jumps[0][0].probability = -.1;
    Driven x(l, bad, one);
  });
  rejects(s, "unmatched reports", [&] {
    auto bad = d;
    bad.jumps.clear();
    Driven x(l, bad, one);
  });
  rejects(s, "invalid background", [&] {
    auto bad = d;
    bad.background.push_back({-1, {0}});
    Driven x(l, bad, one);
  });
  rejects(s, "non-Hermitian Hamiltonian", [&] {
    auto bad = l;
    bad.hamiltonian(0, 1) = .3;
    Driven x(bad, d, one);
  });
  rejects<std::range_error>(s, "exponential tilt overflow", [&] { Driven bad(l, d, Vector{800}); });
  rejects<std::range_error>(s, "exponential tilt underflow", [&] { Driven bad(l, d, Vector{-800}); });
  rejects<std::domain_error>(s, "no unique relaxation mode",
                             [] { Driven bad(lindbladian(Operator(2), {}), Detector{1, {}}, Vector{1}); });
  rejects<std::domain_error>(s, "no gap in a unitary channel",
                             [] { Driven bad(lindbladian(pauli_x(), {}), Detector{1, {}}, Vector{1}); });
  rejects(s, "zero projection", [&] { rare::point(l, d, Vector{0}, 1); });
  rejects(s, "unbracketed current", [&] { rare::target(l, d, one, -1, -1, 1); });
  rejects(s, "bracket endpoint", [&] { rare::target(l, d, one, rare::point(l, d, one, 1).current, 0, 1); });
  rejects(s, "inverted bracket", [&] { rare::target(l, d, one, 1, 1, -1); });
  rejects(s, "flat observable", [&] { rare::target(l, open::currents::counters(std::array{0.}), one, 0, -1, 1); });
  rejects(s, "wrong response dimension", [&] { rare::response(l, d).precision(Vector{1, 2}); });
  const Driven model(l, d, one);
  rejects(s, "invalid density state", [&] { rare::window(model, pauli_z(), 1); });
  rejects(s, "invalid duration", [&] { rare::window(model, basis_state(2, 1), -1); });
  calx::random::Stream rng(1, 2, 3, 4);
  rejects(s, "invalid initial ket dimension", [&] { rare::sample(model, {1}, 1, rng); });
  rejects(s, "zero initial ket", [&] { rare::sample(model, {0, 0}, 1, rng); });
  rejects<std::runtime_error>(s, "background event limit", [&] {
    const Driven prolific(lindbladian(Operator(1), {}), Detector{1, {}, {{100, {1}}}}, Vector{0});
    rare::sample(prolific, {1}, 1, rng, 1e-10, 0);
  });
  rejects(s, "single trajectory estimate", [] { rare::estimate(std::array{rare::Hit{0, true}}); });
  rejects(s, "nonfinite log weight", [] { rare::estimate(std::array{rare::Hit{0, true}, rare::Hit{NAN, false}}); });
}
} // namespace

int main(int argc, char** argv) {
  if (argc == 2 && std::string_view(argv[1]) == "--reference") return rare_examples::reference();
  if (argc == 2 && std::string_view(argv[1]) == "--tail") return rare_examples::tails(4096);
  if (argc != 1) return 2;
  calx::verification::Suite s;
  poisson(s);
  two_baths(s);
  quantum(s);
  geometry(s);
  composition(s);
  trajectories(s);
  intermittence(s);
  invalid(s);
  return s.done();
}
