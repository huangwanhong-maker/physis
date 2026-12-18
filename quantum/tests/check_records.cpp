#include <physis/quantum/records.hpp>
#include <physis/quantum/information.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using namespace physis::quantum;
using namespace physis::quantum::records;
using calx::verification::Suite;

const auto id = Operator::identity(2), x = pauli_x(), y = pauli_y(), z = pauli_z();
const auto excited = basis_state(2, 0), ground = basis_state(2, 1), sm = lowering();
const auto rho = .5 * (id + .23 * x - .41 * y + .66 * z);
const auto h = .37 * x + .11 * y - .23 * z;
const std::vector<Operator> jumps{std::sqrt(.79) * sm, std::sqrt(.16) * dagger(sm), .3 * z};
constexpr std::array eta{.72, .15, .08};
constexpr double nan_value = std::numeric_limits<double>::quiet_NaN();
constexpr double field = -.84;

double error(const Operator& a, const Operator& b) { return operator_frobenius_norm(a - b); }
template <class Function> bool rejects(Function f) {
  try {
    f();
  } catch (const std::logic_error&) {
    return true;
  } catch (const std::range_error&) {
    return true;
  }
  return false;
}

void instruments(Suite& s) {
  const auto project = from_kraus({{excited}, {ground}});
  const auto p = project.probabilities(rho);
  s.check("Born rule", p[0] - .83, 1e-14);
  s.check("nonselective measurement dephases", error(project.average(rho), .83 * excited + .17 * ground), 1e-14);
  s.check("a single outcome can have multiple Kraus terms", error(from_kraus({{excited, ground}}).map(0), project.total()),
          1e-14);
  const auto reset = feedback(project, {x, id});
  s.check("record feedback resets both states", error(reset.average(rho), ground), 1e-14);
  const auto confused = readout(project, {{.81, .16}, {.19, .84}});
  s.check("classical reporting error", confused.probabilities(rho)[0] - (.81 * .83 + .16 * .17), 1e-14);
  s.check("loss of report preserves ensemble", error(confused.total(), project.total()), 1e-14);
  s.check("feedback before reporting loss", error(readout(reset, {{.81, .16}, {.19, .84}}).average(rho), ground), 1e-14);
  s.check("feedback after reporting loss leaves residual excitation",
          feedback(confused, {x, id}).average(rho)(0, 0).real() - (.19 * .83 + .16 * .17), 1e-14);
  const auto rotated = from_kraus({{Complex(.6, .8) * x * excited}, {ground}});
  const auto a = Complex(.31, .17) * x + y + Complex(.3, .6) * id;
  const auto b = Complex(.73, -.21) * z - sm;
  s.check("adjoint identity on non-Hermitian probes",
          std::abs(trace(dagger(b) * rotated.apply(0, a)) - trace(dagger(rotated.pullback(0, b)) * a)), 1e-14);
  const auto observed = filter({confused, project}, rho, {1, 0});
  s.check("record joint probability", observed.log_probability - std::log(.19 * .83), 1e-13);
  s.check("conditional state", error(observed.states.back(), excited), 1e-14);
  s.require("record includes initial state", observed.states.size() == 3 && observed.probabilities.size() == 2);
  const auto effects = backward_effects({confused, project}, {1, 0});
  s.check("future evidence", error(effects[1], excited), 1e-14);
  s.check("terminal evidence uninformative", error(effects[2], .5 * id), 1e-14);
  s.check("future evidence selects probe", retrodict(project, rho, effects[1])[0] - 1, 1e-14);
  s.check("instrument physically disturbs the probe", retrodict(feedback(project, {x, x}), rho, effects[1])[1] - 1, 1e-14);
  s.check("effect scale irrelevant", retrodict(confused, rho, 1e-200 * excited)[0] - .81, 1e-14);
  s.check("no future evidence reduces to filtering", retrodict(project, rho, effects[2])[0] - p[0], 1e-14);
  s.require("impossible evidence refused", rejects([&] { retrodict(project, ground, excited); }));
  s.require("impossible history refused", rejects([&] { filter({project, project}, rho, {0, 1}); }));
  s.require("inconsistent backward history refused", rejects([&] { backward_effects({project, project}, {0, 1}); }));
  s.require("empty history permitted", filter({}, rho, {}).states.size() == 1);
  s.require("nonempty history for dimension inference", rejects([&] { backward_effects({}, {}); }));
  s.require("wrong history length", rejects([&] { filter({project}, rho, {}); }));
  s.require("unknown outcome", rejects([&] { filter({project}, rho, {2}); }));
  s.require("mixed dimensions rejected",
            rejects([&] { filter({project, from_kraus({{Operator::identity(3)}})}, rho, {0, 0}); }));
  s.require("unnormalized initial state rejected", rejects([&] { project.probabilities(2. * rho); }));
  s.require("negative initial state rejected", rejects([&] { project.probabilities(2. * excited - ground); }));
  s.require("non-Hermitian effect rejected", rejects([&] { retrodict(project, rho, sm); }));
  s.require("nonunitary feedback rejected", rejects([&] { feedback(project, {excited, id}); }));
  s.require("missing feedback rejected", rejects([&] { feedback(project, {id}); }));
  s.require("bad report probability rejected", rejects([&] { readout(project, {{1, -.1}, {0, 1.1}}); }));
  s.require("incomplete readout rejected", rejects([&] { readout(project, {{1, .99}}); }));
  s.require("malformed readout rejected", rejects([&] { readout(project, {{1}}); }));
  s.require("missing Kraus group rejected", rejects([&] { from_kraus({{id}, {}}); }));
  s.require("empty instrument rejected", rejects([&] { Instrument(2, {}); }));
  s.require("dimension mismatch rejected", rejects([&] { Instrument(2, {id}); }));
  s.require("large malformed map rejected before allocation", rejects([&] { Instrument(1000, {id}); }));
  s.require("incomplete instrument rejected", rejects([&] { from_kraus({{ground}}); }));
  s.require("a nonfinite map rejected", rejects([&] { Instrument(2, {nan_value * project.total()}); }));
  auto transpose = Operator::identity(4);
  transpose(1, 1) = transpose(2, 2) = 0;
  transpose(1, 2) = transpose(2, 1) = 1;
  s.require("positive trace-preserving transpose fails complete positivity", rejects([&] { Instrument(2, {transpose}); }));
  s.require("tiny non-CP branch rejected even if the sum is physical", rejects([&] {
              const auto depolarize = from_kraus({{.5 * id, .5 * x, .5 * y, .5 * z}});
              Instrument(2, {1e-16 * transpose, depolarize.total() - 1e-16 * transpose});
            }));
}

void controller(Suite& s) {
  const auto plus = .5 * (id + x), minus = .5 * (id - x);
  const auto pz = from_kraus({{excited}, {ground}}), px = from_kraus({{plus}, {minus}});
  // A positive Z outcome switches to an X measurement for exactly one subsequent step.
  const auto controlled = memory_control({pz, px}, {{1, 0}, {0, 0}});
  const Schedule steps(3, controlled);
  const auto initial = kron(excited, plus);
  const auto path = filter(steps, initial, {0, 1, 1});
  s.check("three adaptive Born probabilities", path.log_probability - std::log(.125), 1e-13);
  s.check("controller selects the X setting", error(partial_trace_b(path.states[1], 2, 2), ground), 1e-13);
  s.check("conditional negative X outcome", error(partial_trace_a(path.states[2], 2, 2), minus), 1e-13);
  s.check("controller returns to Z", error(path.states[3], kron(excited, ground)), 1e-13);
  s.check("erased readout preserves an internal memory update",
          error(readout(controlled, {{1., 1.}}).average(initial), .5 * (kron(ground, excited) + kron(excited, ground))),
          1e-13);
  const auto coherent = kron(plus, rho), classical = kron(.5 * id, rho);
  s.check("classical memory has no interference between input settings",
          error(controlled.average(coherent), controlled.average(classical)), 1e-13);
  const auto changed = doob_transform(steps, initial, Scores(3, {0, 1}), .21);
  const auto biased = filter(changed.steps, changed.initial, path.outcomes);
  s.check("change of measure includes controller transitions",
          biased.log_probability - path.log_probability + .42 + changed.log_partition, 1e-11);
  s.require("unknown memory state rejected", rejects([&] { memory_control({px}, {{1, 0}}); }));
  s.require("controller alphabet mismatch rejected",
            rejects([&] { memory_control({px, from_kraus({{id}})}, {{1, 0}, {0}}); }));
  s.require("controller storage bound checked", rejects([&] { memory_control({pz, px}, {{1, 0}, {0, 0}}, 511); }));
}

void exposures(Suite& s) {
  const double rate = .93, t = 1.7, e = .43;
  const std::array monitor{e};
  const auto model = lindbladian(.15 * z, {std::sqrt(rate) * sm});
  const auto bins = count_bins(model, t, 2, monitor);
  const double survive = std::exp(-rate * t), detected = e * (1 - survive);
  const auto p = bins.probabilities(excited);
  s.check("zero recorded photons include missed emissions", p[0] - (1 - detected), 2e-13);
  s.check("one detected photon", p[1] - detected, 2e-13);
  s.check("no re-excitation", p[2], 1e-14);
  const auto no_click = filter({bins}, excited, {0});
  s.check("mixed conditional state after no click", no_click.states.back()(0, 0).real() - survive / (1 - detected), 1e-13);
  s.check("emission resets to ground", error(filter({bins}, excited, {1}).states.back(), ground), 1e-13);
  s.check("no counts at zero exposure", count_bins(model, 0, 2).probabilities(excited)[0] - 1, 1e-14);
  s.check("unobserved channel still evolves",
          error(count_bins(model, t, 1, std::array{0.}).apply(0, rho), evolved(model, rho, t)), 2e-13);
  const double lambda = 2.3;
  const auto dark = count_bins(lindbladian(Operator(2), {}), 1., 4, {}, lambda);
  const auto counts = dark.probabilities(rho);
  double pois = std::exp(-lambda), tail = 1, err = 0;
  for (Index j = 0; j < 4; ++j) {
    tail -= pois;
    err = std::max(err, std::abs(counts[j] - pois));
    pois *= lambda / (j + 1);
  }
  s.check("dark counts follow Poisson law", err, 1e-13);
  s.check("saturated bin retains all higher counts", counts.back() - tail, 1e-13);
  s.check("dark counts leave state invariant", error(filter({dark}, rho, {4}).states.back(), rho), 1e-13);
  const auto tiny = count_bins(lindbladian(Operator(1), {}), 1e-12, 2, {}, 1.);
  s.check("rare tail resolved without subtracting probabilities from one",
          tiny.probabilities(Operator::identity(1))[2] / 5e-25 - 1, 2e-12);
  const auto rare = count_bins(lindbladian(Operator(1), {1e-6 * Operator::identity(1)}), 1., 2);
  s.check("rare physical count retained without dark events", rare.probabilities(Operator::identity(1))[2] / 5e-25 - 1,
          2e-12);
  const auto pump = lindbladian(Operator(2), {sm, 1e-9 * dagger(sm)});
  const auto repumped = count_bins(pump, 1., 2, std::array{1., 0.});
  s.check("weak hidden pump makes a genuine second emission possible",
          repumped.probabilities(excited)[2] / (1e-18 * (3 / std::exp(1.) - 1)) - 1, 2e-11);
  double forbidden = 0, rotated_error = 0;
  for (double time : {.01, .2, 1., 4.})
    for (double angle : {.11, .41, 1.59}) {
      const auto rotation = exponential(Complex(0., angle) * (.5 * x + .24 * y));
      const auto decay = lindbladian(Operator(2), {rotation * sm * dagger(rotation)});
      const auto events = count_bins(decay, time, 2);
      forbidden = std::max(forbidden, operator_frobenius_norm(events.map(2)));
      const auto input = rotation * excited * dagger(rotation);
      rotated_error = std::max(rotated_error, std::abs(events.probabilities(input)[1] + std::expm1(-time)));
    }
  s.check("forbidden second photon remains absent in complex bases", forbidden, 1e-14);
  s.check("rotating the decay operator preserves the one-photon law", rotated_error, 1e-12);
  const auto driven = lindbladian(h, jumps);
  const auto first = count_bins(driven, .63, 3, eta, .035), second = count_bins(driven, .91, 3, eta, .035);
  const auto joint = count_bins(driven, 1.54, 3, eta, .035);
  std::vector<Operator> convolution(4, Operator(4));
  for (Index j = 0; j < 4; ++j)
    for (Index k = 0; k < 4; ++k) {
      const Index n = std::min<Index>(j + k, 3);
      convolution[n] = convolution[n] + second.map(k) * first.map(j);
    }
  err = 0;
  for (Index j = 0; j < 4; ++j)
    err = std::max(err, error(convolution[j], joint.map(j)));
  s.check("saturated count convolution commutes with splitting an exposure", err, 2e-12);
  s.check("counting restores the unconditional Lindbladian", error(joint.average(rho), evolved(driven, rho, 1.54)), 1e-12);
  const auto zero = open::count_generating(driven, rho, 1.54, 0., eta);
  s.check("quiet interval against counting generating function",
          std::abs(joint.probabilities(rho)[0] - std::exp(-.035 * 1.54) * zero), 1e-12);
  const auto oscillator = lindbladian(Operator(3), {annihilation(3)});
  const auto two = count_bins(oscillator, .71, 2);
  s.check("three levels, loss of both initial photons",
          two.probabilities(basis_state(3, 2))[2] - std::pow(1 - std::exp(-.71), 2), 2e-12);
  s.check("two clicks condition oscillator to vacuum",
          error(filter({two}, basis_state(3, 2), {2}).states.back(), basis_state(3, 0)), 2e-12);
  s.require("zero saturation threshold rejected", rejects([&] { count_bins(model, 1, 0); }));
  s.require("negative exposure rejected", rejects([&] { count_bins(model, -1, 2); }));
  s.require("negative dark rate rejected", rejects([&] { count_bins(model, t, 1, {}, -1); }));
  s.require("invalid detector efficiency rejected", rejects([&] { count_bins(model, t, 1, std::array{1.1}); }));
  s.require("wrong detector count rejected", rejects([&] { count_bins(model, t, 1, eta); }));
  s.require("order limit enforced", rejects([&] { count_bins(model, t, 2, {}, 0., 11); }));
  s.require("overflow checked before allocation",
            rejects([&] { count_bins(model, t, std::numeric_limits<Index>::max()); }));
}

void weak_measurement(Suite& s) {
  using Mode = Measurement;
  const double rate = .71, dt = .08, efficiency = .63, phase = .4;
  const auto model = lindbladian(Operator(2), {std::sqrt(rate) * z});
  s.require("declaring a detector defaults to ideal efficiency", Detector{Mode::homodyne}.efficiency == 1.);
  s.require("dense branch storage limit", rejects([&] { weak_step(model, dt, {{Mode::homodyne}}, 8, 31); }));
  const auto weak = weak_step(model, dt, {{Mode::homodyne, efficiency, phase}});
  const double scale = 2 * dt * std::sqrt(rate * efficiency * (1 - rate * dt)) * .66;
  const auto p = weak.instrument.probabilities(rho);
  s.check("binary quadrature drift", std::sqrt(dt) * (p[1] - p[0]) - scale * std::cos(phase), 1e-13);
  s.require("homodyne labels expose signed increments", weak.signals[0].increments[0] == -std::sqrt(dt) &&
                                                            weak.signals[1].increments[0] == std::sqrt(dt) &&
                                                            !weak.signals[0].click);
  const auto both = weak_step(model, dt, {{Mode::heterodyne, efficiency, phase}});
  const auto weights = both.instrument.probabilities(rho);
  Complex iq = 0, proper = 0;
  double second = 0;
  for (Index j = 0; j < weights.size(); ++j) {
    const Complex zeta = both.signals[j].increments[0];
    iq += weights[j] * zeta;
    proper += weights[j] * zeta * zeta;
    second += weights[j] * std::norm(zeta);
  }
  s.check("complex heterodyne phase and normalization", std::abs(iq - std::polar(scale / std::sqrt(2.), -phase)), 1e-13);
  s.check("two raw quadratures", second - 2 * dt, 1e-13);
  s.check("orthogonal signs for a single Hermitian coupling", std::abs(proper), 1e-13);
  s.check("averaging heterodyne and homodyne yields the same channel",
          error(weak.instrument.total(), both.instrument.total()), 1e-13);
  const auto off = weak_step(model, dt, {{Mode::homodyne, 0}});
  s.check("zero-efficiency record is a fair coin", off.instrument.probabilities(rho)[1] - .5, 1e-14);
  s.check("system still dephases with detector disabled",
          error(filter({off.instrument}, rho, {1}).states.back(), (1 - rate * dt) * rho + (rate * dt) * (z * rho * z)),
          1e-13);
  const auto plus = .5 * (id + x);
  const auto ideal = weak_step(model, dt, {{Mode::homodyne, 1}});
  s.check("efficient observation preserves purity", purity(filter({ideal.instrument}, plus, {0}).states.back()) - 1,
          1e-12);
  s.require("inefficiency leaves a mixed conditional state",
            purity(filter({weak.instrument}, plus, {0}).states.back()) < .99);
  const auto simultaneous =
      weak_step(lindbladian(h, jumps), dt, {{Mode::homodyne, .81, .23}, {Mode::heterodyne, .67, .13}, {Mode::count, .7}});
  const auto hidden = weak_step(lindbladian(h, jumps), dt, {{}, {}, {}});
  s.require("three signs and a resolved event",
            simultaneous.instrument.size() == 9 && simultaneous.signals.back().click == 2);
  s.check("count observation probability", simultaneous.instrument.probabilities(rho)[8] - .7 * .09 * dt, 1e-13);
  s.check("combined detection leaves unconditional channel unchanged",
          error(simultaneous.instrument.total(), hidden.instrument.total()), 1e-12);
  s.require("all three measurements trace preserving when averaged",
            certify_cptp(open::detail::choi_of(2, [&](const auto& a) { return simultaneous.instrument.average(a); }), 2)
                .trace_preserving);
  const auto counter = weak_step(lindbladian(Operator(2), {sm}), 1, {{Mode::count, 1}});
  s.check("boundary step with a singular no-jump amplitude", counter.instrument.probabilities(excited)[1] - 1, 1e-14);
  s.check("click feedback immediately restores excited level",
          error(feedback(counter.instrument, {id, x}).average(excited), excited), 1e-14);
  const auto closed = weak_step(lindbladian(.7 * x, {}), .91, {});
  const auto u = exponential(Complex(0, -.7 * .91) * x);
  s.check("exactly unitary without dissipation", error(closed.instrument.average(rho), u * rho * dagger(u)), 1e-12);
  const auto shifted = weak_step(lindbladian(.7 * x + 1e20 * id, {}), .91, {});
  s.check("large scalar energy offset removed", error(shifted.instrument.average(rho), closed.instrument.average(rho)),
          1e-13);
  s.require("overlarge weak timestep refused", rejects([&] { weak_step(model, 2, {{}}); }));
  s.require("nonpositive timestep refused", rejects([&] { weak_step(model, 0, {{}}); }));
  s.require("missing detector rejected", rejects([&] { weak_step(model, dt, {}); }));
  s.require("nonfinite phase rejected", rejects([&] { weak_step(model, dt, {{Mode::homodyne, 1, nan_value}}); }));
  s.require("hidden detector with positive efficiency rejected",
            rejects([&] { weak_step(model, dt, {{Mode::hidden, .2}}); }));
  s.require("count detector has no phase", rejects([&] { weak_step(model, dt, {{Mode::count, .2, .3}}); }));
  s.require("invalid efficiency rejected", rejects([&] { weak_step(model, dt, {{Mode::count, -.1}}); }));
  s.require("finite outcome limit", rejects([&] { weak_step(model, dt, {{Mode::heterodyne, 1}}, 3); }));
  s.require("count branches included in limit", rejects([&] { weak_step(model, dt, {{Mode::count, 1}}, 1); }));
  s.require("guard against excessive sign expansion", rejects([&] {
              weak_step(lindbladian(Operator(2), std::vector<Operator>(48, sm)), .01,
                        std::vector<Detector>(48, {Mode::heterodyne, 1}), std::numeric_limits<Index>::max());
            }));
  s.require("non-Hermitian Hamiltonian rejected", rejects([&] { weak_step(lindbladian(sm, {}), dt, {}); }));
}

void ensemble(Suite& s) {
  const auto qnd = from_kraus({{excited}, {ground}});
  const Schedule repeated(10, qnd);
  const Scores score(10, {1., 0.});
  const auto moments = additive_moments(repeated, rho, score);
  s.check("repeated QND mean", moments.mean - 8.3, 1e-12);
  s.check("QND variance includes every temporal covariance", moments.variance - 100 * .83 * .17, 1e-12);
  const auto anti = feedback(qnd, {x, x});
  const auto alternating = additive_moments(Schedule(10, anti), rho, score);
  s.check("alternating feedback fixes the total", alternating.mean - 5, 1e-12);
  s.check("negative temporal covariance cancels the variance", alternating.variance, 1e-12);
  const auto offset = additive_moments(repeated, rho, Scores(10, {1e12 + 1, 1e12}));
  s.check("variance retains differences on a huge common baseline", offset.variance - moments.variance, 1e-12);
  const auto tilted = doob_transform(repeated, rho, score, .4);
  const double partition = .83 * std::exp(-4) + .17;
  s.check("two possible QND words give the exact partition", tilted.log_partition - std::log(partition), 1e-12);
  s.check("initial state changed before first observation", tilted.initial(0, 0).real() - .83 * std::exp(-4) / partition,
          1e-12);
  s.check("smallest backward eigenvalue ratio", tilted.minimum_eigenvalue_ratio - std::exp(-4), 1e-12);
  const auto bias_offset = doob_transform(repeated, rho, Scores(10, {1e12 + 1, 1e12}), .4);
  s.check("large score translation leaves the driven initial state unchanged", error(bias_offset.initial, tilted.initial),
          1e-13);
  s.check("constant shift recovered in log partition", bias_offset.log_partition + 4e12 - tilted.log_partition, 1e-3);
  s.check("empty schedule partition", doob_transform({}, rho, {}, field).log_partition, 1e-14);
  const auto impossible = from_kraus({{id}, {Operator(2)}});
  s.check("zero-support label does not set logarithmic shift",
          doob_transform({impossible}, rho, {{1., -1e8}}, 2.).log_partition + 2, 1e-12);
  const auto coin = from_kraus({{std::sqrt(.001) * id}, {std::sqrt(.999) * id}});
  const auto long_path = filter(Schedule(500, coin), rho, Outcomes(500, 0));
  s.check("very small path probability retained as a log", long_path.log_probability - 500 * std::log(.001), 1e-10);
  s.check("long rare record leaves coin state unchanged", error(long_path.states.back(), rho), 1e-12);
  const auto long_bias = doob_transform(Schedule(300, coin), rho, Scores(300, {1., 0.}), -10.);
  s.check("partition larger than binary64 range", long_bias.log_partition - 300 * std::log(.999 + .001 * std::exp(10)),
          1e-10);
  const auto driven = long_bias.steps.front().probabilities(long_bias.initial);
  s.check("rare iid outcomes made typical", driven[0] - .001 * std::exp(10) / (.999 + .001 * std::exp(10)), 1e-13);
  const auto calibration = target_mean({coin}, rho, {{1, 0}}, .5, -20., 2.);
  s.check("Bernoulli calibration against exact log odds", calibration.field - std::log(.001 / .999), 1e-10);
  s.check("calibrated Bernoulli variance", calibration.achieved.variance - .25, 1e-13);
  s.check("target met at an endpoint", target_mean({coin}, rho, {{1, 0}}, .001, 0., 1.).field, 1e-14);
  s.require("constant score gives no identifiable field",
            rejects([&] { target_mean({coin}, rho, {{1, 1}}, 1., -1., 1.); }));
  s.require("impossible target mean rejected", rejects([&] { target_mean({coin}, rho, {{1, 0}}, 1.5, -2., 2.); }));
  s.require("reversed field bracket rejected", rejects([&] { target_mean({coin}, rho, {{1, 0}}, .5, 1., -1.); }));
  bool budget = false;
  try {
    target_mean({coin}, rho, {{1, 0}}, .5, -20., 2., 1e-10, 2);
  } catch (const std::runtime_error&) {
    budget = true;
  }
  s.require("calibration budget exhausted explicitly", budget);
  calx::random::Stream a(271838, 1, 0, 0), b(271838, 1, 0, 0);
  s.require("identical streams give identical rare-event trajectories",
            sample(long_bias.steps, long_bias.initial, a).outcomes ==
                sample(long_bias.steps, long_bias.initial, b).outcomes);
  Index detected = 0;
  const Schedule single{qnd};
  for (Index i = 0; i < 6000; ++i)
    if (sample(single, rho, a).outcomes[0] == 0) ++detected;
  s.check("sampled Born frequency within six standard errors", double(detected) / 6000 - .83,
          6 * std::sqrt(.83 * .17 / 6000));

  s.require("unknown score rejected", rejects([&] { additive_moments({qnd}, rho, {{1.}}); }));
  s.require("missing score row rejected", rejects([&] { doob_transform({qnd}, rho, {}, 1.); }));
  s.require("nonfinite score rejected", rejects([&] { additive_moments({qnd}, rho, {{nan_value, 0}}); }));
  s.require("nonfinite field rejected", rejects([&] { doob_transform(repeated, rho, score, nan_value); }));
  s.require("unresolved effect support rejected", rejects([&] { doob_transform(repeated, rho, score, 3.); }));
  s.require("exponent underflow rejected before dropping possible words",
            rejects([&] { doob_transform({coin}, rho, {{1., 0.}}, 1000.); }));
  s.require("invalid eigenvalue ratio rejected", rejects([&] { doob_transform(repeated, rho, score, .1, 0.); }));
}

// Numerical constants are independently generated by tests/reference_records.py. The QuTiP oracle
// uses column stacking, Fourier coefficients of a counting-field propagator and explicit enumeration.
void qutip_counts(Suite& s) {
  constexpr std::array intervals{.81, 1.3, .57, .77, .39};
  Schedule steps;
  for (Index k = 0; k < intervals.size(); ++k) {
    const auto local = k % 2 ? -.13 * x + .31 * y + .07 * z : h;
    const auto counts = count_bins(lindbladian(local, jumps), intervals[k], 2, eta, .035);
    steps.push_back(k == 0 || k == 2 || k == 3 ? feedback(counts, {id, y, x}) : counts);
  }
  const Outcomes word{0, 1, 2, 1, 0};
  const auto filtered = filter(steps, rho, word);
  s.check("QuTiP Fourier probability of 01210", filtered.log_probability + 8.591466029475644, 1e-11);
  s.check("QuTiP posterior population", filtered.states.back()(0, 0).real() - .7535871526536625, 1e-11);
  s.check("QuTiP posterior coherence",
          std::abs(filtered.states.back()(0, 1) - Complex(.0892715014192266, .14302852576568148)), 1e-11);
  const auto effects = backward_effects(steps, word);
  const auto probe = from_kraus({{.5 * (id + y)}, {.5 * (id - y)}});
  const auto past = retrodict(probe, filtered.states[2], effects[2]);
  s.check("QuTiP probability of an inserted Y measurement given the entire word", past[0] - .4701321607409103, 1e-11);
  const Scores scores(steps.size(), {0, 1, 2});
  const auto natural = additive_moments(steps, rho, scores);
  s.check("QuTiP mean clipped counts", natural.mean - 1.0844949349471573, 2e-12);
  s.check("QuTiP clipped count variance", natural.variance - 1.0226725740590084, 2e-12);
  s.check("QuTiP unconditional population", natural.final_state(0, 0).real() - .3261349622334405, 2e-12);
  s.check("QuTiP unconditional coherence",
          std::abs(natural.final_state(0, 1) - Complex(-.0718510466585104, -.032038513125896444)), 2e-12);
  const auto bias = doob_transform(steps, rho, scores, field);
  const auto driven = additive_moments(bias.steps, bias.initial, scores);
  s.check("QuTiP finite-time log partition", bias.log_partition - 1.3607632803140566, 2e-11);
  s.check("QuTiP biased mean", driven.mean - 2.2671724576441026, 2e-11);
  s.check("QuTiP biased variance", driven.variance - 1.813955312403555, 2e-11);
  double max_identity = 0, max_final = 0, weight = 0;
  for (Index code = 0; code < 243; ++code) {
    Outcomes digits;
    double count = 0;
    Index value = code;
    for (Index j = 0; j < 5; ++j) {
      count += value % 3;
      digits.push_back(value % 3);
      value /= 3;
    }
    const auto original = filter(steps, rho, digits), changed = filter(bias.steps, bias.initial, digits);
    max_identity = std::max(
        max_identity, std::abs(changed.log_probability - original.log_probability + field * count + bias.log_partition));
    max_final = std::max(max_final, error(original.states.back(), changed.states.back()));
    weight += std::exp(changed.log_probability);
  }
  s.check("every transformed word has its exact exponential likelihood ratio", max_identity, 1e-10);
  s.check("normalized final state unchanged for each of 243 words", max_final, 1e-10);
  s.check("probabilities of all transformed words sum to one", weight - 1., 1e-12);
  const double ds = 1e-4;
  const auto up = doob_transform(steps, rho, scores, field + ds);
  const auto down = doob_transform(steps, rho, scores, field - ds);
  s.check("log partition slope is negative mean", driven.mean + (up.log_partition - down.log_partition) / (2 * ds), 1e-8);
  const auto fit = target_mean(steps, rho, scores, 2.2671724576441026, -2., 1., 1e-11);
  s.check("calibration recovers field from QuTiP reference mean", fit.field - field, 2e-11);
  s.check("calibrated experiment log partition", fit.ensemble.log_partition - bias.log_partition, 2e-11);
  s.check("log partition curvature is variance",
          driven.variance - (up.log_partition - 2 * bias.log_partition + down.log_partition) / (ds * ds), 2e-6);
  const auto same = doob_transform(steps, rho, scores, 0.);
  s.check("unbiased partition", same.log_partition, 2e-12);
  s.check("unbiased state", error(rho, same.initial), 2e-12);
  s.check("unbiased branch map", error(same.steps[1].map(1), steps[1].map(1)), 2e-12);
}

void change_of_basis(Suite& s) {
  // The qutrit Fourier basis is complex. It detects transposition and conjugation mistakes that a
  // diagonal measurement or a real rotation of a qubit can hide.
  Operator u(3);
  for (Index i = 0; i < 3; ++i)
    for (Index j = 0; j < 3; ++j)
      u(i, j) = std::polar(1. / std::sqrt(3.), 2 * std::acos(-1.) * i * j / 3.);
  const auto rotate = [&](const Operator& a) { return u * a * dagger(u); };
  const auto loss = annihilation(3), gain = .42 * dagger(loss);
  const auto undriven = count_bins(lindbladian(Operator(3), {rotate(loss)}), .81, 3, std::array{.71});
  s.check("rotated qutrit with missed counts cannot emit three photons", operator_frobenius_norm(undriven.map(3)), 1e-14);
  const auto h3 = Complex(.23, -.31) * loss + Complex(.23, .31) * dagger(loss) + .11 * (dagger(loss) * loss);
  const auto r = pure_state({Complex(.1, .3), .7, Complex(.2, -.6)});
  const auto schedule = [&](const Lindbladian& model) {
    const auto measured = weak_step(model, .09, {{Measurement::heterodyne, .63, .7}, {Measurement::count, .86}});
    const auto counted = count_bins(model, .41, 2, std::array{.51, .39}, .07);
    return Schedule{measured.instrument, counted, readout(counted, {{1., .25, .4}, {0., .75, .6}})};
  };
  const auto a = schedule(lindbladian(h3, {loss, gain})),
             b = schedule(lindbladian(rotate(h3), {rotate(loss), rotate(gain)}));
  const Outcomes word{3, 1, 0};
  const auto unrotated = filter(a, r, word), rotated = filter(b, rotate(r), word);
  s.check("complex basis covariance of record likelihood", unrotated.log_probability - rotated.log_probability, 2e-11);
  s.check("complex basis covariance of filtered state", error(rotate(unrotated.states.back()), rotated.states.back()),
          2e-11);
  const auto left = backward_effects(a, word), right = backward_effects(b, word);
  s.check("complex basis covariance of backward effects", error(rotate(left.front()), right.front()), 2e-11);
  const Scores q{{-.2, .4, .1, -.8, 2.}, {0., .8, 1.1}, {-.9, 1.4}};
  const auto driven = doob_transform(a, r, q, -.52), changed = doob_transform(b, rotate(r), q, -.52);
  s.check("complex basis covariance of partition", driven.log_partition - changed.log_partition, 2e-11);
  s.check("complex basis covariance of transformed initial state", error(rotate(driven.initial), changed.initial), 2e-11);
  const auto before = filter(driven.steps, driven.initial, word), after = filter(changed.steps, changed.initial, word);
  s.check("complex basis covariance of transformed intermediate state", error(rotate(before.states[1]), after.states[1]),
          2e-11);
  const auto stats = additive_moments(driven.steps, driven.initial, q);
  double sum = 0, mean = 0, second = 0;
  for (Index i = 0; i < 5; ++i)
    for (Index j = 0; j < 3; ++j)
      for (Index k = 0; k < 2; ++k) {
        const double value = q[0][i] + q[1][j] + q[2][k];
        const double weight = std::exp(filter(a, r, {i, j, k}).log_probability + .52 * value);
        sum += weight;
        mean += weight * value;
        second += weight * value * value;
      }
  s.check("mixed detectors and signed scores, partition by enumeration", std::log(sum) - driven.log_partition, 2e-11);
  s.check("mixed detectors and signed scores, mean by enumeration", mean / sum - stats.mean, 2e-11);
  s.check("mixed detectors and signed scores, variance by enumeration",
          second / sum - std::pow(mean / sum, 2) - stats.variance, 2e-11);
}

void qutip_continuous(Suite& s) {
  // Complete binary instrument vs continuous homodyne tilted master equation and mesolve.
  const auto model = lindbladian(h, jumps);
  const auto exact = .2869931363951801 * excited + (1 - .2869931363951801) * ground +
                     Complex(-.0202061299930475, .0820197007800981) * dagger(sm) +
                     Complex(-.0202061299930475, -.0820197007800981) * sm;
  std::array<double, 4> previous{};
  bool linear = true;
  for (Index n : {32, 64, 128, 256, 512}) {
    const auto step = weak_step(model, 1.2 / n, {{Measurement::homodyne, .72, .37}, {}, {}});
    const Schedule steps(n, step.instrument);
    const Scores q(n, {step.signals[0].increments[0].real(), step.signals[1].increments[0].real()});
    const auto stats = additive_moments(steps, rho, q);
    const auto bias = doob_transform(steps, rho, q, field);
    const std::array now{std::abs(stats.mean - .191289029366134), std::abs(stats.variance - 1.8342535755314258),
                         std::abs(bias.log_partition - .7488626249781336), error(stats.final_state, exact)};
    // The leading and next terms in the small mean error partially cancel on coarse grids.
    if (n == 32) s.check("coarse grid mean already close to the continuum", now[0], 1e-4);
    if (n > 64)
      for (Index j = 0; j < now.size(); ++j)
        linear &= now[j] > .42 * previous[j] && now[j] < .58 * previous[j];
    previous = now;
  }
  s.require("first order convergence on three refinements of all four quantities", linear);
  s.check("continuous homodyne mean at 512 steps", previous[0], 1e-5);
  s.check("continuous homodyne variance at 512 steps", previous[1], 1.3e-3);
  s.check("continuous homodyne log partition at 512 steps", previous[2], 7e-4);
  s.check("QuTiP mesolve density at 512 steps", previous[3], 3.5e-4);
}
} // namespace

int main() {
  Suite suite;
  instruments(suite);
  controller(suite);
  exposures(suite);
  weak_measurement(suite);
  ensemble(suite);
  change_of_basis(suite);
  qutip_counts(suite);
  qutip_continuous(suite);
  return suite.done();
}
