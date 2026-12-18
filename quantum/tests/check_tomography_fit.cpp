#include <physis/quantum/tomography_fit.hpp>
#include <calx/verification/check.hpp>

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string_view>

namespace {
using namespace physis::quantum;
using namespace physis::quantum::tomography;
using calx::verification::Suite;

const Operator id = Operator::identity(2), x = pauli_x(), y = pauli_y(), z = pauli_z();
Effects basis(const Operator& h) { return {.5 * (id + h), .5 * (id - h)}; }

template <class E = std::invalid_argument, class F> void rejects(Suite& s, std::string_view name, F fn) {
  bool failed = false;
  try {
    fn();
  } catch (const E&) {
    failed = true;
  }
  s.require(name, failed);
}

void states(Suite& s) {
  const auto qubit = Space::state(2);
  const Experiment data(qubit, {{basis(x), {60, 40}}, {basis(y), {60, 140}}, {basis(z), {13, 7}}});
  const auto answer = .5 * (id + .2 * x - .4 * y + .3 * z);
  FitOptions tight;
  tight.tolerance = 1e-9;
  auto model = fit(data, tight);
  s.require("interior fit",
            model.converged() && model.gap <= tight.tolerance && data.shots() == 320 && data.outcomes() == 6);
  s.check("mixed state from unequal allocations", open::detail::norm(model.estimate - answer), 2e-8);
  s.check("saturated likelihood", model.deviance, 1e-10);
  const Information info(data, answer);
  const auto c = info.contrast(x + 2. * y);
  s.require("complete design", info.complete() && info.rank() == 3 && c.standard_error && c.interval);
  s.check("linear functional", c.interval->estimate + .6, 2e-14);
  s.check("two independent binomial variances", *c.standard_error - std::sqrt(.96 / 100 + 4 * .84 / 200), 1e-14);

  // Raw Bloch vector (1,1,1) is outside the ball. Symmetry and concavity
  // imply an exact pure maximizer along the normalized diagonal.
  Experiment corner(qubit, {{basis(x), {100, 0}}, {basis(y), {100, 0}}, {basis(z), {100, 0}}});
  const auto boundary = fit(corner);
  s.require("boundary fit", boundary.converged());
  s.check("pure ML estimate", open::detail::norm(boundary.estimate - .5 * (id + (1 / std::sqrt(3.)) * (x + y + z))),
          1e-13);
  s.check("boundary objective", boundary.deviance + 600 * std::log(.5 + .5 / std::sqrt(3.)), 1e-10);
  s.require("no silently clipped probabilities", std::isinf(deviance(corner, basis(x)[1])));
  rejects(s, "boundary local error bars", [&] { Information test(corner, boundary.estimate); });

  auto limited = tight;
  limited.iterations = 1;
  const auto stop = fit(data, limited);
  s.require("outer budget", stop.stop == Stop::iterations && stop.steps == 1 && stop.gap > tight.tolerance);
  s.require("dual certificate covers analytic loss", stop.deviance / (2 * data.shots()) <= stop.gap + 1e-14);
  limited.initial_step = 1.e4;
  limited.backtracks = 1;
  const auto failed = fit(data, limited);
  s.require("outer line search failure", failed.stop == Stop::line_search && failed.steps == 0);
}

void information(Suite& s) {
  const auto qubit = Space::state(2);
  const Experiment data(qubit, {{basis(z), {18, 2}}, {basis(z), {12, 68}}});
  const Information info(data);
  const auto observed = info.contrast(2. * z - .2 * id);
  s.require("large known offset preserves rank test", !info.contrast(1.e10 * id + y).interval);
  const auto missing = info.contrast(z + .1 * y);
  s.require("rank deficient", info.rank() == 1 && !info.complete());
  s.require("distinguish estimable functionals",
            observed.interval && !missing.interval && !missing.standard_error && missing.unresolved_norm > .1);
  s.check("center of local information", observed.reference_value + .2, 1e-14);
  s.check("shot-weighted direct estimator", observed.interval->estimate + 1., 1e-14);
  s.check("center standard error", *observed.standard_error - .2, 1e-14);
  s.check("weighted Hoeffding radius", observed.interval->radius - 4 * std::sqrt(std::log(40.) / 200.), 1e-13);
  auto family = info.contrast(2. * z - .2 * id, .1, 10);
  s.require("family adjustment", family.interval->radius > observed.interval->radius);
  auto answer = fit(data);
  s.check("rank-deficient fit predicts pooled counts", trace(z * answer.estimate).real() + .4, 3e-7);
  const auto mn = Information(Experiment(qubit, {{Effects{id}, {100}}}));
  s.require("constant tester has rank zero", !mn.rank());
  s.check("constant functional known", mn.contrast(id).interval->radius, 0.);
  rejects(s, "unknown confidence level", [&] { info.contrast(z, .05, 0); });
  rejects(s, "non-Hermitian contrast", [&] { info.contrast(Complex(0, 1) * z); });
}

void channels(Suite& s) {
  const auto channel = Space::channel(2);
  // quarter-turn about Z plus depolarizing noise. Independently generate
  // Pauli outcomes by rotation of Bloch vectors.
  const std::array axes{x, y, z};
  const std::array output{y, -1. * x, z};
  std::vector<Setting> data;
  std::vector<Setting> sparse;
  for (std::size_t j = 0; j < 3; j++)
    for (const auto& h : basis(axes[j]))
      for (const auto& obs : axes) {
        const auto moment = .6 * trace(axes[j] * h).real() * .5 * trace(output[j] * obs).real();
        const auto n = static_cast<std::uint64_t>(std::lround(50 * (1 + moment)));
        data.push_back({channel_tester(h, basis(obs)), {n, 100 - n}});
        if (j == 2) sparse.push_back(data.back());
      }
  const auto u = basis(z)[0] + Complex(0., 1.) * basis(z)[1];
  const auto goal = .6 * kraus_to_choi({u}) + .2 * Operator::identity(4);
  const auto experiment = Experiment(channel, data);
  const auto estimate = fit(experiment);
  s.require("full channel tomography", estimate.converged() && Information(experiment).rank() == 12);
  s.check("coherent channel with noise", open::detail::norm(channel.choi(estimate.estimate) - goal), 1e-6);
  s.require("diagonal inputs hide coherences", Information(Experiment(channel, sparse)).rank() == 6);
  // A single polarized input leaves the rest unidentified, but purity
  // constraints remain active for a near-deterministic response.
  Experiment incomplete(channel, {{channel_tester(basis(z)[0], basis(y)), {100, 0}}});
  auto best = fit(incomplete);
  s.check("incomplete data likelihood", best.deviance, 1e-8);
  FitOptions small;
  small.projection.iterations = 1;
  small.initial_step = 3;
  small.backtracks = 1;
  s.require("inner projection failure", fit(incomplete, small).stop == Stop::projection);
}

void memory(Suite& s) {
  const auto space = Space::process(2, 1);
  const std::array axes{x, y, z};
  std::vector<Setting> data, passive;
  for (std::size_t i = 0; i < 3; i++)
    for (std::size_t j = 0; j < 3; j++) {
      // Bell pair mixed with 40% white noise, followed by SWAP. Only the
      // first measurement axis and the last readout matter. YY anticorrelates.
      const std::uint64_t a = i == j ? (i == 1 ? 8 : 32) : 20;
      for (const auto& p : open::tomography_preparations(2)) {
        const auto intervention = measure_prepare(basis(axes[i]), Effects{p, p});
        data.push_back({process_tester(2, std::array{intervention}, basis(axes[j])), {a, 40 - a, 40 - a, a}});
      }
    }
  for (const auto& u : std::array{id, x, y, z})
    for (const auto& h : axes)
      passive.push_back({process_tester(2, std::array{Instrument{{u}}}, basis(h)), {50, 50}});
  const Experiment experiment(space, data);
  const auto model = fit(experiment);
  s.require("complete process data", model.converged() && Information(experiment).rank() == 51);
  s.require("unitary controls incomplete", Information(Experiment(space, passive)).rank() < 51);
  Operator swap(4);
  swap(0, 0) = swap(3, 3) = swap(1, 2) = swap(2, 1) = 1.;
  auto joint = .3 * kraus_to_choi({id}) + .1 * Operator::identity(4);
  const auto actual = open::MemoryChannel(2, 2, {swap}).process(joint, 1);
  const auto inferred = open::ProcessTensor(2, 1, space.choi(model.estimate));
  s.check("learned process vs collision dynamics", open::detail::norm(inferred.choi() - actual.choi()), 5e-6);
  s.check("causality after MLE", inferred.audit().causality_error, 2e-13);
  s.require("correlated process", inferred.audit().product_defect > .1);
  auto strong = break_contrast(Counts{800, 200, 200, 800}, .05, 20);
  s.check("raw causal break difference", strong.difference - .6, 1e-14);
  s.check("simultaneous confidence", strong.absolute_lower - (.6 - std::sqrt(std::log(800.) / 1000)), 1e-14);
  s.check("independent histories", break_contrast(Counts{7, 3, 70, 30}).absolute_lower, 0.);
  s.check("weakly sampled branches", break_contrast(Counts{1, 0, 0, 1}).absolute_lower, 0.);
}

void limits(Suite& s) {
  const auto q = Space::state(2);
  const auto experiment = Experiment(q, {{basis(x), {1, 9}}});
  rejects(s, "no data", [&] { Experiment e(q, {}); });
  rejects(s, "incomplete record", [&] { Experiment e(q, {{basis(x), {1}}}); });
  rejects(s, "missing allocation", [&] { Experiment e(q, {{basis(x), {0, 0}}}); });
  rejects(s, "positive counts on impossible outcome", [&] { Experiment e(q, {{Effects{id, Operator(2)}, {1, 2}}}); });
  rejects<std::length_error>(s, "overflowing shot count",
                             [&] { Experiment e(q, {{basis(x), {1, std::uint64_t{1} << 53}}}); });
  rejects(s, "no iteration budget", [&] {
    FitOptions o;
    o.iterations = 0;
    fit(experiment, o);
  });
  rejects(s, "nonfinite step", [&] {
    FitOptions o;
    o.initial_step = INFINITY;
    fit(experiment, o);
  });
  rejects(s, "missing branch", [] { break_contrast(Counts{50, 50, 0, 0}); });
  rejects(s, "invalid alpha", [] { break_contrast(Counts{50, 50, 30, 40}, 0); });
}
} // namespace

int main() {
  Suite s;
  states(s);
  information(s);
  channels(s);
  memory(s);
  limits(s);
  return s.done();
}
