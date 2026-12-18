#include <physis/quantum/noise_fit.hpp>
#include <calx/verification/check.hpp>

#include <array>
#include <string_view>

namespace {
using namespace physis::quantum::noise;
using calx::verification::Suite;
using Vector = std::vector<double>;
using Data = std::vector<Datum>;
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

void readout(Suite& s) {
  // For a common response the one-dimensional problem reduces to a weighted mean in W.
  const Data repeats{{{2}, 1.1, .2}, {{2}, -.05, .1}, {{2}, .55, .1}, {{2}, .12, .03, -.3, .2}, {{2}, -.2, .1, 0., .4}};
  double num = 0, den = 0;
  for (const auto& r : repeats) {
    num += r.visibility * (r.measured - r.offset) / (r.uncertainty * r.uncertainty);
    den += std::pow(r.visibility / r.uncertainty, 2);
  }
  const auto expected = -.5 * std::log(num / den);
  const auto fit = reconstruct(repeats);
  s.require("weighted readout converges", fit.converged());
  s.check("unclipped signed measurements", fit.power[0] - expected, 2e-10);
  double square = 0;
  for (const auto& r : repeats)
    square += std::pow((predict(r, Vector{expected}) - r.measured) / r.uncertainty, 2);
  s.check("chi square of raw contrast", fit.chi_square - square, 6e-14);
  const auto c = Information(repeats, fit.power).contrast(Vector{1.});
  s.require("calibrated parameter identifiable", c.has_value());
  if (c) s.check("analytic inverse information", c->standard_error - .5 * std::exp(2 * expected) / std::sqrt(den), 3e-10);
  // Optimum at the positivity boundary although one observation lies above one.
  FitOptions opts;
  opts.initial = {2};
  const auto high = reconstruct(Data{{{1}, 1.2, .1}, {{1}, .9, .2}}, opts);
  s.require("active positivity and KKT", high.converged() && high.power[0] == 0 && high.projected_gradient == 0);
  s.check("positive-bound cost", high.chi_square - 4.25, 4e-15);
  opts.max_iterations = 1;
  const auto short_run = reconstruct(repeats, opts);
  s.require("iteration budget is visible",
            !short_run.converged() && short_run.iterations == 1 && short_run.projected_gradient > 1e-4);
  const auto underflow = reconstruct(Data{{{800}, .5, .05}}, opts);
  s.require("extinguished model cannot certify a fit", !underflow.converged() && std::isinf(underflow.projected_gradient));
  const auto runaway = reconstruct(Data{{{1}, -.1, .1}});
  s.require("no finite optimum for negative-only readout", runaway.stop == Stop::no_finite_optimum);
  const auto baseline = reconstruct(Data{{{1}, .5, .1, -1, .5}});
  s.require("fully attenuated contrast has no finite solution", baseline.stop == Stop::no_finite_optimum);
  FitOptions opt;
  opt.penalty = {{1}};
  const auto anchored = reconstruct(Data{{{1}, .5, .1, -1, .5}}, opt);
  s.require("finite solution is penalty dependent", anchored.converged() && anchored.power.front() > 0);
}

void recovery(Suite& s) {
  // The two-sided density has a broad shoulder, one dark band and a white floor.
  const Vector truth{.04, .9, 0., .25};
  Data data;
  for (std::size_t j = 0; j <= 5; ++j)
    for (double t : {.3, 1., 2.5, 4., 6.}) {
      const auto seq = cpmg(t, j);
      auto row = bands(seq, std::array{.4, 1., 2., 5.});
      row.insert(row.begin(), white(seq));
      Datum r{row, 0, .04, .85, -.04};
      r.measured = predict(r, truth);
      data.push_back(r);
    }
  FitOptions opt;
  opt.initial = {.2, .6, .2, .1};
  const auto fit = reconstruct(data, opt);
  s.require("multiband positive fit", fit.converged() && fit.iterations > 1);
  for (std::size_t i = 0; i < truth.size(); ++i)
    s.check("recovered band power", fit.power[i] - truth[i], 3e-8);
  s.check("exact fit chi-square", fit.chi_square, 5e-14);
  const auto info = Information(data, fit.power);
  s.require("full resolution", info.rank() == 4);
  const Vector target{.1, 1., -.2, 2.};
  auto contrast = info.contrast(target);
  s.require("signed linear combination", contrast.has_value());
  if (contrast) {
    double var = 0;
    for (std::size_t i = 0; i < data.size(); ++i)
      var += std::pow(contrast->weights[i] * data[i].uncertainty, 2);
    s.check("weights reproduce standard error", contrast->standard_error - std::sqrt(var), 3e-14);
    for (std::size_t j = 0; j < 4; ++j) {
      double projection = 0;
      for (std::size_t i = 0; i < data.size(); ++i) {
        const auto& row = data[i];
        projection -= contrast->weights[i] * (predict(row, fit.power) - row.offset) * row.response[j];
      }
      s.check("weight times calibration Jacobian", projection - target[j], 5e-13);
    }
  }
  if (contrast) {
    Vector shape;
    for (const auto& r : data)
      shape.push_back(r.response[1]);
    s.check("calibrated leakage on a model column", leakage(*contrast, data, fit.power, shape) - target[1], 5e-14);
    shape.clear();
    for (std::size_t j = 0; j <= 5; ++j)
      for (double t : {.3, 1., 2.5, 4., 6.})
        shape.push_back(line(cpmg(t, j), 6.8));
    const double response = leakage(*contrast, data, fit.power, shape);
    // Direct perturbation by a weak narrow line above all modeled bands.
    double finite_difference = 0;
    const double eps = 1e-6;
    for (std::size_t i = 0; i < data.size(); ++i) {
      const double base = predict(data[i], fit.power) - data[i].offset;
      finite_difference += contrast->weights[i] * base * std::expm1(-eps * shape[i]) / eps;
    }
    s.check("out-of-band bias from a hidden line", response - finite_difference, 1e-5);
    s.require("finite filters have leakage", std::abs(response) > 1e-3);
  }
  auto attenuated = data;
  for (auto& row : attenuated)
    row.visibility *= .5;
  const auto less = Information(attenuated, fit.power).contrast(target);
  if (contrast && less)
    s.check("halving visibility doubles standard error", less->standard_error / contrast->standard_error - 2, 1e-13);
  else
    s.require("nonzero visibility preserves rank", false);
}

void identifiable(Suite& s) {
  // Duplicate band shapes. A positive solution exists, only the sum is identified.
  const Data tied{{{1., 1.}, std::exp(-.8), .1}, {{2., 2.}, std::exp(-1.6), .2}};
  const Vector sum{1., 1.}, diff{1., -1.};
  FitOptions opts;
  opts.penalty = {{2, -2}};
  opts.initial = {.7, .05};
  const auto fit = reconstruct(tied, opts);
  s.require("regularized fit converges", fit.converged());
  s.check("symmetry from smoothing", fit.power[0] - .4, 1e-8);
  s.check("penalty norm", fit.penalty_square, 1e-15);
  const Information info(tied, fit.power);
  s.require("penalty does not create information",
            info.rank() == 1 && !info.contrast(diff) && !info.contrast(Vector{1, 0}));
  const auto c = info.contrast(sum);
  s.require("sum seen despite rank deficiency", c.has_value());
  if (c) s.check("sum standard error", c->standard_error - .1 / std::sqrt(std::exp(-1.6) + std::exp(-3.2)), 3e-9);
  const auto proposal = info.forecast({{2, 1}, 0, .1});
  s.require("new probe resolves missing contrast", proposal.adds_direction && !proposal.log_information_ratio);
  const Information one(std::span<const Datum>(tied.data(), 1), fit.power);
  const auto duplicate = one.forecast(tied.front());
  s.require("repeat adds precision only", !duplicate.adds_direction && duplicate.log_information_ratio.has_value());
  if (duplicate.log_information_ratio)
    s.check("doubling Fisher eigenvalue", *duplicate.log_information_ratio - std::log(2.), 1e-14);
  const auto calibrated = one.forecast({{1, 1}, 100, .1, .5});
  if (calibrated.log_information_ratio)
    s.check("gain for lower visibility", *calibrated.log_information_ratio - std::log(1.25), 1e-14);
  else
    s.require("same direction after calibration", false);
  const Data blind{{{0., 0.}, 1., .1}};
  const Information none(blind, fit.power);
  s.require("zero signal rank", none.rank() == 0 && !none.contrast(sum));
  s.require("zero functional always known", none.contrast(Vector{0., 0.})->standard_error == 0);
  s.require("blind rank can grow", none.forecast(tied.front()).adds_direction);
  auto near = tied;
  near[1].response[0] += 1e-8;
  s.require("rank relative to chosen tolerance",
            Information(near, fit.power, 1e-6).rank() == 1 && Information(near, fit.power, 1e-12).rank() == 2);
  const Data wide{{{1., 2., 1.}, 0, .1}};
  const Information sparse(wide, Vector{.1, .3, .1});
  s.require("underdetermined pivot permutation",
            sparse.contrast(Vector{.5, 1., .5}) && !sparse.contrast(Vector{1., 2., 0.}));
}

void regularization(Suite& s) {
  // Pick observed data so the exact KKT point is (.2,0) with unequal positive penalty.
  const double x = .2, w = std::exp(-x), a = .5;
  const Data data{{{1., 0.}, w - a * a * x / w, 1.}, {{0., 1.}, 1.3, 1.}};
  FitOptions opts;
  opts.penalty = {{a, -a}};
  const auto fit = reconstruct(data, opts);
  s.require("constrained roughness fit", fit.converged() && fit.power[1] == 0);
  s.check("known penalized optimum", fit.power[0] - x, 2e-7);
  s.check("nonzero squared regularization", fit.penalty_square - a * a * x * x, 2e-8);
  auto scaled = data;
  for (auto& row : scaled)
    row.response[0] *= 1e8;
  opts.penalty[0][0] *= 1e8;
  const auto converted = reconstruct(scaled, opts);
  s.require("units conversion still converged", converted.converged());
  s.check("damped steps scale with parameter units", converted.power[0] * 1e8 - fit.power[0], 1e-14);
}

void invalid(Suite& s) {
  const Data data{{{1}, .5, .1}};
  const Vector x{.1};
  const auto information = Information(data, x);
  rejects(s, "empty data", [] { reconstruct({}); });
  rejects(s, "inconsistent design", [] { reconstruct(Data{{{1}, .3, .02}, {{2, 1}, .3, .02}}); });
  rejects(s, "zero uncertainty", [] { reconstruct(Data{{{1}, 1, 0}}); });
  rejects(s, "non-finite measurement", [] { reconstruct(Data{{{1}, nan_value, .1}}); });
  rejects(s, "negative response", [] { reconstruct(Data{{{-1}, .5, .1}}); });
  rejects(s, "negative spectral power", [&] { predict(data[0], Vector{-1}); });
  rejects(s, "invalid calibration", [&] { predict({{1}, .1, .1, nan_value}, x); });
  rejects(s, "rank tolerance", [&] { Information bad(data, x, 1); });
  rejects(s, "contrast length", [&] { information.contrast(Vector{1., 0.}); });
  rejects(s, "contrast non-finite", [&] { information.contrast(Vector{nan_value}); });
  rejects(s, "leakage response mismatch", [&] { leakage(*information.contrast(x), data, x, {}); });
  rejects(s, "incompatible proposal", [&] { information.forecast({{1, 2}, 1, .1}); });
  rejects(s, "penalty width", [&] {
    FitOptions o;
    o.penalty = {{1, -1}};
    reconstruct(data, o);
  });
  rejects(s, "non-finite penalty", [&] {
    FitOptions o;
    o.penalty = {{nan_value}};
    reconstruct(data, o);
  });
  rejects(s, "initial dimension", [&] {
    FitOptions o;
    o.initial = {.1, .2};
    reconstruct(data, o);
  });
  rejects(s, "invalid tolerance", [&] {
    FitOptions o;
    o.tolerance = 0;
    reconstruct(data, o);
  });
  rejects<std::overflow_error>(s, "unrepresentable response", [&] { predict({{1e300}, .3, .1}, Vector{1e300}); });
}
} // namespace

int main() {
  Suite s;
  readout(s);
  recovery(s);
  identifiable(s);
  regularization(s);
  invalid(s);
  return s.done();
}
