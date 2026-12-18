// Finite windows under a time-independent Doob proposal. The driven
// process is generally biased at the endpoints. Account for the initial
// normalization and terminal effect in both matrix and path calculations.
#pragma once

#include "rare.hpp"
#include <optional>

namespace physis::quantum::open::rare {

struct Window {
  double log_mgf; // log E exp(field . totals)
  Operator final; // normalized exponentially weighted terminal state
};

inline Window window(const Driven& driven, const Operator& initial, double time) {
  detail::duration(time);
  detail::state(driven.model(), initial);
  if (time == 0) return {0., initial};
  const auto& gauge = driven.gauge();
  const auto& inv = driven.inverse_gauge();
  auto state = gauge * initial * gauge;
  const auto map = detail::superoperator(driven.model(), {}, false);
  state.a = detail::act(detail::propagate(map, time, initial.n), state.a);
  state = inv * state * inv;
  const double mass = impl::finite(trace(state).real());
  if (!(mass > 0)) throw std::domain_error("rare: invalid finite-time endpoint normalization");
  state = (1 / mass) * state;
  detail::state(driven.model(), state);
  return {impl::finite(std::fma(time, driven.theta(), std::log(mass))), std::move(state)};
}

struct Path {
  JumpPath driven;
  // For each physical jump, the index into its report list, or a miss.
  std::vector<std::optional<std::size_t>> reports;
  std::vector<Vector> background_times; // one sorted list per background
  Vector totals;
  std::vector<Complex> original_final;
  double log_weight; // log dP_original/dP_driven
};

inline Path sample(const Driven& biased, std::vector<Complex> initial, double time, calx::random::Stream& rng,
                   double tolerance = 1e-11, std::size_t max_events = 100000) {
  detail::duration(time);
  if (initial.size() != biased.model().n) throw std::invalid_argument("rare: incompatible ket");
  detail::normalize(initial);
  auto prepared = detail::act(biased.gauge(), initial);
  const auto norm0 = detail::squared(prepared);
  Path path;
  path.driven = event_path(biased.model(), std::move(prepared), time, rng, tolerance, max_events);
  const auto& detector = biased.detector();
  path.totals.resize(detector.outputs);
  for (const auto& jump : path.driven.jumps) {
    const auto& channel = detector.jumps[jump.channel];
    double u = std::min(rng.uniform(), std::nextafter(1., 0.));
    std::optional<std::size_t> observed;
    for (std::size_t j = 0; j < channel.size(); ++j) {
      u -= channel[j].probability;
      if (u < 0) {
        observed = j;
        currents::impl::add(path.totals, 1., channel[j].increments);
        break;
      }
    }
    path.reports.push_back(observed);
  }
  std::size_t count = path.driven.jumps.size();
  for (const auto& source : detector.background) {
    auto& times = path.background_times.emplace_back();
    if (!source.rate) continue;
    double t = 0;
    while (t < time) {
      const double u = std::min(rng.uniform(), std::nextafter(1., 0.));
      const double next = t - std::log(u) / source.rate;
      if (next >= time) break;
      if (!(next > t)) throw std::range_error("rare: unresolved background arrival");
      if (count >= max_events) throw std::runtime_error("rare: background event budget exceeded");
      ++count;
      times.push_back(next);
      currents::impl::add(path.totals, 1., source.increments);
      t = next;
    }
  }
  path.original_final = detail::act(biased.inverse_gauge(), path.driven.states.back());
  const double end = detail::squared(path.original_final);
  detail::normalize(path.original_final);
  path.log_weight = impl::finite(std::fma(time, biased.theta(), -impl::dot(biased.field(), path.totals)) +
                                 std::log(norm0) + std::log(end));
  return path;
}

struct Hit {
  double log_weight;
  bool event;
};

struct Estimate {
  std::size_t trials = 0, hits = 0;
  double log_mean_weight = 0, effective_paths = 0, effective_hits = 0;
  // Absent if no trajectory hit. No zero-uncertainty claim from no hits.
  std::optional<double> log_probability, relative_standard_error;
};

namespace impl {
struct LogSum {
  double top = -std::numeric_limits<double>::infinity();
  long double sum = 0, squares = 0;
  void add(double x) {
    if (!std::isfinite(x)) throw std::invalid_argument("rare: invalid log weight");
    if (x > top) {
      const auto ratio = std::exp(static_cast<long double>(top) - x);
      sum *= ratio;
      squares *= ratio * ratio;
      top = x;
    }
    const auto w = std::exp(static_cast<long double>(x) - top);
    sum += w;
    squares += w * w;
  }
  double effective() const { return static_cast<double>(sum * sum / squares); }
  double log_mean(std::size_t n) const { return finite(top + static_cast<double>(std::log(sum / n))); }
};
} // namespace impl

// Ordinary importance sampling, without division by the random sum of
// all weights. The Monte Carlo standard error assumes independent paths.
inline Estimate estimate(std::span<const Hit> paths) {
  if (paths.size() < 2) throw std::invalid_argument("rare: need multiple independent paths");
  impl::LogSum all, hits;
  Estimate result;
  result.trials = paths.size();
  for (auto p : paths) {
    all.add(p.log_weight);
    if (p.event) {
      hits.add(p.log_weight);
      ++result.hits;
    }
  }
  result.log_mean_weight = all.log_mean(paths.size());
  result.effective_paths = all.effective();
  if (result.hits) {
    result.effective_hits = hits.effective();
    result.log_probability = hits.log_mean(paths.size());
    const auto variance = (paths.size() * hits.squares / (hits.sum * hits.sum) - 1) / (paths.size() - 1);
    result.relative_standard_error = std::sqrt(std::max(0., static_cast<double>(variance)));
  }
  return result;
}
} // namespace physis::quantum::open::rare
