// Finite-shot confidence bounds and validation of an independently
// selected discrimination experiment. Input-first trace-one Choi states.
#pragma once
#include <physis/quantum/divisibility_probes.hpp>
#include <physis/quantum/tomography_fit.hpp>
#include <cstdint>

namespace physis::quantum::divisibility {

struct Snapshot {
  Channel point;
  double radius = 0; // half-diamond radius, simultaneous when comparing selected pairs
};

inline void validate(const Snapshot& x) {
  if (!(x.radius >= 0 && x.radius <= 1)) throw std::invalid_argument("divisibility: invalid channel error radius");
}
inline Interval propagate(Interval distance, double early_radius, double late_radius) {
  if (!(distance.lower >= 0 && distance.lower <= distance.upper && distance.upper <= 1 && early_radius >= 0 &&
        early_radius <= 1 && late_radius >= 0 && late_radius <= 1))
    throw std::invalid_argument("divisibility: invalid distance or radius");
  double r = early_radius + late_radius;
  return {std::max(0., distance.lower - r), std::min(1., distance.upper + r)};
}

struct Reconstruction {
  Snapshot estimate;
  Operator raw;
  double frobenius_radius; // before physical projection
  double projection_error; // bound on deviation from the exact nearest point
  std::size_t contrasts;
};

// Recover all Hilbert-Schmidt coordinates in the affine channel space.
// The center and the basis are fixed independently of the counts.
// Allocate alpha over all coordinates and all declared snapshots.
inline Reconstruction reconstruct(const tomography::Experiment& data, double alpha = .05, std::size_t snapshots = 1,
                                  tomography::ProjectionOptions options = {}) {
  auto& space = data.space();
  if (!space.initial_input() || space.slots() || !(alpha > 0 && alpha < 1) || !snapshots)
    throw std::invalid_argument("divisibility: need channel tomography and a confidence budget");
  const auto d = space.dimension(), count = space.parameters();
  if (count && snapshots > std::numeric_limits<std::size_t>::max() / count)
    throw std::length_error("divisibility: too many simultaneous contrasts");
  auto raw = space.center();
  if (!count) return {{Channel(d, raw), 0}, raw, 0, 0, 0};
  tomography::Information info(data);
  if (!info.complete()) throw std::invalid_argument("divisibility: incomplete channel tomography");
  auto traceless = detail::traceless(d);
  double radius = 0;
  for (auto& x : open::detail::hermitian_basis(d))
    for (auto& y : traceless) {
      auto basis = kron(x, y);
      auto contrast = info.contrast(basis, alpha, snapshots * count);
      if (!contrast.interval) throw std::runtime_error("divisibility: unresolved channel direction");
      auto [value, error] = *contrast.interval;
      open::detail::add(raw, value - contrast.reference_value, basis);
      radius = std::hypot(radius, error);
    }
  auto p = tomography::physical_projection(space, raw, options);
  if (!p.converged) throw std::runtime_error("divisibility: physical projection did not converge");
  // Projection onto a convex set is nonexpansive. Strong convexity
  // controls error in the projected point by sqrt(2*objective gap).
  auto extra = std::sqrt(2. * p.gap);
  auto half = std::min(1., .5 * d * std::sqrt(double(d)) * (radius + extra));
  return {{Channel(d, std::move(p.estimate)), half}, std::move(raw), radius, extra, count};
}

struct Validation {
  double frequency;
  double probability_lower;
  double postprocessing_cap;
  double distance_lower;
};

// One-sided Bernoulli KL inversion. The probe must be fixed before
// collecting these trials. alpha pays for the holdout tests only.
inline Validation validate_probe(const Snapshot& early, const Probe& probe, std::uint64_t successes, std::uint64_t shots,
                                 double alpha = .05, std::size_t comparisons = 1, double readout_bias = 0) {
  validate(early);
  if (!verify(early.point, probe) || !shots || shots > tomography::detail::max_shots || successes > shots ||
      !(alpha > 0 && alpha < 1) || !comparisons || !(readout_bias >= 0 && readout_bias <= 1))
    throw std::invalid_argument("divisibility: invalid held-out probe or counts");
  const long double p = static_cast<long double>(successes) / shots;
  const long double budget =
      (std::log(static_cast<long double>(comparisons)) - std::log(static_cast<long double>(alpha))) / shots;
  long double lo = 0, hi = p;
  if (successes == shots)
    lo = std::exp(-budget);
  else if (successes)
    for (int i = 0; i < 80; ++i) {
      auto q = (lo + hi) / 2;
      auto kl = p * (std::log(p) - std::log(q)) + (1 - p) * (std::log1p(-p) - std::log1p(-q));
      if (kl > budget)
        lo = q;
      else
        hi = q;
    }
  double lower = std::max(0., double(lo) - readout_bias);
  double cap = std::min(1., probe.cap() + early.radius);
  return {double(p), lower, cap, std::max(0., lower - cap)};
}

struct Window {
  std::size_t begin, end;
  Interval model;    // numerical interval at the fitted channels
  Interval possible; // includes both measurement radii
  bool converged;
};
struct Profile {
  std::vector<Window> windows;
  std::vector<std::size_t> partition; // indices into windows, in time order
  Interval accumulated;               // sum of adjacent half-diamond distances
  std::size_t unresolved;
};

// Long windows cannot exceed the sum of shorter windows spanning
// them. Use a maximum-weight partition to avoid charging uncertainty
// at an uninformative intermediate observation.
inline Profile profile(std::span<const Snapshot> stages, Options options = {}) {
  const auto n = stages.size();
  if (n < 2) throw std::invalid_argument("divisibility: expected at least two observations");
  for (auto& s : stages) {
    validate(s);
    detail::common(stages.front().point, s.point);
  }
  Profile out{};
  std::vector<double> best(n);
  std::vector<std::size_t> back(n);
  for (std::size_t j = 1; j < n; ++j) {
    for (std::size_t i = 0; i < j; ++i) {
      auto a = compare(stages[i].point, stages[j].point, options);
      auto fitted = a.certificate.distance;
      auto possible = propagate(fitted, stages[i].radius, stages[j].radius);
      if (!a.converged) ++out.unresolved;
      if (!i || best[i] + possible.lower > best[j]) {
        back[j] = out.windows.size();
        best[j] = best[i] + possible.lower;
      }
      if (i + 1 == j) out.accumulated.upper += possible.upper;
      out.windows.push_back({i, j, fitted, possible, a.converged});
    }
  }
  out.accumulated.lower = best.back();
  for (std::size_t j = n - 1; j > 0; j = out.windows[back[j]].begin)
    out.partition.push_back(back[j]);
  std::reverse(out.partition.begin(), out.partition.end());
  return out;
}
} // namespace physis::quantum::divisibility
