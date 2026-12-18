// Finite-shot inference for small, calibrated quantum experiments.
#pragma once
#include <physis/quantum/tomography.hpp>
#include <calx/linalg/qr.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::quantum::tomography {

struct Setting {
  Effects effects;
  Counts counts;
};

namespace detail {
constexpr std::uint64_t max_shots = std::uint64_t{1} << 53;
inline std::uint64_t total(std::span<const std::uint64_t> counts) {
  std::uint64_t n = 0;
  for (auto k : counts) {
    if (k > max_shots - n) throw std::length_error("tomography: count exceeds exact double integer range");
    n += k;
  }
  if (!n) throw std::invalid_argument("tomography: no shots");
  return n;
}
} // namespace detail

class Experiment {
  Space space_;
  std::vector<Setting> settings_;
  std::uint64_t shots_ = 0;
  std::size_t outcomes_ = 0;

public:
  Experiment(Space space, std::vector<Setting> settings) : space_(space), settings_(std::move(settings)) {
    for (const auto& s : settings_) {
      if (s.counts.size() != s.effects.size()) throw std::invalid_argument("tomography: need a count for every outcome");
      const auto n = detail::total(s.counts);
      if (n > detail::max_shots - shots_) throw std::length_error("tomography: too many shots");
      shots_ += n;
      outcomes_ += s.effects.size();
      validate_tester(space_, s.effects);
      for (std::size_t j = 0; j < s.effects.size(); ++j)
        if (s.counts[j] && !(trace(s.effects[j]).real() > 0))
          throw std::invalid_argument("tomography: impossible positive count");
    }
    if (!shots_) throw std::invalid_argument("tomography: empty experiment");
  }
  const Space& space() const { return space_; }
  const std::vector<Setting>& settings() const { return settings_; }
  std::uint64_t shots() const { return shots_; }
  std::size_t outcomes() const { return outcomes_; }
};

namespace detail {
// Half the multinomial deviance per shot. Excluding empty cells from
// log p preserves the exact objective, even on the boundary.
inline double loss(const Experiment& data, const Operator& x, Operator* gradient = nullptr) {
  long double sum = 0;
  for (const auto& s : data.settings()) {
    const double n = total(s.counts);
    for (std::size_t j = 0; j < s.counts.size(); ++j) {
      const double count = s.counts[j];
      if (count == 0) continue;
      const auto& e = s.effects[j];
      const double p = inner(x, e);
      if (!(p > 0)) return std::numeric_limits<double>::infinity();
      sum += count * (std::log(count / n) - std::log(p));
      if (gradient) add(*gradient, -(count / data.shots()) / p, e);
    }
  }
  return static_cast<double>(sum / data.shots());
}

inline std::vector<double> coordinates(const Operator& h) {
  std::vector<double> v;
  v.reserve(h.a.size());
  for (std::size_t i = 0; i < h.n; ++i) {
    v.push_back(h(i, i).real());
    for (std::size_t j = 0; j < i; ++j) {
      v.push_back(std::sqrt(2.) * h(i, j).real());
      v.push_back(std::sqrt(2.) * h(i, j).imag());
    }
  }
  return v;
}
} // namespace detail

inline double deviance(const Experiment& data, const Operator& x) {
  data.space().validate(x);
  return 2 * data.shots() * detail::loss(data, x);
}

struct Interval {
  double estimate; // linear estimator, may be outside the physical range
  double radius;
};

struct Contrast {
  double reference_value;
  double unresolved_norm; // residual in the pivoted linear system for this contrast
  std::optional<double> standard_error;
  std::optional<Interval> interval;
};

// Factor the square root of expected Fisher information, not its Gram
// matrix. The local model is the affine hull at a full-rank reference.
// This intentionally refuses boundary standard errors.
class Information {
  Space space_;
  Operator point_;
  calx::linalg::Qr qr_;
  double threshold_;
  struct Cell {
    double total, frequency_error, scaling;
    bool last;
  };
  std::vector<Cell> cells_;

public:
  Information(const Experiment& data, Operator reference, double threshold = 1.e-10)
      : space_(data.space()), point_(std::move(reference)), threshold_(threshold) {
    open::detail::tolerance(threshold);
    space_.validate(point_);
    if (detail::eigen(point_).values.front() <= detail::tol)
      throw std::invalid_argument("tomography: information requires an interior reference");
    const auto cols = point_.a.size();
    if (data.outcomes() > std::vector<double>().max_size() / cols)
      throw std::length_error("tomography: information matrix too large");
    calx::linalg::Rectangular design(data.outcomes(), cols);
    std::size_t row = 0;
    for (const auto& s : data.settings()) {
      const double n = detail::total(s.counts);
      for (std::size_t j = 0; j < s.effects.size(); ++j) {
        const auto& e = s.effects[j];
        const double p = detail::inner(e, point_);
        cells_.push_back({n, s.counts[j] / n - p, 0., j + 1 == s.effects.size()});
        auto tangent = space_.tangent(e);
        if (detail::norm(tangent) > 64 * std::numeric_limits<double>::epsilon() * detail::norm(e)) {
          if (!(p > 0)) throw std::range_error("tomography: zero likelihood at interior point");
          cells_.back().scaling = std::sqrt(n) / std::sqrt(p);
          if (!std::isfinite(cells_.back().scaling)) throw std::range_error("tomography: unrepresentable scaling");
          const auto v = detail::coordinates(tangent);
          for (std::size_t k = 0; k < cols; ++k) {
            design(row, k) = v[k] * cells_.back().scaling;
            if (!std::isfinite(design(row, k))) throw std::range_error("tomography: unrepresentable information");
          }
        }
        ++row;
      }
    }
    qr_ = calx::linalg::qr(std::move(design), true, threshold);
  }
  explicit Information(const Experiment& data) : Information(data, data.space().center()) {}
  std::size_t rank() const { return qr_.rank; }
  std::size_t parameters() const { return space_.parameters(); }
  bool complete() const { return rank() == parameters(); }

  // A functional with gradient v is estimable iff P^T v lies in range(R^T)
  // for the pivoted design D P = Q R. The minimum-norm weights give the
  // regular local standard error for the supplied allocation of shots.
  // The interval additionally requires a reference and a family of
  // contrasts fixed independently of the shots used to estimate them.
  Contrast contrast(const Operator& h, double alpha = .05, std::size_t comparisons = 1) const {
    if (!(alpha > 0 && alpha < 1) || !comparisons) throw std::invalid_argument("tomography: invalid contrast confidence");
    detail::check(h, space_.order());
    if (detail::norm(h - dagger(h)) > detail::tol * detail::norm(h))
      throw std::invalid_argument("tomography: non-Hermitian observable");
    const auto gradient = space_.tangent(h);
    const auto v = detail::coordinates(gradient);
    std::vector<double> b(rank());
    for (std::size_t i = 0; i < rank(); ++i)
      b[i] = v[qr_.permutation[i]];
    const auto w = calx::linalg::solve_upper_transpose(calx::linalg::r_factor(qr_), b);
    double residual = 0, se = 0;
    for (const auto t : w)
      se = std::hypot(se, t);
    for (std::size_t j = 0; j < v.size(); ++j) {
      double r = v[qr_.permutation[j]];
      for (std::size_t i = 0; i < std::min(j + 1, rank()); ++i)
        r -= qr_.factors(i, j) * w[i];
      residual = std::hypot(residual, r);
    }
    Contrast out{detail::inner(h, point_), residual, {}, {}};
    const double roundoff = 64 * std::numeric_limits<double>::epsilon() * detail::norm(h);
    if (residual > threshold_ * detail::norm(gradient) + roundoff) return out;
    out.standard_error = se;
    // D^T z = v. For each setting use the range across outcomes, since
    // multinomial counts in the same setting are dependent.
    auto weights = w;
    weights.resize(cells_.size());
    weights = calx::linalg::apply_q(qr_, weights);
    double estimate = out.reference_value, range = 0, lo = 0, hi = 0;
    bool first = true;
    for (std::size_t i = 0; i < cells_.size(); i++) {
      const auto& c = cells_[i];
      const double coeff = weights[i] * c.scaling;
      estimate += coeff * c.frequency_error;
      lo = first ? coeff : std::min(lo, coeff);
      hi = first ? coeff : std::max(hi, coeff);
      if (c.last) range = std::hypot(range, (hi - lo) / std::sqrt(c.total));
      first = c.last;
    }
    // Frobenius diameter of trace-one positive operators is sqrt(2).
    const double radius =
        std::sqrt(.5 * (std::log(2. * comparisons) - std::log(alpha))) * range + std::sqrt(2.) * residual;
    if (!std::isfinite(estimate) || !std::isfinite(radius) || !std::isfinite(se))
      throw std::range_error("tomography: unrepresentable contrast");
    out.interval = Interval{estimate, radius};
    return out;
  }
};

struct FitOptions {
  double tolerance = 1.e-7; // objective gap per shot, natural log units
  std::size_t iterations = 2000;
  double initial_step = 1.;
  std::size_t backtracks = 45;
  ProjectionOptions projection{2.e-14, 2000};
};

enum class Stop { optimal, iterations, projection, line_search };

struct Fit {
  Operator estimate;
  double deviance;
  double gap; // upper bound on excess negative log likelihood per shot
  std::size_t steps;
  std::size_t projection_iterations;
  Stop stop;
  bool converged() const { return stop == Stop::optimal; }
};

// Monotone projected descent with adaptive Barzilai-Borwein steps and
// Armijo backtracking. At any feasible X, a causal normal V changes no
// directional derivatives. Thus <G+V,X>-lambda_min(G+V) bounds suboptimality.
// Use the normal from the inner projection for a sharp boundary certificate.
inline Fit fit(const Experiment& data, FitOptions options = {}) {
  open::detail::tolerance(options.tolerance);
  if (!options.iterations || !options.backtracks || !(options.initial_step > 0) || !std::isfinite(options.initial_step))
    throw std::invalid_argument("tomography: invalid optimization budget or step");
  const auto& space = data.space();
  auto x = space.center();
  double step = options.initial_step;
  std::size_t projection_iterations = 0;
  Operator prev_g, prev_delta;
  for (std::size_t k = 0;; ++k) {
    Operator g(x.n);
    const auto value = detail::loss(data, x, &g);
    if (!std::isfinite(value)) throw std::range_error("tomography: nonfinite likelihood");
    g = space.tangent(g);
    if (k) {
      const auto curvature = detail::inner(prev_delta, g - prev_g);
      const auto size = detail::inner(prev_delta, prev_delta);
      step = curvature > 0 ? std::clamp(size / curvature, .2 * step, 5 * step) : 1.5 * step;
    }
    double gap = std::numeric_limits<double>::infinity();
    auto result = [&](Stop reason) {
      return Fit{std::move(x), 2 * data.shots() * value, gap, k, projection_iterations, reason};
    };
    bool accepted = false, projected = false;
    for (std::size_t trial = 0; trial < options.backtracks; ++trial, step *= .5) {
      if (!(step > 0) || !std::isfinite(1. / step)) break;
      auto proj = physical_projection(space, x - step * g, options.projection);
      projection_iterations += proj.iterations;
      if (!proj.converged) continue;
      projected = true;
      const auto h = g + (1. / step) * proj.normal;
      gap = std::min(gap, detail::objective_bound(h, x));
      if (gap <= options.tolerance) return result(Stop::optimal);
      if (k == options.iterations) return result(Stop::iterations);
      auto delta = proj.estimate - x;
      const auto slope = detail::inner(g, delta);
      if (slope < 0) {
        double rate = 1.;
        for (; trial < options.backtracks; ++trial, rate *= .5) {
          auto next = x + rate * delta;
          if (detail::loss(data, next) <= value + 1.e-4 * rate * slope) {
            prev_delta = rate * delta;
            prev_g = std::move(g);
            x = std::move(next);
            step *= rate;
            accepted = true;
            break;
          }
        }
        break;
      }
    }
    if (!accepted) return result(projected ? Stop::line_search : Stop::projection);
  }
}

// Difference in final binary success probabilities conditional on two
// histories with the SAME post-break state and downstream controls.
// The bound assumes independent trials, conditioning on the row totals.
struct BreakContrast {
  double difference;
  double radius;
  double absolute_lower; // simultaneous (1-alpha) lower bound
};
inline BreakContrast break_contrast(std::span<const std::uint64_t> table, double alpha = .05,
                                    std::size_t comparisons = 1) {
  if (table.size() != 4 || !(alpha > 0 && alpha < 1) || !comparisons)
    throw std::invalid_argument("tomography: expected two binary rows, confidence and comparison count");
  const double a = detail::total(table.first(2)), b = detail::total(table.last(2));
  const double diff = table[0] / a - table[2] / b;
  // Hoeffding for the weighted sum of two independent Bernoulli averages;
  // union bound over the family. No asymptotic approximation or fitted model.
  const double radius = std::sqrt(.5 * (1 / a + 1 / b) * (std::log(2. * comparisons) - std::log(alpha)));
  return {diff, radius, std::max(0., std::abs(diff) - radius)};
}

} // namespace physis::quantum::tomography
