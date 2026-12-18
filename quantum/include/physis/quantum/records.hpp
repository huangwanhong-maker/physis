// Finite-dimensional quantum instruments, inference on sequential records and finite-time biased ensembles.
// Row-major Liouville matrices, unnormalized outcome maps and hbar = 1. See records.md.
#pragma once

#include <physis/quantum/counting.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::quantum::records {

using Index = std::size_t;
using Outcomes = std::vector<Index>;
using Scores = std::vector<std::vector<double>>;

namespace detail {
namespace op = open::detail;
constexpr double tol = 2e-10;

inline void state(const Operator& rho, Index d) {
  op::check(rho, d);
  if (!(std::abs(trace(rho) - 1.) <= tol && op::norm(rho - dagger(rho)) <= tol && op::eigen(rho).values.front() >= -tol))
    throw std::invalid_argument("records needs a normalized positive density matrix");
}

inline Operator sandwich(const Operator& k) {
  auto conjugate = k;
  for (auto& v : conjugate.a)
    v = std::conj(v);
  return kron(k, conjugate);
}

inline Operator act(const Operator& map, const Operator& rho) {
  Operator y;
  y.n = rho.n;
  y.a = op::act(map, rho.a);
  op::check(y, y.n);
  return y;
}

inline Operator adjoint(const Operator& map, const Operator& effect) {
  Operator y(effect.n);
  for (Index i = 0; i < map.n; ++i)
    for (Index j = 0; j < map.n; ++j)
      y.a[j] += std::conj(map(i, j)) * effect.a[i];
  op::check(y, y.n);
  return y;
}

// Validate CP for each map separately. A small branch should not inherit an absolute error allowance
// from the dominant outcome.
inline bool positive(const Operator& x) {
  const double scale = op::norm(x);
  return scale == 0 || (op::norm(x - dagger(x)) <= tol * scale && op::eigen(x).values.front() >= -tol * scale);
}

inline bool cp(const Operator& map, Index d) {
  Operator j(map.n);
  for (Index i = 0; i < d; ++i)
    for (Index k = 0; k < d; ++k)
      for (Index a = 0; a < d; ++a)
        for (Index b = 0; b < d; ++b)
          j(i * d + a, k * d + b) = map(a * d + b, i * d + k);
  return positive(j);
}

inline double mass(const Operator& x) {
  const auto z = trace(x);
  if (!(std::isfinite(z.real()) && z.real() >= -tol && std::abs(z.imag()) <= tol * (1 + std::abs(z.real()))))
    throw std::runtime_error("invalid branch probability or effect trace");
  return std::max(z.real(), 0.);
}

// No projection onto the positive cone. Only remove roundoff in the anti-Hermitian part after validation.
inline Operator normalized(Operator x, double p) {
  if (!(p > 0 && std::isfinite(p))) throw std::domain_error("records cannot condition on zero weight");
  for (auto& z : x.a)
    z /= p;
  state(x, x.n);
  return .5 * (x + dagger(x));
}

inline Operator centered(const Lindbladian& model) {
  return model.hamiltonian - model.hamiltonian(0, 0).real() * Operator::identity(model.n);
}

// An exactly forbidden count sector can appear as a tiny indefinite matrix after cancellation in an
// arbitrary basis. Bound its reachable Hilbert subspace independently of the exponential. After each
// detected jump, close the range under no-jump evolution and every possible hidden jump.
inline Index first_forbidden(const Lindbladian& model, std::span<const double> efficiencies, Index cap) {
  using Ket = std::vector<Complex>;
  using Space = std::vector<Ket>;
  const Index d = model.n;
  auto drift = Complex(0, -1) * centered(model);
  for (const auto& jump : model.jumps)
    drift = drift - .5 * (dagger(jump) * jump);
  drift = op::remove_scalar(drift);
  const auto eta = [&](Index j) { return efficiencies.empty() ? 1. : efficiencies[j]; };
  const auto extend = [&](Space& basis, const Operator& a, const Ket& v) {
    if (basis.size() == d) return;
    auto w = op::act(a, v);
    for (int pass = 0; pass < 2; ++pass)
      for (const auto& u : basis) {
        Complex proj = 0;
        for (Index i = 0; i < d; ++i)
          proj += std::conj(u[i]) * w[i];
        for (Index i = 0; i < d; ++i)
          w[i] -= proj * u[i];
      }
    double residual = 0;
    for (auto z : w)
      residual = std::hypot(residual, std::abs(z));
    if (residual <= 32 * d * std::numeric_limits<double>::epsilon() * op::norm(a)) return;
    for (auto& z : w)
      z /= residual;
    basis.push_back(std::move(w));
  };
  Space support(d, Ket(d));
  for (Index i = 0; i < d; ++i)
    support[i][i] = 1.;
  for (Index k = 1; k <= cap; ++k) {
    Space next;
    next.reserve(d);
    for (Index j = 0; j < model.jumps.size(); ++j)
      if (eta(j) > 0)
        for (const auto& v : support)
          extend(next, model.jumps[j], v);
    if (next.empty()) return k;
    for (Index i = 0; i < next.size(); ++i) {
      extend(next, drift, next[i]);
      for (Index j = 0; j < model.jumps.size(); ++j)
        if (eta(j) < 1) extend(next, model.jumps[j], next[i]);
    }
    // These support spaces are nested. Equal dimension means the recurrence has reached a fixed point.
    if (next.size() >= support.size()) break;
    support = std::move(next);
  }
  return cap + 1;
}
} // namespace detail

// One completely positive map per reported outcome, including any unresolved alternatives. Their sum is
// trace preserving. Copies share immutable transfer matrices, including when repeating a step in a schedule.
class Instrument {
  struct Data {
    Index d;
    std::vector<Operator> maps;
    Operator total;
  };
  std::shared_ptr<const Data> data_;

public:
  Instrument(Index dimension, std::vector<Operator> maps) {
    if (maps.empty()) throw std::invalid_argument("an instrument needs an outcome");
    const Index m = open::detail::liouville_order(dimension);
    for (const auto& map : maps)
      open::detail::check(map, m);
    Operator total(m);
    for (const auto& map : maps) {
      if (!detail::cp(map, dimension)) throw std::invalid_argument("a record branch is not completely positive");
      open::detail::add(total, 1., map);
    }
    const auto identity = Operator::identity(dimension);
    if (open::detail::norm(detail::adjoint(total, identity) - identity) > detail::tol * std::sqrt(double(dimension)))
      throw std::invalid_argument("instrument is not trace preserving when outcomes are summed");
    data_ = std::make_shared<const Data>(Data{dimension, std::move(maps), std::move(total)});
  }
  Index dimension() const { return data_->d; }
  Index size() const { return data_->maps.size(); }
  const Operator& map(Index outcome) const { return data_->maps.at(outcome); }
  const Operator& total() const { return data_->total; }

  // Linear operations on arbitrary operators, without normalization.
  Operator apply(Index outcome, const Operator& x) const {
    open::detail::check(x, dimension());
    return detail::act(map(outcome), x);
  }
  Operator pullback(Index outcome, const Operator& x) const {
    open::detail::check(x, dimension());
    return detail::adjoint(map(outcome), x);
  }
  Operator average(const Operator& x) const {
    open::detail::check(x, dimension());
    return detail::act(total(), x);
  }
  std::vector<double> probabilities(const Operator& rho) const {
    detail::state(rho, dimension());
    std::vector<double> weights;
    for (const auto& m : data_->maps)
      weights.push_back(detail::mass(detail::act(m, rho)));
    return weights;
  }
};

using Schedule = std::vector<Instrument>;

inline Instrument from_kraus(const std::vector<std::vector<Operator>>& outcomes) {
  if (outcomes.empty() || outcomes.front().empty()) throw std::invalid_argument("missing Kraus operators");
  const auto d = outcomes.front().front().n;
  const auto m = open::detail::liouville_order(d);
  std::vector<Operator> maps;
  for (const auto& group : outcomes) {
    if (group.empty()) throw std::invalid_argument("missing Kraus operators for an outcome");
    for (const auto& k : group)
      open::detail::check(k, d);
    Operator map(m);
    for (const auto& k : group) {
      open::detail::add(map, 1., detail::sandwich(k));
    }
    maps.push_back(std::move(map));
  }
  return Instrument(d, std::move(maps));
}

// Classical report matrix p[observed][ideal]. Each column must be a probability distribution.
inline Instrument readout(const Instrument& ideal, const std::vector<std::vector<double>>& p) {
  std::vector<double> total(ideal.size());
  std::vector<Operator> maps;
  for (const auto& row : p) {
    if (row.size() != ideal.size()) throw std::invalid_argument("wrong readout matrix shape");
    Operator map(ideal.total().n);
    for (Index j = 0; j < row.size(); ++j) {
      if (!(row[j] >= 0 && row[j] <= 1)) throw std::invalid_argument("invalid report probability");
      total[j] += row[j];
      open::detail::add(map, row[j], ideal.map(j));
    }
    maps.push_back(std::move(map));
  }
  for (double sum : total)
    if (std::abs(sum - 1) > 1e-12) throw std::invalid_argument("readout probabilities must sum to one per ideal outcome");
  return Instrument(ideal.dimension(), std::move(maps));
}

inline Instrument feedback(const Instrument& measured, const std::vector<Operator>& unitaries) {
  if (unitaries.size() != measured.size())
    throw std::invalid_argument("one feedback operation per record symbol required");
  const auto id = Operator::identity(measured.dimension());
  std::vector<Operator> maps;
  for (Index j = 0; j < measured.size(); ++j) {
    const auto& u = unitaries[j];
    open::detail::check(u, id.n);
    if (open::detail::norm(dagger(u) * u - id) > detail::tol)
      throw std::invalid_argument("feedback requires a unitary for every outcome");
    maps.push_back(detail::sandwich(u) * measured.map(j));
  }
  return Instrument(id.n, std::move(maps));
}

// Finite classical control with register first and system second. In memory state a, use settings[a].
// Reporting y writes b=next[a][y]. Distinct old memory values are incoherent alternatives.
inline Instrument memory_control(const std::vector<Instrument>& settings, const std::vector<Outcomes>& next,
                                 Index map_entry_limit = Index{1} << 24) {
  const Index count = settings.size();
  if (!count || next.size() != count) throw std::invalid_argument("one transition row per controller state required");
  const Index d = settings.front().dimension(), outcomes = settings.front().size();
  if (d > std::numeric_limits<Index>::max() / count) throw std::length_error("controller dimension overflow");
  const Index size = d * count, order = open::detail::liouville_order(size);
  if (outcomes > map_entry_limit / order / order) throw std::length_error("controller exceeds the dense map entry limit");
  for (Index a = 0; a < count; ++a) {
    if (settings[a].dimension() != d || settings[a].size() != outcomes || next[a].size() != outcomes)
      throw std::invalid_argument("controller settings require common dimensions and outcome labels");
    for (Index b : next[a])
      if (b >= count) throw std::invalid_argument("unknown controller state");
  }
  std::vector<Operator> maps(outcomes, Operator(order));
  const auto slot = [&](Index memory, Index i) { return (memory * d + i / d) * size + memory * d + i % d; };
  for (Index a = 0; a < count; ++a)
    for (Index y = 0; y < outcomes; ++y) {
      const auto& map = settings[a].map(y);
      for (Index i = 0; i < map.n; ++i)
        for (Index j = 0; j < map.n; ++j)
          maps[y](slot(next[a][y], i), slot(a, j)) = map(i, j);
    }
  return Instrument(size, std::move(maps));
}

// One finite exposure at constant rates. The last label N is the exact tail n >= N. Recycling in this
// sector remains active. A dark event changes the counter without disturbing the system.
inline Instrument count_bins(const Lindbladian& model, double exposure, Index at_least,
                             std::span<const double> efficiencies = {}, double dark_rate = 0, Index order_limit = 1024) {
  namespace op = open::detail;
  op::model(model, 1e-11);
  op::detector(model, efficiencies);
  op::duration(exposure);
  if (!(dark_rate >= 0 && std::isfinite(dark_rate))) throw std::invalid_argument("invalid dark rate");
  if (!at_least || at_least == std::numeric_limits<Index>::max()) throw std::invalid_argument("invalid count threshold");
  const auto d = model.n, m = op::liouville_order(d), order = op::liouville_order(d, at_least + 1);
  if (order > order_limit) throw std::length_error("count-bin generator exceeds the dense order limit");
  Lindbladian centered;
  centered.n = d;
  centered.hamiltonian = detail::centered(model);
  centered.jumps = model.jumps;
  const auto full = op::superoperator(centered, {}, false);
  const auto clicks = op::superoperator(centered, efficiencies, true) + dark_rate * Operator::identity(m);
  const auto quiet = full - clicks;
  Operator generator(order);
  for (Index k = 0; k <= at_least; ++k)
    for (Index i = 0; i < m; ++i)
      for (Index j = 0; j < m; ++j) {
        generator(k * m + i, k * m + j) = (k == at_least ? full : quiet)(i, j);
        if (k < at_least) generator((k + 1) * m + i, k * m + j) = clicks(i, j);
      }
  const auto flow = op::checked_exponential(generator, exposure);
  std::vector<Operator> maps(at_least + 1, Operator(m));
  for (Index k = 0; k <= at_least; ++k)
    for (Index i = 0; i < m; ++i)
      for (Index j = 0; j < m; ++j)
        maps[k](i, j) = flow(k * m + i, j);
  // A small probability alone is never a reason to discard a branch. Only clear a failed CP audit
  // at roundoff scale when a separate reachability test confirms the absence of that many clicks.
  if (dark_rate == 0) {
    std::optional<Index> forbidden;
    for (Index k = 2; k <= at_least; ++k) {
      const double magnitude = op::norm(maps[k]);
      if (magnitude > 0 && magnitude <= 64 * m * std::numeric_limits<double>::epsilon() && !detail::cp(maps[k], d)) {
        if (!forbidden) forbidden = detail::first_forbidden(model, efficiencies, at_least);
        if (k >= *forbidden) maps[k] = Operator(m);
      }
    }
  }
  return Instrument(d, std::move(maps));
}

enum class Measurement { hidden, count, homodyne, heterodyne };
struct Detector {
  Measurement type = Measurement::hidden;
  double efficiency = type == Measurement::hidden ? 0. : 1.;
  double phase = 0; // radians for quadratures
};
struct Signal {
  std::optional<Index> click;      // index of the monitored jump, when counted
  std::vector<Complex> increments; // one entry per jump, real homodyne or complex IQ, zero on count outcomes
};
struct WeakStep {
  Instrument instrument;
  std::vector<Signal> signals;
};

// A discrete, exactly complete weak instrument. The small-dt limit is the simultaneous jump and diffusive
// unraveling. Each monitored quadrature uses two outcomes, each heterodyne channel uses four.
inline WeakStep weak_step(const Lindbladian& model, double dt, const std::vector<Detector>& detectors,
                          Index outcome_limit = 4096, Index map_entry_limit = Index{1} << 24) {
  namespace op = open::detail;
  op::model(model, 1e-11);
  if (!(dt > 0 && std::isfinite(dt)) || detectors.size() != model.jumps.size())
    throw std::invalid_argument("weak step needs positive duration and one detector per jump");
  Index outcomes = 1, counts = 0;
  for (const auto& x : detectors) {
    if (!(x.efficiency >= 0 && x.efficiency <= 1 && std::isfinite(x.phase)))
      throw std::invalid_argument("invalid efficiency or quadrature phase");
    Index factor = 1;
    switch (x.type) {
    case Measurement::hidden:
      if (x.efficiency != 0 || x.phase != 0) throw std::invalid_argument("hidden jump cannot have detector settings");
      break;
    case Measurement::count:
      if (x.phase != 0) throw std::invalid_argument("counting has no phase");
      ++counts;
      break;
    case Measurement::homodyne:
      factor = 2;
      break;
    case Measurement::heterodyne:
      factor = 4;
      break;
    default:
      throw std::invalid_argument("unknown detector type");
    }
    if (outcomes > outcome_limit / factor) throw std::length_error("weak measurement exceeds the outcome limit");
    outcomes *= factor;
  }
  if (outcome_limit < outcomes || counts > outcome_limit - outcomes)
    throw std::length_error("weak measurement exceeds the outcome limit");
  const auto d = model.n, m = op::liouville_order(d);
  if (outcomes + counts > map_entry_limit / m / m)
    throw std::length_error("weak measurement exceeds the dense map entry limit");
  const double root = std::sqrt(dt);
  const auto u = op::checked_exponential(Complex(0, -.5) * detail::centered(model), dt);
  auto remaining = Operator::identity(d);
  Operator unobserved(m);
  std::vector<Operator> jumps;
  for (Index j = 0; j < detectors.size(); ++j) {
    const auto k = root * model.jumps[j];
    remaining = remaining - dagger(k) * k;
    jumps.push_back(u * k * u);
    op::add(unobserved, 1. - detectors[j].efficiency, detail::sandwich(jumps.back()));
  }
  op::check(remaining, d);
  if (op::eigen(remaining).values.front() < -1e-13)
    throw std::invalid_argument("weak measurement step too long, reduce dt");
  const auto no_jump = u * matrix_sqrt_psd(remaining) * u;
  std::vector<Operator> maps;
  std::vector<Signal> labels;
  for (Index mask = 0; mask < outcomes; ++mask) {
    Signal signal{std::nullopt, std::vector<Complex>(detectors.size())};
    auto amplitude = no_jump;
    Index bits = mask;
    const auto sign = [&]() {
      const double x = (bits & 1) ? 1. : -1.;
      bits >>= 1;
      return x;
    };
    for (Index j = 0; j < detectors.size(); ++j) {
      const auto& detector = detectors[j];
      const bool iq = detector.type == Measurement::heterodyne;
      if (!iq && detector.type != Measurement::homodyne) continue;
      const double real = sign();
      const Complex sample(real, iq ? sign() : 0.);
      signal.increments[j] = root * sample;
      op::add(amplitude, std::polar(std::sqrt(detector.efficiency / (iq ? 2. : 1.)), -detector.phase) * std::conj(sample),
              jumps[j]);
    }
    maps.push_back((1. / outcomes) * (detail::sandwich(amplitude) + unobserved));
    labels.push_back(std::move(signal));
  }
  for (Index j = 0; j < detectors.size(); ++j)
    if (detectors[j].type == Measurement::count) {
      maps.push_back(detectors[j].efficiency * detail::sandwich(jumps[j]));
      labels.push_back({j, std::vector<Complex>(detectors.size())});
    }
  return {Instrument(d, std::move(maps)), std::move(labels)};
}

struct Record {
  Outcomes outcomes;
  std::vector<double> probabilities; // conditional probabilities, one per observed outcome
  std::vector<Operator> states;      // normalized state before the first step and after each observation
  double log_probability = 0;
};

namespace detail {
inline void compatible(const Schedule& steps, Index d) {
  for (const auto& step : steps)
    if (step.dimension() != d) throw std::invalid_argument("incompatible dimensions in record schedule");
}

inline void observations(const Schedule& steps, const Outcomes& y) {
  if (steps.size() != y.size()) throw std::invalid_argument("expected one observation per step");
  for (Index k = 0; k < steps.size(); ++k)
    if (y[k] >= steps[k].size()) throw std::invalid_argument("unknown instrument outcome");
}

inline Index draw(const std::vector<double>& p, calx::random::Stream& random) {
  double total = 0;
  for (double weight : p)
    total += weight;
  if (!(std::abs(total - 1.) <= 5 * tol)) throw std::runtime_error("unresolved outcome probabilities");
  double target = std::min(random.uniform() * total, std::nextafter(total, 0.));
  Index last = 0;
  for (Index j = 0; j < p.size(); ++j) {
    if (target < p[j]) return j;
    if (p[j] > 0) last = j;
    target -= p[j];
  }
  return last;
}

inline Record evolve(const Schedule& steps, const Operator& initial, Outcomes y, calx::random::Stream* rng) {
  state(initial, initial.n);
  compatible(steps, initial.n);
  if (!rng) observations(steps, y);
  Record r{std::move(y), {}, {initial}, 0};
  long double logp = 0;
  for (Index k = 0; k < steps.size(); ++k) {
    if (rng) r.outcomes.push_back(draw(steps[k].probabilities(r.states.back()), *rng));
    auto branch = steps[k].apply(r.outcomes[k], r.states.back());
    const double p = mass(branch);
    r.states.push_back(normalized(std::move(branch), p));
    r.probabilities.push_back(p);
    logp += std::log(p);
  }
  r.log_probability = static_cast<double>(logp);
  return r;
}

inline void scores_for(const Schedule& steps, const Scores& values) {
  if (values.size() != steps.size()) throw std::invalid_argument("one row of scores per instrument required");
  for (Index k = 0; k < steps.size(); ++k) {
    if (values[k].size() != steps[k].size()) throw std::invalid_argument("one score per outcome required");
    for (double x : values[k])
      if (!std::isfinite(x)) throw std::invalid_argument("nonfinite trajectory score");
  }
}
} // namespace detail

inline Record filter(const Schedule& steps, const Operator& initial, const Outcomes& outcomes) {
  return detail::evolve(steps, initial, outcomes, nullptr);
}

inline Record sample(const Schedule& steps, const Operator& initial, calx::random::Stream& rng) {
  return detail::evolve(steps, initial, {}, &rng);
}

// Effects[k] conditions on observations k,...,T-1. Their overall positive scale is immaterial.
inline std::vector<Operator> backward_effects(const Schedule& steps, const Outcomes& outcomes) {
  if (steps.empty()) throw std::invalid_argument("backward effects need a nonempty schedule");
  detail::observations(steps, outcomes);
  const auto d = steps.front().dimension();
  detail::compatible(steps, d);
  std::vector<Operator> effects(steps.size() + 1);
  effects.back() = (1. / d) * Operator::identity(d);
  for (Index i = steps.size(); i > 0; --i) {
    auto x = steps[i - 1].pullback(outcomes[i - 1], effects[i]);
    const auto scale = detail::mass(x);
    effects[i - 1] = detail::normalized(std::move(x), scale);
  }
  return effects;
}

// Posterior over the outcomes of a specified intervening instrument. The measurement backaction is essential.
inline std::vector<double> retrodict(const Instrument& probe, const Operator& prior, const Operator& future) {
  detail::state(prior, probe.dimension());
  open::detail::check(future, probe.dimension());
  if (!detail::positive(future)) throw std::invalid_argument("retrodiction requires a positive effect");
  const auto effect = detail::normalized(future, detail::mass(future));
  std::vector<double> p;
  double sum = 0;
  for (Index j = 0; j < probe.size(); ++j) {
    const double weight = detail::mass(effect * probe.apply(j, prior));
    p.push_back(weight);
    sum += weight;
  }
  if (!(sum > 0)) throw std::domain_error("intervention and evidence are incompatible");
  for (auto& w : p)
    w /= sum;
  return p;
}

struct Moments {
  double mean, variance;
  Operator final_state;
};

// Centered first-moment operator C = E[(Q-E Q) rho]. Propagate C to include every temporal covariance.
// A per-step score offset is removed before computing fluctuations.
inline Moments additive_moments(const Schedule& steps, const Operator& initial, const Scores& scores) {
  namespace op = open::detail;
  detail::state(initial, initial.n);
  detail::compatible(steps, initial.n);
  detail::scores_for(steps, scores);
  auto state = initial;
  Operator centered(initial.n);
  long double mean = 0, variance = 0, absolute = 0;
  for (Index k = 0; k < steps.size(); ++k) {
    const auto& step = steps[k];
    const auto& q = scores[k];
    const auto p = step.probabilities(state);
    const auto pivot = static_cast<Index>(std::max_element(p.begin(), p.end()) - p.begin());
    long double offset = 0;
    for (Index j = 0; j < step.size(); ++j)
      offset += p[j] * (static_cast<long double>(q[j]) - q[pivot]);
    mean += q[pivot] + offset;
    auto next = step.average(centered);
    for (Index j = 0; j < step.size(); ++j) {
      const long double a = (static_cast<long double>(q[j]) - q[pivot]) - offset;
      if (!std::isfinite(static_cast<double>(a))) throw std::range_error("unrepresentable score difference");
      const auto cov = trace(step.apply(j, centered)).real();
      variance += a * a * p[j] + 2 * a * cov;
      absolute += a * a * p[j] + 2 * std::abs(a * cov);
      op::add(next, static_cast<double>(a), step.apply(j, state));
    }
    state = step.average(state);
    state = detail::normalized(state, detail::mass(state));
    centered = .5 * (next + dagger(next)) - trace(next).real() * state;
    op::check(centered, state.n);
  }
  if (!std::isfinite(static_cast<double>(mean)) || !std::isfinite(static_cast<double>(variance)))
    throw std::range_error("unrepresentable trajectory moments");
  if (variance < -detail::tol * absolute) throw std::runtime_error("unresolved trajectory variance");
  return {static_cast<double>(mean), static_cast<double>(std::max(0.L, variance)), std::move(state)};
}

struct Biased {
  Schedule steps;
  Operator initial;
  double log_partition;
  double minimum_eigenvalue_ratio; // smallest lambda_min/lambda_max among backward effects
};

// Exact finite-record change of measure P_s(y) = exp(-field * Q(y)) P(y) / Z.
// No steady state or long-time eigenvector is assumed. Both the instrument and the initial state change.
inline Biased doob_transform(const Schedule& steps, const Operator& initial, const Scores& scores, double field,
                             double relative_floor = 1e-11) {
  namespace op = open::detail;
  op::tolerance(relative_floor);
  if (!std::isfinite(field)) throw std::invalid_argument("nonfinite trajectory bias");
  const Index d = initial.n;
  detail::state(initial, d);
  detail::compatible(steps, d);
  detail::scores_for(steps, scores);
  auto effect = Operator::identity(d);
  auto root = effect;
  Schedule driven;
  driven.reserve(steps.size());
  long double log_scale = 0;
  double minimum_ratio = 1;
  for (Index k = steps.size(); k > 0; --k) {
    const auto& step = steps[k - 1];
    const auto& q = scores[k - 1];
    // Remove the most favoured active score before multiplication. This also cancels a large common baseline.
    std::optional<double> pivot;
    std::vector<bool> active(step.size());
    for (Index j = 0; j < step.size(); ++j)
      if (op::norm(step.map(j)) > 0) {
        active[j] = true;
        if (!pivot || (field > 0 ? q[j] < *pivot : q[j] > *pivot)) pivot = q[j];
      }
    const long double shift = -static_cast<long double>(field) * pivot.value();
    if (!std::isfinite(shift)) throw std::range_error("unrepresentable log weight");
    Operator previous(d);
    std::vector<double> weights(step.size());
    for (Index j = 0; j < step.size(); ++j)
      if (active[j]) {
        const long double delta = static_cast<long double>(q[j]) - *pivot;
        weights[j] = static_cast<double>(std::exp(-field * delta));
        if (!(weights[j] > 0)) throw std::range_error("bias underflows an active branch");
        op::add(previous, weights[j], step.pullback(j, effect));
      }
    const double scale = detail::mass(previous) / d;
    if (!(scale > 0)) throw std::range_error("backward tilt lost support");
    log_scale += shift + std::log(scale);
    for (auto& z : previous.a)
      z /= scale;
    op::check(previous, d);
    if (op::norm(previous - dagger(previous)) > detail::tol * op::norm(previous))
      throw std::runtime_error("unresolved Hermiticity of the backward effect");
    previous = .5 * (previous + dagger(previous));
    const auto spec = op::eigen(previous);
    const double ratio = spec.values.front() / spec.values.back();
    if (!(ratio > relative_floor)) throw std::domain_error("ill-conditioned backward tilt, reduce the bias or horizon");
    minimum_ratio = std::min(minimum_ratio, ratio);
    Operator previous_root(d), inverse(d);
    for (Index r = 0; r < d; ++r) {
      const double value = std::sqrt(spec.values[r]);
      const auto projector = pure_state(spec.vectors[r]);
      op::add(previous_root, value, projector);
      op::add(inverse, 1. / value, projector);
    }
    const auto left = detail::sandwich(root), right = detail::sandwich(inverse);
    std::vector<Operator> maps;
    for (Index j = 0; j < step.size(); ++j) {
      auto map = left * step.map(j) * right;
      for (auto& z : map.a)
        z = (z * weights[j]) / scale;
      if (weights[j] > 0 && op::norm(map) == 0) throw std::range_error("transformed branch underflow");
      maps.push_back(std::move(map));
    }
    driven.emplace_back(d, std::move(maps));
    effect = std::move(previous);
    root = std::move(previous_root);
  }
  std::reverse(driven.begin(), driven.end());
  const auto tilted = root * initial * root;
  const double weight = detail::mass(tilted);
  const auto rho = detail::normalized(tilted, weight);
  const double log_z = static_cast<double>(log_scale + std::log(weight));
  if (!std::isfinite(log_z)) throw std::range_error("unrepresentable log partition");
  return {std::move(driven), rho, log_z, minimum_ratio};
}

struct BiasFit {
  double field;
  Moments achieved;
  Biased ensemble;
  Index evaluations;
};

// Select a finite field for a target ensemble mean. The response derivative is minus the variance.
// The interval is supplied by the caller so the conditioning of each endpoint can be checked explicitly.
inline BiasFit target_mean(const Schedule& steps, const Operator& initial, const Scores& scores, double target,
                           double lower, double upper, double absolute_tolerance = 1e-10, Index max_evaluations = 80,
                           double relative_floor = 1e-11) {
  if (!(std::isfinite(target) && std::isfinite(lower) && std::isfinite(upper) && lower < upper && absolute_tolerance > 0 &&
        std::isfinite(absolute_tolerance) && max_evaluations >= 2))
    throw std::invalid_argument("invalid target, field interval or numerical controls");
  Index calls = 0;
  const auto evaluate = [&](double field) {
    auto bias = doob_transform(steps, initial, scores, field, relative_floor);
    auto stats = additive_moments(bias.steps, bias.initial, scores);
    return BiasFit{field, std::move(stats), std::move(bias), ++calls};
  };
  {
    auto left = evaluate(lower);
    auto right = evaluate(upper);
    if (!(left.achieved.mean > right.achieved.mean))
      throw std::domain_error("the score mean does not resolve these fields");
    if (std::abs(left.achieved.mean - target) <= absolute_tolerance) {
      left.evaluations = calls;
      return left;
    }
    if (std::abs(right.achieved.mean - target) <= absolute_tolerance) return right;
    if (left.achieved.mean < target || right.achieved.mean > target)
      throw std::domain_error("the field interval does not bracket the requested mean");
  }
  double field = std::midpoint(lower, upper);
  while (calls < max_evaluations && field > lower && field < upper) {
    auto result = evaluate(field);
    const double residual = result.achieved.mean - target;
    if (std::abs(residual) <= absolute_tolerance) return result;
    if (residual > 0)
      lower = field;
    else
      upper = field;
    const double proposed = result.achieved.variance > 0 ? field + residual / result.achieved.variance : field;
    // An endpoint proposal can stall on a flat response. Bisect until Newton gives an interior step.
    field = (proposed > lower && proposed < upper) ? proposed : std::midpoint(lower, upper);
  }
  throw std::runtime_error("requested mean unresolved at this tolerance or evaluation budget");
}

} // namespace physis::quantum::records
