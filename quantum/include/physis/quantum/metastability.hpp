// A physical two-state model for one isolated real slow mode. The error
// estimate compares against the full propagator, including nonnormal transients.
#pragma once

#include <physis/quantum/spectral_clusters.hpp>
#include <physis/quantum/tomography.hpp>

namespace physis::quantum::open::relaxation {

struct Phase {
  Operator state;
  double coordinate;
  double correction; // trace distance (half trace norm) to unprojected endpoint
};

struct PhaseError {
  double discarded_gain;
  double discarded_bound;
  double repair_bound;
  double uniform_bound; // trace distance, no ancilla
};

class TwoPhase {
  Dynamics d_;
  Cluster mode_;
  Operator steady_, effect_;
  Phase plus_, minus_;
  double p_, lambda_, next_, radius_;
  Matrix slow_;

public:
  // The orientation observable chooses which end to call plus. It must
  // separate the two endpoints of the slow line before positivity repair.
  TwoPhase(const Dynamics& d, Circle window, const Operator& orientation)
      : d_(d), mode_(cluster(d, window)), steady_(d.steady()) {
    impl::hermitian(orientation, d.dimension());
    if (mode_.multiplicity != 1 || !(*mode_.centroid < 0))
      throw std::domain_error("two-phase: need one decaying mode");
    lambda_ = *mode_.centroid;
    auto poles = d.poles();
    std::sort(poles.begin(), poles.end(), [](Complex a, Complex b) { return a.real() > b.real(); });
    next_ = poles[1].real();
    auto tol = 1e-8 * util::norm(d.generator());
    if (!(std::abs(poles[0] - lambda_) <= tol && next_ + tol < lambda_))
      throw std::domain_error("two-phase: slow real mode not resolved");

    // Factor P = r l^T with ||r||=1 using a well-scaled column.
    const auto& p = mode_.projector;
    Vector r(p.n);
    double best = 0;
    for (std::size_t j = 0; j < p.n; ++j) {
      Vector col(p.n);
      for (std::size_t i = 0; i < p.n; ++i) col[i] = p(i,j);
      auto h = impl::euclidean(col);
      if (h > best) {
        best = h;
        r = std::move(col);
      }
    }
    auto reference = d.project(detail::remove_scalar(orientation));
    auto overlap = util::dot(reference, r);
    if (!(std::abs(overlap) > 1e-10 * best * impl::euclidean(reference)))
      throw std::domain_error("two-phase: orientation cannot distinguish phases");
    for (auto& v : r) v /= std::copysign(best, overlap);
    auto l = util::act(alg::transpose(p), r);
    auto normalization = util::dot(l,r);
    if (!(std::abs(normalization - 1) <= 1e-8))
      throw std::runtime_error("two-phase: inaccurate mode factorization");
    slow_ = Matrix(p.n);
    for (std::size_t j = 0; j < p.n; ++j) {
      l[j] /= normalization;
      for (std::size_t i = 0; i < p.n; ++i) slow_(i,j) = r[i]*l[j];
    }

    const Operator left = d.component(l), right = d.component(r);
    auto id = Operator::identity(d.dimension());
    auto f = left - detail::inner(left, steady_) * id;
    auto eig = detail::eigen(f);
    const double lo = eig.values.front(), hi = eig.values.back(), width = hi - lo;
    if (!(width > 0 && lo <= 1e-10 && hi >= -1e-10))
      throw std::runtime_error("two-phase: invalid extreme coordinates");
    effect_ = (1/width) * (f - lo*id);
    p_ = std::clamp(-lo / width, 0., 1.);
    auto phase = [&](double c) {
      auto raw = steady_ + c*right;
      auto state = tomography::detail::density(raw);
      detail::state(d.model(), state);
      return Phase{state, c, .5 * impl::trace_norm(raw-state)};
    };
    plus_ = phase(hi);
    minus_ = phase(lo);
    radius_ = std::sqrt(1 + detail::inner(steady_, steady_) - 2 * detail::eigen(steady_).values.front());
  }

  const Cluster& mode() const { return mode_; }
  const Operator& steady() const { return steady_; }
  const Operator& effect() const { return effect_; }
  const Phase& plus() const { return plus_; }
  const Phase& minus() const { return minus_; }
  double stationary_plus() const { return p_; }
  double to_plus() const { return -lambda_ * p_; }
  double to_minus() const { return -lambda_ * (1-p_); }
  double slow_decay() const { return -lambda_; }
  double next_decay() const { return -next_; }

  double probability(const Operator& initial, double t) const {
    detail::duration(t);
    detail::state(d_.model(), initial);
    double initial_plus = std::clamp(detail::inner(initial, effect_), 0., 1.);
    return std::lerp(p_, initial_plus, std::exp(lambda_ * t));
  }

  Operator predict(const Operator& initial, double t) const {
    double p = probability(initial,t);
    return p * plus_.state + (1-p) * minus_.state;
  }

  PhaseError error(double t) const {
    auto transfer = d_.transfer(t);
    auto remainder = transfer - std::exp(lambda_ * t) * slow_;
    auto gain = impl::singular(remainder).values.back();
    double discarded = .5 * impl::trace_factor(d_.dimension()) * radius_ * gain;
    double repair = std::max(plus_.correction, minus_.correction);
    return {gain, discarded, repair, std::min(1., discarded + repair)};
  }
};
} // namespace physis::quantum::open::relaxation
