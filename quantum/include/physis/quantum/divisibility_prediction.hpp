// Partial identification of a relay experiment under a hard
// half-diamond tolerance. See divisibility.md for assumptions.
#pragma once
#include <physis/quantum/divisibility.hpp>

namespace physis::quantum::divisibility {

struct Multipliers {
  Operator budget, effect, majorant;
};
struct Endpoint {
  Interval probability; // enclosure of the optimum for this endpoint
  Primal attainable;
  Multipliers dual;
  std::size_t iterations;
  bool converged;
};
struct Prediction {
  Endpoint minimum, maximum;
  Interval outer() const { return {minimum.probability.lower, maximum.probability.upper}; }
  Interval inner() const { return {minimum.probability.upper, maximum.probability.lower}; }
};

namespace detail {
inline Operator payoff(std::size_t d, const Operator& state, const Operator& effect) {
  tomography::Space::state(d).validate(state);
  if (!hermitian_within(effect, d, 1.e-10) || low(effect) < -1.e-10 || high(effect) > 1. + 1.e-10)
    throw std::invalid_argument("divisibility: expected a binary effect");
  return double(d) * hermitian(kron(transpose(state), effect));
}

inline bool fits(const Channel& a, const Channel& b, const Primal& x, double cap, double tol) {
  const auto d = a.dimension();
  if (!hermitian_within(x.relay, d * d, tol) || !hermitian_within(x.cover, d * d, tol)) return false;
  return low(x.relay) >= -tol && norm(reduce(x.relay, d) - (1. / d) * Operator::identity(d)) <= tol &&
         low(x.cover) >= -tol && low(x.cover + link(a, x.relay) - b.state()) >= -tol && upper(x, d) <= cap + tol;
}

inline double support(const Multipliers& m, double cap, const Channel& b) {
  return (trace(m.majorant).real() + cap * trace(m.budget).real()) / b.dimension() - inner(b.state(), m.effect);
}

inline bool endpoint(const Channel& a, const Channel& b, double cap, const Operator& g, const Endpoint& e, bool minimum,
                     double tol) {
  const auto d = a.dimension();
  auto& [r, q, y] = e.dual;
  if (!fits(a, b, e.attainable, cap, tol) || !hermitian_within(r, d, tol) || !hermitian_within(q, d * d, tol) ||
      !hermitian_within(y, d, tol))
    return false;
  if (low(r) < -tol || low(q) < -tol || low(lift(r) - q) < -tol ||
      low(lift(y) - link(a, q, true) - (minimum ? -1. : 1.) * g) < -tol)
    return false;
  auto [l, u] = e.probability;
  if (!(0 <= l && l <= u && u <= 1)) return false;
  double achievable = inner(g, e.attainable.relay), bound = support(e.dual, cap, b);
  return minimum ? (u + tol >= achievable && l - tol <= std::max(0., -bound))
                 : (l - tol <= achievable && u + tol >= std::min(1., bound));
}

// Return a physical candidate inside the hard budget by mixing its
// cover with that of a strictly feasible comparison. Convexity of the
// largest eigenvalue makes the chosen mixing weight sufficient.
inline Primal affordable(const Channel& a, const Channel& b, const Primal& anchor, double cap, const Iteration& state) {
  auto trial = feasible(a, b, state.x, state.z);
  auto cost = upper(trial, state.d);
  if (cost <= cap || cap == 1) return trial;
  auto baseline = upper(anchor, state.d);
  double w = (cap - baseline) / (cost - baseline);
  return {w * trial.relay + (1. - w) * anchor.relay, w * trial.cover + (1. - w) * anchor.cover};
}

inline Endpoint predict_one(const Channel& a, const Channel& b, const Primal& anchor, double cap, const Operator& g,
                            bool minimum, Options options) {
  const auto d = a.dimension();
  const auto signed_g = (minimum ? -1. : 1.) * g;
  Iteration state(d, options);
  Endpoint best{{0., 1.}, anchor, {}, 0, false};
  double lo = inner(signed_g, anchor.relay), hi = minimum ? 0. : 1.;
  for (std::size_t i = 0; i < options.iterations; ++i) {
    state.step(a, b, &signed_g, cap);
    if ((i + 1) % options.check_every && i + 1 < options.iterations) continue;
    auto candidate = affordable(a, b, anchor, cap, state);
    auto score = inner(signed_g, candidate.relay);
    if (score > lo) {
      best.attainable = std::move(candidate);
      lo = score;
    }
    auto r = shift(state.rho, std::max(0., high(state.q - lift(state.rho))) + guard(norm(state.q)));
    auto f = signed_g + link(a, state.q, true);
    auto y = (1. / d) * reduce(state.h + f, d);
    y = shift(y, high(f - lift(y)) + guard(norm(y)));
    Multipliers witness{std::move(r), state.q, std::move(y)};
    double bound = support(witness, cap, b);
    if (!best.dual.effect.n || bound < hi) {
      best.dual = std::move(witness);
      hi = std::min(hi, bound);
    }
    if (hi < lo - 1.e-9) throw std::runtime_error("divisibility: inconsistent prediction bounds");
    best.iterations = i + 1;
    best.converged = hi - lo <= options.tolerance;
    if (best.converged) break;
  }
  auto l = std::max(0., std::min(1., minimum ? -hi : lo));
  auto u = std::max(0., std::min(1., minimum ? -lo : hi));
  best.probability = {std::min(l, u), std::max(l, u)};
  return best;
}
} // namespace detail

inline bool verify(const Channel& a, const Channel& b, double cap, const Operator& state, const Operator& effect,
                   const Prediction& p, double tol = 1.e-8) {
  open::detail::tolerance(tol);
  auto g = detail::payoff(detail::common(a, b), state, effect);
  try {
    return cap >= 0 && cap <= 1 && p.inner().gap() >= -tol && detail::endpoint(a, b, cap, g, p.minimum, true, tol) &&
           detail::endpoint(a, b, cap, g, p.maximum, false, tol);
  } catch (const std::logic_error&) {
    return false;
  } catch (const std::range_error&) {
    return false;
  }
}

// For relay V, bound Pr(effect | V(state)) over all V such that
// half-diamond(B,V after A) <= cap. For cap < 1 the supplied feasible
// relay must leave strictly positive slack to permit certificate repair.
inline Prediction predict(const Channel& a, const Channel& b, const Certificate& anchor, double cap, const Operator& state,
                          const Operator& effect, Options options = {}) {
  const auto d = detail::common(a, b);
  if (!(cap > 0 && cap <= 1) || !verify(a, b, anchor) || (cap < 1 && cap <= detail::upper(anchor.primal, d)))
    throw std::invalid_argument("divisibility: need a feasible relay and a strictly larger prediction budget");
  auto g = detail::payoff(d, state, effect);
  Prediction p{detail::predict_one(a, b, anchor.primal, cap, g, true, options),
               detail::predict_one(a, b, anchor.primal, cap, g, false, options)};
  // Both endpoints can always fall back to the same anchor.
  if (!verify(a, b, cap, state, effect, p)) throw std::runtime_error("divisibility: failed prediction audit");
  return p;
}
} // namespace physis::quantum::divisibility
