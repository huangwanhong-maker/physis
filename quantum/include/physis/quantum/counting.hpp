// Jump-resolved statistics for a time-independent Lindbladian. Detector
// labels refer to the supplied unraveling, including jump normalization.
#pragma once

#include <physis/quantum/open_algebra.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>

namespace physis::quantum::open {

namespace detail {

inline void duration(double t) {
  if (!(t >= 0 && std::isfinite(t))) throw std::invalid_argument("counting: invalid duration");
}

inline void state(const Lindbladian& l, const Operator& rho) {
  model(l,1e-11);
  check(rho,l.n);
  if (!(std::abs(trace(rho)-1.) <= 1e-10 && norm(rho-dagger(rho)) <= 1e-10 &&
        eigen(rho).values.front() >= -1e-10))
    throw std::invalid_argument("counting: expected a density operator");
}

inline void detector(const Lindbladian& l, std::span<const double> eta) {
  if (!eta.empty() && eta.size() != l.jumps.size())
    throw std::invalid_argument("counting: expected one efficiency per jump");
  for (double x : eta)
    if (!(x >= 0 && x <= 1)) throw std::invalid_argument("counting: efficiency outside [0,1]");
}

inline Operator recycling(const Lindbladian& l, const Operator& rho, std::span<const double> eta) {
  Operator out(l.n);
  for (std::size_t i = 0; i < l.jumps.size(); ++i) {
    const auto& j = l.jumps[i];
    add(out,eta.empty() ? 1. : eta[i],j*rho*dagger(j));
  }
  return out;
}

inline Operator checked_exponential(const Operator& a, double t) {
  auto scaled = t*a;
  check(scaled,scaled.n);
  if (!(norm(scaled) < std::numeric_limits<double>::max()/(2.*a.n)))
    throw std::range_error("counting: matrix exponential scale");
  auto result = exponential(scaled);
  check(result,a.n);
  return result;
}

inline std::vector<Complex> act(const Operator& a, std::span<const Complex> x) {
  std::vector<Complex> y(a.n);
  for (std::size_t i = 0; i < a.n; ++i) for (std::size_t j = 0; j < a.n; ++j) y[i] += a(i,j)*x[j];
  return y;
}

inline double squared(std::span<const Complex> x) {
  double r = 0;
  for (auto z : x) r += std::norm(z);
  if (!std::isfinite(r)) throw std::range_error("counting: nonfinite ket");
  return r;
}

inline void normalize(std::vector<Complex>& x) {
  double scale = 0;
  for (auto z : x) {
    if (!(std::isfinite(z.real()) && std::isfinite(z.imag()))) throw std::invalid_argument("counting: nonfinite ket");
    scale = std::max({scale,std::abs(z.real()),std::abs(z.imag())});
  }
  if (!(scale > 0)) throw std::invalid_argument("counting: zero ket");
  for (auto& z : x) z /= scale;
  const auto r = std::sqrt(squared(x));
  for (auto& z : x) z /= r;
}

inline Operator superoperator(const Lindbladian& l, std::span<const double> eta, bool jumps) {
  const auto m = liouville_order(l.n);
  Operator a(m);
  for (std::size_t k = 0; k < m; ++k) {
    Operator unit(l.n);
    unit.a[k] = 1;
    const auto column = jumps ? recycling(l,unit,eta) : l.apply(unit);
    for (std::size_t i = 0; i < m; ++i) a(i,k) = column.a[i];
  }
  return a;
}

inline Complex extract_trace(std::size_t d, const Operator& map, const Operator& rho) {
  Complex total = 0;
  for (std::size_t i = 0; i < d; ++i) for (std::size_t j = 0; j < d*d; ++j)
    total += map(i*(d+1),j)*rho.a[j];
  if (!std::isfinite(std::abs(total))) throw std::range_error("counting: nonfinite output trace");
  return total;
}

struct ShortTime {
  Operator map;
  std::size_t doublings;
};

inline ShortTime short_time(const Operator& generator, double t) {
  const double scale = norm(generator);
  std::size_t steps = 0;
  while (t*scale > 1) { t *= .5; ++steps; }
  return {checked_exponential(generator,t),steps};
}

// Preserve trace on each column of the unconditional propagator during
// repeated squaring. Correct only roundoff and keep exact structural zeros.
inline void preserve_trace(Operator& p, std::size_t d) {
  for (std::size_t j = 0; j < p.n; ++j) {
    const double target = j%(d+1) == 0 ? 1. : 0.;
    std::size_t pivot = 0;
    Complex total = 0;
    for (std::size_t i = 0; i < d; ++i) {
      const auto k = i*(d+1);
      total += p(k,j);
      if (std::abs(p(k,j)) > std::abs(p(pivot,j))) pivot = k;
    }
    if (!(std::abs(total-target) < 1e-10)) throw std::runtime_error("counting: unresolved trace preservation");
    p(pivot,j) += target-total;
  }
}

inline Operator propagate(const Operator& generator, double t, std::size_t d) {
  auto [p,steps] = short_time(generator,t);
  preserve_trace(p,d);
  for (std::size_t k = 0; k < steps; ++k) {
    p = p*p;
    preserve_trace(p,d);
  }
  check(p,p.n);
  return p;
}

// A weak tilt in a long interval can be smaller than roundoff in A.
// Evolve the difference R = exp(t(A+D))-exp(tA) in its own block until
// the tilted propagator is resolved. Only the unperturbed P preserves trace.
inline Operator tilted_map(const Operator& a, const Operator& delta, double t, std::size_t d) {
  const auto scale = norm(a);
  if (t*scale <= 1e3 || norm(delta) >= .01*scale) return checked_exponential(a+delta,t);
  const auto n = a.n;
  Operator pair(liouville_order(d,2));
  for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) {
    pair(i,j) = a(i,j);
    pair(n+i,j) = delta(i,j);
    pair(n+i,n+j) = a(i,j)+delta(i,j);
  }
  const auto [map,steps] = short_time(pair,t);
  Operator p(n), r(n);
  for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) {
    p(i,j) = map(i,j);
    r(i,j) = map(n+i,j);
  }
  std::size_t k = 0;
  preserve_trace(p,d);
  for (; k < steps && norm(r) < .25; ++k) {
    r = r*p+p*r+r*r;
    p = p*p;
    preserve_trace(p,d);
  }
  auto result = p+r;
  for (; k < steps; ++k) result = result*result;
  check(result,n);
  return result;
}

} // namespace detail

// Probability generating function E[z^N]. At z=0 this is the probability
// of recording no counts. For |z|=1 this is the characteristic function.
inline Complex count_generating(const Lindbladian& l, const Operator& rho, double t, Complex z,
                                std::span<const double> efficiencies = {}) {
  detail::state(l,rho);
  detail::duration(t);
  detail::detector(l,efficiencies);
  if (!std::isfinite(std::abs(z))) throw std::invalid_argument("counting: nonfinite counting variable");
  if (t == 0 || z == 1.) return 1.;
  const auto delta = (z-1.)*detail::superoperator(l,efficiencies,true);
  if (detail::norm(delta) == 0) return 1.;
  const auto tilted = detail::tilted_map(detail::superoperator(l,{},false),delta,t,l.n);
  const auto result = detail::extract_trace(l.n,tilted,rho)/trace(rho);
  if (std::abs(z) <= 1 && std::abs(result) > 1+1e-8)
    throw std::runtime_error("counting: unresolved generating function");
  return result;
}

struct CountMoments {
  double mean, variance, second_factorial;
};

// Differentiate the probability generating map at z=1 over a short
// interval. Compose maps by doubling, factoring out exp(c*(z-1)) after
// each step so the second derivative need not carry the squared mean.
inline CountMoments count_moments(const Lindbladian& l, const Operator& rho, double t,
                                  std::span<const double> efficiencies = {}) {
  detail::state(l,rho);
  detail::duration(t);
  detail::detector(l,efficiencies);
  if (t == 0) return {};
  const auto order = detail::liouville_order(l.n,3);
  const auto a = detail::superoperator(l,{},false), j = detail::superoperator(l,efficiencies,true);
  const auto n = a.n;
  Operator block(order);
  for (std::size_t k = 0; k < 3; ++k)
    for (std::size_t r = 0; r < n; ++r) for (std::size_t c = 0; c < n; ++c) {
      block(k*n+r,k*n+c) = a(r,c);
      if (k) block(k*n+r,(k-1)*n+c) = static_cast<double>(k)*j(r,c);
    }
  const auto [map,doublings] = detail::short_time(block,t);
  Operator p(n), first(n), second(n);
  for (std::size_t r = 0; r < n; ++r) for (std::size_t c = 0; c < n; ++c) {
    p(r,c) = map(r,c);
    first(r,c) = map(n+r,c);
    second(r,c) = map(2*n+r,c);
  }
  const auto moment = [&](const Operator& v) {
    const auto z = detail::extract_trace(l.n,v,rho)/trace(rho);
    if (!(std::abs(z.imag()) <= 1e-9*(1+std::abs(z.real()))))
      throw std::runtime_error("counting: complex count moment");
    return z.real();
  };
  double centre = 0;
  for (std::size_t step = 0; ; ++step) {
    detail::preserve_trace(p,l.n);
    // Recenter both derivatives using the same unshifted first derivative.
    const double shift = moment(first);
    centre += shift;
    detail::add(second,-2*shift,first);
    detail::add(second,shift*shift,p);
    detail::add(first,-shift,p);
    if (step == doublings) break;
    second = second*p+p*second+2.*(first*first);
    first = first*p+p*first;
    p = p*p;
    centre *= 2;
  }
  // The derivatives are of exp(-centre*(z-1))*G(z). Their traces
  // are E[N]-centre and Var(N)-E[N]+(E[N]-centre)^2.
  const double residual = moment(first);
  const double mean = centre+residual;
  const double excess = std::fma(-residual,residual,moment(second));
  const double variance = excess+mean;
  const double factorial = std::fma(mean,mean,excess);
  if (!(std::isfinite(mean) && std::isfinite(factorial) && std::isfinite(variance) &&
        mean >= -1e-10 && factorial >= -1e-10 && variance >= -1e-10*(1+std::abs(mean))))
    throw std::runtime_error("counting: unresolved count moments");
  // If P retains memory of its input, persistent sectors with different
  // count rates can leave O(t²) terms in the centered derivative maps.
  // Estimate their sensitivity to secular roundoff. P restricted to
  // trace-zero inputs vanishes for a fully mixed, unique stationary state.
  auto memory = p;
  for (std::size_t i = 0; i < n; ++i) {
    Complex sum = 0;
    for (std::size_t k = 0; k < l.n; ++k) sum += p(i,k*(l.n+1));
    for (std::size_t k = 0; k < l.n; ++k) memory(i,k*(l.n+1)) -= sum/static_cast<double>(l.n);
  }
  const auto secular = std::ldexp(std::numeric_limits<double>::epsilon()*detail::norm(memory),
                                 static_cast<int>(doublings));
  const long double f1 = detail::norm(first);
  const auto risk = secular*std::max(f1*f1,static_cast<long double>(detail::norm(second)));
  if (!(risk <= 1e-5L*(1+std::abs(variance))))
    throw std::runtime_error("counting: poorly resolved long-time sector variance");
  return {std::max(0.,mean),std::max(0.,variance),std::max(0.,factorial)};
}

// Normal-ordered stationary correlation, excluding the coincident shot-noise
// delta function. The chosen detectors feed a single pooled counter.
inline double intensity_correlation(const Lindbladian& l, const Operator& steady, double delay,
                                    std::span<const double> efficiencies = {}) {
  detail::state(l,steady);
  detail::duration(delay);
  detail::detector(l,efficiencies);
  const auto a = detail::superoperator(l,{},false);
  if (detail::norm(l.apply(steady)) > 1e-9*detail::norm(a))
    throw std::invalid_argument("counting: need a stationary initial state");
  auto post = detail::recycling(l,steady,efficiencies);
  const double flux = trace(post).real();
  if (!(flux > 0 && std::isfinite(flux))) throw std::domain_error("counting: no stationary counts");
  for (auto& z : post.a) z /= flux;
  post.a = detail::act(detail::propagate(a,delay,l.n),post.a);
  const auto g2 = trace(detail::recycling(l,post,efficiencies))/flux;
  if (!(std::isfinite(std::abs(g2)) && g2.real() >= -1e-10 && std::abs(g2.imag()) <= 1e-9*(1+std::abs(g2))))
    throw std::runtime_error("counting: unresolved intensity correlation");
  return g2.real();
}

// Exact no-jump propagation under H_eff. Resolve the first crossing of the
// survival threshold in continuous time before drawing the jump channel.
// JumpPath records t=0, each normalized post-jump ket and the terminal ket.
inline JumpPath event_path(const Lindbladian& l, std::vector<Complex> psi, double end, calx::random::Stream& rng,
                           double relative_tolerance = 1e-11, std::size_t max_events = 100000) {
  detail::model(l,1e-11);
  detail::duration(end);
  detail::tolerance(relative_tolerance);
  if (psi.size() != l.n) throw std::invalid_argument("counting: ket dimension mismatch");
  detail::normalize(psi);
  // A real scalar energy contributes only a common phase. Remove it
  // before exponentiation so it cannot perturb the survival probability.
  const double origin = l.hamiltonian(0,0).real();
  auto k = Complex(0,-1)*(l.hamiltonian-origin*Operator::identity(l.n));
  for (const auto& jump : l.jumps) k = k-0.5*(dagger(jump)*jump);
  JumpPath path{{0},{psi},{}};
  const auto record = [&](double t, std::vector<Complex> state) {
    const long double angle = -static_cast<long double>(origin)*t;
    if (!std::isfinite(angle)) throw std::range_error("counting: unrepresentable global phase");
    const Complex phase(static_cast<double>(std::cos(angle)),static_cast<double>(std::sin(angle)));
    for (auto& v : state) v *= phase;
    path.times.push_back(t);
    path.states.push_back(std::move(state));
  };
  double time = 0;
  while (time < end) {
    const auto fly = [&](double dt) { return detail::act(detail::checked_exponential(k,dt),psi); };
    auto last = fly(end-time);
    const double survival = detail::squared(last);
    if (survival > 1+1e-9) throw std::runtime_error("counting: loss of contractivity");
    const double threshold = std::min(rng.uniform(),std::nextafter(1.,0.));
    if (l.jumps.empty() || survival > threshold) {
      detail::normalize(last);
      record(end,std::move(last));
      break;
    }
    if (path.jumps.size() >= max_events) throw std::runtime_error("counting: event budget exceeded");
    double lo = 0, hi = end-time;
    for (int it = 0; it < 256 && hi-lo > relative_tolerance*hi; ++it) {
      const double mid = std::midpoint(lo,hi);
      if (mid == lo || mid == hi) break;
      auto trial = fly(mid);
      if (detail::squared(trial) > threshold) lo = mid;
      else {
        hi = mid;
        last = std::move(trial);
      }
    }
    if (!(time+hi > time && hi-lo <= relative_tolerance*hi))
      throw std::runtime_error("counting: unresolved waiting time");
    std::vector<double> weights;
    double total = 0;
    for (const auto& j : l.jumps) {
      const auto rate = detail::squared(detail::act(j,last));
      weights.push_back(rate);
      total += rate;
    }
    if (!(total > 0 && std::isfinite(total))) throw std::runtime_error("counting: unresolved jump weights");
    double sample = std::min(rng.uniform()*total,std::nextafter(total,0.));
    std::size_t selected = 0;
    for (std::size_t i = 0; i < weights.size(); ++i) {
      if (weights[i] > 0) selected = i;
      sample -= weights[i];
      if (sample < 0) break;
    }
    psi = detail::act(l.jumps[selected],last);
    detail::normalize(psi);
    time = std::min(end,time+hi);
    path.jumps.push_back({time,selected});
    record(time,psi);
  }
  return path;
}

} // namespace physis::quantum::open
