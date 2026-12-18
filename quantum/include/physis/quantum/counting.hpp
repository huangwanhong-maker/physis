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
  const auto r = std::sqrt(squared(x));
  if (!(r > 0)) throw std::invalid_argument("counting: zero ket");
  for (auto& z : x) z /= r;
}

inline Operator superoperator(const Lindbladian& l, std::span<const double> eta, bool jumps) {
  const auto m = l.n*l.n;
  Operator a(m);
  for (std::size_t k = 0; k < m; ++k) {
    Operator unit(l.n);
    unit.a[k] = 1;
    const auto column = jumps ? recycling(l,unit,eta) : l.apply(unit);
    for (std::size_t i = 0; i < m; ++i) a(i,k) = column.a[i];
  }
  return a;
}

inline Complex extract_trace(std::size_t d, const Operator& map, const Operator& rho, std::size_t block) {
  Complex total = 0;
  for (std::size_t i = 0; i < d; ++i) for (std::size_t j = 0; j < d*d; ++j)
    total += map(block*d*d+i*(d+1),j)*rho.a[j];
  if (!std::isfinite(std::abs(total))) throw std::range_error("counting: nonfinite output trace");
  return total;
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
  const auto tilted = detail::superoperator(l,{},false)+(z-1.)*detail::superoperator(l,efficiencies,true);
  return detail::extract_trace(l.n,detail::checked_exponential(tilted,t),rho,0);
}

struct CountMoments {
  double mean, variance, second_factorial;
};

// Integrate the density and its first two derivatives at z=1 with a
// single triangular block exponential. Each detected jump contributes +1.
inline CountMoments count_moments(const Lindbladian& l, const Operator& rho, double t,
                                  std::span<const double> efficiencies = {}) {
  detail::state(l,rho);
  detail::duration(t);
  detail::detector(l,efficiencies);
  const auto a = detail::superoperator(l,{},false), j = detail::superoperator(l,efficiencies,true);
  const auto n = a.n;
  Operator block(3*n);
  for (std::size_t k = 0; k < 3; ++k)
    for (std::size_t r = 0; r < n; ++r) for (std::size_t c = 0; c < n; ++c) {
      block(k*n+r,k*n+c) = a(r,c);
      if (k) block(k*n+r,(k-1)*n+c) = static_cast<double>(k)*j(r,c);
    }
  const auto map = detail::checked_exponential(block,t);
  const auto p = detail::extract_trace(l.n,map,rho,0);
  const auto m = detail::extract_trace(l.n,map,rho,1);
  const auto f = detail::extract_trace(l.n,map,rho,2);
  const double variance = f.real()+m.real()-m.real()*m.real();
  if (!(std::abs(p-1.) < 1e-8 && std::abs(m.imag()) <= 1e-9*(1+std::abs(m)) &&
        std::abs(f.imag()) <= 1e-9*(1+std::abs(f)) && m.real() >= -1e-10 && f.real() >= -1e-10 &&
        variance >= -1e-10*(1+std::abs(m)) && std::isfinite(variance)))
    throw std::runtime_error("counting: unresolved count moments");
  return {m.real(),variance,f.real()};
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
  post.a = detail::act(detail::checked_exponential(a,delay),post.a);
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
  auto k = Complex(0,-1)*l.hamiltonian;
  for (const auto& jump : l.jumps) k = k-0.5*(dagger(jump)*jump);
  JumpPath path{{0},{psi},{}};
  double time = 0;
  while (time < end) {
    const auto fly = [&](double dt) { return detail::act(detail::checked_exponential(k,dt),psi); };
    auto last = fly(end-time);
    const double survival = detail::squared(last);
    if (survival > 1+1e-9) throw std::runtime_error("counting: loss of contractivity");
    const double threshold = std::min(rng.uniform(),std::nextafter(1.,0.));
    if (l.jumps.empty() || survival > threshold) {
      detail::normalize(last);
      path.times.push_back(end);
      path.states.push_back(std::move(last));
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
    path.times.push_back(time);
    path.states.push_back(psi);
  }
  return path;
}

} // namespace physis::quantum::open
