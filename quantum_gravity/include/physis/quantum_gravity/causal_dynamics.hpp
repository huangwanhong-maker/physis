// Benincasa–Dowker scalar operators and causal propagators.
// Natural units. Coordinates and lengths in the same unit. Metric (-,+,...,+).
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <physis/spacetime/causal_set.hpp>

namespace physis::quantum_gravity {

// The conformal factor a(x) in ds² = a(x)²(-dη² + dx²) preserves causal
// order. Thin an envelope Poisson process to obtain intensity rho*a(x)^d.
// The caller supplies a bound valid throughout the coordinate diamond.
template<std::size_t d, class ScaleFactor>
std::vector<spacetime::Event<d>> sprinkle_conformal(double duration, double rho, double bound,
                                                   ScaleFactor&& a, calx::random::Stream& rng) {
  static_assert(d == 2 || d == 4);
  const double rate = rho * std::pow(bound,d);
  const double volume = duration > 0 ? spacetime::alexandrov_volume(d,duration) : 0;
  if (!(duration > 0 && rho > 0 && bound > 0 && std::isfinite(rate) && rate > 0 &&
        std::isnormal(volume) && rate*volume < std::vector<spacetime::Event<d>>().max_size()))
    throw std::invalid_argument("sprinkle_conformal: invalid duration, density or conformal bound");
  auto events = spacetime::sprinkle_diamond<d>(duration,rate,rng);
  std::size_t kept = 0;
  for (const auto& event : events) {
    const double scale = a(event);
    if (!(scale > 0 && scale <= bound)) throw std::domain_error("sprinkle_conformal: scale outside its bounds");
    if (rng.uniform() < std::pow(scale/bound,d)) events[kept++] = event;
  }
  events.resize(kept);
  return events;
}

enum class Propagation { retarded, advanced };

// Cache just the order information needed for the two retarded kernels.
// No coordinates are used in their evaluation. Input and output are in
// the time-sorted labeling of spacetime::CausalSet.
template<std::size_t d>
class CausalDynamics {
  static_assert(d == 2 || d == 4);
  struct Term {
    std::size_t index;
    double box;
    bool hop;
  };
  std::vector<std::vector<Term>> past_;
  double density_, scale_, amplitude_;

  void check(std::span<const double> field) const {
    if (field.size() != size()) throw std::invalid_argument("causal field: expected one value per element");
    for (double v : field) if (!std::isfinite(v)) throw std::invalid_argument("causal field: nonfinite value");
  }
  static double square(double mass) {
    if (!(mass >= 0 && std::isfinite(mass*mass))) throw std::invalid_argument("causal field: invalid mass");
    return mass*mass;
  }
  static double finite(long double x) {
    if (!(std::abs(x) <= std::numeric_limits<double>::max())) throw std::overflow_error("causal field: nonfinite result");
    return static_cast<double>(x);
  }

 public:
  // epsilon = (ell / ell_nonlocal)^d is the retention probability.
  // Conditional on keeping x, y is retained with probability epsilon
  // and its n intervening elements have a Binomial(n,epsilon) count.
  CausalDynamics(const spacetime::CausalSet<d>& order, double density, double epsilon = 1)
      : past_(order.size()), density_(density) {
    if (!(density > 0 && std::isfinite(density) && epsilon > 0 && epsilon <= 1 && density*epsilon > 0))
      throw std::invalid_argument("causal field: positive density and retention in (0,1] required");
    const double effective = density*epsilon;
    scale_ = d == 2 ? 2*effective : (4/std::sqrt(6.))*std::sqrt(effective);
    amplitude_ = d == 2 ? .5 : std::sqrt(density)/(2*std::numbers::pi*std::sqrt(6.));
    if (!std::isfinite(scale_)) throw std::overflow_error("causal field: unrepresentable density");

    // Recursing the first four probabilities avoids powers of 1-epsilon
    // with negative exponents and remains defined at epsilon = 1.
    std::vector<double> weights(size());
    std::array<long double,4> bin{1,0,0,0};
    for (double& weight : weights) {
      const auto sum = d == 2 ? 2*(bin[0]-2*bin[1]+bin[2]) : bin[0]-9*bin[1]+16*bin[2]-8*bin[3];
      weight = static_cast<double>(epsilon*sum);
      for (std::size_t k=3; k>0; --k) bin[k] = (1.L-epsilon)*bin[k] + epsilon*bin[k-1];
      bin[0] *= 1.L-epsilon;
    }
    for (std::size_t i=0; i<size(); ++i) {
      for (std::size_t j=0; j<i; ++j) if (order.precedes(j,i)) {
        const auto n = order.interval_size(j,i);
        const bool hop = d == 2 || n == 0;
        if (hop || weights[n] != 0) past_[i].push_back({j,weights[n],hop});
      }
    }
  }

  std::size_t size() const { return past_.size(); }

  // B phi estimates Box phi - R phi/2 in the continuum interior.
  std::vector<double> box(std::span<const double> field) const {
    check(field);
    std::vector<double> result(size());
    for (std::size_t i=0; i<size(); ++i) {
      long double sum = -field[i];
      for (const auto& t : past_[i]) sum += static_cast<long double>(t.box)*field[t.index];
      result[i] = finite(scale_*sum);
    }
    return result;
  }

  std::vector<double> curvature() const {
    auto r = box(std::vector<double>(size(),1.));
    for (auto& v : r) v = finite(-2.L*v);
    return r;
  }

  // Geometric action, (1/2) integral R dV including finite-region
  // boundary effects, without Newton's constant or hbar.
  double action() const {
    long double total = 0;
    for (const auto& row : past_) {
      total += 1;
      for (const auto& t : row) total -= t.box;
    }
    return finite(total*scale_/density_);
  }

  // Exact lower-triangular solve of (-B + m²) phi = source. Includes
  // the diagonal response. This is a different kernel from propagate().
  std::vector<double> solve(std::span<const double> source, double mass = 0) const {
    check(source);
    const long double denominator = static_cast<long double>(scale_) + square(mass);
    std::vector<double> field(size());
    for (std::size_t i=0; i<size(); ++i) {
      long double sum = 0;
      for (const auto& t : past_[i]) sum += static_cast<long double>(t.box)*field[t.index];
      field[i] = finite((source[i]+scale_*sum)/denominator);
    }
    return field;
  }

  // Apply the strictly retarded or advanced chain (2D) or link (4D)
  // kernel K_m = K_0 - (m²/rho) K_0 K_m to point-source strengths.
  // For a sampled continuum source density, supply its values / rho.
  // The flat-spacetime normalization always uses the full sprinkling.
  std::vector<double> propagate(std::span<const double> source, double mass = 0,
                                Propagation direction = Propagation::retarded) const {
    check(source);
    const long double stop = -static_cast<long double>(square(mass))/density_;
    std::vector<long double> sums(size());
    std::vector<double> result(size());
    if (direction == Propagation::retarded) {
      for (std::size_t i=0; i<size(); ++i) {
        long double sum = 0;
        for (const auto& t : past_[i]) if (t.hop) sum += sums[t.index];
        result[i] = finite(amplitude_*sum);
        sums[i] = source[i] + stop*result[i];
      }
    } else {
      for (std::size_t i=size(); i-- > 0;) {
        result[i] = finite(amplitude_*sums[i]);
        const long double strength = source[i] + stop*result[i];
        for (const auto& t : past_[i]) if (t.hop) sums[t.index] += strength;
      }
    }
    return result;
  }

  // Real Pauli–Jordan kernel in the convention K_ret - K_adv.
  std::vector<double> commutator(std::span<const double> source, double mass = 0) const {
    auto result = propagate(source,mass);
    const auto transpose = propagate(source,mass,Propagation::advanced);
    for (std::size_t i=0; i<size(); ++i) result[i] = finite(static_cast<long double>(result[i])-transpose[i]);
    return result;
  }
};

}  // namespace physis::quantum_gravity
