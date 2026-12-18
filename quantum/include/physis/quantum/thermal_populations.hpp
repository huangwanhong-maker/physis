// Stationary populations and heat noise for a nondegenerate system
// in the fully secular regime. Avoid a d^2 by d^2 Liouville matrix.
#pragma once

#include <physis/quantum/thermal_generator.hpp>

namespace physis::quantum::thermal {
struct Populations {
  Vector energies, probabilities; // ascending energy order
  Operator state;
  calx::linalg::Matrix generator;          // columns act on probability vectors
  std::vector<calx::linalg::Matrix> rates; // off-diagonal rates for each reservoir
  Vector currents;                         // heat into system per time
  calx::linalg::Matrix noise;              // covariance of integrated heats per unit time in long-time limit
  double production, residual, minimum_level_spacing, minimum_bohr_separation, maximum_exit_rate;
};

namespace detail {
inline calx::linalg::Matrix rates(const Eigenbasis& e, const Reservoir& bath) {
  auto n = e.u.n;
  temperature(bath.temperature);
  if (!bath.emission || bath.couplings.empty() || bath.couplings.size() > 64)
    throw std::invalid_argument("thermal: invalid reservoir");
  Operators q;
  Vector bound;
  auto ud = dagger(e.u);
  for (auto& a : bath.couplings) {
    q.push_back(ud * hermitian(a, n) * e.u);
    bound.push_back(roundoff * norm(a));
  }
  calx::linalg::Matrix rates(n);
  for (Index low = 0; low < n; ++low)
    for (Index high = low + 1; high < n; ++high) {
      bool active = false;
      for (Index k = 0; k < q.size(); ++k)
        if (std::abs(q[k](low, high)) > bound[k]) active = true;
      if (!active) continue;
      auto w = finite(e.energies[high] - e.energies[low]);
      double down = 0;
      for (const auto& row : factors(bath.emission(w), q.size(), false)) {
        Complex value = 0;
        for (Index j = 0; j < q.size(); ++j)
          value += row[j] * q[j](low, high);
        down += std::norm(value);
      }
      rates(low, high) = finite(down);
      rates(high, low) = down * std::exp(-w / bath.temperature);
    }
  return rates;
}
} // namespace detail

inline Populations populations(const Operator& h, const std::vector<Reservoir>& reservoirs,
                               double rank_tolerance = 1.e-12) {
  using calx::linalg::Matrix;
  using detail::finite;
  const auto n = h.n, m = reservoirs.size();
  if (n < 2 || n > 128 || !m || m > 64)
    throw std::invalid_argument("thermal: require 2 to 128 states and 1 to 64 reservoirs");
  open::detail::tolerance(rank_tolerance);
  detail::Eigenbasis e(h);
  auto energy = e.energies;
  auto minimum = finite(energy.back() - energy.front());
  auto resolution = minimum * detail::roundoff;
  for (Index i = 1; i < n; ++i)
    minimum = std::min(minimum, energy[i] - energy[i - 1]);
  if (!(minimum > resolution)) throw std::domain_error("thermal: unresolved or degenerate levels require a block solver");

  Vector gaps{0};
  for (Index i = 0; i < n; ++i)
    for (Index j = i + 1; j < n; ++j)
      gaps.push_back(energy[j] - energy[i]);
  std::sort(gaps.begin(), gaps.end());
  double previous = 0, separation = minimum;
  for (auto g : gaps)
    if (g - previous > resolution) {
      separation = std::min(separation, g - previous);
      previous = g;
    }

  std::vector<Matrix> rates;
  Matrix generator(n);
  for (auto& bath : reservoirs) {
    rates.push_back(detail::rates(e, bath));
    for (Index i = 0; i < n; ++i)
      for (Index j = 0; j < n; ++j) {
        auto r = rates.back()(i, j);
        generator(i, j) = finite(generator(i, j) + r);
        generator(j, j) = finite(generator(j, j) - r);
      }
  }
  double scale = 0;
  for (Index i = 0; i < n; ++i)
    scale = std::max(scale, -generator(i, i));
  if (!(scale > 0)) throw std::domain_error("thermal: no resolved population dynamics");
  calx::linalg::Rectangular a(n + 1, n);
  for (Index j = 0; j < n; ++j) {
    a(n, j) = 1;
    for (Index i = 0; i < n; ++i)
      a(i, j) = generator(i, j) / scale;
  }
  auto factor = calx::linalg::qr(std::move(a), true, rank_tolerance);
  if (factor.rank != n) throw std::domain_error("thermal: population dynamics lack a resolved unique steady state");
  Vector rhs(n + 1);
  rhs[n] = 1;
  auto p = calx::linalg::least_squares(factor, rhs);
  double sum = 0;
  for (auto& value : p) {
    if (finite(value) < -detail::tolerance) throw std::runtime_error("thermal: negative stationary probability");
    value = std::max(value, 0.);
    sum += value;
  }
  if (!(sum > 0)) throw std::runtime_error("thermal: invalid normalization");
  for (auto& value : p)
    value /= sum;
  double residual = 0;
  for (Index i = 0; i < n; ++i) {
    double r = 0;
    for (Index j = 0; j < n; ++j)
      r += generator(i, j) * p[j];
    residual = std::max(residual, std::abs(finite(r)));
  }
  if (residual > detail::tolerance * scale) throw std::runtime_error("thermal: population residual too large");

  // For the tilted generator, the right eigenvector derivative solves
  // G p'_a = (J_a I - G'_a) p, sum p'_a=0. Include the direct shot term.
  Vector currents(m);
  std::vector<Vector> read(m, Vector(n)), slope;
  Matrix noise(m);
  double production = 0;
  for (Index b = 0; b < m; ++b) {
    rhs.assign(n + 1, 0.);
    for (Index i = 0; i < n; ++i)
      for (Index j = 0; j < n; ++j) {
        double heat = energy[i] - energy[j];
        double rate = heat * rates[b](i, j);
        read[b][j] += rate;
        currents[b] += rate * p[j];
        noise(b, b) += heat * (rate * p[j]);
        rhs[i] -= rate * p[j];
      }
    production = finite(production - currents[b] / reservoirs[b].temperature);
    for (Index j = 0; j < n; ++j)
      rhs[j] = finite((rhs[j] + currents[b] * p[j]) / scale);
    slope.push_back(calx::linalg::least_squares(factor, rhs));
  }
  for (Index a = 0; a < m; ++a)
    for (Index b = 0; b < m; ++b) {
      for (Index k = 0; k < n; ++k)
        noise(a, b) += read[a][k] * slope[b][k] + read[b][k] * slope[a][k];
      finite(noise(a, b));
    }
  for (auto& v : energy)
    v = finite(v + e.origin);
  auto state = e.diagonal(p);
  return {std::move(energy), std::move(p),
          std::move(state),  std::move(generator),
          std::move(rates),  std::move(currents),
          std::move(noise),  production,
          residual,          minimum,
          separation,        scale};
}
} // namespace physis::quantum::thermal
