// Riemann theta with half characteristics and scaled derivatives, DLMF 21.2, 21.3.
// Shifted ellipsoid enumeration and shell bounds are derived in geometry/jacobian.md (6)-(11).
#pragma once

#include "period_matrix.hpp"

#include <array>
#include <numbers>

namespace physis::geometry {

struct ThetaCharacteristic {
  std::vector<unsigned> epsilon, delta; // twice the upper and lower half-characteristics
  bool odd() const {
    if (epsilon.size() != delta.size()) throw std::invalid_argument("theta: mismatched characteristics");
    unsigned parity = 0;
    for (std::size_t i = 0; i < epsilon.size(); ++i) {
      if (epsilon[i] > 1 || delta[i] > 1) throw std::invalid_argument("theta: characteristic entries must be bits");
      parity ^= epsilon[i] & delta[i];
    }
    return parity != 0;
  }
};

struct ThetaOptions {
  double absolute_tail = 1.e-13;     // common target on scaled value and each scaled partial
  std::size_t max_nodes = 1'000'000; // partial integer assignments included
};

struct ThetaJet {
  using C = PeriodMatrix::Scalar;
  // A single factor exp(-log_scale) applied AFTER complex differentiation.
  double log_scale;
  C scaled_value;
  PeriodMatrix::Point scaled_gradient;
  PeriodMatrix::Rows scaled_hessian;
  std::array<double, 3> tail_bound; // orders 0, 1, 2. Analytic truncation only.
  double radius, mass;              // ellipsoid radius, sum of included scaled absolute values
  std::size_t nodes, terms;

  // Heat equation for the independent variables tau_ij = tau_ji.
  C scaled_period_partial(std::size_t i, std::size_t j) const {
    return scaled_hessian.at(i).at(j) / C(0, (i == j ? 4. : 2.) * std::numbers::pi);
  }
};

namespace theta_detail {
using Real = long double;
using C = std::complex<Real>;
constexpr Real pi = std::numbers::pi_v<Real>;
constexpr Real max_coordinate = 0x1p24L; // half-integer outer products are then exact
struct Accumulator {
  C total{}, remainder{};
  void add(C term) {
    const C y = term - remainder, next = total + y;
    remainder = (next - total) - y;
    total = next;
  }
};

inline PeriodMatrix::Scalar narrow(C z) {
  if (!(std::abs(z.real()) <= std::numeric_limits<double>::max() &&
        std::abs(z.imag()) <= std::numeric_limits<double>::max()))
    throw std::domain_error("theta: unresolved derivative");
  return {static_cast<double>(z.real()), static_cast<double>(z.imag())};
}

// Phase is in units of pi. Reduce a product mod two, retaining the low product
// bits. a is a half-integer (linear) or quarter-integer (quadratic) coefficient.
inline Real phase_product(Real a, Real b) {
  const auto p = a * b;
  return std::remainder(p, 2.L) + std::fma(a, b, -p);
}

struct Truncation {
  std::array<double, 3> tail;
  Real radius;
};

inline Truncation truncate(const std::vector<double>& sizes, Real offset, double tolerance) {
  const Real width = *std::max_element(sizes.begin(), sizes.end());
  const auto log_shell = [&](Real r, unsigned order) {
    Real log_bound = -pi * r * r;
    for (auto s : sizes)
      log_bound += std::log1p(2 * (r + 1) * s);
    if (order) log_bound += order * std::log(2 * pi * (offset + width * (r + 1)));
    return log_bound;
  };
  // The ratio of successive shell majorants is decreasing. Their sum is
  // bounded by a geometric series once the first ratio is below one.
  Truncation out{};
  for (Real r = 1; r <= 2048; r += .125L) {
    bool done = true;
    for (unsigned k = 0; k < 3; ++k) {
      const auto first = log_shell(r, k), ratio = std::exp(log_shell(r + 1, k) - first);
      if (!(ratio < 1)) {
        done = false;
        break;
      }
      const auto log_tail = first - std::log1p(-ratio);
      if (!(log_tail < std::log(static_cast<Real>(tolerance)))) {
        done = false;
        break;
      }
      out.tail[k] = std::nextafter(static_cast<double>(std::exp(log_tail)), std::numeric_limits<double>::infinity());
      if (out.tail[k] > tolerance) {
        done = false;
        break;
      }
    }
    if (done) {
      out.radius = r;
      return out;
    }
  }
  throw std::domain_error("theta: unresolved truncation bound");
}

struct Slice {
  Real previous, base;
  std::int64_t next, last;
};
} // namespace theta_detail

// z and tau are dimensionless coordinates in a fixed marking. No modular transformation
// is applied. Each ellipsoid point contributes to all first and second derivatives.
inline ThetaJet riemann_theta(const PeriodMatrix& tau, const PeriodMatrix::Point& z,
                              const ThetaCharacteristic& characteristic = {}, ThetaOptions options = {}) {
  using namespace theta_detail;
  const auto g = tau.genus();
  if (!(options.absolute_tail >= std::numeric_limits<double>::min() && options.absolute_tail <= 1) || !options.max_nodes)
    throw std::invalid_argument("theta: invalid tail target or enumeration budget");
  characteristic.odd(); // checks both bit vectors
  const bool trivial = characteristic.epsilon.empty();
  if (!trivial && characteristic.epsilon.size() != g)
    throw std::invalid_argument("theta: characteristic dimension mismatch");

  const auto vertical = tau.vertical(z);
  std::vector<Real> alpha(g), linear(g), offset(g), u(g), shifted(g);
  Real largest = 0, log_scale = 0;
  for (std::size_t i = 0; i < g; ++i) {
    alpha[i] = trivial ? 0 : .5L * characteristic.epsilon[i];
    linear[i] = 2 * std::remainder(static_cast<Real>(z[i].real()), 2.L) + (trivial ? 0 : characteristic.delta[i]);
    offset[i] = vertical[i] + alpha[i];
    largest = std::max(largest, std::abs(static_cast<Real>(vertical[i])));
    log_scale += pi * static_cast<Real>(vertical[i]) * z[i].imag();
  }
  if (!(largest < max_coordinate && log_scale >= 0 && log_scale <= std::numeric_limits<double>::max()))
    throw std::domain_error("theta: unresolved Gaussian center or scale");
  auto truncation = truncate(tau.coordinate_radii(), largest, options.absolute_tail);
  const auto radius = truncation.radius;
  const auto limit = radius * radius;
  const auto& L = tau.lower_factor();
  Accumulator value;
  std::vector<Accumulator> first(g), second(g * g);
  Real mass = 0;
  std::size_t nodes = 0, terms = 0;
  const auto include = [&](Real squared) {
    ++terms;
    Real phase = 0;
    for (std::size_t i = 0; i < g; ++i) {
      phase += phase_product(u[i], linear[i]);
      for (std::size_t j = 0; j <= i; ++j)
        phase +=
            phase_product((i == j ? 1.L : 2.L) * u[i] * u[j], std::remainder(static_cast<Real>(tau(i, j).real()), 8.L));
    }
    const Real amplitude = std::exp(-pi * squared);
    mass += amplitude;
    const C term = std::polar(amplitude, pi * std::remainder(phase, 2.L));
    value.add(term);
    for (std::size_t i = 0; i < g; ++i) {
      first[i].add(C(0, 2 * pi * u[i]) * term);
      for (std::size_t j = 0; j <= i; ++j)
        second[i * g + j].add((-4 * pi * pi * u[i] * u[j]) * term);
    }
  };

  // Enumerate from the last coordinate. In row i of L^T all higher coordinates
  // have already been chosen. Include a small guard around each interval endpoint.
  std::vector<Slice> slices(g);
  const auto slice = [&](std::size_t i, Real previous) {
    Real base = 0;
    for (std::size_t j = i + 1; j < g; ++j)
      base += L(j, i) * shifted[j];
    const Real center = -offset[i] - base / L(i, i);
    const Real half = std::sqrt(std::max(0.L, limit - previous)) / L(i, i);
    const Real pad = 32 * std::numeric_limits<double>::epsilon() * (1 + std::abs(center) + half);
    if (!(std::abs(center) + half + pad < max_coordinate))
      throw std::domain_error("theta: ellipsoid too wide for resolved phases");
    slices[i] = {previous, base, static_cast<std::int64_t>(std::ceil(center - half - pad)),
                 static_cast<std::int64_t>(std::floor(center + half + pad))};
  };
  const auto guard = 64 * std::numeric_limits<double>::epsilon() * limit;
  std::size_t i = g - 1;
  slice(i, 0);
  while (i < g) {
    auto& state = slices[i];
    if (state.next > state.last) {
      ++i;
      continue;
    }
    if (nodes == options.max_nodes) throw std::length_error("theta: ellipsoid search budget exhausted");
    ++nodes;
    u[i] = static_cast<Real>(state.next++) + alpha[i];
    shifted[i] = u[i] + vertical[i];
    const Real component = state.base + L(i, i) * shifted[i];
    const Real squared = state.previous + component * component;
    if (squared > limit + guard) continue;
    if (i) {
      --i;
      slice(i, squared);
    } else
      include(squared);
  }
  ThetaJet out{static_cast<double>(log_scale),
               narrow(value.total),
               PeriodMatrix::Point(g),
               PeriodMatrix::Rows(g, PeriodMatrix::Point(g)),
               truncation.tail,
               static_cast<double>(radius),
               static_cast<double>(mass),
               nodes,
               terms};
  for (std::size_t k = 0; k < g; ++k) {
    out.scaled_gradient[k] = narrow(first[k].total);
    for (std::size_t j = 0; j <= k; ++j)
      out.scaled_hessian[k][j] = out.scaled_hessian[j][k] = narrow(second[k * g + j].total);
  }
  return out;
}

} // namespace physis::geometry
