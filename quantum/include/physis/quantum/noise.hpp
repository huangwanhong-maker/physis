// Finite-time noise spectroscopy under ideal instantaneous pi rotations, H/hbar = beta(t) Z/2.
// See quantum/noise.md for units, the two-sided spectrum convention and the distinction between
// the Gaussian approximation and a fluctuator with the same second-order spectrum.
#pragma once

#include <calx/quadrature/gauss.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <concepts>
#include <cstddef>
#include <limits>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::quantum::noise {
namespace detail {
inline bool nonnegative(double x) { return x >= 0 && std::isfinite(x); }
inline bool positive(double x) { return x > 0 && std::isfinite(x); }
inline double checked(double x) {
  if (!std::isfinite(x)) throw std::overflow_error("noise spectroscopy: non-finite result");
  return x;
}
inline double sinc(double x) { return x == 0 ? 1 : std::sin(x) / x; }
} // namespace detail

// Starts with sign +1. Absolute times must be strictly inside (0,T).
class Sequence {
  double duration_;
  std::vector<double> pulses_;

public:
  explicit Sequence(double duration, std::vector<double> pulses = {}) : duration_(duration), pulses_(std::move(pulses)) {
    if (!detail::positive(duration)) throw std::invalid_argument("noise: positive finite duration required");
    double previous = 0;
    for (double t : pulses_) {
      if (!(t > previous && t < duration)) throw std::invalid_argument("noise: pulse times out of order or outside (0,T)");
      previous = t;
    }
  }
  double duration() const noexcept { return duration_; }
  std::span<const double> pulses() const noexcept { return pulses_; }
  template <class F> void segments(F&& f) const {
    double begin = 0, sign = 1;
    for (double t : pulses_) {
      f(begin, t, sign);
      begin = t;
      sign = -sign;
    }
    f(begin, duration_, sign);
  }
};

// Equally spaced pi pulses with half intervals at the ends. n=1 is Hahn echo, n=0 is Ramsey.
inline Sequence cpmg(double duration, std::size_t n) {
  std::vector<double> t(n);
  for (std::size_t j = 0; j < n; ++j)
    t[j] = duration * ((j + .5) / n);
  return Sequence(duration, std::move(t));
}
inline Sequence uhrig(double duration, std::size_t n) {
  std::vector<double> t(n);
  for (std::size_t j = 0; j < n; ++j) {
    const double s = std::sin((.5 * std::numbers::pi) * (j + 1.) / (n + 1.));
    t[j] = duration * (s * s);
  }
  return Sequence(duration, std::move(t));
}

// Equal clock ticks. Global sign is fixed to +1 so the complex filter has an unambiguous phase.
inline Sequence binary(double duration, std::span<const int> signs) {
  if (signs.empty() || signs.front() != 1)
    throw std::invalid_argument("noise: nonempty modulation starting at +1 required");
  std::vector<double> pulses;
  for (std::size_t j = 1; j < signs.size(); ++j) {
    if (signs[j] != 1 && signs[j] != -1) throw std::invalid_argument("noise: binary signs must be +1 or -1");
    if (signs[j] != signs[j - 1]) pulses.push_back(duration * (static_cast<double>(j) / signs.size()));
  }
  return Sequence(duration, std::move(pulses));
}

// Integral of y(t) exp(i omega t). Integrate each interval about its midpoint to retain the DC limit.
inline std::complex<double> filter(const Sequence& seq, double omega) {
  if (!std::isfinite(omega)) throw std::invalid_argument("noise: non-finite angular frequency");
  detail::checked(omega * seq.duration());
  std::complex<double> sum{}, correction{};
  seq.segments([&](double a, double b, double sign) {
    const double phase = omega * std::midpoint(a, b), weight = sign * (b - a) * detail::sinc(.5 * (omega * (b - a)));
    const auto term = weight * std::complex<double>(std::cos(phase), std::sin(phase)) - correction;
    const auto next = sum + term;
    correction = (next - sum) - term;
    sum = next;
  });
  detail::checked(std::abs(sum));
  return sum;
}

// Repeat a pulse block without a seam pulse. Odd blocks flip the starting
// sign on alternate copies. Construction and filter evaluation do not unroll the train.
class Repeated {
  Sequence block_;
  std::size_t count_;
  double duration_;

public:
  Repeated(Sequence block, std::size_t count)
      : block_(std::move(block)), count_(count), duration_(block_.duration() * count) {
    if (!count || count > 9007199254740992ULL || !detail::positive(duration_))
      throw std::invalid_argument("noise: invalid repetition count or train duration");
  }
  const Sequence& block() const noexcept { return block_; }
  std::size_t count() const noexcept { return count_; }
  double duration() const noexcept { return duration_; }
};

inline std::complex<double> filter(const Repeated& train, double omega) {
  const auto y = filter(train.block(), omega);
  if (train.count() == 1) return y;
  detail::checked(omega * train.duration());
  constexpr long double pi = std::numbers::pi_v<long double>;
  const long double phase = static_cast<long double>(omega) * train.block().duration();
  const bool odd = train.block().pulses().size() % 2;
  if (omega == 0) return y * static_cast<double>(odd ? train.count() % 2 : train.count());
  const long double h = .5L * std::remainder(phase + (odd ? pi : 0), 2 * pi);
  // Sum exp(2 i k h) through k=N-1, with its analytic limit at resonance.
  const long double n = train.count();
  const double ratio = static_cast<double>(h == 0 ? n : std::sin(n * h) / std::sin(h));
  const double angle = static_cast<double>(std::remainder((n - 1) * h, 2 * pi));
  const auto result = y * (ratio * std::complex<double>(std::cos(angle), std::sin(angle)));
  detail::checked(std::abs(result));
  return result;
}

template <class T>
concept FilterControl = std::same_as<T, Sequence> || std::same_as<T, Repeated>;

// Coefficients of chi = -log W for a flat two-sided density and for C(dt)=variance*cos(omega*dt).
inline double white(const FilterControl auto& seq) { return .5 * seq.duration(); }
inline double line(const FilterControl auto& seq, double omega) {
  return detail::checked(.5 * std::norm(filter(seq, omega)));
}

// Positive half of a real, even two-sided density. Panel phase width <= 2 pi for the fastest
// interference in |Y|^2. Split intervals at features of S and refine min_panels separately.
template <class Spectrum>
double integrate(const FilterControl auto& seq, double lower, double upper, Spectrum&& spectrum,
                 std::size_t min_panels = 1) {
  constexpr double tau = 2 * std::numbers::pi;
  constexpr std::size_t max_panels = 1'000'000;
  if (!detail::nonnegative(lower) || !detail::positive(upper) || !(lower < upper) || min_panels == 0 ||
      min_panels > max_panels)
    throw std::invalid_argument("noise: invalid frequency interval or quadrature budget");
  const double required = std::ceil((upper - lower) * seq.duration() / tau);
  if (required > max_panels) throw std::length_error("noise: split the spectrum into smaller intervals");
  const std::size_t n = std::max(min_panels, static_cast<std::size_t>(required));
  static const auto gl = calx::quadrature::gauss_legendre(16);
  long double result = 0;
  double a = lower;
  for (std::size_t k = 1; k <= n; ++k) {
    const double b = std::lerp(lower, upper, static_cast<double>(k) / n);
    const double mid = std::midpoint(a, b), h = (b - a) * .5;
    if (!(mid > a && mid < b)) throw std::range_error("noise: quadrature panel below frequency resolution");
    for (std::size_t i = 0; i < gl.x.size(); ++i) {
      const double w = mid + h * gl.x[i];
      const double s = spectrum(w);
      if (!detail::nonnegative(s)) throw std::invalid_argument("noise: expected finite nonnegative spectral density");
      const long double y = std::abs(filter(seq, w));
      result += static_cast<long double>(s) * h * gl.w[i] * y * y;
    }
    a = b;
  }
  return detail::checked(static_cast<double>(result / tau));
}

// Excess above any white floor in each pair of adjacent angular-frequency edges.
inline std::vector<double> bands(const FilterControl auto& seq, std::span<const double> edges,
                                 std::size_t min_panels = 1) {
  if (edges.size() < 2) throw std::invalid_argument("noise: expected at least one frequency band");
  std::vector<double> row;
  row.reserve(edges.size() - 1);
  for (std::size_t j = 1; j < edges.size(); ++j)
    row.push_back(integrate(seq, edges[j - 1], edges[j], [](double) { return 1.; }, min_panels));
  return row;
}

// Exact Gaussian chi for C(dt) = sigma^2 exp(-|dt|/tau). With u=t/tau and f'=y-f,
// integral y f du = f(T)^2/2 + integral f^2 du. A nonnegative representation for
// the integral on each interval avoids cancelling O(T^2) terms in a nearly static echo.
inline double ornstein_uhlenbeck(const Sequence& seq, double sigma, double tau) {
  if (!detail::nonnegative(sigma) || !detail::positive(tau))
    throw std::invalid_argument("noise: invalid OU scale or correlation time");
  if (!sigma) return 0;
  long double f = 0, integral = 0;
  seq.segments([&](double a, double b, double sign) {
    const long double x = static_cast<long double>(b - a) / tau, z = -std::expm1(-x);
    // Mean and integrated squared deviation of 1-exp(-u), u in [0,x].
    long double mean = 1 - z / x, scatter = z * (mean - z / 2);
    if (x < .125L) {
      mean = 0;
      scatter = 0;
      long double term = x / 2;
      for (int n = 1; n <= 14; ++n) {
        mean += term;
        scatter -= .5L * (n - 1) * term;
        term *= -x / (n + 2);
      }
      scatter *= z;
    }
    const long double delta = sign - f, m = f + delta * mean;
    integral += x * m * m + delta * delta * scatter;
    f += delta * z;
  });
  const long double scale = static_cast<long double>(sigma) * tau;
  return detail::checked(static_cast<double>(scale * scale * (integral + .5L * f * f)));
}

// Exact signed coherence for a stationary symmetric two-state fluctuator beta=+/-amplitude.
// Each state escapes at rate gamma. W and the signed conditional quadrature evolve under
// [0,-a*y; a*y,-2*gamma]. Factor both real exponentials before evaluating a slow overdamped mode.
inline double telegraph(const Sequence& seq, double amplitude, double gamma) {
  if (!detail::nonnegative(amplitude) || !detail::nonnegative(gamma))
    throw std::invalid_argument("noise: invalid telegraph parameters");
  if (!amplitude) return 1;
  const long double a = amplitude, g = gamma, k = std::sqrt(std::abs(g - a) * (g + a));
  long double w = 1, v = 0;
  seq.segments([&](double begin, double end, double y) {
    const long double dt = end - begin;
    long double c, s;
    if (g > a) {
      const long double slow = std::exp(-(a / (g + k)) * a * dt);
      const long double z = -std::expm1(-2 * k * dt);
      c = slow * (1 - z / 2);
      s = slow * z / (2 * k);
    } else {
      const long double r = std::exp(-g * dt);
      c = r * std::cos(k * dt);
      s = r * (k == 0 ? dt : std::sin(k * dt) / k);
    }
    const long double w1 = (c + g * s) * w - y * a * s * v;
    v = (c - g * s) * v + y * a * s * w;
    w = w1;
  });
  return detail::checked(static_cast<double>(w));
}

} // namespace physis::quantum::noise
