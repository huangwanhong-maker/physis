// Gaussian bath correlations in units hbar = k_B = 1. See quantum/heom.md.
#pragma once

#include <physis/quantum/open_algebra.hpp>
#include <calx/linalg/eigen.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::quantum::heom {

namespace detail {
inline bool finite(Complex z) { return std::isfinite(std::abs(z)); }
inline bool positive(double v) { return std::isfinite(v) && v > 0; }
inline bool nonnegative(double v) { return std::isfinite(v) && v >= 0; }
inline constexpr double tolerance = 1.e-10;
} // namespace detail

// C(t) and C(t)* share the rates, with separate coefficients at each rate.
// Multiple baths are independent, each coupled through one Hermitian operator.
struct Pole {
  Complex rate, forward, backward;
};

class Bath {
public:
  explicit Bath(Operator coupling, double white = 0) : q_(std::move(coupling)), white_(white) {
    open::detail::check(q_, q_.n);
    if (open::detail::norm(q_ - dagger(q_)) > detail::tolerance * open::detail::norm(q_) || !detail::nonnegative(white_))
      throw std::invalid_argument("heom: expected Hermitian coupling and nonnegative white-noise area");
  }

  void decay(double rate, Complex coefficient) {
    if (!detail::positive(rate) || !detail::finite(coefficient)) throw std::invalid_argument("heom: invalid decay");
    if (coefficient != Complex{}) poles_.push_back({rate, coefficient, std::conj(coefficient)});
  }

  // Positive and negative refer to the frequencies in exp[-(damping +/- i omega)t].
  void pair(double damping, double omega, Complex positive, Complex negative) {
    if (!detail::positive(damping) || !detail::positive(omega) || !detail::finite(positive) || !detail::finite(negative))
      throw std::invalid_argument("heom: invalid conjugate pair");
    if (positive == Complex{} && negative == Complex{}) return;
    poles_.insert(poles_.end(),
                  {{{damping, omega}, positive, std::conj(negative)}, {{damping, -omega}, negative, std::conj(positive)}});
  }

  const Operator& coupling() const { return q_; }
  std::span<const Pole> poles() const { return poles_; }
  double white() const { return white_; }

  // At zero, return the right limit of the finite exponential sum. The singular
  // 2*white*delta(t) term is kept separate, and included in the spectrum below.
  Complex correlation(double lag) const {
    if (!std::isfinite(lag)) throw std::invalid_argument("heom: invalid correlation lag");
    Complex c{};
    for (const auto& p : poles_)
      c += p.forward * std::exp(-std::abs(lag) * p.rate);
    if (!detail::finite(c)) throw std::overflow_error("heom: bath correlation overflow");
    return lag < 0 ? std::conj(c) : c;
  }

  // Integral over all t of C(t) exp(+i omega t). Negative values can expose
  // a nonphysical fit or a poorly converged bath expansion. Never clip them.
  double spectrum(double omega) const {
    if (!std::isfinite(omega)) throw std::invalid_argument("heom: invalid frequency");
    double value = white_;
    for (const auto& p : poles_)
      value += std::real(p.forward / (p.rate - Complex(0, omega)));
    if (!std::isfinite(2 * value)) throw std::overflow_error("heom: bath spectrum overflow");
    return 2 * value;
  }

private:
  Operator q_;
  double white_;
  std::vector<Pole> poles_;
};

// A damped harmonic mode coupled through g Q (a + a†). Kappa is the decay rate
// of the occupation, so the correlation decays at kappa/2.
inline Bath damped_mode(Operator q, double g, double omega, double kappa, double occupation = 0) {
  if (!detail::nonnegative(occupation) || !detail::nonnegative(g))
    throw std::invalid_argument("heom: invalid oscillator coupling or occupation");
  Bath b(std::move(q));
  b.pair(kappa / 2, omega, g * g * (occupation + 1), g * g * occupation);
  return b;
}

enum class Expansion { matsubara, pade };

namespace detail {
// Continued fraction for coth(x) truncated to 2N levels. The Jacobi resolvent
// gives poles and residues from ONE symmetric eigensystem, avoiding products
// of differences between nearby roots.
struct ThermalPole {
  double frequency, weight;
};
inline std::vector<ThermalPole> thermal_poles(std::size_t n, Expansion method) {
  std::vector<ThermalPole> poles;
  if (!n) return poles;
  if (method == Expansion::matsubara) {
    poles.reserve(n);
    for (std::size_t k = 0; k < n; ++k)
      poles.push_back({2 * std::numbers::pi * (k + 1), 1});
    return poles;
  }
  if (n > std::vector<double>().max_size() / 4 / n) throw std::length_error("heom: Pade matrix too large");
  calx::linalg::Matrix jacobi(2 * n);
  for (std::size_t i = 1; i < 2 * n; ++i) {
    const double d = 2. * i + 1;
    jacobi(i, i - 1) = jacobi(i - 1, i) = 1 / std::sqrt(d * (d + 2));
  }
  const auto eig = calx::linalg::symmetric_eigen(jacobi);
  for (std::size_t k = 0; k < n; ++k) {
    const double f = -2 / eig.values[k], component = eig.vectors(0, k);
    poles.push_back({f, f * f * component * component / 12});
  }
  return poles;
}
} // namespace detail

// J(w) = 2 lambda gamma w/(w² + gamma²). Retain the Drude pole and nk
// thermal poles. Optionally replace omitted integrated area by white noise.
inline Bath drude_lorentz(Operator q, double lambda, double gamma, double temperature, std::size_t nk,
                          Expansion method = Expansion::matsubara, bool terminator = true) {
  if (!(detail::nonnegative(lambda) && detail::positive(gamma) && detail::positive(temperature)) ||
      (method != Expansion::matsubara && method != Expansion::pade))
    throw std::invalid_argument("heom: invalid Drude-Lorentz parameters");
  if (lambda == 0) return Bath(std::move(q));

  const long double x = static_cast<long double>(gamma) / (2 * static_cast<long double>(temperature));
  if (!std::isfinite(x) || !(x > 0) || std::abs(std::sin(x)) <= 1e-10L * std::min(x, 1.L))
    throw std::invalid_argument("heom: degenerate thermal and Drude poles");
  const long double cot = 1 / std::tan(x);
  // Avoid subtracting two large nearly equal terms at high temperature.
  const long double x2 = x * x;
  long double remainder =
      lambda * (x < .001L ? x * (1.L / 3 + x2 * (1.L / 45 + x2 * (2.L / 945 + x2 / 4725))) : 1 / x - cot);
  long double magnitude = std::abs(remainder);
  std::vector<std::pair<double, double>> terms;
  for (const auto& thermal : detail::thermal_poles(nk, method)) {
    const long double nu = static_cast<long double>(temperature) * thermal.frequency;
    if (std::abs(nu - gamma) <= 1e-10L * std::max(nu, static_cast<long double>(gamma)))
      throw std::invalid_argument("heom: degenerate expansion poles");
    const long double area = 4.L * lambda * gamma * temperature * thermal.weight / ((nu - gamma) * (nu + gamma));
    remainder -= area;
    magnitude += std::abs(area);
    terms.emplace_back(static_cast<double>(nu), static_cast<double>(area * nu));
  }
  if (terminator && remainder < -1e-12L * magnitude)
    throw std::invalid_argument("heom: negative white-noise remainder, increase the expansion order");
  Bath bath(std::move(q), terminator ? static_cast<double>(std::max(0.L, remainder)) : 0);
  const long double prefactor = static_cast<long double>(lambda) * gamma;
  bath.decay(gamma, {static_cast<double>(prefactor * cot), -lambda * gamma});
  for (const auto& [nu, c] : terms)
    bath.decay(nu, c);
  return bath;
}
} // namespace physis::quantum::heom
