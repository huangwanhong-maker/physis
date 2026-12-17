// The light of a black body at each frequency (Planck 1900; Rybicki and Lightman 1979, Radiative Processes in
// Astrophysics, §1.5; Mather et al. 1999, ApJ 512, 511, for brightness temperatures).
//
// With x = hν/(kT):
//
//   B_ν = (2hν³/c²) / (eˣ − 1)        W m⁻² Hz⁻¹ sr⁻¹,     B_λ = (2hc²/λ⁵) / (e^{hc/λkT} − 1)   W m⁻³ sr⁻¹,
//   ∂B_ν/∂T = (2k ν²/c²) x² eˣ/(eˣ − 1)²,
//   ν_max = 2.82143937… kT/h,  λ_max T = hc/(4.96511423… k) (Wien's laws: x = 3(1 − e^{−x}) and 5(1 − e^{−x})),
//   n_γ = (2ζ(3)/π²) (kT/ħc)³,   u_γ = (4σ/c) T⁴,
//   F(x) = (15/π⁴) ∫₀ˣ t³/(eᵗ − 1) dt, the fraction of the energy below x: for x < 1 the series
//          x³ [1/3 − x/8 + x²/60 − x⁴/5040 + …] in the Bernoulli numbers, above it
//          1 − (15/π⁴) Σ_k e^{−kx} (x³/k + 3x²/k² + 6x/k³ + 6/k⁴).
//
// Two temperatures name an intensity: the brightness temperature, that of the black body as bright at ν, and
// the Rayleigh–Jeans (antenna) temperature c² I/(2kν²), in which intensities add.
//
// The mean opacity of matter near equilibrium is Rosseland's, 1/κ_R = ∫ κ_ν⁻¹ ∂B/∂T dν / ∫ ∂B/∂T dν, and the
// mean for emission Planck's, κ_P = ∫ κ_ν B_ν dν / ∫ B_ν dν; both are taken in x (Mihalas and Mihalas 1984,
// §81–82). κ is given as a function of x.
//
// Units: SI, per steradian.
//
// Checks: tests/check_planck.cpp.

#pragma once

#include <cmath>
#include <numbers>
#include <stdexcept>

#include <calx/quadrature/gauss_kronrod.hpp>
#include <physis/radiation/black_body.hpp>
#include <physis/units/constants.hpp>

namespace physis::radiation {

inline constexpr double wien_frequency_root = 2.8214393721220788934;   // x = 3(1 − e^{−x})
inline constexpr double wien_wavelength_root = 4.9651142317442763037;  // x = 5(1 − e^{−x})

// hν/(kT).
inline double photon_ratio(double frequency, double temperature) { return units::si::planck * frequency / (units::si::boltzmann * temperature); }

inline double planck_frequency(double frequency, double temperature) {
  if (!(frequency > 0) || !(temperature > 0)) throw std::domain_error("planck_frequency: a frequency and a temperature are positive");
  const double c = units::si::speed_of_light;
  return 2 * units::si::planck * frequency * frequency * frequency / (c * c) / std::expm1(photon_ratio(frequency, temperature));
}

inline double planck_wavelength(double wavelength, double temperature) {
  if (!(wavelength > 0) || !(temperature > 0)) throw std::domain_error("planck_wavelength: a wavelength and a temperature are positive");
  const double c = units::si::speed_of_light;
  return 2 * units::si::planck * c * c / std::pow(wavelength, 5) / std::expm1(photon_ratio(c / wavelength, temperature));
}

// ∂B_ν/∂T.
inline double planck_slope(double frequency, double temperature) {
  const double x = photon_ratio(frequency, temperature), c = units::si::speed_of_light, d = -std::expm1(-x);
  return 2 * units::si::boltzmann * frequency * frequency / (c * c) * x * x * std::exp(-x) / (d * d);
}

inline double peak_frequency(double temperature) { return wien_frequency_root * units::si::boltzmann * temperature / units::si::planck; }
inline double peak_wavelength(double temperature) { return units::si::planck * units::si::speed_of_light / (wien_wavelength_root * units::si::boltzmann * temperature); }

// The temperature of the black body as bright as `intensity` (W m⁻² Hz⁻¹ sr⁻¹) at a frequency.
inline double brightness_temperature(double frequency, double intensity) {
  const double c = units::si::speed_of_light, h = units::si::planck;
  return h * frequency / units::si::boltzmann / std::log1p(2 * h * frequency * frequency * frequency / (c * c * intensity));
}

inline double antenna_temperature(double frequency, double intensity) {
  const double c = units::si::speed_of_light;
  return c * c * intensity / (2 * units::si::boltzmann * frequency * frequency);
}

// Photons per m³ and their energy, J/m³.
inline double photon_density(double temperature) {
  const double k = units::si::boltzmann * temperature * 2 * std::numbers::pi / (units::si::planck * units::si::speed_of_light);
  return 2 * 1.2020569031595942854 / (std::numbers::pi * std::numbers::pi) * k * k * k;
}
inline double radiation_energy_density(double temperature) { return 4 * stefan_boltzmann / units::si::speed_of_light * std::pow(temperature, 4); }

// F(x): the fraction of a black body's energy below hν = x kT.
inline double energy_fraction_below(double x) {
  if (!(x > 0)) return 0;
  const double norm = 15 / std::pow(std::numbers::pi, 4);
  if (x < 1) {
    // t/(eᵗ − 1) = 1 − t/2 + Σ B_{2k} t^{2k}/(2k)!
    static constexpr double b[] = {1.0 / 12, -1.0 / 720, 1.0 / 30240, -1.0 / 1209600, 1.0 / 47900160, -691.0 / 1307674368000.0, 1.0 / 74724249600.0, -3617.0 / 10670622842880000.0, 43867.0 / 5109094217170944000.0, -174611.0 / 802857662698291200000.0};
    double sum = 1.0 / 3 - x / 8, p = x * x;
    for (int k = 1; k <= 10; k++, p *= x * x) sum += b[k - 1] * p / (2 * k + 3);
    return norm * x * x * x * sum;
  }
  double rest = 0;
  for (int k = 1; k < 80; k++) {
    const double i = 1.0 / k, t = std::exp(-k * x) * i * (x * x * x + i * (3 * x * x + i * (6 * x + 6 * i)));
    rest += t;
    if (t < 1e-17 * rest) break;
  }
  return 1 - norm * rest;
}

// Rosseland's and Planck's means of an opacity κ(x), x = hν/(kT). Where κ has edges, pass where they are.
namespace detail {
template <class F>
inline double over_spectrum(F&& f, std::initializer_list<double> edges) {
  double a = 0, sum = 0;
  const auto piece = [&](double b) { if (b > a) { sum += calx::quadrature::integrate(f, a, b, 0.0, 1e-12).value; a = b; } };
  for (double e : edges) piece(e);
  piece(std::max(a, 1.0));
  piece(std::max(a, 10.0));
  piece(std::max(a + 1, 60.0));
  return sum;
}
}  // namespace detail

template <class Opacity>
inline double rosseland_mean(Opacity&& kappa, std::initializer_list<double> edges = {}) {
  const auto w = [](double x) { if (x == 0) return 0.0; const double d = -std::expm1(-x); return std::pow(x, 4) * std::exp(-x) / (d * d); };
  return 4 * std::pow(std::numbers::pi, 4) / 15 / detail::over_spectrum([&](double x) { return x == 0 ? 0.0 : w(x) / kappa(x); }, edges);
}

template <class Opacity>
inline double planck_mean(Opacity&& kappa, std::initializer_list<double> edges = {}) {
  return 15 / std::pow(std::numbers::pi, 4) * detail::over_spectrum([&](double x) { return x == 0 ? 0.0 : kappa(x) * x * x * x / std::expm1(x); }, edges);
}

}  // namespace physis::radiation
