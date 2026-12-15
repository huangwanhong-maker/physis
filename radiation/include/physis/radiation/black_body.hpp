// The black body's total emission.
//
// A black body at temperature T emits σT⁴ through each unit of its surface, with Stefan and Boltzmann's constant
//   σ = 2π⁵k⁴ / (15 h³ c²)                                                                     (1)
// (Planck's law integrated over frequency and over the outward hemisphere; e.g. Rybicki and Lightman 1979,
// Radiative Processes in Astrophysics, Ch. 1), exact once k, h and c are (BIPM 2019): CODATA 2018 gives
// 5.670 374 419… × 10⁻⁸ W m⁻² K⁻⁴. Its intensity, the same in every direction, is B = σT⁴/π.
#pragma once

#include <numbers>
#include <stdexcept>

#include <physis/units/constants.hpp>

namespace physis::radiation {

// σ, W m⁻² K⁻⁴, by (1) from the SI's defining constants.
inline constexpr double stefan_boltzmann = [] {
  constexpr double pi = std::numbers::pi, k = units::si::boltzmann, h = units::si::planck, c = units::si::speed_of_light;
  return 2 * pi * pi * pi * pi * pi * k * k * k * k / (15 * h * h * h * c * c);
}();

// The black body's intensity integrated over frequency, B(T) = σT⁴/π, W m⁻² sr⁻¹; T in K, T ≥ 0.
inline double black_body_intensity(double temperature) {
  if (!(temperature >= 0)) throw std::domain_error("physis::radiation::black_body_intensity: the temperature must not be negative");
  const double t2 = temperature * temperature;
  return stefan_boltzmann * t2 * t2 / std::numbers::pi;
}

}  // namespace physis::radiation
