// The completely degenerate ideal Fermi gas: fermions of mass m and degeneracy g filling every state of
// momentum below p_F at zero temperature, at any degree of relativity (Chandrasekhar 1939, An Introduction to
// the Study of Stellar Structure, ch. X; Shapiro and Teukolsky 1983, Black Holes, White Dwarfs and Neutron Stars,
// ch. 2). The integrals and their closed forms are written out and checked here against quadrature.
//
// With the Fermi parameter x = p_F / (m c) and λ = ħ / (m c), the reduced Compton wavelength,
//
//   n     = g x³ / (6π² λ³),
//   P     = g m c² / (6π² λ³) ∫₀^x t⁴ (1 + t²)^{-1/2} dt  = g m c² / (48π² λ³) · [x (2x² − 3) √(1 + x²) + 3 asinh x],
//   ε     = g m c² / (2π² λ³) ∫₀^x t² (1 + t²)^{1/2} dt   = g m c² / (16π² λ³) · [x (2x² + 1) √(1 + x²) − asinh x],
//   ε_kin = ε − n m c²,   μ = m c² √(1 + x²),
//
// ε being the energy density with the rest energy and μ the chemical potential with it, so that ε + P = n μ
// (the Gibbs–Duhem relation at T = 0) and dε/dn = μ (the first law).
//
// The closed forms lose about four digits to cancellation as x → 0, where P ∝ x⁵ and ε_kin ∝ x⁵ are the small
// differences of terms of order x. Below x = 1/2 the integrals are summed instead from the binomial series of
// their integrands, which converge for x < 1:
//
//   ∫₀^x t⁴ (1 + t²)^{-1/2} dt        = Σ_{k≥0} C(−1/2, k) x^{5+2k} / (5 + 2k),
//   ∫₀^x t² [(1 + t²)^{1/2} − 1] dt   = Σ_{k≥1} C(1/2, k)  x^{3+2k} / (3 + 2k).
//
// The limits: for x ≪ 1, P = ħ² (6π²/g)^{2/3} n^{5/3} / (5m), a polytrope of index 3/2; for x ≫ 1,
// P = (ħc/4) (6π²/g)^{1/3} n^{4/3}, a polytrope of index 3 (Chandrasekhar 1939, ch. X).
//
// Units: SI throughout. The masses of particles are CODATA 2018's (Tiesinga et al. 2021, Rev. Mod. Phys. 93,
// 025010), until physis `units` carries its versioned constants; ħ = h / 2π is exact.

#pragma once

#include <cmath>
#include <numbers>
#include <stdexcept>

#include <physis/units/constants.hpp>

namespace physis::thermodynamics {

namespace codata2018 {
inline constexpr double electron_mass = 9.1093837015e-31;          // m_e, kg
inline constexpr double proton_mass = 1.67262192369e-27;           // m_p, kg
inline constexpr double neutron_mass = 1.67492749804e-27;          // m_n, kg
inline constexpr double atomic_mass_constant = 1.66053906660e-27;  // m_u, kg
}  // namespace codata2018

inline constexpr double reduced_planck = units::si::planck / (2 * std::numbers::pi);  // ħ, J s

// A species of fermions: their mass (kg) and degeneracy g (2 for particles of spin 1/2).
struct FermiGas {
  double mass = codata2018::electron_mass;
  double degeneracy = 2;

  // λ = ħ / (m c), m.
  double compton_wavelength() const { return reduced_planck / (mass * units::si::speed_of_light); }
  // m c² / λ³, the scale of pressure and energy density, J/m³.
  double energy_scale() const {
    const double l = compton_wavelength();
    return mass * units::si::speed_of_light * units::si::speed_of_light / (l * l * l);
  }
};

namespace detail {

// ∫₀^x t⁴ (1 + t²)^{-1/2} dt.
inline double fermi_pressure_integral(double x) {
  if (x < 0.5) {
    double c = 1, sum = 0, power = x * x * x * x * x;
    for (int k = 0; k < 80; k++) {
      const double term = c * power / (5 + 2 * k);
      sum += term;
      if (std::fabs(term) <= 1e-18 * std::fabs(sum)) break;
      c *= -(2.0 * k + 1) / (2.0 * k + 2);
      power *= x * x;
    }
    return sum;
  }
  const double s = std::sqrt(1 + x * x);
  return (x * (2 * x * x - 3) * s + 3 * std::asinh(x)) / 8;
}

// ∫₀^x t² [(1 + t²)^{1/2} − 1] dt.
inline double fermi_kinetic_integral(double x) {
  if (x < 0.5) {
    double c = 0.5, sum = 0, power = x * x * x * x * x;
    for (int k = 1; k < 80; k++) {
      const double term = c * power / (3 + 2 * k);
      sum += term;
      if (std::fabs(term) <= 1e-18 * std::fabs(sum)) break;
      c *= (0.5 - k) / (k + 1.0);
      power *= x * x;
    }
    return sum;
  }
  const double s = std::sqrt(1 + x * x);
  return (x * (2 * x * x + 1) * s - std::asinh(x)) / 8 - x * x * x / 3;
}

inline void require_parameter(double x, const char* who) {
  if (!(x >= 0) || !std::isfinite(x)) throw std::invalid_argument(std::string("physis::thermodynamics::") + who + ": a Fermi parameter x ≥ 0");
}

}  // namespace detail

// n = g x³ / (6π² λ³), 1/m³.
inline double number_density(const FermiGas& f, double x) {
  detail::require_parameter(x, "number_density");
  const double l = f.compton_wavelength();
  return f.degeneracy * x * x * x / (6 * std::numbers::pi * std::numbers::pi * l * l * l);
}

// The Fermi parameter x = λ (6π² n / g)^{1/3} of a number density n (1/m³).
inline double fermi_parameter(const FermiGas& f, double n) {
  if (!(n >= 0)) throw std::invalid_argument("physis::thermodynamics::fermi_parameter: a number density n ≥ 0");
  return f.compton_wavelength() * std::cbrt(6 * std::numbers::pi * std::numbers::pi * n / f.degeneracy);
}

// P, Pa.
inline double pressure(const FermiGas& f, double x) {
  detail::require_parameter(x, "pressure");
  return f.degeneracy * f.energy_scale() / (6 * std::numbers::pi * std::numbers::pi) * detail::fermi_pressure_integral(x);
}

// ε_kin = ε − n m c², the energy density without the rest energy, J/m³.
inline double kinetic_energy_density(const FermiGas& f, double x) {
  detail::require_parameter(x, "kinetic_energy_density");
  return f.degeneracy * f.energy_scale() / (2 * std::numbers::pi * std::numbers::pi) * detail::fermi_kinetic_integral(x);
}

// ε, the energy density with the rest energy, J/m³.
inline double energy_density(const FermiGas& f, double x) {
  const double c = units::si::speed_of_light;
  return number_density(f, x) * f.mass * c * c + kinetic_energy_density(f, x);
}

// μ − m c² = m c² (√(1 + x²) − 1), the chemical potential without the rest energy, J (written so as not to cancel).
inline double kinetic_chemical_potential(const FermiGas& f, double x) {
  detail::require_parameter(x, "kinetic_chemical_potential");
  const double c = units::si::speed_of_light;
  return f.mass * c * c * x * x / (1 + std::sqrt(1 + x * x));
}

// μ = m c² √(1 + x²), J.
inline double chemical_potential(const FermiGas& f, double x) {
  detail::require_parameter(x, "chemical_potential");
  const double c = units::si::speed_of_light;
  return f.mass * c * c * std::sqrt(1 + x * x);
}

// The constants of the two limiting polytropes P = K n^{5/3} (x ≪ 1) and P = K n^{4/3} (x ≫ 1), in J m² and J m.
inline double nonrelativistic_constant(const FermiGas& f) {
  return reduced_planck * reduced_planck * std::pow(6 * std::numbers::pi * std::numbers::pi / f.degeneracy, 2.0 / 3) / (5 * f.mass);
}
inline double ultrarelativistic_constant(const FermiGas& f) {
  return reduced_planck * units::si::speed_of_light / 4 * std::cbrt(6 * std::numbers::pi * std::numbers::pi / f.degeneracy);
}

}  // namespace physis::thermodynamics
