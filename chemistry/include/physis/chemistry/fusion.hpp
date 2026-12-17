// Reactions between nuclei in a hot gas (Clayton 1983, Principles of Stellar Evolution and Nucleosynthesis, ch. 4; Iliadis
// 2015, Nuclear Physics of Stars, ch. 3; Adelberger et al. 2011, Rev. Mod. Phys. 83, 195).
//
// Two nuclei of charges Z₁, Z₂ and reduced mass μ meet with the energy E. Their repulsion lets them through with the
// probability e^{−2πη}, 2πη = b/√E, b = παZ₁Z₂√(2μc²), and what is left of the cross-section is written as σ = S(E) e^{−2πη}/E
// with S slow. Averaged over Maxwell's distribution,
//
//   ⟨σv⟩ = √(8/πμ) (kT)^{−3/2} ∫ S(E) exp(−E/kT − b/√E) dE,                                                (1)
//
// whose integrand stands about the Gamow peak E₀ = (b kT/2)^{2/3}, Δ = 4√(E₀kT/3) wide. With S constant and τ = 3E₀/kT,
// ⟨σv⟩ ≃ √(8/πμ) (kT)^{−3/2} S (√π/2)Δ e^{−τ} (1 + 5/12τ − 35/288τ² …), so that d ln⟨σv⟩/d ln T = (τ − 2)/3 nearly.
//
// A narrow resonance at E_r of strength ωγ gives (2π/μkT)^{3/2} ħ² ωγ e^{−E_r/kT}.
//
// The way back. In equilibrium every reaction runs as often backwards, and the densities obey Saha's law; so for a reaction
// A₁ + … → B₁ + … releasing Q, with N! for like particles on each side and G = g(mkT/2πħ²)^{3/2},
//
//   rate back / rate forth = (Π N_B!/Π N_A!) Π G_A / Π G_B e^{−Q/kT}                                        (2)
//
// for rates that count ⟨σv⟩ n₁n₂/N!. Light emitted or absorbed needs no factor.
//
// The other charges of the gas screen the repulsion and quicken the reaction by e^{H}. In a thin hot gas H = Z₁Z₂e²/(4πε₀
// λ_D kT), λ_D Debye's length (Salpeter 1954, Aust. J. Phys. 7, 373). Denser gases by Graboske, DeWitt, Grossman and
// Cooper (1973, ApJ 181, 457, Table 4): with z̃² = ⟨Z²⟩ + θ_e⟨Z⟩ and Λ₀ = 1.88 × 10⁸ √(ρ/μ_I T³) (g/cm³, K), Λ₁₂ = Z₁Z₂z̃Λ₀,
//   weak, to 0.1: H = Λ₁₂;
//   intermediate, 0.1 to 5: 0.380 Λ₀^{0.86} ⟨Z^{1.58}⟩ z̃^{−0.58} z̄^{−0.28} [(Z₁ + Z₂)^{1.86} − Z₁^{1.86} − Z₂^{1.86}];
//   strong, from 2: 0.624 z̄^{1/3} Λ₀^{2/3} {[5/3] + 0.316 z̄^{1/3}[4/3] + 0.737/(z̄Λ₀^{2/3}) [2/3]}, [p] standing for the same
//   bracket with the power p.
// Their fits do not meet (for carbon H falls by a quarter at Λ₁₂ = 0.1), which no star could be iterated through; here
// one passes into the next smoothly in ln Λ₁₂, from 0.05 to 0.2 and from 2 to 5.
// θ_e = d ln n_e/dη, the electrons' response, is one for a gas that is not degenerate and falls to nought.
//
// Units: SI; S in J m² (1 MeV barn = 1.602176634 × 10⁻⁴¹ J m²); ⟨σv⟩ in m³/s.
//
// Checks: tests/check_fusion.cpp.

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include <calx/quadrature/gauss.hpp>
#include <physis/thermodynamics/fermi.hpp>
#include <physis/units/constants.hpp>

namespace physis::chemistry {

inline constexpr double mega_electron_volt = 1e6 * units::si::elementary_charge;  // J
inline constexpr double mega_electron_volt_barn = 1e-28 * mega_electron_volt;     // J m²
inline constexpr double fine_structure = 7.2973525693e-3;                          // CODATA 2018

// b of (1), √J.
inline double coulomb_barrier(double z1, double z2, double reduced_mass) {
  const double c = units::si::speed_of_light;
  return std::numbers::pi * fine_structure * z1 * z2 * std::sqrt(2 * reduced_mass) * c;
}

struct GamowPeak {
  double energy = 0, width = 0, tau = 0;
};
inline GamowPeak gamow_peak(double z1, double z2, double reduced_mass, double temperature) {
  const double kT = units::si::boltzmann * temperature, e = std::pow(coulomb_barrier(z1, z2, reduced_mass) * kT / 2, 2.0 / 3);
  return {e, 4 * std::sqrt(e * kT / 3), 3 * e / kT};
}

// ⟨σv⟩ of (1) for any slow S(E).
template <class S>
double thermal_rate(S&& s, double z1, double z2, double reduced_mass, double temperature) {
  if (!(z1 * z2 > 0) || !(reduced_mass > 0) || !(temperature > 0)) throw std::domain_error("thermal_rate: two charges, a mass and a temperature");
  const double kT = units::si::boltzmann * temperature;
  const GamowPeak g = gamow_peak(z1, z2, reduced_mass, temperature);
  // the exponent above its least value, −τ, in t = ln(E/E₀): E/kT + b/√E = (E₀/kT)(e^t + 2e^{−t/2})
  const double u = g.energy / kT;
  const auto above = [u](double t) { return u * (std::exp(t) + 2 * std::exp(-t / 2) - 3); };
  const auto end = [&](double side) { double far = side; while (above(far) < 45) far *= 1.15; return far; };
  static const auto rule = calx::quadrature::gauss_legendre(24);
  const double from = end(-0.05), to = end(0.05);
  double sum = 0;
  const int panels = 12;
  for (int i = 0; i < panels; i++)
    sum += rule.on(from + (to - from) * i / panels, from + (to - from) * (i + 1) / panels, [&](double t) {
      const double x = std::exp(t);
      return s(g.energy * x) * x * std::exp(-above(t));
    });
  return std::sqrt(8 / (std::numbers::pi * reduced_mass)) * std::pow(kT, -1.5) * g.energy * std::exp(-g.tau) * sum;
}

// The same for a constant S by its series in 1/τ.
inline double thermal_rate_series(double s, double z1, double z2, double reduced_mass, double temperature) {
  const double kT = units::si::boltzmann * temperature;
  const GamowPeak g = gamow_peak(z1, z2, reduced_mass, temperature);
  const double i = 1 / g.tau;
  return std::sqrt(8 / (std::numbers::pi * reduced_mass)) * std::pow(kT, -1.5) * s * 0.5 * std::sqrt(std::numbers::pi) * g.width * std::exp(-g.tau) * (1 + i * (5.0 / 12 - i * 35.0 / 288));
}

// Of one narrow resonance; `strength` is ωγ in J.
inline double resonant_rate(double energy, double strength, double reduced_mass, double temperature) {
  const double kT = units::si::boltzmann * temperature, h = thermodynamics::reduced_planck;
  return std::pow(2 * std::numbers::pi / (reduced_mass * kT), 1.5) * h * h * strength * std::exp(-energy / kT);
}

// G of (2), 1/m³: the states open to a particle of mass m with g of its own.
inline double translational_states(double g, double mass, double temperature) {
  const double h = thermodynamics::reduced_planck;
  return g * std::pow(mass * units::si::boltzmann * temperature / (2 * std::numbers::pi * h * h), 1.5);
}

// What the gas is, as screening sees it: per nucleus, not per nucleon.
struct ScreeningGas {
  double density = 0;       // kg/m³
  double temperature = 0;   // K
  double ion_weight = 1;    // μ_I, atomic mass units for each nucleus
  double charge = 1;        // z̄ = ⟨Z⟩
  double charge_squared = 1;  // ⟨Z²⟩
  double charge_158 = 1;    // ⟨Z^{1.58}⟩
  double response = 1;      // θ_e
};

// H of the quickening e^H.
inline double screening_exponent(double z1, double z2, const ScreeningGas& g) {
  const double tilde = std::sqrt(g.charge_squared + g.response * g.charge);
  const double lambda0 = 1.88e8 * std::sqrt(g.density * 1e-3 / (g.ion_weight * g.temperature * g.temperature * g.temperature)), lambda = z1 * z2 * tilde * lambda0;
  if (lambda <= 0.05) return lambda;
  const auto bracket = [&](double p) { return std::pow(z1 + z2, p) - std::pow(z1, p) - std::pow(z2, p); };
  const auto middle = [&] { return 0.380 * std::pow(lambda0, 0.86) * g.charge_158 * std::pow(tilde, -0.58) * std::pow(g.charge, -0.28) * bracket(1.86); };
  const auto strong = [&] {
    const double l = std::pow(lambda0, 2.0 / 3), z = std::cbrt(g.charge);
    return 0.624 * z * l * (bracket(5.0 / 3) + 0.316 * z * bracket(4.0 / 3) + 0.737 / (g.charge * l) * bracket(2.0 / 3));
  };
  const auto pass = [&](double from, double to, double a, double b) { const double t = std::log(lambda / from) / std::log(to / from), w = t * t * (3 - 2 * t); return (1 - w) * a + w * b; };
  if (lambda < 0.2) return pass(0.05, 0.2, lambda, middle());
  if (lambda <= 2) return middle();
  return lambda < 5 ? pass(2, 5, middle(), strong()) : strong();
}

}  // namespace physis::chemistry
