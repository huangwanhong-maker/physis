// Ionisation and dissociation in equilibrium: the law of mass action for dilute gases, and Saha's equation for
// a mixture of elements, each in any number of stages (Saha 1920, Phil. Mag. 40, 472; Landau and Lifshitz 1980,
// Statistical Physics, Part 1, §101–104; Mihalas and Mihalas 1984, Foundations of Radiation Hydrodynamics, §7).
//
// A non-relativistic gas far from degeneracy has n = g λ⁻³ e^{(μ − mc²)/kT} with its thermal wavelength
// λ = h/√(2π m kT). Where A + B ⇌ C with binding energy B (μ_A + μ_B = μ_C),
//
//   n_C / (n_A n_B) = [g_C/(g_A g_B)] (λ_A λ_B / λ_C)³ e^{B/kT}.                                      (1)
//
// For an ion losing an electron the ions' masses cancel but for parts in 10⁴, which is Saha's equation, with χ
// the ionisation energy and U the partition functions of the stages:
//
//   n_{j+1} n_e / n_j = S_j(T) = 2 (U_{j+1}/U_j) λ_e⁻³ e^{−χ_j/kT}.                                   (2)
//
// For a mixture the electrons are those the ions lost, n_e = Σ_i n_i Σ_j j f_ij(n_e) with f_ij ∝ Π_{l<j} S_il/n_e.
// The right side falls as n_e rises, so the root is single; it is found in ln n_e, the fractions as sums of
// exponentials about their greatest term, so nothing overflows at any temperature. Pure hydrogen has
// x²/(1 − x) = S/n.
//
// Left out: the lowering of the ionisation energies by the plasma, excited states beyond what the partition
// functions given hold, and degeneracy. The ionisation energies and the partition functions are the caller's.
//
// Units: SI; energies in joules.
//
// Checks: tests/check_ionisation.cpp.

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <vector>

#include <calx/solvers/roots.hpp>
#include <physis/thermodynamics/fermi.hpp>
#include <physis/units/constants.hpp>

namespace physis::thermodynamics {

// λ = h/√(2π m kT), m.
inline double thermal_wavelength(double mass, double temperature) {
  if (!(temperature > 0)) throw std::domain_error("thermal_wavelength: a temperature is positive");
  return units::si::planck / std::sqrt(2 * std::numbers::pi * mass * units::si::boltzmann * temperature);
}

// A species of the law of mass action: its mass (kg) and statistical weight.
struct Species {
  double mass = 0;
  double weight = 1;
};

// ln[n_C/(n_A n_B)] of (1), the densities in 1/m³.
inline double log_association(const Species& a, const Species& b, const Species& c, double binding, double temperature) {
  return std::log(c.weight / (a.weight * b.weight)) +
         3 * std::log(thermal_wavelength(a.mass, temperature) * thermal_wavelength(b.mass, temperature) / thermal_wavelength(c.mass, temperature)) +
         binding / (units::si::boltzmann * temperature);
}

// ln S of (2): the ratio n_{j+1} n_e / n_j, the weight the ratio U_{j+1}/U_j.
inline double log_saha(double energy, double weight_ratio, double temperature) {
  return std::log(2 * weight_ratio) - 3 * std::log(thermal_wavelength(codata2018::electron_mass, temperature)) - energy / (units::si::boltzmann * temperature);
}

// x of pure hydrogen-like matter: x²/(1 − x) = ratio, written so that neither end loses digits.
inline double ionised_fraction(double ratio) {
  if (ratio > 1e30) return 1;
  return 2 / (1 + std::sqrt(1 + 4 / ratio));
}

// An element: the energies that take it from stage j to j + 1 (J), and its partition functions, one more.
struct Element {
  std::vector<double> energies;
  std::vector<double> weights;
};

struct Ionisation {
  double electrons = 0;                         // 1/m³
  std::vector<std::vector<double>> fractions;  // by element, by stage
  double mean_charge(std::size_t i) const {
    double z = 0;
    for (std::size_t j = 0; j < fractions[i].size(); j++) z += static_cast<double>(j) * fractions[i][j];
    return z;
  }
};

namespace detail {
// The fractions of one element's stages at a given ln n_e.
inline void stage_fractions(const std::vector<double>& log_s, double log_ne, std::vector<double>& f) {
  f.assign(log_s.size() + 1, 0);
  double l = 0, greatest = 0;
  for (std::size_t j = 0; j < log_s.size(); j++) {
    l += log_s[j] - log_ne;
    f[j + 1] = l;
    greatest = std::max(greatest, l);
  }
  double sum = 0;
  for (double& v : f) { v = std::exp(v - greatest); sum += v; }
  for (double& v : f) v /= sum;
}
}  // namespace detail

// The mixture's ionisation: `densities` are the elements' nuclei per m³. Electrons from elsewhere, or missing
// (negative), may be added.
inline Ionisation ionise(std::span<const Element> elements, std::span<const double> densities, double temperature, double other_electrons = 0) {
  if (elements.size() != densities.size() || elements.empty()) throw std::invalid_argument("ionise: a density for each element");
  std::vector<std::vector<double>> log_s(elements.size());
  double all = std::max(other_electrons, 0.0);
  for (std::size_t i = 0; i < elements.size(); i++) {
    const Element& e = elements[i];
    if (e.weights.size() != e.energies.size() + 1) throw std::invalid_argument("ionise: one partition function more than ionisation energies");
    if (!(densities[i] >= 0)) throw std::invalid_argument("ionise: densities are not negative");
    for (std::size_t j = 0; j < e.energies.size(); j++) log_s[i].push_back(log_saha(e.energies[j], e.weights[j + 1] / e.weights[j], temperature));
    all += densities[i] * static_cast<double>(e.energies.size());
  }
  Ionisation out;
  out.fractions.resize(elements.size());
  if (!(all > 0)) {
    for (std::size_t i = 0; i < elements.size(); i++) detail::stage_fractions(log_s[i], 0, out.fractions[i]);
    return out;
  }
  const auto freed = [&](double log_ne) {
    double n = other_electrons;
    for (std::size_t i = 0; i < elements.size(); i++) {
      detail::stage_fractions(log_s[i], log_ne, out.fractions[i]);
      n += densities[i] * out.mean_charge(i);
    }
    return n;
  };
  const auto excess = [&](double log_ne) {
    const double n = freed(log_ne);
    return n > 0 ? log_ne - std::log(n) : std::numeric_limits<double>::infinity();
  };
  const double hi = std::log(all);
  double lo = hi, step = 1;
  while (excess(lo) >= 0) { lo -= step; step *= 2; if (lo < -1e6) throw std::domain_error("ionise: no electrons"); }
  const double l = lo == hi ? hi : calx::solvers::brent(excess, lo, hi, 1e-15).x;
  freed(l);
  out.electrons = std::exp(l);
  return out;
}

}  // namespace physis::thermodynamics
