// Ideal gases of fermions and bosons at any temperature, mass and chemical potential, and relics that
// decoupled while they were relativistic (Landau and Lifshitz 1980, Statistical Physics, Part 1, §56–63; Kolb
// and Turner 1990, The Early Universe, §3.3–3.4).
//
// With x = m c²/(kT), η = μ/(kT) (μ with the rest energy), q = p c/(kT), e = √(q² + x²) and the occupation
// f = 1/(exp(e − η) ± 1) (+ for fermions, − for bosons), a gas of degeneracy g has
//
//   n = g (kT/ħc)³ N,        N = (1/2π²) ∫₀^∞ q² f dq,
//   u = g kT (kT/ħc)³ E,     E = (1/2π²) ∫₀^∞ q² e f dq            (energy density with the rest energy),
//   P = g kT (kT/ħc)³ p,     p = (1/6π²) ∫₀^∞ (q⁴/e) f dq,
//   s = g k (kT/ħc)³ S,      S = E + p − η N                        (Euler's relation),
//   T ∂u/∂T |_η = g kT (kT/ħc)³ C,  C = (1/2π²) ∫₀^∞ q² e² f (1 ∓ f) dq.
//
// Closed forms, against which the integrals are checked: at x = 0 = η, N = ζ(3)/π² and E = π²/30 for bosons,
// 3/4 and 7/8 of them for fermions, p = E/3; at x = 0, a fermion less its antiparticle N(η) − N(−η) =
// (η + η³/π²)/6 and together E(η) + E(−η) = 7π²/120 + η²/4 + η⁴/(8π²); at any x and η < x, the sums
// N = (1/2π²) Σ_k (∓1)^{k+1} (x²/k) K₂(kx) e^{kη}, p = (1/2π²) Σ_k (∓1)^{k+1} (x²/k²) K₂(kx) e^{kη}.
//
// The integrals are taken in v = √(e − x), which is smooth where the gas is non-relativistic, with the range
// cut where the occupation is below e^{−45} of its greatest and divided at the Fermi edge when there is one,
// each piece by adaptive Gauss–Kronrod quadrature. A Bose gas needs η < x or η = x = 0; no condensate is
// included.
//
// A relic that decoupled while relativistic keeps its momenta, redshifted: f = 1/(e^{q} ± 1) with q = p c/(k T)
// and T ∝ 1/a, whatever its mass becomes against T (Weinberg 2008, Cosmology, §3.1). `relic` gives N, E and p
// of that distribution at y = m c²/(kT): E → 7π²/240 as y → 0 and y N as y → ∞ (fermions).
//
// Units: the functions of (x, η) are pure numbers; `gas` returns SI.
//
// Checks: tests/check_quantum_gas.cpp.

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include <calx/quadrature/gauss_kronrod.hpp>
#include <calx/solvers/roots.hpp>
#include <physis/thermodynamics/fermi.hpp>
#include <physis/units/constants.hpp>

namespace physis::thermodynamics {

enum class Statistics { fermi, bose };

// N, E, p, S and C above: pure numbers.
struct GasIntegrals {
  double number = 0, energy = 0, pressure = 0, entropy = 0, heat = 0;
};

namespace detail {
// ∫ over the pieces of [0, end], each adaptively. The pieces are in v = √(e − x).
template <class F>
inline double over_pieces(F&& f, const double* cut, int n, double relative) {
  double sum = 0;
  for (int i = 0; i + 1 < n; i++)
    if (cut[i + 1] > cut[i]) sum += calx::quadrature::integrate(f, cut[i], cut[i + 1], 0.0, relative).value;
  return sum;
}
}  // namespace detail

inline GasIntegrals gas_integrals(Statistics statistics, double x, double eta, double relative = 1e-13) {
  if (!(x >= 0)) throw std::domain_error("gas_integrals: the mass over the temperature is not negative");
  const bool fermi = statistics == Statistics::fermi;
  if (!fermi && !(eta < x) && !(eta == 0 && x == 0)) throw std::domain_error("gas_integrals: a Bose gas needs a chemical potential below its rest energy");
  // f = e^{shift} / (e^{t} ± e^{shift}), t = e − x, so that a very dilute gas does not underflow early.
  const double edge = eta - x, shift = std::min(edge, 0.0), scale = std::exp(shift);
  const double top = std::sqrt(std::max(edge, 0.0) + 46);
  double cut[6] = {0, 0, 0, top, top, top};
  int cuts = 4;
  if (edge > 0) {
    cut[1] = std::sqrt(std::max(edge - 40, 0.0));  // below it every state is full, to e^{−40}
    cut[2] = std::sqrt(edge);
  } else {
    cut[1] = std::min(1.0, top);
    cut[2] = std::min(3.0, top);
  }
  // the occupation over `scale`, and 1 ∓ f
  const auto occupation = [&](double t, double& f, double& rest) {
    if (edge > 0) {  // fermions with an edge
      const double z = std::exp(std::min(t - edge, 700.0));
      f = 1 / (z + 1);
      rest = z / (z + 1);
    } else if (fermi) {
      const double z = std::exp(-t);
      f = z / (1 + scale * z);
      rest = 1 / (1 + scale * z);
    } else {
      const double d = -std::expm1(shift - t);  // 1 − e^{η−e}
      f = std::exp(-t) / d;
      rest = 1 / d;
    }
  };
  const double norm = scale / (2 * std::numbers::pi * std::numbers::pi);
  // q dq = e de, q = v √(v² + 2x), de = 2 v dv
  const auto integral = [&](auto&& g) {
    return norm * detail::over_pieces(
                      [&](double v) {
                        if (v == 0) return 0.0;
                        const double t = v * v, e = x + t, q = v * std::sqrt(t + 2 * x);
                        double f, rest;
                        occupation(t, f, rest);
                        return 2 * v * g(q, e, f, rest);
                      },
                      cut, cuts, relative);
  };
  GasIntegrals out;
  out.number = integral([](double q, double e, double f, double) { return q * e * f; });
  out.energy = integral([](double q, double e, double f, double) { return q * e * e * f; });
  out.pressure = integral([](double q, double, double f, double) { return q * q * q * f; }) / 3;
  out.heat = integral([](double q, double e, double f, double rest) { return q * e * e * e * f * rest; });
  out.entropy = out.energy + out.pressure - eta * out.number;
  return out;
}

// A gas's densities in SI.
struct GasState {
  double number = 0;    // 1/m³
  double energy = 0;    // J/m³, with the rest energy
  double pressure = 0;  // Pa
  double entropy = 0;   // J/(K m³)
  double energy_slope = 0;  // T ∂u/∂T at fixed μ/(kT), J/m³
};

struct IdealGas {
  Statistics statistics = Statistics::fermi;
  double mass = codata2018::electron_mass;  // kg
  double degeneracy = 2;
};

// (kT/ħc)³, 1/m³: the number of thermal wavelengths cubed in a cubic metre.
inline double thermal_density(double temperature) {
  const double k = units::si::boltzmann * temperature / (reduced_planck * units::si::speed_of_light);
  return k * k * k;
}

// x = m c²/(kT).
inline double rest_energy_ratio(double mass, double temperature) {
  return mass * units::si::speed_of_light * units::si::speed_of_light / (units::si::boltzmann * temperature);
}

// The gas at a temperature (K) and chemical potential over kT (with the rest energy).
inline GasState gas(const IdealGas& g, double temperature, double eta = 0, double relative = 1e-13) {
  if (!(temperature > 0)) throw std::domain_error("gas: a temperature is positive");
  const GasIntegrals i = gas_integrals(g.statistics, rest_energy_ratio(g.mass, temperature), eta, relative);
  const double n = g.degeneracy * thermal_density(temperature), kT = units::si::boltzmann * temperature;
  return {n * i.number, n * kT * i.energy, n * kT * i.pressure, n * units::si::boltzmann * i.entropy, n * kT * i.heat};
}

// A fermion with its antiparticles in equilibrium with light: their chemical potentials are opposite.
// `excess` is the number density of particles less antiparticles (1/m³), as charge neutrality fixes it.
struct PairState {
  double eta = 0;  // μ/(kT) of the particles, with the rest energy
  GasState particles, antiparticles;
};

inline PairState pairs(const IdealGas& g, double temperature, double excess, double relative = 1e-13) {
  if (g.statistics != Statistics::fermi) throw std::domain_error("pairs: only fermions");
  const double x = rest_energy_ratio(g.mass, temperature), unit = g.degeneracy * thermal_density(temperature), target = std::fabs(excess) / unit;
  const auto surplus = [&](double eta) {
    return gas_integrals(Statistics::fermi, x, eta, relative).number - gas_integrals(Statistics::fermi, x, -eta, relative).number;
  };
  PairState out;
  if (target > 0) {
    double hi = 1;
    // above the degenerate gas's chemical potential with room for the temperature
    while (surplus(hi) < target) hi *= 2;
    // a tiny excess leaves η in proportion to it, so the root is sought in the logarithm
    double lo = hi;
    while (surplus(lo) > target) lo *= lo > 1 ? 0.5 : 1e-2;
    out.eta = std::exp(calx::solvers::brent([&](double l) { return std::log(surplus(std::exp(l)) / target); }, std::log(lo), std::log(hi), 1e-15).x);
    if (excess < 0) out.eta = -out.eta;
  }
  out.particles = gas(g, temperature, out.eta, relative);
  out.antiparticles = gas(g, temperature, -out.eta, relative);
  return out;
}

// What the densities of a relativistic gas are measured by: g_ρ = u/[(π²/30)(kT)⁴/(ħc)³] and
// g_s = s/[(2π²/45) k (kT/ħc)³], the effective numbers of relativistic degrees of freedom: 1 for each boson
// state and 7/8 for each fermion state far above their masses.
inline double effective_energy_freedom(const GasIntegrals& i) { return i.energy * 30 / (std::numbers::pi * std::numbers::pi); }
inline double effective_entropy_freedom(const GasIntegrals& i) { return i.entropy * 45 / (2 * std::numbers::pi * std::numbers::pi); }

// A relic that decoupled while relativistic, at y = m c²/(kT) with T ∝ 1/a its redshifted temperature. The
// entropy and heat are not set: the distribution is not one of equilibrium once y is not small.
inline GasIntegrals relic(Statistics statistics, double y, double relative = 1e-13) {
  if (!(y >= 0)) throw std::domain_error("relic: the mass over the temperature is not negative");
  const double sign = statistics == Statistics::fermi ? 1 : -1;
  const double cut[4] = {0, 1, 8, 50};
  const auto integral = [&](auto&& g) {
    return detail::over_pieces([&](double q) { return q == 0 ? 0.0 : g(q, std::sqrt(q * q + y * y)) / (std::exp(q) + sign); }, cut, 4, relative) /
           (2 * std::numbers::pi * std::numbers::pi);
  };
  GasIntegrals out;
  out.number = integral([](double q, double) { return q * q; });
  out.energy = integral([](double q, double e) { return q * q * e; });
  out.pressure = integral([](double q, double e) { return q * q * q * q / e; }) / 3;
  return out;
}

}  // namespace physis::thermodynamics
