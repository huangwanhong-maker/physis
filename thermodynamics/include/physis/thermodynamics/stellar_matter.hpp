// The matter of a star: nuclei and atoms, electrons at any degeneracy, and light, from one free energy, so that every quantity agrees with every other.
//
// For a kilogram at ρ and T, with n_B = ρ/m_u baryons in a volume and the numbers Y of each kind for a baryon, F = F_light + F_ions + F_electrons + F_charges
// + F_crowding, each for a volume:
//
//   light:      −aT⁴/3
//   ions:       Σ n_j kT [ln(n_j λ_j³/G_j) − 1] − Σ n_j B_j, for H, H⁺, He, He⁺, He⁺⁺ and the heavier nuclei; λ = h/√(2πmkT), B the binding of what is bound
//   electrons:  n_e μ − P_e of an ideal Fermi gas of any degeneracy, relativistic or not (quantum_gas.hpp's integrals without the rest energy)
//   charges:    −V kT (D^{−3/2} + S^{−3/2})^{−2/3}, between Debye and Hückel's D = κ³/12π, κ² = 4πe² (Σ nZ² + ∂n_e/∂η)/kT, for weak coupling and 0.9 Σ n_j Γ_j, near an
//               ion sphere's, for strong; for one kind of ion it lies within 4% of the simulated plasma (Potekhin and Chabrier 2000, PRE 62, 8554) from
//               Γ = 0.1 to 10, with the electrons held stiff
//   crowding:   kT n_B Σ n_b v_b, v_b = (4π/3)(2r_b)³ of each bound state's size: what is crowded is freed
//
// The freed share of each element is Saha's with the electrons' degeneracy and the crowding. The charges' own small push on it is left out; since P, s and all
// else are derivatives of the F that results,
//
//   P = ρ² ∂f/∂ρ,  s = −∂f/∂T,  f = F/ρ,                                                                        (1)
//
// they still agree with one another exactly. Derivatives are central differences of f of the sixth order, of which the electrons' sums, trapezia that
// converge faster than any power, leave all but ten or eleven digits.
//
// Left out: molecules (the matter is to be hotter than some 5,000 K), excited states, positrons (and colder than some 5 × 10⁸ K). The electrons of the heavier
// elements are held at one energy, 50 eV, each by itself: a hundredth of the electrons of the Sun.
//
// Units: SI, for a kilogram.
//
// Checks: tests/check_stellar_matter.cpp.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include <physis/thermodynamics/fermi.hpp>
#include <physis/units/constants.hpp>

namespace physis::thermodynamics {

struct Mixture {  // numbers for a baryon
  double hydrogen = 0, helium = 0;
  double heavy = 0;             // nuclei of the rest
  double heavy_electrons = 0;   // Σ YZ of the rest
  double heavy_squares = 0;     // Σ YZ²
  double heavy_weight = 16;     // their mean mass, m_u
  double electrons() const { return hydrogen + 2 * helium + heavy_electrons; }
};
// By mass: X of hydrogen, Y of helium, and the rest as carbon, nitrogen, oxygen and their fellows with A/Z = 2 and ⟨Z⟩ = 8 or so.
inline Mixture mixture(double X, double Y, double charge = 8) {
  const double z = std::max(0.0, 1 - X - Y), n = z / (2 * charge);
  return {X / 1.00782503, Y / 4.00260325, n, n * charge, n * charge * charge, 2 * charge};
}

struct StellarMatter {
  double pressure = 0, energy = 0, entropy = 0;       // Pa, J/kg, J/(kg K)
  double chi_density = 0, chi_temperature = 0;         // ∂ln P/∂ln ρ|_T, ∂ln P/∂ln T|_ρ
  double cv = 0, cp = 0;                               // J/(kg K)
  double expansion = 0;                                // δ = −∂ln ρ/∂ln T|_P
  double adiabatic_gradient = 0;                       // ∂ln T/∂ln P|_s
  double gamma1 = 0;                                   // ∂ln P/∂ln ρ|_s
  double degeneracy = 0;                               // η = μ_e/kT, without the rest energy
  double free_electrons = 0;                           // for a baryon
  double ionised_hydrogen = 0, ionised_helium = 0;     // the share of H stripped; electrons freed of helium's two
  double light = 0;                                    // of the pressure
};

namespace stellar_detail {

// N and P of the electrons over (kT/ħc)³ and kT(kT/ħc)³, x = mc²/kT: in v with e = x + v², q² dq = 2v²√(v² + 2x)(x + v²) dv, (q⁴/e) dq = 2v⁴(v² + 2x)^{3/2} dv.
struct Electrons { double number, pressure, slope; };  // and ∂number/∂η
inline Electrons electrons(double x, double eta) {
  const double pole = 0.5 * std::sqrt(2 * (std::hypot(eta, std::numbers::pi) - eta));  // of the occupation, from the real axis; the squares of the roots ±iπ
  const double h = std::min({0.5, 0.2 * std::sqrt(x), 2 * std::numbers::pi * std::min(pole, 1.2 * std::sqrt(x)) / 34}), end = std::sqrt(std::max(0.0, eta) + 38);
  double n = 0, p = 0, d = 0;
  for (double v = h; v < end; v += h) {
    const double w = v * v, f = 1 / (std::exp(w - eta) + 1), r = w + 2 * x, s = std::sqrt(r);
    const double q = w * s * (x + w) * f;
    n += q; d += q * (1 - f);
    p += w * w * r * s * f;
  }
  const double c = 1 / (std::numbers::pi * std::numbers::pi);
  return {2 * h * n * c, 2 * h * p * c / 3, 2 * h * d * c};
}

struct Balance { double f = 0, eta = 0, free = 0, hydrogen = 0, helium = 0; };

// f = F/ρ, light and all, J/kg. `guess` the degeneracy to begin from.
inline Balance free_energy(const Mixture& m, double rho, double T, double guess = std::nan("")) {
  using namespace codata2018;
  const double k = units::si::boltzmann, kT = k * T, c = units::si::speed_of_light, nB = rho / atomic_mass_constant, hbar = units::si::planck / (2 * std::numbers::pi);
  const double x = electron_mass * c * c / kT, unit = std::pow(kT / (hbar * c), 3), eV = units::si::elementary_charge / kT;
  constexpr double bohr = 5.29177210903e-11;
  const auto crowd = [&](double r) { return 4 * std::numbers::pi / 3 * 8 * r * r * r * nB; };
  // ln of the weight of each stage against the one before, without −η
  const double h1 = 13.598434 * eV, he1 = 24.587389 * eV, he2 = 54.417765 * eV, z1 = 50 * eV;
  const double vh = crowd(bohr), vhe = crowd(0.7 * bohr), vhe1 = crowd(0.5 * bohr), vz = crowd(0.3 * bohr);
  const double sh = -h1 + vh - std::log(2.0), she1 = -he1 + vhe - vhe1 + std::log(2.0), she2 = -he2 + vhe1 - std::log(2.0), sz = -z1 + vz - std::log(2.0);
  struct Shares { double h, he1, he2, z, free; };
  const auto shares = [&](double eta) {
    Shares s;
    const auto freed = [](double l) { return 1 / (1 + std::exp(-l)); };
    s.h = freed(sh - eta);
    const double a = she1 - eta, b = a + she2 - eta, t = std::max({0.0, a, b}), w0 = std::exp(-t), w1 = std::exp(a - t), w2 = std::exp(b - t), w = w0 + w1 + w2;
    s.he1 = w1 / w; s.he2 = w2 / w;
    s.z = freed(sz - eta);
    s.free = m.hydrogen * s.h + m.helium * (s.he1 + 2 * s.he2) + m.heavy_electrons * s.z;
    return s;
  };
  // ln of the electrons the gas holds at η over those freed: rises with η
  const double all = nB / unit;
  const auto excess = [&](double eta) { return std::log(electrons(x, eta).number) - std::log(std::max(1e-300, all * shares(eta).free)); };
  double eta = guess;
  if (!std::isfinite(eta)) { const double n = all * m.electrons(), q = n * std::numbers::pi * std::numbers::pi / (std::sqrt(std::numbers::pi / 2) * std::pow(x, 1.5)); eta = std::log(q) + std::pow(q, 2.0 / 3) * 1.2; }
  double lo = eta - 0.3, hi = eta + 0.3, flo = excess(lo), fhi = excess(hi);
  for (double step = 1; flo > 0; step *= 2) { hi = lo; fhi = flo; lo -= step; flo = excess(lo); if (step > 1e6) throw std::domain_error("stellar_matter: no balance of charges"); }
  for (double step = 1; fhi < 0; step *= 2) { lo = hi; flo = fhi; hi += step; fhi = excess(hi); if (step > 1e6) throw std::domain_error("stellar_matter: no balance of charges"); }
  // regula falsi of Anderson and Björck, until the root stands still
  eta = lo;
  int side = 0;
  for (int i = 0; i < 100; i++) {
    const double next = (lo * fhi - hi * flo) / (fhi - flo), f = excess(next), moved = std::fabs(next - eta);
    eta = next;
    if (f == 0 || moved < 1e-13 * (1 + std::fabs(eta)) || hi - lo < 1e-14 * (1 + std::fabs(eta))) break;
    if (f < 0) { if (side < 0) { const double g = 1 - f / flo; fhi *= g > 0 ? g : 0.5; } lo = next; flo = f; side = -1; }
    else { if (side > 0) { const double g = 1 - f / fhi; flo *= g > 0 ? g : 0.5; } hi = next; fhi = f; side = 1; }
  }
  const Shares s = shares(eta);
  const double free = m.hydrogen * s.h + m.helium * (s.he1 + 2 * s.he2) + m.heavy_electrons * s.z;
  // all of F/(n_B kT) but the light
  const auto ideal = [&](double y, double weight, double lnG) { return y > 0 ? y * (std::log(y * nB) - 1.5 * std::log(2 * std::numbers::pi * weight * atomic_mass_constant * kT / (units::si::planck * units::si::planck)) - lnG - 1) : 0.0; };
  const double l2 = std::log(2.0), yh0 = m.hydrogen * (1 - s.h), yh = m.hydrogen * s.h, y0 = m.helium * (1 - s.he1 - s.he2), y1 = m.helium * s.he1, y2 = m.helium * s.he2;
  double f = ideal(yh0, 1.008, l2) + ideal(yh, 1.008, 0) + ideal(std::max(0.0, y0), 4.003, 0) + ideal(y1, 4.003, l2) + ideal(y2, 4.003, 0) + ideal(m.heavy, m.heavy_weight, 0);
  f -= yh0 * h1 + y0 * (he1 + he2) + y1 * he2;
  f += yh0 * vh + y0 * vhe + y1 * vhe1;
  const auto mix = [](double p) { return p > 0 ? p * std::log(p) : 0.0; };
  f += m.heavy_electrons * (mix(s.z) + mix(1 - s.z) - (1 - s.z) * l2 + (1 - s.z) * (vz - z1));
  const Electrons e = electrons(x, eta);
  f += free * eta - e.pressure / all;  // n_e μ − P_e, by the gas's own number, which is the freed one
  // charges
  {
    const double e2 = units::si::elementary_charge * units::si::elementary_charge / (4 * std::numbers::pi * 8.8541878128e-12) / kT, ne = free * nB;
    const double zbar = m.heavy > 0 ? m.heavy_electrons / m.heavy : 0, square = yh + y1 + 4 * y2 + m.heavy_squares * s.z * s.z;
    const double kappa2 = 4 * std::numbers::pi * e2 * nB * (square + free * e.slope / e.number), D = std::pow(kappa2, 1.5) / (12 * std::numbers::pi) / nB;
    const double g = e2 * std::cbrt(4 * std::numbers::pi / 3 * ne), Sg = 0.9 * g * (yh + y1 + std::pow(2.0, 5.0 / 3) * y2 + m.heavy * std::pow(zbar * s.z, 5.0 / 3));
    if (D > 0 && Sg > 0) f -= D / std::pow(1 + std::pow(D / Sg, 1.5), 2.0 / 3);
  }
  const double a = 8 * std::pow(std::numbers::pi, 5) * std::pow(k, 4) / (15 * std::pow(units::si::planck * c, 3));
  return {f * kT / atomic_mass_constant - a * T * T * T * T / (3 * rho), eta, free, s.h, s.he1 + 2 * s.he2};
}

}  // namespace stellar_detail

inline StellarMatter stellar_matter(const Mixture& m, double rho, double T) {
  if (!(rho > 0) || !(T > 0)) throw std::domain_error("stellar_matter: a density and a temperature above nought");
  const auto mid = stellar_detail::free_energy(m, rho, T);
  // f/T on a cross and a diagonal of ln ρ and ln T. Steps of 0.01: sixth order, its errors (0.01)⁶ of seventh derivatives.
  constexpr double h = 0.01;
  const double g0 = mid.f / T;
  const auto at = [&](double i, double j) { const double t = T * std::exp(j * h); return stellar_detail::free_energy(m, rho * std::exp(i * h), t, mid.eta).f / t; };
  std::array<double, 7> r, t, d;
  r[3] = t[3] = d[3] = g0;
  for (int i = -3; i <= 3; i++) if (i) { r[static_cast<std::size_t>(i + 3)] = at(i, 0); t[static_cast<std::size_t>(i + 3)] = at(0, i); d[static_cast<std::size_t>(i + 3)] = at(i, i); }
  const auto first = [&](const std::array<double, 7>& v) { return (45 * (v[4] - v[2]) - 9 * (v[5] - v[1]) + (v[6] - v[0])) / (60 * h); };
  const auto second = [&](const std::array<double, 7>& v) { return (270 * (v[4] + v[2]) - 27 * (v[5] + v[1]) + 2 * (v[6] + v[0]) - 490 * v[3]) / (180 * h * h); };
  // φ = f/T of ln ρ, ln T: P = ρTφ_ρ, u = −Tφ_T, s = −φ − φ_T
  const double pr = first(r), pt = first(t), prr = second(r), ptt = second(t), prt = 0.5 * (second(d) - prr - ptt);
  StellarMatter q;
  q.pressure = rho * T * pr;
  q.energy = -T * pt;
  q.entropy = -g0 - pt;
  q.chi_density = 1 + prr / pr;
  q.chi_temperature = 1 + prt / pr;
  q.cv = -(pt + ptt);
  const double pv = q.pressure / (rho * T);
  q.cp = q.cv + pv * q.chi_temperature * q.chi_temperature / q.chi_density;
  q.expansion = q.chi_temperature / q.chi_density;
  q.gamma1 = q.chi_density * q.cp / q.cv;
  q.adiabatic_gradient = pv * q.expansion / q.cp;
  q.degeneracy = mid.eta; q.free_electrons = mid.free; q.ionised_hydrogen = mid.hydrogen; q.ionised_helium = mid.helium;
  const double k = units::si::boltzmann, c = units::si::speed_of_light;
  q.light = 8 * std::pow(std::numbers::pi, 5) * std::pow(k * T, 4) / (45 * std::pow(units::si::planck * c, 3)) / q.pressure;
  return q;
}

}  // namespace physis::thermodynamics
