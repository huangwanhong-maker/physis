// Checks of stellar matter: the electrons' sums against adaptive integrals, the limits of an ideal gas, of light and of cold electrons, the identities that
// one free energy must keep, ionisation, and the Sun's own pressure and stiffness along a published model of it.

#include <algorithm>
#include <cmath>

#include <calx/verification/check.hpp>
#include <physis/thermodynamics/barotropes.hpp>
#include <physis/thermodynamics/quantum_gas.hpp>
#include <physis/thermodynamics/stellar_matter.hpp>

namespace pt = physis::thermodynamics;

int main() {
  calx::verification::Suite s;
  {
    double w = 0, v = 0;
    for (double x : {10.0, 59.3, 593.0, 6e4}) for (double eta : {-12.0, -2.0, 0.0, 3.0, 25.0, 150.0}) {
      const auto a = pt::stellar_detail::electrons(x, eta);
      const auto b = pt::gas_integrals(pt::Statistics::fermi, x, eta + x);
      w = std::max(w, std::fabs(a.number / (2 * b.number) - 1));
      v = std::max(v, std::fabs(a.pressure / (2 * b.pressure) - 1));
    }
    s.check("the electrons' number by an even sum, from dilute to degenerate and a thousandth to a tenth of mc² (relative)", w, 3e-11);
    s.check("and their pressure", v, 3e-11);
  }
  const double R = physis::units::si::boltzmann / pt::codata2018::atomic_mass_constant;
  {
    const auto m = pt::mixture(0.7, 0.28);
    const auto a = pt::stellar_matter(m, 1e-7, 2e6);  // thin and hot: stripped, with light
    const double mu = m.hydrogen + m.helium + m.heavy + m.electrons(), gas = 1e-7 * R * 2e6 * mu, light = 7.565733e-16 / 3 * 16e24;
    s.check("thin hot matter is a gas of free particles and light (relative)", std::fabs(a.pressure / (gas + light) - 1), 1e-6);
    const double b = gas / (gas + light), ad = 2 * (4 - 3 * b) / (32 - 24 * b - 3 * b * b);
    s.check("with the gradient of a gas with light, 2(4 − 3β)/(32 − 24β − 3β²)", std::fabs(a.adiabatic_gradient - ad), 1e-6);
    const auto c = pt::stellar_matter(pt::mixture(0.7, 0.28), 1e-3, 1e5);
    s.check("c_p − c_v = Pδχ_T/ρT, Γ₁ = χ_ρc_p/c_v", std::fabs((c.cp - c.cv) / (c.pressure / (1e-3 * 1e5) * c.expansion * c.chi_temperature) - 1) + std::fabs(c.gamma1 * c.cv / (c.chi_density * c.cp) - 1), 1e-12);
    // s along an adiabat: step ln P by dlnP, ln T by ∇ad, and the entropy must stand
    double w = 0;
    for (const auto& [rho, T] : {std::pair{1e-4, 1.2e4}, {1e-2, 4e4}, {10.0, 3e6}, {1.5e5, 1.5e7}, {1e9, 3e7}}) {
      const auto q = pt::stellar_matter(m, rho, T);
      const double h = 1e-3, dT = q.adiabatic_gradient * h, dr = (h - q.chi_temperature * dT) / q.chi_density;
      const double up = pt::stellar_matter(m, rho * std::exp(dr), T * std::exp(dT)).entropy, down = pt::stellar_matter(m, rho * std::exp(-dr), T * std::exp(-dT)).entropy;
      w = std::max(w, std::fabs(up - down) / (2 * h) / q.cp);
    }
    s.check("along the adiabatic gradient entropy does not change (of c_p for a step of e in P)", w, 1e-4);
  }
  {
    const auto he = pt::mixture(0, 1);
    const double rho = 1e9;
    const auto q = pt::stellar_matter(he, rho, 1e6);
    const pt::DegenerateMatter cold(1 / he.electrons());
    const double P = cold.pressure(cold.enthalpy_at_density(rho));
    s.check("cold dense helium stands on its electrons, its charges holding it some 3% less at 10⁹ kg/m³", std::fabs(q.pressure / P - 0.97), 0.02);
    const auto hot = pt::stellar_matter(he, rho, 1e7);
    s.check("and heating it hardly presses: δ small", hot.expansion, 0.05);
  }
  {
    const auto m = pt::mixture(1, 0);
    const auto q = pt::stellar_matter(m, 1e-6, 1.1e4);
    const double n = 1e-6 / (1.00782503 * pt::codata2018::atomic_mass_constant), lambda = physis::units::si::planck / std::sqrt(2 * std::numbers::pi * pt::codata2018::electron_mass * physis::units::si::boltzmann * 1.1e4);
    const double K = std::exp(-13.598434 * physis::units::si::elementary_charge / (physis::units::si::boltzmann * 1.1e4)) / (n * std::pow(lambda, 3)), y = 0.5 * (-K + std::sqrt(K * K + 4 * K));
    s.check("thin hydrogen ionises as Saha says", std::fabs(q.ionised_hydrogen / y - 1), 1e-4);
    double least = 1;
    for (double T = 8e3; T < 3e4; T *= 1.03) least = std::min(least, pt::stellar_matter(m, 1e-6, T).adiabatic_gradient);
    s.check("and while it does its adiabatic gradient falls to a fifth of 2/5 or less", least, 0.08);
    s.check("cold and crushed it is freed by crowding", pt::stellar_matter(m, 3e4, 5e4).ionised_hydrogen > 0.95 ? 0 : 1, 0);
  }
  {
    // Model S of the Sun (Christensen-Dalsgaard et al. 1996, Science 272, 1286): r/R, ρ, P, Γ₁, T on seven of its shells; above 0.7 R its mixed envelope,
    // X = 0.7373, Z = 0.0181
    struct Shell { double r, rho, P, g1, T; };
    const Shell shells[] = {
#include "fixtures/model_s.inc"
    };
    double w = 0, g = 0;
    for (const auto& k : shells) {
      const auto q = pt::stellar_matter(pt::mixture(0.7373, 0.2446), 1e3 * k.rho, k.T);
      std::printf("      r = %.4f R: P %+.4f, Γ₁ %+.4f, ionised hydrogen %.3f\n", k.r, q.pressure / (0.1 * k.P) - 1, q.gamma1 - k.g1, q.ionised_hydrogen);
      w = std::max(w, std::fabs(q.pressure / (0.1 * k.P) - 1));
      g = std::max(g, std::fabs(q.gamma1 - k.g1));
    }
    s.check("the Sun's envelope by Model S: its pressure (greatest relative difference, where hydrogen is nearly all ionised)", w, 0.025);
    s.check("and its Γ₁, from the ionisation of hydrogen inward", g, 0.02);
  }
  return s.done();
}
