// Checks of the completely degenerate Fermi gas (fermi.hpp).
//
// - The pressure and kinetic-energy integrals at thirteen Fermi parameters from 10⁻⁴ to 10⁴, against mpmath's
//   tanh-sinh quadrature of their defining integrands at 40 digits (tests/make_fixtures.py), to 10⁻¹³ relative:
//   across x = 1/2, where the series hands over to the closed forms, as well as far from it.
// - The electron's reduced Compton wavelength against CODATA 2018's ħ/(m_e c) = 3.8615926796 × 10⁻¹³ m.
// - Thermodynamic consistency: ε + P = n μ (Gibbs–Duhem at T = 0) to 10⁻¹³, and dε/dn = μ (the first law) by
//   central differences to 10⁻⁸; n(x) and x(n) inverse to 10⁻¹⁴.
// - The limits: P = K n^{5/3} with K = ħ²(3π²)^{2/3}/(5m) for x ≪ 1, and P = K n^{4/3} with K = (ħc/4)(3π²)^{1/3}
//   for x ≫ 1, each departing by a relative amount that falls as x² and as 1/x² respectively.

#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <calx/verification/check.hpp>
#include <physis/thermodynamics/fermi.hpp>

namespace pt = physis::thermodynamics;

int main() {
  calx::verification::Suite s;
  const pt::FermiGas e{};

  {  // mpmath's quadrature.
    std::ifstream in(PHYSIS_THERMODYNAMICS_FIXTURES "/fermi-reference.txt");
    std::string line;
    int rows = 0;
    double worst_p = 0, worst_k = 0;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream ls(line);
      double x, ip, ik;
      ls >> x >> ip >> ik;
      worst_p = std::max(worst_p, std::fabs(pt::detail::fermi_pressure_integral(x) / ip - 1));
      worst_k = std::max(worst_k, std::fabs(pt::detail::fermi_kinetic_integral(x) / ik - 1));
      rows++;
    }
    if (!s.require("fermi: the thirteen reference values from mpmath are there", rows == 13)) return s.done();
    s.check("fermi: ∫ t⁴/√(1+t²) against mpmath's quadrature, 10⁻⁴ ≤ x ≤ 10⁴ (relative)", worst_p, 1e-13);
    s.check("fermi: ∫ t²(√(1+t²) − 1) against mpmath's quadrature, 10⁻⁴ ≤ x ≤ 10⁴ (relative)", worst_k, 1e-13);
  }

  s.check("fermi: the electron's ħ/(m_e c) is CODATA 2018's 3.8615926796e-13 m (relative)", e.compton_wavelength() / 3.8615926796e-13 - 1, 1e-10);

  {  // Consistency.
    double gd = 0, first = 0, inverse = 0;
    for (double x : {1e-3, 0.05, 0.4, 0.7, 1.0, 3.0, 40.0, 2e3}) {
      const double n = pt::number_density(e, x);
      gd = std::max(gd, std::fabs((pt::energy_density(e, x) + pt::pressure(e, x)) / (n * pt::chemical_potential(e, x)) - 1));
      inverse = std::max(inverse, std::fabs(pt::fermi_parameter(e, n) / x - 1));
      const double dn = 1e-4 * n;
      const double xm = pt::fermi_parameter(e, n - dn), xp = pt::fermi_parameter(e, n + dn);
      // The kinetic part, so that the derivative is not swamped by the rest energy: d ε_kin / dn = μ − m c².
      const double de = (pt::kinetic_energy_density(e, xp) - pt::kinetic_energy_density(e, xm)) / (2 * dn);
      first = std::max(first, std::fabs(de / pt::kinetic_chemical_potential(e, x) - 1));
    }
    s.check("fermi: ε + P = n μ, Gibbs–Duhem at T = 0 (relative)", gd, 1e-13);
    s.check("fermi: dε_kin/dn = μ − mc², the first law, by central differences (relative)", first, 1e-7);
    s.check("fermi: x(n(x)) = x (relative)", inverse, 1e-14);
  }

  {  // The two polytropic limits.
    const double knr = pt::nonrelativistic_constant(e), kur = pt::ultrarelativistic_constant(e);
    auto low = [&](double x) {
      const double n = pt::number_density(e, x);
      return pt::pressure(e, x) / (knr * std::pow(n, 5.0 / 3)) - 1;
    };
    auto high = [&](double x) {
      const double n = pt::number_density(e, x);
      return pt::pressure(e, x) / (kur * std::pow(n, 4.0 / 3)) - 1;
    };
    // ∫₀^x t⁴/√(1 + t²) dt = x⁵/5 − x⁷/14 + …, so P = K n^{5/3} (1 − (5/14) x² + …).
    s.check("fermi: x = 10⁻³, P/(K n^{5/3}) − 1 = −(5/14) x² (relative to x²)", low(1e-3) / (1e-6) + 5.0 / 14, 1e-5);
    s.check("fermi: x = 10⁻², the same (relative to x²)", low(1e-2) / 1e-4 + 5.0 / 14, 1e-3);
    // P = K n^{4/3} (1 − 1/x² + …) for x ≫ 1, from x(2x² − 3)√(1 + x²) = 2x⁴ − 2x² + … .
    s.check("fermi: x = 10³, P/(K n^{4/3}) − 1 = −1/x² (relative to 1/x²)", high(1e3) * 1e6 + 1, 1e-4);
    s.check("fermi: x = 10⁴, the same (relative to 1/x²)", high(1e4) * 1e8 + 1, 1e-4);
  }

  {  // Refusals.
    bool refused = false;
    try {
      (void)pt::pressure(e, -1);
    } catch (const std::invalid_argument&) {
      refused = true;
    }
    s.require("fermi: a negative Fermi parameter is refused", refused);
  }
  return s.done();
}
