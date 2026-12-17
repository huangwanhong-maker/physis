// Checks of reactions between nuclei in a hot gas (fusion.hpp).
//
// - the Sun's centre (T = 1.55 × 10⁷ K): E₀ = 5.9 keV for p + p, 26.5 for p + ¹⁴N (Clayton 1983, §4-3), and the powers
//   of T by which they run, 3.9 and 19.9;
// - ⟨σv⟩ of a constant S by the integral against its series in 1/τ, and against a direct sum over E;
// - the rate of p + p → d e⁺ν from S(0) = 4.01 × 10⁻²⁵ MeV b, S′/S = 11.2/MeV (Adelberger et al. 2011) against the rate in
//   REACLIB at the Sun's centre, within a per cent or two;
// - a narrow resonance against the same integral over a Breit–Wigner shape;
// - the way back: p + n ⇄ d + γ in balance with Saha's law;
// - screening: Salpeter's 0.188 Z₁Z₂ζ√(ρ/T₆³), five per cent for p + p at the Sun's centre; it rises with
//   the density without a leap.

#include <algorithm>
#include <cmath>
#include <numbers>

#include <calx/verification/check.hpp>
#include <physis/chemistry/fusion.hpp>

namespace pc = physis::chemistry;
namespace pt = physis::thermodynamics;

int main() {
  calx::verification::Suite s;
  const auto off = [](double a, double b) { return std::fabs(a / b - 1); };
  const double u = pt::codata2018::atomic_mass_constant, mp = 1.007276467 * u, T = 1.55e7, keV = 1e-3 * pc::mega_electron_volt, k = physis::units::si::boltzmann;
  const double mn14 = 13.999234 * u, pn = mp * mn14 / (mp + mn14);
  const auto a = pc::gamow_peak(1, 1, mp / 2, T), b = pc::gamow_peak(1, 7, pn, T);
  s.check("the Gamow peak of p + p at the Sun's centre, 5.9 to 6.1 keV (keV)", std::fabs(a.energy / keV - 6.05), 0.15, "keV");
  s.check("of p + ¹⁴N, 26.5 to 27.2 keV (keV)", std::fabs(b.energy / keV - 27), 0.6, "keV");
  s.check("p + p runs as T⁴ (its power less 3.9)", std::fabs((a.tau - 2) / 3 - 3.9), 0.1);
  s.check("p + ¹⁴N as T²⁰ (its power less 20)", std::fabs((b.tau - 2) / 3 - 20), 0.4);
  {
    double series = 0, direct = 0, slope = 0;
    for (double t : {3e6, 1.55e7, 1e8, 1e9}) {
      const double S = pc::mega_electron_volt_barn, x = pc::thermal_rate([&](double) { return S; }, 1, 7, pn, t);
      series = std::max(series, off(pc::thermal_rate_series(S, 1, 7, pn, t), x) * std::pow(pc::gamow_peak(1, 7, pn, t).tau, 3));
      const double kT = k * t, c = pc::coulomb_barrier(1, 7, pn), e0 = pc::gamow_peak(1, 7, pn, t).energy;
      double sum = 0;
      const int n = 200000;
      const double top = 40 * e0 + 60 * kT, h = top / n;
      for (int i = 1; i < n; i++) sum += h * S * std::exp(-i * h / kT - c / std::sqrt(i * h));
      direct = std::max(direct, off(std::sqrt(8 / (std::numbers::pi * pn)) * std::pow(kT, -1.5) * sum, x));
    }
    for (double t : {1e7, 3e7}) {
      const auto r = [&](double q) { return std::log(pc::thermal_rate([](double) { return 1.0; }, 1, 1, mp / 2, q)); };
      const double h = 1e-3, tau = pc::gamow_peak(1, 1, mp / 2, t).tau;
      slope = std::max(slope, std::fabs((r(t * (1 + h)) - r(t * (1 - h))) / (std::log1p(h) - std::log1p(-h)) - (tau - 2) / 3));
    }
    s.check("⟨σv⟩ against its series: what is left falls as τ⁻³ (times τ³)", series, 0.2);
    s.check("and against a plain sum over the energies (relative)", direct, 2e-6);
    s.check("the power of the temperature, (τ − 2)/3, to first order in 1/τ", slope, 0.03);
  }
  {
    // REACLIB's set bet+ for p + p, T₉ in 10⁹ K, cm³/(mol s)
    const double t9 = T / 1e9, t13 = std::cbrt(t9);
    const double table = std::exp(-34.7863 - 3.51193 / t13 + 3.10086 * t13 - 0.198314 * t9 + 0.0126251 * t9 * t13 * t13 - 1.02517 * std::log(t9));
    const double ours = pc::thermal_rate([&](double e) { return 4.01e-25 * pc::mega_electron_volt_barn * (1 + 11.2 * e / pc::mega_electron_volt); }, 1, 1, mp / 2, T) * 1e6 * physis::units::si::avogadro;
    s.check("p + p → d from its S-factor against REACLIB (relative)", off(ours, table), 0.03);
  }
  {
    // σ(E) = (π ħ²/2μE) ωγ Γ/((E − E_r)² + Γ²/4): through (1) with S = σ E e^{2πη}
    const double er = 0.3 * pc::mega_electron_volt, width = 1e-9 * er, strength = 1e-9 * pc::mega_electron_volt, t = 3e8, kT = k * t, h = pt::reduced_planck;
    double sum = 0;
    const int n = 400000;
    for (int i = 0; i <= n; i++) {
      const double y = -0.5 * std::numbers::pi * (1 - 1e-9) + std::numbers::pi * (1 - 1e-9) * i / n, e = er + 0.5 * width * std::tan(y);  // the shape taken out
      if (e <= 0) continue;
      sum += (i == 0 || i == n ? 0.5 : 1) * std::numbers::pi * (1 - 1e-9) / n * 2 * std::numbers::pi * h * h / (2 * pn * e) * strength * e * std::exp(-e / kT);
    }
    const double integral = std::sqrt(8 / (std::numbers::pi * pn)) * std::pow(kT, -1.5) * sum;
    s.check("a narrow resonance against its shape integrated (relative)", off(pc::resonant_rate(er, strength, pn, t), integral), 1e-3);
  }
  {
    const double mn = pt::codata2018::neutron_mass, md = 2.013553213 * u, q = (mp + mn - md) * physis::units::si::speed_of_light * physis::units::si::speed_of_light, t = 8e8;
    const double back = pc::translational_states(2, mp, t) * pc::translational_states(2, mn, t) / pc::translational_states(3, md, t) * std::exp(-q / (k * t));
    // Saha: n_p n_n/n_d
    const double saha = 4.0 / 3 * std::pow(mp * mn / md * k * t / (2 * std::numbers::pi * pt::reduced_planck * pt::reduced_planck), 1.5) * std::exp(-2.224566 * pc::mega_electron_volt / (k * t));
    s.check("p + n ⇄ d + γ: the way back keeps Saha's law (relative)", off(back, saha), 2e-5);
  }
  {
    // hydrogen and helium at the Sun's centre: X = 0.34, Y = 0.64, and 0.02 of oxygen; per nucleus
    const double X = 0.34, Y = 0.64, Z = 0.02, n = X + Y / 4 + Z / 16;
    pc::ScreeningGas g{.density = 1.5e5, .temperature = T, .ion_weight = 1 / n, .charge = (X + Y / 2 + Z / 2) / n, .charge_squared = (X + Y + 4 * Z) / n, .charge_158 = 1, .response = 0.92};
    const double zeta = std::sqrt(X + Y + 4 * Z + 0.92 * (X + Y / 2 + Z / 2)), salpeter = 0.188 * zeta * std::sqrt(150 / std::pow(15.5, 3));
    s.check("screening in a thin gas is Salpeter's (relative)", off(pc::screening_exponent(1, 1, g), salpeter), 1e-12);
    s.check("five per cent for p + p at the Sun's centre (less 0.049)", std::fabs(std::exp(salpeter) - 1.049), 0.004);
    pc::ScreeningGas c{.density = 1e6, .temperature = 3e8, .ion_weight = 12, .charge = 6, .charge_squared = 36, .charge_158 = std::pow(6, 1.58), .response = 1};
    double last = 0, least = 1, most = 0;
    for (double d = 1e2; d < 1e13; d *= 1.01) {
      c.density = d;
      const double h = pc::screening_exponent(6, 6, c);
      if (last > 0) { const double p = std::log(h / last) / std::log(1.01); least = std::min(least, p); most = std::max(most, p); }
      last = h;
    }
    s.check("for carbon H rises with the density through all regimes, by powers between 0.05 and 0.6 (how far outside them)", std::max({0.0, 0.05 - least, most - 0.6}), 0);
  }
  return s.done();
}
