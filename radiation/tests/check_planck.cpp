// Checks of the black body at each frequency (planck.hpp).
//
// - ∫ B_ν dν = ∫ B_λ dλ = σT⁴/π at 2.7255 K and 5772 K; B_λ = B_ν ν²/c;
// - Wien's laws: the peaks of both forms found by a search, and CODATA's constants 2.897771955 × 10⁻³ m K and
//   5.878925757 × 10¹⁰ Hz/K;
// - the slope ∂B/∂T by differences; brightness and antenna temperatures, and their difference at low frequency;
// - photons: 410.7 per cm³ at 2.7255 K (Fixsen 2009); u = (4σ/c)T⁴; the mean energy π⁴/(30ζ(3)) kT;
// - the fraction below x against quadrature on both its forms, on both sides of x = 1, and its median,
//   x = 3.503;
// - Rosseland's and Planck's means of a grey opacity, of κ ∝ x⁻³ (Kramers) against its closed form, and of a step.

#include <cmath>

#include <calx/verification/check.hpp>
#include <physis/radiation/planck.hpp>

namespace pr = physis::radiation;

int main() {
  calx::verification::Suite s;
  const double pi = std::numbers::pi, c = 299792458.0;
  const auto off = [](double a, double b) { return std::fabs(a / b - 1); };
  {
    double nu = 0, la = 0, same = 0;
    for (double T : {2.7255, 5772.0}) {
      const double peak = pr::peak_frequency(T), want = pr::stefan_boltzmann * std::pow(T, 4) / pi;
      double sum = 0;
      for (int i = 0; i < 12; i++) sum += calx::quadrature::integrate([&](double f) { return f == 0 ? 0.0 : pr::planck_frequency(f, T); }, i * 2 * peak, (i + 1) * 2 * peak, 0, 1e-13).value;
      nu = std::max(nu, off(sum, want));
      // over ln λ
      sum = 0;
      for (int i = -24; i < 24; i++) sum += calx::quadrature::integrate([&](double l) { const double w = pr::peak_wavelength(T) * std::exp(l); return w * pr::planck_wavelength(w, T); }, i * 0.5, (i + 1) * 0.5, 0, 1e-13).value;
      la = std::max(la, off(sum, want));
      same = std::max(same, off(pr::planck_wavelength(c / peak, T), pr::planck_frequency(peak, T) * peak * peak / c));
    }
    s.check("∫ B_ν dν = σT⁴/π at 2.7255 K and 5772 K (relative)", nu, 1e-12);
    s.check("∫ B_λ dλ = σT⁴/π (relative)", la, 1e-10);
    s.check("B_λ = B_ν ν²/c (relative)", same, 1e-14);
  }
  {
    s.check("Wien's displacement constant against CODATA 2018, 2.897771955 mm K (relative)", off(pr::peak_wavelength(1), 2.897771955e-3), 1e-9);
    s.check("and in frequency, 58.78925757 GHz/K (relative)", off(pr::peak_frequency(1), 5.878925757e10), 1e-9);
    s.check("the roots: x − 3(1 − e^{−x}) and x − 5(1 − e^{−x})", std::max(std::fabs(pr::wien_frequency_root + 3 * std::expm1(-pr::wien_frequency_root)), std::fabs(pr::wien_wavelength_root + 5 * std::expm1(-pr::wien_wavelength_root))), 1e-15);
    const double T = 3000, f = pr::peak_frequency(T), h = 1e-4;
    s.check("B_ν is level at its peak: the difference across it over the curvature", std::fabs(pr::planck_frequency(f * (1 + h), T) - pr::planck_frequency(f * (1 - h), T)) / std::fabs(pr::planck_frequency(f * (1 + h), T) + pr::planck_frequency(f * (1 - h), T) - 2 * pr::planck_frequency(f, T)), 1e-3);
  }
  {
    double slope = 0, bright = 0;
    for (double x : {0.01, 1.0, 5.0, 30.0}) {
      const double T = 100, f = x * T / pr::photon_ratio(1, 1), h = 1e-5;
      slope = std::max(slope, off((pr::planck_frequency(f, T * (1 + h)) - pr::planck_frequency(f, T * (1 - h))) / (2 * h * T), pr::planck_slope(f, T)));
      bright = std::max(bright, off(pr::brightness_temperature(f, pr::planck_frequency(f, T)), T));
    }
    s.check("∂B/∂T by differences, x from 0.01 to 30 (relative)", slope, 1e-7);
    s.check("the brightness temperature of a black body is its temperature (relative)", bright, 1e-13);
    const double f = 1e9, T = 2.7255, x = pr::photon_ratio(f, T);
    s.check("at 1 GHz the antenna temperature falls short by x/2 (relative to x²)", std::fabs(pr::antenna_temperature(f, pr::planck_frequency(f, T)) / T - 1 + x / 2) / (x * x), 0.1);
  }
  {
    s.check("410.7 photons per cm³ at 2.7255 K (per cm³)", std::fabs(pr::photon_density(2.7255) * 1e-6 - 410.73), 0.01);
    s.check("their mean energy is π⁴/(30 ζ(3)) kT (relative)", off(pr::radiation_energy_density(50) / pr::photon_density(50), std::pow(pi, 4) / (30 * 1.2020569031595942854) * physis::units::si::boltzmann * 50), 1e-14);
  }
  {
    double worst = 0;
    for (double x : {1e-3, 0.3, 0.999999, 1.0, 2.0, 3.0, 6.0, 20.0}) {
      const double q = 15 / std::pow(pi, 4) * calx::quadrature::integrate([](double t) { return t == 0 ? 0.0 : t * t * t / std::expm1(t); }, 0, x, 0, 1e-14).value;
      worst = std::max(worst, off(pr::energy_fraction_below(x), q));
    }
    s.check("the fraction of the energy below x against quadrature (relative)", worst, 1e-12);
    s.check("half of it lies below x = 3.50302", std::fabs(pr::energy_fraction_below(3.50302) - 0.5), 1e-6);
    s.check("all of it below x = 100, none below 0", std::fabs(pr::energy_fraction_below(100) - 1) + pr::energy_fraction_below(0), 1e-15);
  }
  {
    s.check("the means of a grey opacity are its own (relative)", std::max(off(pr::rosseland_mean([](double) { return 3.0; }), 3), off(pr::planck_mean([](double) { return 3.0; }), 3)), 1e-12);
    // κ = x⁻³: ∫ x⁷eˣ/(eˣ−1)² dx = 7! ζ(7), so κ_R = (4π⁴/15)/(5040 ζ(7)) = 1/196.5…; Planck's: ∫ e^{…} 1/(eˣ−1) diverges, so κ = x⁻¹: 2ζ(3)·15/π⁴
    const double zeta7 = 1.0083492773819228268;
    s.check("Rosseland's mean of κ ∝ ν⁻³ is (4π⁴/15)/(7! ζ(7)) (relative)", off(pr::rosseland_mean([](double x) { return 1 / (x * x * x); }), 4 * std::pow(pi, 4) / 15 / (5040 * zeta7)), 1e-11);
    s.check("Planck's mean of κ ∝ ν⁻¹ is 30 ζ(3)/π⁴ (relative)", off(pr::planck_mean([](double x) { return 1 / x; }), 30 * 1.2020569031595942854 / std::pow(pi, 4)), 1e-11);
    s.check("Planck's mean of a step at x = 2 is 1 + F(2) (relative)", off(pr::planck_mean([](double x) { return x < 2 ? 2.0 : 1.0; }, {2.0}), 1 + pr::energy_fraction_below(2)), 1e-11);
  }
  return s.done();
}
