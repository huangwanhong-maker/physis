// Checks of ionisation in equilibrium (ionisation.hpp).
//
// - Pure hydrogen against its closed form x²/(1 − x) = S/n from 1500 K to 10⁶ K, where x runs from 10⁻²⁰ to 1;
// - the mass action (1) with a proton, an electron and an atom of hydrogen against Saha's equation, the atom's
//   mass less the binding: they part by the ratio of the masses to the 3/2;
// - hydrogen with helium: charge neutral, every stage's law (2) held, helium's second electron lost last;
// - the limits: cold, the electrons are √(n S); hot, every electron is free;
// - one step of a table: half of hydrogen ionised at ρ = 10⁻⁴ kg/m³ near the textbook's 10⁴ K.

#include <cmath>
#include <vector>

#include <calx/verification/check.hpp>
#include <physis/thermodynamics/ionisation.hpp>

namespace pt = physis::thermodynamics;

int main() {
  calx::verification::Suite s;
  const double eV = physis::units::si::elementary_charge;
  const pt::Element hydrogen{{13.598434599702 * eV}, {2, 1}}, helium{{24.587389011 * eV, 54.4177655282 * eV}, {1, 2, 1}};
  const auto off = [](double a, double b) { return std::fabs(a / b - 1); };

  double worst = 0, least = 1;
  for (double T : {1500.0, 3000.0, 3700.0, 6000.0, 1e4, 3e4, 1e6}) {
    const std::vector<double> n{1e21};
    const std::vector<pt::Element> e{hydrogen};
    const auto i = pt::ionise(e, n, T);
    const double x = pt::ionised_fraction(std::exp(pt::log_saha(e[0].energies[0], 0.5, T)) / n[0]);
    least = std::min(least, x);
    worst = std::max({worst, off(i.electrons / n[0], x), off(i.fractions[0][1], x)});
  }
  s.check("hydrogen against x²/(1 − x) = S/n, 1500 K to 10⁶ K (relative)", worst, 1e-12);
  s.check("and the coldest is all but neutral (x)", least, 1e-19);

  {
    const double T = 8000, B = hydrogen.energies[0], mp = pt::codata2018::proton_mass, me = pt::codata2018::electron_mass;
    const double atom = mp + me - B / (299792458.0 * 299792458.0);
    const double l = pt::log_association({mp, 2}, {me, 2}, {atom, 4}, B, T);
    s.check("mass action of p + e ⇌ H is Saha's, but for (1 + m_e/m_p)^{3/2} (relative)", off(std::exp(-l - pt::log_saha(B, 0.5, T)), std::pow(mp / atom, 1.5)), 1e-9);
  }
  {
    const std::vector<pt::Element> e{hydrogen, helium};
    const std::vector<double> n{1e20, 8e18};
    double neutral = 0, law = 0, last = 1;
    for (double T : {5000.0, 9000.0, 14000.0, 22000.0, 60000.0}) {
      const auto i = pt::ionise(e, n, T);
      neutral = std::max(neutral, off(i.electrons, n[0] * i.mean_charge(0) + n[1] * i.mean_charge(1)));
      for (std::size_t k = 0; k < 2; k++)
        for (std::size_t j = 0; j < e[k].energies.size(); j++)
          law = std::max(law, std::fabs(std::log(i.fractions[k][j + 1] * i.electrons / i.fractions[k][j]) - pt::log_saha(e[k].energies[j], e[k].weights[j + 1] / e[k].weights[j], T)));
      // below χ/kT ≈ 10 the statistical weights, 4 against 1, turn the order round
      if (T < 3e4 && i.fractions[0][1] < i.fractions[1][1] + i.fractions[1][2]) last = 0;
    }
    s.check("hydrogen with helium: as many electrons as charges (relative)", neutral, 1e-13);
    s.check("every stage's law n_{j+1} n_e/n_j = S (in the logarithm)", law, 1e-12);
    s.check("below 30 000 K hydrogen loses its electron before helium its first (0 if so)", 1 - last, 0);
    const auto hot = pt::ionise(e, n, 1e7), cold = pt::ionise(e, n, 300);
    s.check("hot, every electron is free (relative)", off(hot.electrons, n[0] + 2 * n[1]), 1e-9);
    s.check("cold, n_e = √(n_H S), though it is 10⁻²⁰⁰ and less (in the logarithm)", std::fabs(std::log(cold.electrons) - 0.5 * (std::log(n[0]) + pt::log_saha(hydrogen.energies[0], 0.5, 300))), 1e-10);
  }
  {
    // the temperature at which half of pure hydrogen of 10⁻⁴ kg/m³ is ionised: S = n/2
    const double n = 1e-4 / pt::codata2018::proton_mass;
    const double T = calx::solvers::brent([&](double t) { return pt::log_saha(hydrogen.energies[0], 0.5, t) - std::log(n / 2); }, 5e3, 5e4, 1e-12).x;
    s.check("hydrogen of 10⁻⁴ kg/m³ is half ionised near 1.4 × 10⁴ K (K from 14000)", std::fabs(T - 14000), 1000, "K");
  }
  int refused = 0;
  const auto refuses = [&](auto&& f) { try { f(); } catch (const std::exception&) { refused++; } };
  refuses([&] { pt::ionise(std::vector<pt::Element>{hydrogen}, std::vector<double>{1, 2}, 1e4); });
  refuses([&] { pt::ionise(std::vector<pt::Element>{{{1e-18}, {1}}}, std::vector<double>{1}, 1e4); });
  refuses([&] { pt::thermal_wavelength(1, -3); });
  s.check("a missing density, a missing partition function and a negative temperature are refused (failures)", 3 - refused, 0);
  return s.done();
}
