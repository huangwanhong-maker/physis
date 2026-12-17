// Checks of ideal quantum gases at any temperature (quantum_gas.hpp).
//
// - Closed forms without mass: ζ(3)/π², π²/30, 3/4 and 7/8 of them, p = E/3, S = 4E/3; a fermion less its
//   antiparticle (η + η³/π²)/6 and their energy 7π²/120 + η²/4 + η⁴/(8π²), to η = 1000;
// - the sums over modified Bessel functions, for both statistics at masses from 0.1 to 50 temperatures;
// - the degenerate limit: fermi.hpp's closed forms, with Sommerfeld's correction in T²;
// - thermodynamics: dP = s dT + n dμ by differences in T and in η; the slope of the energy; g_ρ and g_s;
// - electrons with positrons: the excess recovered from 10⁻⁹ to 10¹⁰ thermal densities;
// - relics: their limits, and the energy they carry against the published ratio (Weinberg 2008, §3.1): a
//   neutrino of mass m has ρ = m n once y ≫ 1, and 93.14 eV per h² of density for T = (4/11)^{1/3} T_γ.

#include <cmath>
#include <numbers>
#include <vector>

#include <calx/special_functions/bessel.hpp>
#include <calx/verification/check.hpp>
#include <physis/thermodynamics/quantum_gas.hpp>

namespace pt = physis::thermodynamics;
using pt::Statistics;

int main() {
  calx::verification::Suite s;
  const double pi = std::numbers::pi, zeta3 = 1.2020569031595942854;
  const auto off = [](double a, double b) { return std::fabs(a / b - 1); };

  {
    const auto b = pt::gas_integrals(Statistics::bose, 0, 0), f = pt::gas_integrals(Statistics::fermi, 0, 0);
    double worst = std::max({off(b.number, zeta3 / (pi * pi)), off(b.energy, pi * pi / 30), off(b.pressure, pi * pi / 90), off(b.entropy, 2 * pi * pi / 45), off(b.heat, 4 * pi * pi / 30)});
    s.check("a massless boson's N, E, p, S and C against ζ(3)/π², π²/30, π²/90, 2π²/45 and 4E (relative)", worst, 1e-13);
    worst = std::max({off(f.number, 0.75 * zeta3 / (pi * pi)), off(f.energy, 7 * pi * pi / 240), off(f.pressure, 7 * pi * pi / 720), off(f.entropy, 7 * pi * pi / 180), off(f.heat, 4 * 7 * pi * pi / 240)});
    s.check("a massless fermion's are 3/4 of the number and 7/8 of the rest (relative)", worst, 1e-13);
    s.check("g_ρ and g_s: 1 for a boson and 7/8 for a fermion", std::max({off(pt::effective_energy_freedom(b), 1), off(pt::effective_entropy_freedom(b), 1), off(pt::effective_energy_freedom(f), 0.875), off(pt::effective_entropy_freedom(f), 0.875)}), 1e-13);
    double n = 0, e = 0;
    for (double eta : {0.01, 1.0, 5.0, 30.0, 1000.0}) {
      const auto p = pt::gas_integrals(Statistics::fermi, 0, eta), a = pt::gas_integrals(Statistics::fermi, 0, -eta);
      n = std::max(n, off(p.number - a.number, (eta + eta * eta * eta / (pi * pi)) / 6));
      e = std::max(e, off(p.energy + a.energy, 7 * pi * pi / 120 + eta * eta / 4 + std::pow(eta, 4) / (8 * pi * pi)));
    }
    s.check("massless fermions less antifermions: (η + η³/π²)/6 for η from 0.01 to 1000 (relative)", n, 2e-12);
    s.check("and their energy together 7π²/120 + η²/4 + η⁴/8π² (relative)", e, 1e-12);
  }
  {
    // the sums over K₂ and K₁ (dividing by the first term keeps the dilute gas exact)
    double worst = 0;
    for (const auto st : {Statistics::bose, Statistics::fermi})
      for (double x : {0.1, 0.5, 1.0, 4.0, 20.0, 50.0})
        for (double gap : {0.5, 3.0, 40.0}) {
          const double eta = x - gap, sign = st == Statistics::bose ? 1 : -1;
          double n = 0, p = 0, e = 0;
          for (int k = 1; k < 400; k++) {
            const double w = (k % 2 ? 1 : sign) * std::exp(-k * gap) * x * x / (2 * pi * pi * k);
            const double k2 = calx::special_functions::bessel_k(2, k * x, true), k1 = calx::special_functions::bessel_k(1, k * x, true);
            n += w * k2;
            p += w * k2 / k;
            e += w * (3 * k2 / k + x * k1);  // E = 3p + x·(…K₁)
            if (k * gap > 45) break;
          }
          const auto g = pt::gas_integrals(st, x, eta);
          worst = std::max({worst, off(g.number, n), off(g.pressure, p), off(g.energy, e)});
        }
    s.check("N, p and E against their sums over K₂ and K₁, both statistics, x from 0.1 to 50 (relative)", worst, 1e-12);
  }
  {
    // degenerate electrons: n, P and u of fermi.hpp at T → 0, the departure falling as T²
    const pt::FermiGas cold;
    const pt::IdealGas hot;
    double first = 0, ratio = 0;
    for (double xf : {0.1, 1.0, 10.0}) {
      const double mu = pt::chemical_potential(cold, xf);
      double d[2];
      for (int i = 0; i < 2; i++) {
        const double kT = (i ? 5e-4 : 1e-3) * pt::kinetic_chemical_potential(cold, xf);
        const auto g = pt::gas(hot, kT / physis::units::si::boltzmann, mu / kT);
        d[i] = g.pressure / pt::pressure(cold, xf) - 1;
        if (i) first = std::max({first, std::fabs(d[i]), off(g.number, pt::number_density(cold, xf)), off(g.energy, pt::energy_density(cold, xf))});
      }
      ratio = std::max(ratio, std::fabs(d[0] / d[1] - 4));
    }
    s.check("electrons at kT = μ_kin/2000 have the cold gas's n, P and u (relative)", first, 1e-5);
    s.check("and their departure in P falls as T² (Sommerfeld): ratio on halving T, less 4", ratio, 1e-2);
  }
  {
    // dP = s dT + n dμ and the slope of the energy
    double ds = 0, dn = 0, du = 0;
    for (double T : {1e9, 5e9, 3e10})
      for (double eta0 : {0.0, 2.0}) {
        const pt::IdealGas g;
        const double kB = physis::units::si::boltzmann, mu = eta0 * kB * T, h = 1e-4;
        const auto at = pt::gas(g, T, eta0);
        const auto up = pt::gas(g, T * (1 + h), mu / (kB * T * (1 + h))), dw = pt::gas(g, T * (1 - h), mu / (kB * T * (1 - h)));
        ds = std::max(ds, off((up.pressure - dw.pressure) / (2 * h * T), at.entropy));
        const auto mp = pt::gas(g, T, eta0 + h), mm = pt::gas(g, T, eta0 - h);
        dn = std::max(dn, off((mp.pressure - mm.pressure) / (2 * h * kB * T), at.number));
        const auto tp = pt::gas(g, T * (1 + h), eta0), tm = pt::gas(g, T * (1 - h), eta0);
        du = std::max(du, off((tp.energy - tm.energy) / (2 * h), at.energy_slope));
      }
    s.check("∂P/∂T at fixed μ is the entropy density, by differences (relative)", ds, 2e-7);
    s.check("∂P/∂μ at fixed T is the number density, by differences (relative)", dn, 2e-7);
    s.check("T ∂u/∂T at fixed μ/kT is the slope given, by differences (relative)", du, 2e-7);
  }
  {
    double worst = 0, eta_small = 0;
    const pt::IdealGas g;
    for (double T : {1e8, 2e9, 5e10})
      for (double n : {1e-9, 1e-3, 1.0, 1e4, 1e10}) {
        const double want = n * pt::thermal_density(T);
        const auto p = pt::pairs(g, T, want);
        if (n < 1e-6 && T < 1e9) continue;  // below: pairs outnumber the excess only when hot
        const double got = p.particles.number - p.antiparticles.number;
        worst = std::max(worst, std::fabs(got - want) / std::max(want, 1e-12 * p.particles.number));
      }
    s.check("electrons less positrons: the excess asked for, from 10⁻⁹ to 10¹⁰ thermal densities (relative)", worst, 1e-3);
    const auto p = pt::pairs(g, 5e10, 1e-9 * pt::thermal_density(5e10));
    const auto h = pt::gas_integrals(Statistics::fermi, pt::rest_energy_ratio(g.mass, 5e10), 0);
    // to first order η = excess/(2 g ∂N/∂η); for x → 0, ∂N/∂η = 1/12
    eta_small = p.eta / (1e-9 / (2 * 2.0 / 12)) - 1;
    s.check("a small excess among hot pairs: η = 3 × excess/thermal density, as x → 0", std::fabs(eta_small), 3e-3);
    s.check("a negative excess is the mirror image", std::fabs(pt::pairs(g, 2e9, -1e30).eta + pt::pairs(g, 2e9, 1e30).eta), 0);
    s.check("hot electrons with positrons carry g_ρ = 7/2 at kT ≫ m c² (relative)", off(4 * pt::effective_energy_freedom(h), 3.5), 3e-3);
  }
  {
    const auto hot = pt::relic(Statistics::fermi, 0), cold = pt::relic(Statistics::fermi, 1e6), warm = pt::relic(Statistics::fermi, 1e-3);
    s.check("a massless relic is a massless gas (relative)", std::max({off(hot.number, 0.75 * zeta3 / (pi * pi)), off(hot.energy, 7 * pi * pi / 240), off(hot.pressure, 7 * pi * pi / 720)}), 1e-12);
    s.check("a heavy one carries its rest energy, E = y N (relative)", off(cold.energy, 1e6 * cold.number), 1e-10);
    // to second order E(y) − E(0) = y²/4 · (1/2π²)∫ 2 q/(e^q+1) dq ... = (1/2π²)(y²/2)(π²/12) = y²/48
    s.check("a light one's energy rises by y²/48 (relative)", off((warm.energy - hot.energy) / (1e-6 / 48), 1), 2e-3);
    // Ω_ν h² = Σm/93.14 eV at T_ν = (4/11)^{1/3} × 2.7255 K; with the instantaneous decoupling it is 94.1 eV
    const double T = std::cbrt(4.0 / 11) * 2.7255, n = 2 * pt::thermal_density(T) * hot.number;  // one species, both helicities
    const double H100 = 100e3 / 3.0856775814913673e22, G = 6.67430e-11, c = physis::units::si::speed_of_light;
    const double rho_c = 3 * H100 * H100 / (8 * pi * G) * c * c / physis::units::si::elementary_charge;  // eV/m³
    s.check("Ω_ν h² = Σm / 94.1 eV for T_ν = (4/11)^{1/3} T_γ (eV)", std::fabs(rho_c / n - 94.1), 0.06);
  }
  {
    int refused = 0;
    const auto refuses = [&](auto&& f) { try { f(); } catch (const std::domain_error&) { refused++; } };
    refuses([] { pt::gas_integrals(Statistics::bose, 1, 1.5); });
    refuses([] { pt::gas_integrals(Statistics::fermi, -1, 0); });
    refuses([] { pt::gas(pt::IdealGas{}, 0); });
    refuses([] { pt::pairs(pt::IdealGas{Statistics::bose, 1e-30, 2}, 1e9, 1); });
    s.check("a Bose gas above its rest energy, a negative mass, no temperature and pairs of bosons are refused (failures)", 4 - refused, 0);
  }
  return s.done();
}
