// Checks of chains of oscillators between Langevin baths (heat_chains.hpp).
//
// - Two exact routes agree: on a two-segment harmonic chain (masses 1 and 2, springs 1 and 0.5, pinning 0.3 and
//   0.1, an interface spring 0.3, frictions 0.7 and 1.3), the current of the Green's function integral equals
//   the current through every bond of the Lyapunov covariance (relative 1e−8).
// - The steady current is the same through every bond (relative 1e−9), and reversing the bias reverses it
//   exactly (no rectification in a harmonic chain however asymmetric; relative 1e−9).
// - Rieder, Lebowitz and Lieb: the homogeneous chain between walls tends to their closed form; at N = 64 it
//   equals it (relative 1e−8) at three frictions λ = 0.3, 1, 2, and the current of N = 16 and N = 256 agree
//   with it alike (independence of the length).
// - The middle particle of the homogeneous chain (N = 9) sits at (θ_L + θ_R)/2 (1e−10).
// - Simulation of the two-segment harmonic chain (h = 0.02): the current agrees with the exact one within four
//   standard errors (batch means) and the O(h²) bias, (hω_max)² of the current.
// - The bath heat balances the energy: H(end) − H(start) = Q_L + Q_R within Verlet's bounded energy error
//   ((hω_max)² N θ̄).
// - Equilibrium of a nonlinear chain (FPU-β bonds with Frenkel–Kontorova pinning, θ_L = θ_R = 0.5, h = 0.02):
//   every kinetic temperature is θ within 4% (statistics and the O(h²) bias), and the mean current is zero
//   within four standard errors.

#include <physis/statistical_mechanics/heat_chains.hpp>

#include <calx/verification/check.hpp>

#include <algorithm>
#include <cmath>
#include <vector>

using namespace physis::statistical_mechanics;

int main() {
  calx::verification::Suite s;

  const OscillatorChain two = chain_of_segments({{4, {1.0, 0.3, 0, 0, 1}, {1.0, 0}}, {4, {2.0, 0.1, 0, 0, 1}, {0.5, 0}}}, {{0.3, 0}});
  const Baths bias{0.7, 1.3, 1.5, 0.5};
  {
    const double green = harmonic_flux(two, bias);
    const HarmonicSteadyState st = harmonic_steady_state(two, bias);
    double worst = 0, spread = 0;
    for (double j : st.bond_flux) worst = std::max(worst, std::fabs(j / green - 1));
    for (double j : st.bond_flux) spread = std::max(spread, std::fabs(j / st.bond_flux[0] - 1));
    s.check("harmonic chain: Green's function current = Lyapunov current through every bond (relative)", worst, 1e-8);
    s.check("harmonic chain: one current through every bond (relative)", spread, 1e-9);
    const Baths reversed{0.7, 1.3, 0.5, 1.5};
    s.check("harmonic chain: reversed bias, J(θ_R, θ_L) = −J(θ_L, θ_R) (relative)", harmonic_steady_state(two, reversed).bond_flux[3] / st.bond_flux[3] + 1, 1e-9);
  }
  {
    double worst = 0;
    for (double lambda : {0.3, 1.0, 2.0}) {
      OscillatorChain h = chain_of_segments({{64, {1, 0, 0, 0, 1}, {1.0, 0}}}, {});
      h.wall_left = h.wall_right = 1;
      worst = std::max(worst, std::fabs(harmonic_flux(h, {lambda, lambda, 1, 0}) / rieder_lebowitz_lieb_flux(1, lambda, 1, 0) - 1));
    }
    s.check("homogeneous chain, N = 64: Rieder–Lebowitz–Lieb current at λ = 0.3, 1, 2 (relative)", worst, 1e-8);
    double length = 0;
    for (std::size_t n : {16u, 256u}) {
      OscillatorChain h = chain_of_segments({{n, {1, 0, 0, 0, 1}, {1.0, 0}}}, {});
      h.wall_left = h.wall_right = 1;
      length = std::max(length, std::fabs(harmonic_flux(h, {1, 1, 1, 0}) / rieder_lebowitz_lieb_flux(1, 1, 1, 0) - 1));
    }
    s.check("homogeneous chain: the current of N = 16 and N = 256 is the same closed form (relative)", length, 1e-8);
    OscillatorChain h9 = chain_of_segments({{9, {1, 0, 0, 0, 1}, {1.0, 0}}}, {});
    h9.wall_left = h9.wall_right = 1;
    s.check("homogeneous chain, N = 9: the middle particle at (θ_L + θ_R)/2", harmonic_steady_state(h9, {1, 1, 2, 1}).temperature[4] - 1.5, 1e-10);
  }
  {
    const Baths wide{0.7, 1.3, 1.9, 0.1};
    const double exact = harmonic_flux(two, wide);
    LangevinChain L(two, wide, 20261209);
    const double h = 0.02;
    L.relax(2000, h);
    const HeatCurrent r = L.measure(60000, h, 20);
    // The largest normal frequency is below Gershgorin's bound √max((Φᵢᵢ + Σ|Φᵢⱼ|)/mᵢ) = √2.6.
    const double bias_allowance = h * h * 2.6 * std::fabs(exact);
    s.check("simulated harmonic chain: current − exact, within 4 standard errors + (hω)²|J|", r.flux - exact, 4 * r.flux_error + bias_allowance);
    const double theta_mean = 0.5 * (wide.temperature_left + wide.temperature_right);
    s.check("simulated harmonic chain: H(end) − H(start) − (Q_L + Q_R), Verlet's bounded error (hω)² N θ̄", r.energy_change - r.heat_left - r.heat_right, h * h * 2.6 * 8 * theta_mean);
  }
  {
    OscillatorChain fpu = chain_of_segments({{6, {1.0, 0, 0, 2.0, 1}, {1.0, 1.0}}, {6, {1.5, 0, 0, 0.5, 1}, {0.6, 2.0}}}, {{0.4, 0.5}});
    LangevinChain L(fpu, {1, 1, 0.5, 0.5}, 77);
    L.relax(1000, 0.02);
    const HeatCurrent r = L.measure(40000, 0.02, 20);
    double worst = 0;
    for (double t : r.temperature) worst = std::max(worst, std::fabs(t / 0.5 - 1));
    s.check("FPU-β chain with Frenkel–Kontorova pinning in equilibrium: kinetic temperatures = θ (relative)", worst, 0.04);
    s.check("FPU-β chain in equilibrium: mean current zero, within 4 standard errors", r.flux, 4 * r.flux_error);
  }
  return s.done();
}
