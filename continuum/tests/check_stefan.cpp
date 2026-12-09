// Checks of the Stefan problem (stefan.hpp): Neumann's solution, its small-Stefan-number series, and the
// enthalpy method held to it.
//
// - The one-phase root λ against its series √(Ste/2)(1 − Ste/6 + 23 Ste²/360): relative error below 1e−7 at
//   Ste = 0.01, and the error falls eightfold as Ste halves (third order; a wrong third coefficient, such as
//   7/180, leaves a second-order error that falls fourfold).
// - The time to carry the front a distance d over the quasi-steady time, Ste/(2λ²), against
//   1 + Ste/3 − 2Ste²/45 (relative 5e−8 at Ste = 0.01).
// - Two-phase melting (an illustrative material: ρ = 850 kg/m³, L = 200 kJ/kg, c_l = 2471, c_s = 1900 J/(kg K),
//   k_l = 0.22, k_s = 0.24 W/(m K), T_m = 300 K; wall 330 K, solid at 285 K): the Stefan condition
//   ρLṡ = −k_l ∂ₓT_l + k_s ∂ₓT_s holds with the gradients taken by finite differences of the two profiles
//   (relative 1e−6).
// - Its energy: the heat through the wall equals the latent heat of the melted layer plus the sensible heat of
//   both phases, integrated by Gauss–Kronrod quadrature (relative 1e−10).
// - The enthalpy method conserves energy: enthalpy gained = heat through the wall, to rounding (1e−12).
// - One-phase melting (the same material, wall 315 K, solid at T_m; d = 2 mm in a 4 mm slab): the time for the
//   melted depth to reach d agrees with Neumann's (relative 1e−3 at 200 cells), and the error halves as the
//   cells double (first order: the ratio within [1.6, 2.6]).
// - Two-phase freezing (liquid at 310 K, wall at 285 K, an 8 mm slab, 60 s): the frozen depth agrees with
//   Neumann's front, and the heat drawn through the wall Neumann's (each relative 1.5e−3 at 200 cells).

#include <physis/continuum/stefan.hpp>

#include <calx/quadrature/gauss_kronrod.hpp>
#include <calx/verification/check.hpp>

#include <cmath>

using namespace physis::continuum;

int main() {
  calx::verification::Suite s;

  // The small-Stefan-number series.
  auto series = [](double ste) { return std::sqrt(ste / 2) * (1 - ste / 6 + 23 * ste * ste / 360); };
  const double e1 = neumann_one_phase_lambda(0.01) / series(0.01) - 1, e2 = neumann_one_phase_lambda(0.02) / series(0.02) - 1;
  s.check("one-phase λ against √(Ste/2)(1 − Ste/6 + 23Ste²/360) at Ste = 0.01 (relative)", e1, 1e-7);
  s.check("its error falls as Ste³: error(0.02)/error(0.01) − 8", e2 / e1 - 8, 0.5);
  {
    const double ste = 0.01, l = neumann_one_phase_lambda(ste);
    s.check("t_exact/t_qs = Ste/(2λ²) against 1 + Ste/3 − 2Ste²/45 at Ste = 0.01 (relative)", ste / (2 * l * l) / (1 + ste / 3 - 2 * ste * ste / 45) - 1, 5e-8);
  }

  const PhaseChangeMaterial m{850, 2e5, 2471, 1900, 0.22, 0.24, 300};

  // Two-phase melting: the front conditions and the energy.
  {
    const NeumannSolution two(m, 330, 285);
    const double t = 40, x = two.front(t), h = 1e-4 * x;
    // Second-order one-sided differences of each profile at the front.
    const double gl = (3 * two.temperature(x * (1 - 1e-15), t) - 4 * two.temperature(x - h, t) + two.temperature(x - 2 * h, t)) / (2 * h);
    const double gs = (-3 * two.temperature(x * (1 + 1e-15), t) + 4 * two.temperature(x + h, t) - two.temperature(x + 2 * h, t)) / (2 * h);
    const double sdot = x / (2 * t);
    s.check("Stefan condition ρLṡ = −k_l∂ₓT_l + k_s∂ₓT_s, gradients by differences (relative)", (-m.conductivity_liquid * gl + m.conductivity_solid * gs) / (m.density * m.latent_heat * sdot) - 1, 1e-6);
    const double far = x + 40 * std::sqrt(m.diffusivity_solid() * t);
    const double liquid = calx::quadrature::integrate([&](double y) { return m.density * m.specific_heat_liquid * (two.temperature(y, t) - 300); }, 0.0, x, 0.0, 1e-13, 200).value;
    const double solid = calx::quadrature::integrate([&](double y) { return m.density * m.specific_heat_solid * (two.temperature(y, t) - 285); }, x, far, 0.0, 1e-13, 400).value;
    const double stored = m.density * m.latent_heat * x + m.density * m.specific_heat_solid * (300 - 285) * x + liquid + solid;
    s.check("two-phase melting: heat through the wall = latent + sensible heat stored (relative)", stored / two.heat_through_wall(t) - 1, 1e-10);
  }

  // The enthalpy method: one-phase melting.
  double conservation = 0;
  {
    const NeumannSolution one(m, 315, 300);
    const double d = 2e-3, exact = one.time_to_reach(d);
    double err[2] = {0, 0};
    const std::size_t cells[2] = {100, 200};
    for (int k = 0; k < 2; k++) {
      EnthalpySlab slab(m, 2 * d, cells[k], 300, 315);
      const double e0 = slab.enthalpy_per_area();
      err[k] = slab.run_until_depth(d, 10 * exact) / exact - 1;
      conservation = std::fmax(conservation, std::fabs((slab.enthalpy_per_area() - e0 - slab.heat_through_wall()) / slab.heat_through_wall()));
    }
    s.check("enthalpy method, one-phase melting: time to melt 2 mm against Neumann at 200 cells (relative)", err[1], 1e-3);
    s.check("its error halves as the cells double: error(100)/error(200) within [1.6, 2.6]", err[0] / err[1] - 2.1, 0.5);
  }
  // Two-phase freezing.
  {
    const NeumannSolution freeze(m, 285, 310);
    const double t = 60;
    EnthalpySlab slab(m, 8e-3, 200, 310, 285);
    const double e0 = slab.enthalpy_per_area();
    slab.run(t);
    conservation = std::fmax(conservation, std::fabs((slab.enthalpy_per_area() - e0 - slab.heat_through_wall()) / slab.heat_through_wall()));
    s.check("enthalpy method, two-phase freezing: frozen depth at 60 s against Neumann at 200 cells (relative)", slab.frozen_depth() / freeze.front(t) - 1, 1.5e-3);
    s.check("its heat drawn through the wall against Neumann at 200 cells (relative)", slab.heat_through_wall() / freeze.heat_through_wall(t) - 1, 1.5e-3);
  }
  s.check("enthalpy method conserves energy: enthalpy gained − heat through the wall (relative)", conservation, 1e-12);

  return s.done();
}
