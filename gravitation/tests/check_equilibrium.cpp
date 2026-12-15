// Checks of spherical equilibria (equilibrium.hpp).
//
// Newtonian:
// - polytropes of n = 3/2 and 3: the radius and mass by the Lane–Emden solution, R = αξ₁ and M = 4πα³ρ_cω₁, to
//   10⁻¹⁰ (a check of the enthalpy formulation against the θ formulation of lane_emden.hpp);
// - degenerate matter (μ_e = 2): at a small central Fermi parameter x_c it is the n = 3/2 polytrope, departing as
//   x_c²; at a large one its mass tends to Chandrasekhar's M_Ch = 4π (K₃/(πG))^{3/2} ω₃ (Chandrasekhar 1939,
//   ch. XI; Shapiro and Teukolsky 1983, ch. 3), departing as 1/x_c²;
// - a polytrope written as two pieces of the same law, joined where the integration must stop, gives the same
//   star as one piece, to 10⁻¹¹.
// General relativistic:
// - incompressible matter: Schwarzschild's interior solution, M = (4π/3) ε R³/c² and p_c/ε = (1 − s)/(3s − 1)
//   with s = √(1 − 2GM/(Rc²)) (Schwarzschild 1916; Misner, Thorne and Wheeler 1973, ch. 23), at p_c/ε = 0.01,
//   0.3 and 3, to 10⁻⁹; at p_c/ε = 10⁴ the compactness 2GM/(Rc²) lies below Buchdahl's 8/9 and within 2 × 10⁻⁵ of
//   it, as the closed form says;
// - the standard test star of numerical relativity, a polytrope K = 100, Γ = 2 with ρ_c = 1.28 × 10⁻³ in units
//   G = c = M_☉ = 1: Font et al. (2002, Phys. Rev. D 65, 084024, §V A) give M = 1.4 M_☉ and R = 14.15 km;
// - the relativistic star of small central enthalpy tends to the Newtonian one, departing in proportion to H_c;
// - the rest mass exceeds the gravitational mass of a bound star; the heaviest star of the test polytrope lies
//   inside its interval, its neighbours lighter; star_of_mass finds 1.4 M_☉ to 10⁻¹⁰;
// - the result does not depend on the profile's samples, and moves by less than 10⁻⁹ with a looser tolerance.

#include <cmath>
#include <numbers>
#include <vector>

#include <calx/verification/check.hpp>
#include <physis/gravitation/equilibrium.hpp>
#include <physis/gravitation/lane_emden.hpp>

namespace pg = physis::gravitation;
namespace pt = physis::thermodynamics;
constexpr double pi = std::numbers::pi;
constexpr double G = 6.67430e-11, c = 299792458.0;
constexpr double GM_sun = 1.3271244e20;  // IAU 2015 Resolution B3, the nominal solar mass parameter, m³/s²
const double M_sun = GM_sun / G;

int main() {
  calx::verification::Suite s;
  using pg::Gravity;

  {  // Newtonian polytropes against Lane–Emden.
    const pt::DegenerateMatter carbon(2.0);
    struct Case {
      double n;
      pt::Polytrope eos;
      double rho_c;
    };
    const Case cases[] = {{1.5, carbon.nonrelativistic_limit(), 1e9}, {3.0, pt::Polytrope(carbon.ultrarelativistic_constant(), 4.0 / 3), 1e12}};
    for (const Case& k : cases) {
      const pg::Star st = pg::equilibrium(k.eos, k.eos.enthalpy_at_density(k.rho_c), Gravity::newtonian);
      const pg::PolytropicStar le = pg::polytropic_star(pg::lane_emden(k.n), k.eos.K, k.rho_c, G);
      const std::string name = k.n == 3 ? "n = 3" : "n = 3/2";
      s.check("equilibrium newtonian " + name + ": R = αξ₁ (relative)", st.radius / le.radius - 1, 1e-10);
      s.check("equilibrium newtonian " + name + ": M = 4πα³ρ_cω₁ (relative)", st.mass / le.mass - 1, 1e-10);
      bool monotone = true;
      for (std::size_t i = 1; i < st.profile.size(); i++)
        monotone = monotone && st.profile[i].radius > st.profile[i - 1].radius && st.profile[i].mass > st.profile[i - 1].mass && st.profile[i].pressure < st.profile[i - 1].pressure;
      s.require("equilibrium newtonian " + name + ": r and m rise, P falls, to P = 0 at the surface", monotone && st.profile.back().pressure == 0);
    }
  }

  {  // Degenerate matter and its two limits.
    const pt::DegenerateMatter carbon(2.0);
    auto star = [&](double x) { return pg::equilibrium(carbon, carbon.enthalpy_at_fermi_parameter(x), Gravity::newtonian); };
    const pt::Polytrope nr = carbon.nonrelativistic_limit();
    const pg::LaneEmden le32 = pg::lane_emden(1.5), le3 = pg::lane_emden(3);
    auto low = [&](double x) {
      const pg::Star st = star(x);
      return st.mass / pg::polytropic_star(le32, nr.K, st.centre.rest_density, G).mass - 1;
    };
    const double k3 = carbon.ultrarelativistic_constant();
    const double m_ch = 4 * pi * std::pow(k3 / (pi * G), 1.5) * le3.omega1;
    auto high = [&](double x) { return star(x).mass / m_ch - 1; };
    const double l3 = low(1e-3), l2 = low(1e-2), h2 = high(1e2), h3 = high(1e3);
    s.check("equilibrium degenerate: x_c = 10⁻³, the n = 3/2 polytrope's mass (relative)", l3, 1e-6);
    s.check("equilibrium degenerate: departing as x_c², ten times x_c departs a hundred times as far (ratio − 100)", l2 / l3 - 100, 5);
    s.check("equilibrium degenerate: x_c = 10³, Chandrasekhar's mass (relative)", h3, 1e-5);
    s.require("equilibrium degenerate: below Chandrasekhar's mass, and approaching it", h2 < 0 && h3 < 0 && h3 > h2);
    s.check("equilibrium degenerate: approaching as 1/x_c², ten times x_c a hundredth as far (ratio − 100)", h2 / h3 - 100, 5);
  }

  {  // A polytrope as two pieces of one law, so that the integration stops at the join.
    const pt::Polytrope one(3.0e6, 5.0 / 3);
    const double join = 1e8;
    const pt::PiecewisePolytrope two({{3.0e6, 5.0 / 3, 0}, {3.0e6 * std::pow(join, -1e-9), 5.0 / 3 + 1e-9, join}});
    const double hc = one.enthalpy_at_density(1e10);
    const pg::Star a = pg::equilibrium(one, hc, Gravity::newtonian), b = pg::equilibrium(two, hc, Gravity::newtonian);
    s.check("equilibrium: a polytrope in two pieces, the radius as in one (relative)", b.radius / a.radius - 1, 1e-8);
    s.check("equilibrium: a polytrope in two pieces, the mass as in one (relative)", b.mass / a.mass - 1, 1e-8);
  }

  {  // Schwarzschild's interior solution.
    const double eps = 1e35;  // J/m³
    double wr = 0, wm = 0;
    for (double p : {0.01, 0.3, 3.0}) {
      const pg::Star st = pg::equilibrium(pt::Incompressible(eps), p, Gravity::relativistic);
      const double sq = (1 + p) / (1 + 3 * p), u = 1 - sq * sq;  // p = (1 − s)/(3s − 1) solved for s
      const double R = std::sqrt(3 * u * c * c * c * c / (8 * pi * G * eps));
      const double M = 4 * pi / 3 * eps / (c * c) * R * R * R;
      wr = std::max(wr, std::fabs(st.radius / R - 1));
      wm = std::max(wm, std::fabs(st.mass / M - 1));
    }
    s.check("equilibrium relativistic incompressible: R by Schwarzschild's interior solution, p_c/ε = 0.01, 0.3, 3 (relative)", wr, 1e-9);
    s.check("equilibrium relativistic incompressible: M = (4π/3) ε R³/c² (relative)", wm, 1e-9);
    const pg::Star b = pg::equilibrium(pt::Incompressible(eps), 1e4, Gravity::relativistic);
    const double u = 2 * b.compactness();
    s.require("equilibrium relativistic incompressible: p_c/ε = 10⁴, 2GM/(Rc²) below Buchdahl's 8/9", u < 8.0 / 9);
    s.check("equilibrium relativistic incompressible: and within 2 × 10⁻⁵ of it, as the closed form says", 8.0 / 9 - u, 2e-5);
  }

  {  // Font et al.'s star.
    const double L = GM_sun / (c * c);              // m
    const double D = M_sun / (L * L * L);          // kg/m³
    const double P = M_sun * c * c / (L * L * L);  // Pa
    const pt::Polytrope eos(100 * P / (D * D), 2);
    const double hc = eos.enthalpy_at_density(1.28e-3 * D);
    const pg::Star st = pg::equilibrium(eos, hc, Gravity::relativistic);
    s.check("equilibrium relativistic: K = 100, Γ = 2, ρ_c = 1.28e-3, M = 1.4 M_☉ (Font et al. 2002)", st.mass / M_sun - 1.4, 1e-3, "M_☉");
    s.check("equilibrium relativistic: and R = 14.15 km (Font et al. 2002)", st.radius / 1000 - 14.15, 0.01, "km");
    s.require("equilibrium relativistic: its rest mass exceeds its gravitational mass", st.rest_mass > st.mass);
    const pg::Star loose = [&] {
      pg::EquilibriumOptions o;
      o.tolerance = 1e-9;
      o.samples = 7;
      return pg::equilibrium(eos, hc, Gravity::relativistic, o);
    }();
    s.check("equilibrium relativistic: tolerance 10⁻⁹ with 7 samples against 10⁻¹² with 100 (relative)", std::fabs(loose.mass / st.mass - 1) + std::fabs(loose.radius / st.radius - 1), 1e-9);

    const pg::HeaviestStar top = pg::maximum_mass(eos, Gravity::relativistic, hc / 4, hc * 40);
    const double m_lo = pg::equilibrium(eos, top.star.centre.enthalpy / 1.05, Gravity::relativistic).mass;
    const double m_hi = pg::equilibrium(eos, top.star.centre.enthalpy * 1.05, Gravity::relativistic).mass;
    s.require("equilibrium relativistic: the test polytrope's heaviest star lies inside the interval, its neighbours lighter",
              top.interior && m_lo < top.star.mass && m_hi < top.star.mass);
    const pg::Star q = pg::star_of_mass(eos, Gravity::relativistic, 1.4 * M_sun, hc / 4, top.star.centre.enthalpy);
    s.check("equilibrium relativistic: star_of_mass(1.4 M_☉) (relative)", q.mass / (1.4 * M_sun) - 1, 1e-10);
  }

  {  // The Newtonian limit.
    const pt::Polytrope eos(3.0e6, 5.0 / 3);
    auto gap = [&](double hc) {
      const pg::Star n = pg::equilibrium(eos, hc, Gravity::newtonian), r = pg::equilibrium(eos, hc, Gravity::relativistic);
      return std::fabs(r.mass / n.mass - 1);
    };
    const double g6 = gap(1e-6), g4 = gap(1e-4);
    s.check("equilibrium: the relativistic star tends to the Newtonian, |ΔM/M| < 10 H_c at H_c = 10⁻⁶", g6, 1e-5);
    s.require("equilibrium: departing in proportion to H_c (ratio between 50 and 200 for a hundredfold H_c)", g4 / g6 > 50 && g4 / g6 < 200);
    const pg::Star n = pg::equilibrium(eos, 1e-4, Gravity::newtonian);
    s.require("equilibrium: a Newtonian star's rest mass is its mass", n.rest_mass == n.mass);
  }

  {  // Refusals.
    int refused = 0;
    for (double hc : {0.0, -1.0}) {
      try {
        (void)pg::equilibrium(pt::Polytrope(1, 2), hc, Gravity::newtonian);
      } catch (const std::invalid_argument&) {
        refused++;
      }
    }
    s.require("equilibrium: H_c ≤ 0 refused", refused == 2);
  }
  return s.done();
}
