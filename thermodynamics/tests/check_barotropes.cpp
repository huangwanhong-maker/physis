// Checks of the cold barotropes (barotropes.hpp).
//
// For every kind (polytropes of Γ = 5/3, 2 and 3; a piecewise polytrope of four pieces, one with Γ < 1;
// degenerate matter with μ_e = 2 and 56/26; incompressible matter), at enthalpies from 10⁻⁸ to 10:
// - the definition of H, ε + P = ρ c² (1 + H), to 10⁻¹³;
// - the first law at T = 0, dP/dH = ρ c², by central differences, to 10⁻⁷;
// - H(ρ(H)) = H, where the kind has a density's enthalpy, to 10⁻¹²;
// - the speed of sound (c_s/c)² = dP/dε, by central differences, where the kind has one, to 10⁻⁷.
// And for each kind what is its own:
// - a piecewise polytrope's ε continuous at every dividing density, its a_i equal to eq. 7 of Read et al. (2009)
//   written out, its pressure jump where the pieces were not made to join, and one piece equal to a Polytrope;
//   d ln c_s²/d ln ρ = Γ − 1 − c_s²/c² (eq. 3 of barotropes.hpp) on every piece, and the greatest c_s² below
//   densities in every piece equal to the greatest of a fine scan, among them where c_s² falls on the piece;
// - degenerate matter tending to its two polytropes, P/(K ρ^{5/3}) → 1 and P/(K ρ^{4/3}) → 1;
// - refusals of H < 0 and of malformed pieces.

#include <cmath>
#include <vector>

#include <calx/verification/check.hpp>
#include <physis/thermodynamics/barotropes.hpp>

namespace pt = physis::thermodynamics;
constexpr double c2 = 299792458.0 * 299792458.0;

template <class B>
void common(calx::verification::Suite& s, const char* name, const B& b, double h_max, bool round_trip) {
  double def = 0, first = 0, trip = 0, sound = 0;
  for (double f : {1e-8, 1e-6, 1e-4, 1e-3, 0.01, 0.1, 0.37, 1.0}) {
    const double h = f * h_max;
    def = std::max(def, std::fabs((b.energy_density(h) + b.pressure(h)) / (b.rest_density(h) * c2 * (1 + h)) - 1));
    const double dh = 1e-5 * h;
    const double dp = (b.pressure(h + dh) - b.pressure(h - dh)) / (2 * dh);
    first = std::max(first, std::fabs(dp / (b.rest_density(h) * c2) - 1));
    if constexpr (requires { b.enthalpy_at_density(1.0); })
      if (round_trip) trip = std::max(trip, std::fabs(b.enthalpy_at_density(b.rest_density(h)) / h - 1));
    if constexpr (requires { b.sound_speed_squared(1.0); }) {
      const double de = (b.energy_density(h + dh) - b.energy_density(h - dh)) / (2 * dh);
      sound = std::max(sound, std::fabs(b.sound_speed_squared(h) / (dp / de) - 1));
    }
  }
  s.check(std::string(name) + ": ε + P = ρc²(1 + H) (relative)", def, 1e-13);
  s.check(std::string(name) + ": dP/dH = ρc², the first law at T = 0, by central differences (relative)", first, 1e-7);
  if (round_trip) s.check(std::string(name) + ": H(ρ(H)) = H (relative)", trip, 1e-12);
  if constexpr (requires { b.sound_speed_squared(1.0); })
    s.check(std::string(name) + ": (c_s/c)² = dP/dε, by central differences (relative)", sound, 1e-7);
}

int main() {
  calx::verification::Suite s;

  // Polytropes, with K giving pressures of white dwarfs and neutron stars (SI).
  common(s, "polytrope Γ = 5/3", pt::Polytrope(3.0e6, 5.0 / 3), 1e-3, true);
  common(s, "polytrope Γ = 2", pt::Polytrope(1.5e-2, 2), 0.5, true);
  common(s, "polytrope Γ = 3", pt::Polytrope(1e-24, 3), 2, true);

  // A piecewise polytrope: four pieces made continuous in pressure, the second with Γ < 1 (as in a fitted crust).
  const std::vector<double> gammas{1.6, 0.7, 1.4, 3.0};
  const std::vector<double> dividing{0, 1e10, 1e14, 5e17};
  std::vector<pt::PiecewisePolytrope::Piece> pieces;
  double K = 1.0e4;
  for (std::size_t i = 0; i < gammas.size(); i++) {
    if (i > 0) K *= std::pow(dividing[i], gammas[i - 1] - gammas[i]);
    pieces.push_back({K, gammas[i], dividing[i]});
  }
  const pt::PiecewisePolytrope pw(pieces);
  common(s, "piecewise polytrope", pw, 0.4, true);
  {
    double eps = 0, jump = 0, a = 0;
    for (std::size_t i = 1; i < pieces.size(); i++) {
      const double r = pieces[i].lower;
      const double below = pw.energy_density(pw.enthalpy_at_density(r * (1 - 1e-12)));
      const double above = pw.energy_density(pw.enthalpy_at_density(r));
      eps = std::max(eps, std::fabs(above / below - 1));
      jump = std::max(jump, std::fabs(pw.pressure_jump(i)));
      // eq. 7 written out: a_i = ε(ρ_{i−1})/ρ_{i−1} − 1 − K_i ρ_{i−1}^{Γ_i − 1} / (Γ_i − 1), c = 1, ρ_{i−1} the dividing density.
      const double prev = 1 + pw.a(i - 1) + pieces[i - 1].K * std::pow(r, pieces[i - 1].Gamma - 1) / ((pieces[i - 1].Gamma - 1) * c2);
      a = std::max(a, std::fabs(pw.a(i) - (prev - 1 - pieces[i].K * std::pow(r, pieces[i].Gamma - 1) / ((pieces[i].Gamma - 1) * c2))));
    }
    s.check("piecewise polytrope: ε continuous at every dividing density (relative)", eps, 1e-11);
    s.check("piecewise polytrope: the pressure continuous where the pieces were made to join (relative)", jump, 1e-13);
    s.check("piecewise polytrope: a_i is eq. 7 of Read et al. (2009)", a, 1e-16);
    s.require("piecewise polytrope: a_0 = 0, so ε/(ρc²) → 1 as ρ → 0", pw.a(0) == 0);
    s.require("piecewise polytrope: three breaks, increasing", pw.breaks().size() == 3 && pw.breaks()[0] < pw.breaks()[1] && pw.breaks()[1] < pw.breaks()[2]);

    std::vector<pt::PiecewisePolytrope::Piece> loose = pieces;
    loose[2].K *= 1.001;
    s.check("piecewise polytrope: a 0.1% change of K_2 is told as a pressure jump of 0.1%", pt::PiecewisePolytrope(loose).pressure_jump(2) - 1e-3, 1e-12);

    const pt::Polytrope one(2.5e-3, 2.2);
    const pt::PiecewisePolytrope single({{2.5e-3, 2.2, 0}});
    double same = 0;
    for (double h : {1e-5, 1e-2, 0.3}) same = std::max(same, std::fabs(single.energy_density(h) / one.energy_density(h) - 1) + std::fabs(single.pressure(h) / one.pressure(h) - 1));
    s.check("piecewise polytrope: one piece is the polytrope (relative)", same, 1e-14);

    // The speed of sound on each piece: eq. 3 by central differences in ln ρ, and its greatest value below a
    // density against a scan of 200 000 densities. On the second piece Γ < 1, so c_s² falls across it and the
    // greatest below densities there is at the top of the first piece. A step of the scan is at most 2.8 × 10⁻⁴
    // in ln ρ and |d ln c_s²/d ln ρ| ≤ 2 on these pieces (eq. 3), so the scan comes within 5.6 × 10⁻⁴.
    double law = 0;
    for (std::size_t i = 0; i < pieces.size(); i++) {
      const double rho = (i + 1 < pieces.size() ? std::sqrt(std::max(pieces[i].lower, 1e4) * pieces[i + 1].lower) : 1e18), d = 1e-5;
      const double v = pw.piece_sound_speed_squared(i, rho);
      const double slope = (std::log(pw.piece_sound_speed_squared(i, rho * std::exp(d))) - std::log(pw.piece_sound_speed_squared(i, rho * std::exp(-d)))) / (2 * d);
      law = std::max(law, std::fabs(slope - (pieces[i].Gamma - 1 - v)));
    }
    s.check("piecewise polytrope: d ln c_s²/d ln ρ = Γ − 1 − c_s²/c² on every piece (eq. 3)", law, 1e-8);
    double over = 0, under = 0;
    bool falls = false;
    for (double rho_max : {3e9, 1e12, 1e16, 1e18}) {
      double scan = 0;
      for (int k = 0; k <= 200000; k++) {
        const double rho = rho_max * std::pow(1e-6 / rho_max, k / 200000.0);
        scan = std::max(scan, pw.sound_speed_squared(pw.enthalpy_at_density(rho)));
      }
      const double g = pw.greatest_sound_speed_squared(rho_max);
      over = std::max(over, scan / g - 1);
      under = std::max(under, 1 - scan / g);
      if (rho_max == 1e12) falls = g > pw.piece_sound_speed_squared(1, rho_max) * 1.5;
    }
    s.check("piecewise polytrope: no density in a scan has c_s² above the greatest (relative)", std::max(over, 0.0), 1e-14);
    s.check("piecewise polytrope: the greatest c_s² is approached by the scan within a step (relative)", under, 5.6e-4);
    s.require("piecewise polytrope: where Γ < 1 the greatest c_s² below ρ lies at the piece's lower end, not at ρ", falls);
  }

  // Degenerate matter.
  const pt::DegenerateMatter carbon(2.0), iron(56.0 / 26);
  common(s, "degenerate matter μ_e = 2", carbon, 0.1, true);
  common(s, "degenerate matter μ_e = 56/26", iron, 0.1, true);
  {
    const pt::Polytrope nr = carbon.nonrelativistic_limit();
    const double kur = carbon.ultrarelativistic_constant();
    const double h_low = carbon.enthalpy_at_fermi_parameter(1e-3), h_high = carbon.enthalpy_at_fermi_parameter(1e3);
    s.check("degenerate matter: x = 10⁻³, P/(K ρ^{5/3}) − 1 = −(5/14) x² (relative to x²)", (carbon.pressure(h_low) / (nr.K * std::pow(carbon.rest_density(h_low), 5.0 / 3)) - 1) / 1e-6 + 5.0 / 14, 1e-5);
    s.check("degenerate matter: x = 10³, P/(K ρ^{4/3}) − 1 = −1/x² (relative to 1/x²)",
            (carbon.pressure(h_high) / (kur * std::pow(carbon.rest_density(h_high), 4.0 / 3)) - 1) * 1e6 + 1, 1e-4);
    s.check("degenerate matter: H = m_e(√(1+x²) − 1)/(μ_e m_u) at x = 1", carbon.enthalpy_at_fermi_parameter(1) / (carbon.ratio() * (std::sqrt(2.0) - 1)) - 1, 1e-15);
  }

  common(s, "incompressible", pt::Incompressible(5e34), 3, false);

  {  // Refusals.
    int refused = 0;
    auto expect = [&](auto&& f) {
      try {
        f();
      } catch (const std::invalid_argument&) {
        refused++;
      }
    };
    expect([] { (void)pt::Polytrope(1, 2).pressure(-1e-3); });
    expect([] { (void)pt::Polytrope(1, 1); });
    expect([] { (void)pt::PiecewisePolytrope({{1, 2, 1e3}}); });
    expect([] { (void)pt::PiecewisePolytrope({{1, 2, 0}, {1, 1, 1e3}}); });
    expect([] { (void)pt::PiecewisePolytrope({{1, 2, 0}, {1, 3, 1e3}, {1, 4, 1e2}}); });
    expect([] { (void)pt::DegenerateMatter(0); });
    s.require("barotropes: H < 0, Γ = 1, a first piece not at 0, Γ = 1 later, unordered densities and μ_e = 0 refused", refused == 6);
  }
  return s.done();
}
