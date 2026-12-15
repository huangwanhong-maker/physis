// Checks of the Lane–Emden solutions (lane_emden.hpp).
//
// - The closed forms: n = 0 (ξ₁ = √6, ω₁ = 2√6), n = 1 (ξ₁ = π, ω₁ = π), each with its profile θ(ξ), θ′(ξ) at
//   every sample, to 10⁻¹¹; n = 5, which has no surface, integrated to θ = 10⁻² and held to (1 + ξ²/3)^{-1/2}.
// - n = 3/2, 2, 5/2, 3, 7/2, 4 and 9/2 against mpmath's Taylor-series integration of the equation in ξ, the
//   standard form, at 30 digits (tests/make_fixtures.py): ξ₁ and ω₁ to 10⁻¹¹ relative. physis takes θ as its
//   variable, so the two share no formulation.
// - The central condensation ρ_c/ρ̄ = 54.18 of n = 3, the index of Eddington's standard model (Chandrasekhar
//   1939, ch. IV), and ρ_c/ρ̄ = π²/3 of n = 1.
// - A polytropic star's radius and mass by (2), against the same written out.
// - Refusals: n < 0, and n ≥ 5 without θ_end.

#include <cmath>
#include <fstream>
#include <numbers>
#include <sstream>
#include <string>

#include <calx/verification/check.hpp>
#include <physis/gravitation/lane_emden.hpp>

namespace pg = physis::gravitation;
constexpr double pi = std::numbers::pi;

int main() {
  calx::verification::Suite s;

  for (double n : {0.0, 1.0}) {
    const pg::LaneEmden le = pg::lane_emden(n);
    const double xi1 = n == 0 ? std::sqrt(6.0) : pi, om1 = n == 0 ? 2 * std::sqrt(6.0) : pi;
    double worst = 0;
    for (const auto& p : le.profile) {
      const pg::LaneEmdenPoint q = pg::lane_emden_closed_form(n, p.xi);
      worst = std::max({worst, std::fabs(p.theta - q.theta), std::fabs(p.derivative - q.derivative)});
    }
    const std::string name = n == 0 ? "n = 0" : "n = 1";
    s.check("lane–emden " + name + ": ξ₁ (relative)", le.xi1 / xi1 - 1, 1e-11);
    s.check("lane–emden " + name + ": ω₁ = −ξ₁²θ′(ξ₁) (relative)", le.omega1 / om1 - 1, 1e-11);
    s.check("lane–emden " + name + ": θ and θ′ at all 200 samples", worst, 1e-11);
  }
  s.check("lane–emden n = 1: ρ_c/ρ̄ = π²/3 (relative)", pg::lane_emden(1).central_condensation() / (pi * pi / 3) - 1, 1e-11);
  {
    pg::LaneEmdenOptions o;
    o.theta_end = 1e-2;
    const pg::LaneEmden le = pg::lane_emden(5, o);
    double worst = 0;
    for (const auto& p : le.profile) {
      const pg::LaneEmdenPoint q = pg::lane_emden_closed_form(5, p.xi);
      worst = std::max({worst, std::fabs(p.theta - q.theta), std::fabs(p.derivative - q.derivative) / std::max(1e-3, std::fabs(q.derivative))});
    }
    s.check("lane–emden n = 5: θ = (1 + ξ²/3)^{-1/2} to θ = 10⁻² (ξ ≈ 173)", worst, 1e-10);
    s.check("lane–emden n = 5: ξ at θ = 10⁻² is √(3(θ⁻² − 1)) (relative)", le.xi1 / std::sqrt(3 * (1e4 - 1)) - 1, 1e-10);
  }

  {  // mpmath.
    std::ifstream in(PHYSIS_GRAVITATION_FIXTURES "/lane-emden-reference.txt");
    std::string line;
    int rows = 0;
    double wx = 0, wo = 0;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream ls(line);
      double n, xi1, om1;
      ls >> n >> xi1 >> om1;
      const pg::LaneEmden le = pg::lane_emden(n);
      wx = std::max(wx, std::fabs(le.xi1 / xi1 - 1));
      wo = std::max(wo, std::fabs(le.omega1 / om1 - 1));
      rows++;
    }
    if (!s.require("lane–emden: the seven reference solutions from mpmath are there", rows == 7)) return s.done();
    s.check("lane–emden n = 3/2 … 9/2: ξ₁ against mpmath at 30 digits (relative)", wx, 1e-11);
    s.check("lane–emden n = 3/2 … 9/2: ω₁ against mpmath at 30 digits (relative)", wo, 1e-11);
  }
  s.check("lane–emden n = 3: ρ_c/ρ̄ = 54.18, Eddington's standard model", pg::lane_emden(3).central_condensation() - 54.18, 0.005);

  {  // A polytropic star by (2).
    const pg::LaneEmden le = pg::lane_emden(1.5);
    const double K = 3.0e6, rho = 1e9, G = 6.67430e-11;
    const pg::PolytropicStar st = pg::polytropic_star(le, K, rho, G);
    const double alpha = std::sqrt(2.5 * K * std::pow(rho, -1.0 / 3) / (4 * pi * G));
    s.check("lane–emden: R = α ξ₁ (relative)", st.radius / (alpha * le.xi1) - 1, 1e-15);
    s.check("lane–emden: M = 4π α³ ρ_c ω₁, i.e. M = (4π/3) R³ ρ_c / (ρ_c/ρ̄) (relative)",
            st.mass / (4 * pi / 3 * std::pow(st.radius, 3) * rho / le.central_condensation()) - 1, 1e-14);
  }

  {  // Refusals.
    int refused = 0;
    for (double n : {-0.5, 5.0, 6.0}) {
      try {
        (void)pg::lane_emden(n);
      } catch (const std::invalid_argument&) {
        refused++;
      }
    }
    s.require("lane–emden: n < 0 and n ≥ 5 without θ_end refused", refused == 3);
  }
  return s.done();
}
