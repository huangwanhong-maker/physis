// Flight into and out of an atmosphere (decision 0034).
//
// The planar motion of a point over a sphere at rest (Vinh, Busemann and Culp 1980, Hypersonic and Planetary Entry Flight Mechanics): speed v,
// flight-path angle γ above the horizontal, radius r, angle θ over the ground,
//   v' = (T cos α − D)/m − g sin γ,   v γ' = L cos σ/m + T sin α/m − (g − v²/r) cos γ,   r' = v sin γ,   θ' = v cos γ/r,
// D/m = ρv²/(2β), L/m its multiple by the lift-to-drag ratio, β = m/(C_D A).
//
// Allen and Eggers (1958, NACA Rep. 1381): a ballistic entry steep enough for gravity to be neglected, in ρ = ρ₀e^{−h/H}, keeps γ and has
// v = v_E exp(ρH/(2β sin γ)) (γ < 0); its greatest deceleration is v_E²|sin γ|/(2eH), whatever the body, at v = v_E e^{−1/2}; the greatest
// heating √ρ v³ at v = v_E e^{−1/6}. Equilibrium glide: lift, weight and the centrifugal force in balance, range ½ r (L/D) ln(1/(1 − v²/gr)).
// Heating at a stagnation point: q = k√(ρ/r_n) v³, k = 1.7415e-4 (SI) for the Earth's air (Sutton and Graves 1971, NASA TR R-376).
//
// Checks: tests/check_entry.cpp.

#pragma once

#include <array>
#include <cmath>
#include <numbers>

namespace physis::mechanics {

struct AtmosphericFlight {  // the state (v, γ, r, θ, heat received per area)
  double mu, radius;
  double ballistic;              // β = m/(C_D A), kg/m²
  double lift_to_drag = 0;
  double bank = 0;               // σ, rad
  double nose_radius = 1, sutton_graves = 1.7415e-4;
  template <class Density>
  auto field(Density density) const {
    return [*this, density](double, const std::array<double, 5>& s) {
      const double v = s[0], r = s[2], g = mu / (r * r), rho = density(r - radius), D = rho * v * v / (2 * ballistic), c = std::cos(s[1]), n = std::sin(s[1]);
      return std::array<double, 5>{-D - g * n, (D * lift_to_drag * std::cos(bank) - (g - v * v / r) * c) / v, v * n, v * c / r, sutton_graves * std::sqrt(rho / nose_radius) * v * v * v};
    };
  }
};

struct AllenEggers {
  double entry_speed, angle, scale_height, surface_density, ballistic;  // angle < 0
  double density(double h) const { return surface_density * std::exp(-h / scale_height); }
  double speed(double h) const { return entry_speed * std::exp(density(h) * scale_height / (2 * ballistic * std::sin(angle))); }
  double greatest_deceleration() const { return entry_speed * entry_speed * -std::sin(angle) / (2 * std::numbers::e * scale_height); }
  double altitude_of_greatest_deceleration() const { return scale_height * std::log(surface_density * scale_height / (ballistic * -std::sin(angle))); }  // below the ground if negative
  double altitude_of_greatest_heating() const { return scale_height * std::log(3 * surface_density * scale_height / (ballistic * -std::sin(angle))); }
};

inline double equilibrium_glide_range(double v, double lift_to_drag, double mu, double r) { return -0.5 * r * lift_to_drag * std::log(1 - v * v * r / mu); }
// The density at which a glider flies at equilibrium at speed v.
inline double equilibrium_glide_density(double v, double lift_to_drag, double ballistic, double mu, double r) { return 2 * ballistic * (mu / (r * r) - v * v / r) / (lift_to_drag * v * v); }
inline double stagnation_heating(double density, double v, double nose_radius, double k = 1.7415e-4) { return k * std::sqrt(density / nose_radius) * v * v * v; }

// An ascent by gravity turn: the thrust along the velocity, so that the path bends by the weight alone. State (v, γ, r, θ, m); the losses of
// speed to gravity and to the air are what the rocket equation gives less what is gained.
struct GravityTurn {
  double mu, radius, thrust, exhaust, drag_area;  // drag_area = C_D A
  template <class Density>
  auto field(Density density) const {
    return [*this, density](double, const std::array<double, 5>& s) {
      const double v = s[0], r = s[2], g = mu / (r * r), c = std::cos(s[1]), n = std::sin(s[1]);
      return std::array<double, 5>{(thrust - 0.5 * density(r - radius) * v * v * drag_area) / s[4] - g * n, -(g - v * v / r) * c / v, v * n, v * c / r, -thrust / exhaust};
    };
  }
};

}  // namespace physis::mechanics
