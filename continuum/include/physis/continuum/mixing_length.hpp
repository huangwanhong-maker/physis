// How steep the temperature falls through a gas that boils: the mixing length (Böhm-Vitense 1958, Z. Astrophys. 46, 108; Kippenhahn, Weigert and Weiss
// 2012, Stellar Structure and Evolution, §7).
//
// ∇ = d ln T/d ln P. Were the heat all carried by light the gradient would be ∇_rad; a parcel that rises without loss follows ∇_ad. Where ∇_rad > ∇_ad the
// gas turns over, parcels rising l = αH_P before they dissolve, and ∇ settles between. With the parcels' loss by light, U, the measure of their leakiness,
//
//   U = (3acT³/(c_P ρ²κ l²)) √(8H_P/(gδ)),  W = ∇_rad − ∇_ad,
//   (ξ − U)³ + (8U/9)(ξ² − U² − W) = 0,  ∇ = ∇_ad + ξ² − U²,                                                    (1)
//
// whose one root lies between U and √(U² + W). Deep within a star U is nearly nought and ∇ = ∇_ad to parts in a million; near the surface parcels leak and ∇
// rises far above it. The parcels' speed is v = l √(gδ/8H_P) (ξ − U).
//
// α is no law's number: it is set so that a model of the Sun has the Sun's size, and then held.
//
// Units: SI.
//
// Checks: tests/check_mixing_length.cpp.

#pragma once

#include <algorithm>
#include <cmath>

#include <physis/units/constants.hpp>

namespace physis::continuum {

struct Boiling { double gradient = 0, ease = 0; bool turning = false; };  // ∇, and ξ − U, which times l√(gδ/8H_P) is the speed

inline double leakiness(double T, double rho, double cp, double opacity, double delta, double gravity, double scale_height, double length) {
  constexpr double ac = 4 * 5.670374419e-8;  // a c = 4σ
  return 3 * ac * T * T * T / (cp * rho * rho * opacity * length * length) * std::sqrt(8 * scale_height / (gravity * delta));
}
inline Boiling mixing_length(double radiative, double adiabatic, double U) {
  const double W = radiative - adiabatic;
  if (!(W > 0)) return {radiative, 0, false};
  // in d = ξ − U, so that nothing is lost when U is large: d³ + (8U/9)(d² + 2Ud − W) = 0, convex and rising; Newton from above never passes the root
  const double c = 8 * U / 9;
  double d = std::min(std::cbrt(c * W), U > 0 ? W / (2 * U) : std::sqrt(W));
  for (int i = 0; i < 100; i++) {
    const double step = (d * d * d + c * (d * (d + 2 * U) - W)) / (3 * d * d + c * (2 * d + 2 * U));
    d -= step;
    if (!(std::fabs(step) > 1e-15 * d)) break;
  }
  return {adiabatic + d * (d + 2 * U), d, true};
}

}  // namespace physis::continuum
