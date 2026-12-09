// Magnetohydrodynamics in its simplest exact forms: the linear waves of a uniform ideal plasma, the shear Alfvén
// wave along a field line of varying density, the resistive scales (Lundquist number, Sweet–Parker sheet, the
// Harris sheet's tearing index) and the Rutherford equations for the width of a magnetic island.
//
// Linear waves. A uniform plasma of density ρ (kg/m³), pressure p (Pa), adiabatic index γ and field B₀ (T)
// carries plane waves e^{i(k·x − ωt)} on three branches (Alfvén 1942; Bernstein, Frieman, Kruskal and Kulsrud
// 1958; e.g. Goedbloed and Poedts 2004, Principles of Magnetohydrodynamics, ch. 5): with the Alfvén speed
// v_A = B₀/√(μ₀ρ), the sound speed c_s = √(γp/ρ) and θ the angle between k and B₀,
//
//   ω_A² = k² v_A² cos²θ,
//   ω_{f,s}² = (k²/2) [ (v_A² + c_s²) ± √((v_A² + c_s²)² − 4 v_A² c_s² cos²θ) ],
//
// ordered ω_s ≤ ω_A ≤ ω_f. phase_speeds() returns ω/k on the three branches. μ₀ is CODATA 2018's
// 1.25663706212 × 10⁻⁶ N A⁻² (no longer exactly 4π × 10⁻⁷ since the SI of 2019).
//
// A field line. Along a straight uniform field B₀ the shear Alfvén displacement ξ(z, t) of a plasma whose density
// varies along the line obeys ρ(z) ξ_tt = (B₀²/μ₀) ξ_zz: a scalar wave of modulus B₀²/μ₀, speed v_A(z) and
// impedance Z = ρ v_A = B₀ √(ρ/μ₀). alfven_line() writes the line as a stack of layered_waves.hpp's layers, so
// that its propagator, its eigenfrequencies (line-tied ends are fixed ends, ξ = 0, the footpoints held by a
// dense conductor) and its exact time-domain lattice all apply. A density jump reflects with
// R = (√ρ₁ − √ρ₂)/(√ρ₁ + √ρ₂).
//
// Resistive scales. With the resistivity η (Ω m) the magnetic diffusivity is η_m = η/μ₀ (m²/s), the resistive
// time of a length a is τ_R = μ₀a²/η and the Lundquist number of a length L is S = μ₀ L v_A/η. Sweet's and
// Parker's steady sheet (Sweet 1958; Parker 1957) balances inflow and outflow (v_in L = v_out δ), Ohm's law
// (v_in = η_m/δ) and the outflow at the upstream Alfvén speed, so δ/L = S^{−1/2}, v_in/v_A = S^{−1/2} and the
// reconnection time L/v_in = S^{1/2} L/v_A. The Harris sheet B_y = B₀ tanh(x/a) has the tearing index
// Δ'(k) a = 2 (1/(ka) − ka) from the exact outer solution ψ = e^{−k|x|}(1 + tanh(|x|/a)/(ka)) (Furth, Killeen
// and Rosenbluth 1963; e.g. Biskamp 2000, Magnetic Reconnection in Plasmas, ch. 4): unstable for ka < 1.
// spitzer_resistivity() is the parallel Spitzer resistivity of the NRL Plasma Formulary,
// η_∥ = 1.03 × 10⁻⁴ Z ln Λ T_e^{−3/2} / 1.96 Ω m with T_e in eV (the factor 1.96 for Z = 1), from memory, to be
// checked; it is declared, not derived, and no check holds it.
//
// Rutherford equations. A magnetic island of full width w on a rational surface grows, once w exceeds the
// resistive layer, as
//
//   dw/dt = k_R G(w),   k_R = c η/μ₀,
//
// with c = 1.22 in Rutherford's (1973, Phys. Fluids 16, 1903–1908) evaluation (later analyses give values near
// 0.8, which only rescale time; c is a parameter). The bracket G (m⁻¹) holds
// - the classical index Δ'(w) = Δ'₀ − α w (the first correction for a finite island, White, Monticello, Rosenbluth
//   and Waddell 1977, Phys. Fluids 20, 800–805), whose island saturates at w = Δ'₀/α and approaches it as
//   w(t) = w_s + (w₀ − w_s) e^{−k_R α t};
// - the neoclassical bootstrap drive a_bs w/(w² + w_d²), the denominator Fitzpatrick's (1995, Phys. Plasmas 2,
//   825–838) transport threshold w_d (perpendicular heat transport flattening the pressure only in islands wider
//   than w_d);
// - the ion polarisation term −a_pol w/(w⁴ + w_p⁴), a regularised form of the 1/w³ term of Wilson et al. (1996)
//   that removes the singularity below w_p;
// - a driven current (electron cyclotron current drive) −a_cd/(w² + w_dep²), a regularised 1/w² with the
//   deposition width w_dep (La Haye 2006, Phys. Plasmas 13, 055501, reviews the forms; from memory).
// This is the modified Rutherford equation (MRE) in the form most often written for neoclassical tearing modes.
// With the bootstrap term alone and Δ'₀ < 0, G = 0 is the quadratic Δ'₀(w² + w_d²) + a_bs w = 0: two widths,
// the smaller a threshold (unstable: smaller seeds heal) and the larger the saturated island (stable), in closed
// form (bootstrap_widths()). With every term, the equilibria are the zeros of G (rutherford_equilibria(), by
// scanning and Brent's method), and the time to grow from w₁ to w₂ is the quadrature ∫ dw/(k_R G(w)), exact up to
// the adaptive Gauss–Kronrod rule's error (rutherford_time()), the lead time a detector has between seeing an
// island at w₁ and its reaching w₂.
//
// Units are SI throughout: widths in m, Δ' in m⁻¹, a_pol in m², a_cd in m, k_R in m²/s.
//
// Limits: linear ideal waves in a uniform plasma (no Hall, no kinetic effects, no gravity, no flow); the field
// line has a uniform field and a straight geometry (a varying field or a varying cross-section adds terms not
// written here); the Rutherford equation holds only for islands wider than the resistive layer and narrower than
// the distance to other surfaces and the wall; no rotation, locking to the wall or error fields; the MRE's
// coefficients are the caller's. Checks: tests/check_magnetohydrodynamics.cpp.
#pragma once

#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include <calx/quadrature/gauss_kronrod.hpp>
#include <calx/solvers/roots.hpp>

#include "layered_waves.hpp"

namespace physis::continuum {

inline constexpr double vacuum_permeability = 1.25663706212e-6;  // N A^-2, CODATA 2018

inline double alfven_speed(double B, double density) {
  if (!(density > 0)) throw std::invalid_argument("physis::continuum::alfven_speed: the density must be positive");
  return std::fabs(B) / std::sqrt(vacuum_permeability * density);
}

inline double sound_speed(double gamma, double pressure, double density) {
  if (!(density > 0) || !(pressure >= 0) || !(gamma > 0)) throw std::invalid_argument("physis::continuum::sound_speed: needs γ > 0, p ≥ 0, ρ > 0");
  return std::sqrt(gamma * pressure / density);
}

// Phase speeds ω/k of the three ideal MHD branches at the angle θ between k and B₀ (m/s).
struct MagnetosonicSpeeds {
  double alfven = 0, fast = 0, slow = 0;
};

inline MagnetosonicSpeeds phase_speeds(double vA, double cs, double theta) {
  const double c = std::cos(theta), s2 = vA * vA + cs * cs, p = vA * vA * cs * cs * c * c;
  const double disc = std::sqrt(std::max(0.0, s2 * s2 - 4 * p));
  MagnetosonicSpeeds out;
  out.alfven = vA * std::fabs(c);
  const double fast2 = 0.5 * (s2 + disc);
  out.fast = std::sqrt(fast2);
  // The slow branch from the product of the roots (Vieta), free of the cancellation in s2 − disc.
  out.slow = fast2 > 0 ? std::sqrt(p / fast2) : 0.0;
  return out;
}

// A segment of a field line as a layer of the layered-wave stack: modulus B²/μ₀, speed v_A.
inline Layer alfven_segment(double length, double density, double B) { return Layer{length, density, alfven_speed(B, density)}; }

inline std::vector<Layer> alfven_line(std::span<const double> lengths, std::span<const double> densities, double B) {
  if (lengths.size() != densities.size()) throw std::invalid_argument("physis::continuum::alfven_line: one density per length");
  std::vector<Layer> line;
  line.reserve(lengths.size());
  for (std::size_t i = 0; i < lengths.size(); i++) line.push_back(alfven_segment(lengths[i], densities[i], B));
  return line;
}

// The Alfvén transit time Σ L_i / v_A,i of a line (s).
inline double alfven_transit_time(std::span<const Layer> line) {
  double t = 0;
  for (const auto& l : line) t += l.travel_time();
  return t;
}

inline double magnetic_diffusivity(double resistivity) { return resistivity / vacuum_permeability; }
inline double resistive_time(double length, double resistivity) { return vacuum_permeability * length * length / resistivity; }
inline double lundquist_number(double length, double vA, double resistivity) { return vacuum_permeability * length * vA / resistivity; }

struct SweetParker {
  double thickness_ratio = 0;  // δ/L
  double inflow_ratio = 0;     // v_in/v_A
  double time = 0;             // L/v_in (s)
  double thickness = 0;        // δ (m)
  double inflow = 0;           // v_in (m/s)
};

inline SweetParker sweet_parker(double length, double vA, double resistivity) {
  const double S = lundquist_number(length, vA, resistivity);
  SweetParker out;
  out.thickness_ratio = 1 / std::sqrt(S);
  out.inflow_ratio = out.thickness_ratio;
  out.thickness = length * out.thickness_ratio;
  out.inflow = magnetic_diffusivity(resistivity) / out.thickness;
  out.time = length / out.inflow;
  return out;
}

// The tearing index Δ' (m⁻¹) of the Harris sheet B_y = B₀ tanh(x/a) at wavenumber k.
inline double harris_delta_prime(double k, double a) { return 2 * (1 / (k * a) - k * a) / a; }

// Parallel Spitzer resistivity (Ω m), T_e in eV; NRL Plasma Formulary, from memory.
inline double spitzer_resistivity(double T_eV, double Z = 1, double coulomb_logarithm = 17) {
  return 1.03e-4 * Z * coulomb_logarithm / std::pow(T_eV, 1.5) / 1.96;
}

// The rate coefficient k_R = c η/μ₀ of the Rutherford equation (m²/s).
inline double rutherford_rate_coefficient(double resistivity, double coefficient = 1.22) { return coefficient * resistivity / vacuum_permeability; }

// The classical Rutherford island with Δ'(w) = Δ'₀ − α w: its saturated width and its width at time t.
inline double classical_saturated_width(double delta0, double alpha) { return delta0 / alpha; }
inline double classical_width(double w0, double t, double kR, double delta0, double alpha) {
  const double ws = delta0 / alpha;
  return ws + (w0 - ws) * std::exp(-kR * alpha * t);
}

// The modified Rutherford bracket G(w) (m⁻¹); every term off when its coefficient is zero.
struct ModifiedRutherford {
  double rate_coefficient = 0;  // k_R (m²/s)
  double delta0 = 0;            // Δ'₀ (m⁻¹)
  double alpha = 0;             // α (m⁻²): Δ'(w) = Δ'₀ − α w
  double a_bs = 0, w_d = 0;     // bootstrap: a_bs (1), w_d (m)
  double a_pol = 0, w_p = 0;    // polarisation: a_pol (m²), w_p (m)
  double a_cd = 0, w_dep = 0;   // driven current: a_cd (m), w_dep (m)

  double bracket(double w) const {
    double g = delta0 - alpha * w;
    if (a_bs != 0) g += a_bs * w / (w * w + w_d * w_d);
    if (a_pol != 0) g -= a_pol * w / (w * w * w * w + w_p * w_p * w_p * w_p);
    if (a_cd != 0) g -= a_cd / (w * w + w_dep * w_dep);
    return g;
  }
  double rate(double w) const { return rate_coefficient * bracket(w); }
};

// The two widths at which Δ'₀ + a_bs w/(w² + w_d²) vanishes, for Δ'₀ < 0: the threshold and the saturated island.
struct BootstrapWidths {
  bool exist = false;
  double threshold = std::numeric_limits<double>::quiet_NaN(), saturated = std::numeric_limits<double>::quiet_NaN();
};

inline BootstrapWidths bootstrap_widths(double delta0, double a_bs, double w_d) {
  if (!(delta0 < 0)) throw std::invalid_argument("physis::continuum::bootstrap_widths: needs Δ'₀ < 0");
  const double b = a_bs / -delta0, disc = b * b - 4 * w_d * w_d;
  BootstrapWidths out;
  if (disc < 0) return out;
  out.exist = true;
  out.saturated = 0.5 * (b + std::sqrt(disc));
  out.threshold = w_d * w_d / out.saturated;  // the product of the roots is w_d²
  return out;
}

// The zeros of a bracket G on (w_lo, w_hi), each with its stability (G decreasing through the zero: stable).
struct IslandEquilibrium {
  double width = 0;
  bool stable = false;
};

template <class G>
inline std::vector<IslandEquilibrium> rutherford_equilibria(G&& g, double w_lo, double w_hi, std::size_t samples = 20000) {
  if (!(w_hi > w_lo) || !(w_lo > 0)) throw std::invalid_argument("physis::continuum::rutherford_equilibria: needs 0 < w_lo < w_hi");
  std::vector<IslandEquilibrium> out;
  // Logarithmic scan, so that small thresholds and large saturated widths are both resolved.
  const double r = std::log(w_hi / w_lo);
  double a = w_lo, ga = g(a);
  for (std::size_t i = 1; i <= samples; i++) {
    const double b = w_lo * std::exp(r * double(i) / double(samples)), gb = g(b);
    if (ga == 0) {
      out.push_back({a, gb < 0});
    } else if ((ga < 0) != (gb < 0) && gb != 0) {
      const double w = calx::solvers::brent([&](double x) { return g(x); }, a, b, 1e-15 * b).x;
      out.push_back({w, ga > 0});
    }
    a = b, ga = gb;
  }
  return out;
}

// The time (s) to grow from w1 to w2 at dw/dt = rate(w), by adaptive quadrature of 1/rate; NaN when rate has a
// zero or changes sign on [w1, w2] (the island never gets there).
template <class Rate>
inline double rutherford_time(Rate&& rate, double w1, double w2, double relative = 1e-12) {
  const std::size_t n = 2000;
  for (std::size_t i = 0; i <= n; i++) {
    const double w = w1 + (w2 - w1) * double(i) / double(n);
    if (!((rate(w) > 0) == (w2 > w1)) || rate(w) == 0) return std::numeric_limits<double>::quiet_NaN();
  }
  const auto e = calx::quadrature::integrate([&](double w) { return 1 / rate(w); }, w1, w2, 0.0, relative, 4000);
  return e.value;
}

}  // namespace physis::continuum
