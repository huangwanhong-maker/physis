// Nematic liquid crystals in the one-constant approximation: the Fréedericksz transition of a cell, the
// relaxation of its director, and the defects of a planar director field as charged point particles.
//
// Elasticity. A nematic's director n (n ≡ −n) costs the Frank energy, which with the three constants
// equal to K reads f = (K/2)[(∇·n)² + (∇×n)²] (de Gennes and Prost 1993, The Physics of Liquid Crystals,
// §3.1). A director confined to a plane, n = (cos θ, sin θ), costs (K/2)|∇θ|²; a director tilting by
// θ(z) out of the plane of a cell, n = (cos θ, 0, sin θ), costs (K/2)θ′². An electric field E along z
// adds −(ε_a/2)E² sin²θ, ε_a = ε₀Δε > 0 the dielectric anisotropy in F/m (de Gennes and Prost 1993, §3.2.3).
//
// The Fréedericksz transition. A cell of thickness d with strong planar anchoring, θ(0) = θ(d) = 0,
// under a uniform field E, relaxes by the torque balance (Leslie–Ericksen without flow: backflow is left
// out)
//
//   γ₁ ∂θ/∂t = K ∂²θ/∂z² + ε_a E² sin θ cos θ,                                         (1)
//
// γ₁ the rotational viscosity in Pa s. The planar state loses stability at
//
//   E_c = (π/d) √(K/ε_a),   V_c = E_c d = π √(K/ε_a)                                    (2)
//
// (Fréedericksz and Zolina 1933; de Gennes and Prost 1993, §3.2.3), independent of the thickness in volts.
// Above it the steady tilt at the midplane θ_m solves
//
//   E/E_c = (2/π) K(sin θ_m),                                                            (3)
//
// K(k) the complete elliptic integral of the first kind (from the first integral of (1),
// (K/2)θ′² = (ε_a E²/2)(sin²θ_m − sin²θ), and the substitution sin θ = sin θ_m sin ψ), so that
// θ_m ≈ 2 √(E/E_c − 1) near threshold. Linearised about θ = 0, the mode sin(πz/d) grows or decays at
// the rate (ε_a E² − Kπ²/d²)/γ₁: the switching times are
//
//   τ_on = γ₁ / (ε_a E² − Kπ²/d²),   τ_off = γ₁ d² / (K π²)                              (4)
//
// (Jakeman and Raynes 1972, Phys. Lett. A 39, 69). The field is taken uniform: the change of the
// capacitance with the tilt under a fixed voltage, flexoelectricity, unequal constants and backflow are
// left out.
//
// Defects. A planar director field may wind by a half-integer q around a point, θ = q atan2(y − y₀,
// x − x₀) + θ₀ (de Gennes and Prost 1993, §4.2). In the one-constant approximation the superposition
// θ = Σ q_k atan2(y − y_k, x − x_k) is harmonic away from the cores and minimises the energy for given
// positions; per unit thickness the energy is
//
//   F = Σ_k π K q_k² ln(R/a) − 2πK Σ_{i<j} q_i q_j ln(r_ij/a)                             (5)
//
// for a system of size R and cores of size a, and defect i feels the Coulomb-like force
// F_i = 2πK Σ_{j≠i} q_i q_j (r_i − r_j)/r_ij² (like charges repel). Moving overdamped with a drag ζ per
// unit length, a ±1/2 pair at separation r₀ meets in t = ζ r₀²/(2πK) (each moves at πK/(2ζr)). The drag of
// a defect grows logarithmically with the system (ζ ≈ πγ₁q² ln(R/a)), and is a parameter here.
//
// Numerics. (1) by fourth-order Runge–Kutta on a centred second difference, error O(h²) in space; the step
// is limited by stability (Δt ≤ γ₁h²/(2K)). K(k) by the arithmetic–geometric mean, to rounding. Units SI.
// Checks: tests/check_nematic.cpp.

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace physis::continuum {

// K(k) = ∫₀^{π/2} dψ / √(1 − k² sin²ψ) = π / (2 AGM(1, √(1 − k²))), 0 ≤ k < 1.
inline double elliptic_k(double k) {
  if (!(k >= 0 && k < 1)) throw std::invalid_argument("physis::continuum::elliptic_k: 0 <= k < 1");
  double a = 1, b = std::sqrt(1 - k * k);
  for (int i = 0; i < 60 && std::abs(a - b) > 1e-16 * a; i++) {
    const double m = 0.5 * (a + b);
    b = std::sqrt(a * b);
    a = m;
  }
  return std::numbers::pi / (2 * a);
}

// (2): the threshold field (V/m) and voltage (V).
inline double freedericksz_field(double K, double eps_a, double d) {
  if (!(K > 0) || !(eps_a > 0) || !(d > 0)) throw std::invalid_argument("physis::continuum::freedericksz_field: positive K, eps_a, d");
  return std::numbers::pi / d * std::sqrt(K / eps_a);
}
inline double freedericksz_voltage(double K, double eps_a) { return freedericksz_field(K, eps_a, 1.0); }

// (3): the midplane tilt (rad) at E/E_c; 0 at or below threshold.
inline double midplane_tilt(double field_ratio) {
  if (field_ratio <= 1) return 0;
  double lo = 0, hi = std::numbers::pi / 2;
  for (int i = 0; i < 200; i++) {
    const double mid = 0.5 * (lo + hi);
    const double k = std::sin(mid);
    if (k >= 1 || 2 / std::numbers::pi * elliptic_k(k) > field_ratio) hi = mid;
    else lo = mid;
  }
  return 0.5 * (lo + hi);
}

// (4): seconds; switch_on_time is infinite at or below threshold.
inline double switch_on_time(double K, double eps_a, double gamma1, double d, double E) {
  const double r = eps_a * E * E - K * std::numbers::pi * std::numbers::pi / (d * d);
  return r > 0 ? gamma1 / r : INFINITY;
}
inline double switch_off_time(double K, double gamma1, double d) {
  return gamma1 * d * d / (K * std::numbers::pi * std::numbers::pi);
}

// A cell of thickness d with strong planar anchoring, resolved at `interior` points.
class FreederickszCell {
 public:
  FreederickszCell(double K, double eps_a, double gamma1, double d, std::size_t interior)
      : K_(K), ea_(eps_a), g_(gamma1), d_(d), h_(d / (interior + 1.0)), theta_(interior, 0.0) {
    if (!(K > 0) || !(eps_a > 0) || !(gamma1 > 0) || !(d > 0) || interior < 3)
      throw std::invalid_argument("physis::continuum::FreederickszCell: positive parameters and at least 3 points");
  }

  double thickness() const { return d_; }
  double spacing() const { return h_; }
  double stable_step() const { return 0.4 * g_ * h_ * h_ / K_; }
  std::vector<double>& tilt() { return theta_; }
  const std::vector<double>& tilt() const { return theta_; }
  double z(std::size_t i) const { return (i + 1.0) * h_; }
  double midplane() const {
    const std::size_t n = theta_.size();
    return n % 2 ? theta_[n / 2] : 0.5 * (theta_[n / 2 - 1] + theta_[n / 2]);
  }

  // The right side of (1) at field E, θ = 0 on both walls.
  void rate(const std::vector<double>& th, double E, std::vector<double>& out) const {
    const std::size_t n = th.size();
    out.resize(n);
    for (std::size_t i = 0; i < n; i++) {
      const double l = i > 0 ? th[i - 1] : 0.0, r = i + 1 < n ? th[i + 1] : 0.0;
      out[i] = (K_ * (l - 2 * th[i] + r) / (h_ * h_) + ea_ * E * E * std::sin(th[i]) * std::cos(th[i])) / g_;
    }
  }

  // One Runge–Kutta step of length dt at field E.
  void step(double dt, double E) {
    const std::size_t n = theta_.size();
    std::vector<double> k1, k2, k3, k4, x(n);
    rate(theta_, E, k1);
    for (std::size_t i = 0; i < n; i++) x[i] = theta_[i] + 0.5 * dt * k1[i];
    rate(x, E, k2);
    for (std::size_t i = 0; i < n; i++) x[i] = theta_[i] + 0.5 * dt * k2[i];
    rate(x, E, k3);
    for (std::size_t i = 0; i < n; i++) x[i] = theta_[i] + dt * k3[i];
    rate(x, E, k4);
    for (std::size_t i = 0; i < n; i++) theta_[i] += dt / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
  }

  // Advance by t at field E with steps no longer than the stable step.
  void run(double t, double E) {
    const double h = stable_step();
    const auto steps = static_cast<std::size_t>(std::ceil(t / h));
    for (std::size_t k = 0; k < steps; k++) step(t / steps, E);
  }

  // The elastic and dielectric energy per unit area, J/m² (the dielectric part relative to θ = 0).
  double energy(double E) const {
    const std::size_t n = theta_.size();
    double f = 0;
    for (std::size_t i = 0; i <= n; i++) {
      const double l = i > 0 ? theta_[i - 1] : 0.0, r = i < n ? theta_[i] : 0.0;
      f += 0.5 * K_ * (r - l) * (r - l) / h_;
    }
    for (double t : theta_) f -= 0.5 * ea_ * E * E * std::sin(t) * std::sin(t) * h_;
    return f;
  }

 private:
  double K_, ea_, g_, d_, h_;
  std::vector<double> theta_;
};

// ---- defects of a planar director ------------------------------------------------------------------------------------------------

struct Defect {
  double x = 0, y = 0, q = 0;  // position (m) and winding number (±1/2, ±1, ...)
};

// The angle difference of a nematic director brought into (−π/2, π/2]: n ≡ −n.
inline double nematic_difference(double a, double b) {
  double d = std::fmod(b - a, std::numbers::pi);
  if (d > std::numbers::pi / 2) d -= std::numbers::pi;
  if (d <= -std::numbers::pi / 2) d += std::numbers::pi;
  return d;
}

// The winding of a director sampled in order around a closed loop (the first sample not repeated):
// Σ Δθ / 2π with each Δθ in (−π/2, π/2], a multiple of 1/2.
inline double winding(const std::vector<double>& loop) {
  double w = 0;
  for (std::size_t i = 0; i < loop.size(); i++) w += nematic_difference(loop[i], loop[(i + 1) % loop.size()]);
  return w / (2 * std::numbers::pi);
}

// θ(x, y) = θ₀ + Σ q_k atan2(y − y_k, x − x_k), the one-constant minimiser for the given defects.
inline double defect_field(const std::vector<Defect>& defects, double x, double y, double theta0 = 0) {
  double t = theta0;
  for (const auto& d : defects) t += d.q * std::atan2(y - d.y, x - d.x);
  return t;
}

// (5) without the self energies: −2πK Σ_{i<j} q_i q_j ln(r_ij/a), J/m.
inline double interaction_energy(const std::vector<Defect>& defects, double K, double core) {
  double f = 0;
  for (std::size_t i = 0; i < defects.size(); i++)
    for (std::size_t j = i + 1; j < defects.size(); j++) {
      const double r = std::hypot(defects[i].x - defects[j].x, defects[i].y - defects[j].y);
      f -= 2 * std::numbers::pi * K * defects[i].q * defects[j].q * std::log(r / core);
    }
  return f;
}

// F_i = 2πK Σ_j q_i q_j (r_i − r_j)/r_ij², N/m.
inline std::vector<std::array<double, 2>> defect_forces(const std::vector<Defect>& defects, double K) {
  std::vector<std::array<double, 2>> f(defects.size(), {0.0, 0.0});
  for (std::size_t i = 0; i < defects.size(); i++)
    for (std::size_t j = 0; j < defects.size(); j++) {
      if (i == j) continue;
      const double dx = defects[i].x - defects[j].x, dy = defects[i].y - defects[j].y;
      const double r2 = dx * dx + dy * dy;
      const double c = 2 * std::numbers::pi * K * defects[i].q * defects[j].q / r2;
      f[i][0] += c * dx;
      f[i][1] += c * dy;
    }
  return f;
}

// The time for an overdamped ±1/2 pair at separation r0 to meet, each with drag ζ (N s/m²).
inline double annihilation_time(double drag, double r0, double K) { return drag * r0 * r0 / (2 * std::numbers::pi * K); }

// The Frank energy (K/2)|∇θ|² of a planar director sampled on an nx × ny grid of spacing h (row-major,
// θ[j*nx + i]), with nematic differences on the links, J/m.
inline double frank_energy(const std::vector<double>& theta, std::size_t nx, std::size_t ny, double K) {
  double f = 0;
  for (std::size_t j = 0; j < ny; j++)
    for (std::size_t i = 0; i < nx; i++) {
      const double t = theta[j * nx + i];
      if (i + 1 < nx) {
        const double d = nematic_difference(t, theta[j * nx + i + 1]);
        f += 0.5 * K * d * d;
      }
      if (j + 1 < ny) {
        const double d = nematic_difference(t, theta[(j + 1) * nx + i]);
        f += 0.5 * K * d * d;
      }
    }
  return f;
}

}  // namespace physis::continuum
