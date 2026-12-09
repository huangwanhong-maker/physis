// The Stefan problem: melting and freezing with a moving boundary, Neumann's similarity solution and the
// enthalpy method held to it.
//
// The problem (Stefan 1891; Carslaw and Jaeger 1959, Conduction of Heat in Solids, 2nd ed., §11.2; Crank 1984,
// Free and Moving Boundary Problems, §1.3). A material of density ρ (the same in both phases), latent heat L
// (J/kg), specific heats c_l, c_s (J/(kg K)) and conductivities k_l, k_s (W/(m K)) melts at T_m. On the half-line
// x > 0, a wall at x = 0 is held from t = 0 at T_w, the material initially at T_i on the other side of T_m. A
// front x = s(t) separates the phase in contact with the wall (the near phase, n) from the other (the far
// phase, f); each conducts heat, ∂ₜT = α ∂ₓ²T with α = k/(ρc), T = T_m on the front, and the front moves by the
// heat it absorbs (the Stefan condition):
//
//   ρ L ṡ = ∓(k_n ∂ₓT_n − k_f ∂ₓT_f) at x = s(t)   (melting: the near phase is the liquid).
//
// Neumann's solution (Carslaw and Jaeger §11.2, eq. (8)–(11)): s(t) = 2λ√(α_n t), with
//
//   T_n = T_w − (T_w − T_m) erf(x/(2√(α_n t)))/erf λ,
//   T_f = T_i + (T_m − T_i) erfc(x/(2√(α_f t)))/erfc(λ√(α_n/α_f)),
//
// and λ the unique root of the transcendental equation, in the form used here,
//
//   k_n ΔT_n e^{−λ²}/(erf λ √(π α_n)) − k_f ΔT_f e^{−μ²}/(erfc μ √(π α_f)) = ρ L λ √α_n,   μ = λ √(α_n/α_f),
//
// ΔT_n = |T_w − T_m|, ΔT_f = |T_m − T_i|. Its left side falls and its right rises with λ, so the root is unique;
// it is found by Brent's method (calx). With ΔT_f = 0 (the far phase at T_m) it is the one-phase problem,
// λ e^{λ²} erf λ = Ste/√π with the Stefan number Ste = c_n ΔT_n / L, whose small-Ste series is
// λ² = (Ste/2)(1 − Ste/3 + 7 Ste²/45 + O(Ste³)), so λ = √(Ste/2)(1 − Ste/6 + 23 Ste²/360 + O(Ste³)) and the time to
// carry the front a distance d, d²/(4λ²α_n), is the quasi-steady time ρ L d²/(2 k_n ΔT_n) times
// Ste/(2λ²) = 1 + Ste/3 − 2Ste²/45 + O(Ste³) (both series derived here by inverting the Taylor series of
// λ e^{λ²} erf λ; the checks hold them). The heat through the wall is k_n ΔT_n/(erf λ √(π α_n t)) per unit area,
// 2 k_n ΔT_n √t /(erf λ √(π α_n)) in all since t = 0.
//
// The numerical method: the enthalpy method (Voller and Cross 1981, Int. J. Heat Mass Transfer 24, 545; Alexiades
// and Solomon 1993, Mathematical Modeling of Melting and Freezing Processes, ch. 4). The volumetric enthalpy
// e(T) (J/m³, zero for solid at T_m) is ρ c_s (T − T_m) below T_m, any value in [0, ρL] at T_m (a cell partly
// melted, liquid fraction e/ρL), and ρL + ρ c_l (T − T_m) above; finite volumes of equal width on [0, ℓ], the
// face conductance of two half cells in series with each cell's k interpolated in its liquid fraction, the wall
// face held at T_w through half a cell, the far end insulated, explicit Euler within its stability bound
// Δt ≤ ½ Δx² min(ρc)/max(k). The update is conservative: the enthalpy gained equals the heat through the wall to
// rounding. The front is read as Σ (liquid fraction) Δx; it converges to Neumann's at first order in Δx.
//
// Limits: one dimension; equal densities (no flow from a change of volume); a sharp melting point (no mushy
// range); constant properties in each phase; no supercooling or nucleation; the far boundary must lie beyond
// the far phase's diffusion length for Neumann's semi-infinite solution to apply.
//
// Checks: tests/check_stefan.cpp.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/solvers/roots.hpp>

namespace physis::continuum {

struct PhaseChangeMaterial {
  double density = 0;               // ρ, kg/m³ (both phases)
  double latent_heat = 0;           // L, J/kg
  double specific_heat_liquid = 0;  // c_l, J/(kg K)
  double specific_heat_solid = 0;   // c_s, J/(kg K)
  double conductivity_liquid = 0;   // k_l, W/(m K)
  double conductivity_solid = 0;    // k_s, W/(m K)
  double melting_temperature = 0;   // T_m, K

  void validate() const {
    if (!(density > 0 && latent_heat > 0 && specific_heat_liquid > 0 && specific_heat_solid > 0 && conductivity_liquid > 0 && conductivity_solid > 0))
      throw std::invalid_argument("physis::continuum::PhaseChangeMaterial: positive ρ, L, c and k in both phases");
  }
  double diffusivity_liquid() const { return conductivity_liquid / (density * specific_heat_liquid); }
  double diffusivity_solid() const { return conductivity_solid / (density * specific_heat_solid); }
};

// Neumann's similarity solution of melting (T_w > T_m ≥ T_i) or freezing (T_w < T_m ≤ T_i) from a wall.
class NeumannSolution {
 public:
  NeumannSolution(const PhaseChangeMaterial& m, double wall_temperature, double initial_temperature) : m_(m), Tw_(wall_temperature), Ti_(initial_temperature) {
    m_.validate();
    const double Tm = m_.melting_temperature;
    melting_ = Tw_ > Tm;
    if (Tw_ == Tm || (melting_ && Ti_ > Tm) || (!melting_ && Ti_ < Tm))
      throw std::invalid_argument("physis::continuum::NeumannSolution: the wall and the material on opposite sides of the melting point (or the material at it)");
    kn_ = melting_ ? m_.conductivity_liquid : m_.conductivity_solid;
    kf_ = melting_ ? m_.conductivity_solid : m_.conductivity_liquid;
    an_ = melting_ ? m_.diffusivity_liquid() : m_.diffusivity_solid();
    af_ = melting_ ? m_.diffusivity_solid() : m_.diffusivity_liquid();
    dn_ = std::fabs(Tw_ - Tm), df_ = std::fabs(Tm - Ti_);
    const double rl = m_.density * m_.latent_heat;
    auto residual = [&](double l) {
      const double mu = l * std::sqrt(an_ / af_);
      double r = kn_ * dn_ * std::exp(-l * l) / (std::erf(l) * std::sqrt(std::numbers::pi * an_)) - rl * l * std::sqrt(an_);
      if (df_ > 0) r -= kf_ * df_ * std::exp(-mu * mu) / (std::erfc(mu) * std::sqrt(std::numbers::pi * af_));
      return r;
    };
    double hi = 1;
    while (residual(hi) > 0) hi *= 2;
    double lo = hi / 2;
    while (residual(lo) < 0) lo /= 2;
    const auto root = calx::solvers::brent(residual, lo, hi, 1e-15);
    if (!root.converged) throw std::runtime_error("physis::continuum::NeumannSolution: the transcendental equation did not converge");
    lambda_ = root.x;
  }

  bool melting() const { return melting_; }
  double lambda() const { return lambda_; }
  // The Stefan number of the near phase, c_n ΔT_n / L.
  double stefan_number() const { return (melting_ ? m_.specific_heat_liquid : m_.specific_heat_solid) * dn_ / m_.latent_heat; }
  double near_diffusivity() const { return an_; }
  double front(double t) const { return 2 * lambda_ * std::sqrt(an_ * t); }
  double time_to_reach(double s) const { return s * s / (4 * lambda_ * lambda_ * an_); }
  // ρ L d²/(2 k_n ΔT_n): the time in which the front would travel d if the near phase held a linear profile.
  double quasi_steady_time(double d) const { return m_.density * m_.latent_heat * d * d / (2 * kn_ * dn_); }
  double temperature(double x, double t) const {
    const double Tm = m_.melting_temperature;
    if (t <= 0) return x > 0 ? Ti_ : Tw_;
    if (x <= front(t)) return Tw_ - (Tw_ - Tm) * std::erf(x / (2 * std::sqrt(an_ * t))) / std::erf(lambda_);
    return Ti_ + (Tm - Ti_) * std::erfc(x / (2 * std::sqrt(af_ * t))) / std::erfc(lambda_ * std::sqrt(an_ / af_));
  }
  // The heat flux through the wall into the material (W/m²; negative when freezing draws heat out).
  double wall_flux(double t) const { return (melting_ ? 1 : -1) * kn_ * dn_ / (std::erf(lambda_) * std::sqrt(std::numbers::pi * an_ * t)); }
  // Its integral since t = 0 (J/m²).
  double heat_through_wall(double t) const { return (melting_ ? 1 : -1) * 2 * kn_ * dn_ * std::sqrt(t) / (std::erf(lambda_) * std::sqrt(std::numbers::pi * an_)); }

 private:
  PhaseChangeMaterial m_;
  double Tw_, Ti_;
  bool melting_ = true;
  double kn_ = 0, kf_ = 0, an_ = 0, af_ = 0, dn_ = 0, df_ = 0, lambda_ = 0;
};

// The root λ of the one-phase equation λ e^{λ²} erf λ = Ste/√π.
inline double neumann_one_phase_lambda(double stefan_number) {
  if (!(stefan_number > 0)) throw std::invalid_argument("physis::continuum::neumann_one_phase_lambda: a positive Stefan number");
  auto f = [&](double l) { return l * std::exp(l * l) * std::erf(l) - stefan_number / std::sqrt(std::numbers::pi); };
  double hi = 1;
  while (f(hi) < 0) hi *= 2;
  return calx::solvers::brent(f, 0.0, hi, 1e-16).x;
}

// A slab [0, ℓ] of phase-change material by the enthalpy method: the wall at x = 0 held at T_w, the far end
// insulated.
class EnthalpySlab {
 public:
  EnthalpySlab(const PhaseChangeMaterial& m, double length, std::size_t cells, double initial_temperature, double wall_temperature)
      : m_(m), dx_(length / static_cast<double>(cells)), Tw_(wall_temperature), e_(cells) {
    m_.validate();
    if (cells < 2 || !(length > 0)) throw std::invalid_argument("physis::continuum::EnthalpySlab: a positive length, two cells or more");
    for (double& e : e_) e = enthalpy(initial_temperature);
  }

  void set_wall_temperature(double T) { Tw_ = T; }
  double wall_temperature() const { return Tw_; }
  std::size_t cells() const { return e_.size(); }
  double cell_width() const { return dx_; }
  double time() const { return t_; }
  double heat_through_wall() const { return q_; }  // J/m² since the start

  // e(T) and its inverse, J/m³ with zero for solid at T_m.
  double enthalpy(double T) const {
    const double Tm = m_.melting_temperature;
    if (T < Tm) return m_.density * m_.specific_heat_solid * (T - Tm);
    if (T > Tm) return m_.density * (m_.latent_heat + m_.specific_heat_liquid * (T - Tm));
    return 0;
  }
  double temperature_of(double e) const {
    const double Tm = m_.melting_temperature, rl = m_.density * m_.latent_heat;
    if (e < 0) return Tm + e / (m_.density * m_.specific_heat_solid);
    if (e > rl) return Tm + (e - rl) / (m_.density * m_.specific_heat_liquid);
    return Tm;
  }
  double liquid_fraction(std::size_t i) const { return std::clamp(e_[i] / (m_.density * m_.latent_heat), 0.0, 1.0); }
  double temperature(std::size_t i) const { return temperature_of(e_[i]); }
  double cell_centre(std::size_t i) const { return (static_cast<double>(i) + 0.5) * dx_; }
  // The melted depth Σ (liquid fraction) Δx (the front, while the liquid is in contact with the wall).
  double melted_depth() const {
    double s = 0;
    for (std::size_t i = 0; i < e_.size(); i++) s += liquid_fraction(i) * dx_;
    return s;
  }
  // The frozen depth Σ (1 − liquid fraction) Δx (the front, while the solid is in contact with the wall).
  double frozen_depth() const { return static_cast<double>(e_.size()) * dx_ - melted_depth(); }
  // The enthalpy per unit area, Σ eᵢ Δx (J/m²).
  double enthalpy_per_area() const {
    double s = 0;
    for (double e : e_) s += e * dx_;
    return s;
  }
  double stable_step() const {
    const double c = std::min(m_.specific_heat_liquid, m_.specific_heat_solid), k = std::max(m_.conductivity_liquid, m_.conductivity_solid);
    return 0.5 * dx_ * dx_ * m_.density * c / k;
  }

  void step(double dt) {
    if (!(dt > 0) || dt > stable_step() * (1 + 1e-12)) throw std::invalid_argument("physis::continuum::EnthalpySlab::step: a positive step within the stability bound");
    const std::size_t n = e_.size();
    std::vector<double> T(n), k(n), flux(n + 1, 0.0);
    for (std::size_t i = 0; i < n; i++) {
      T[i] = temperature(i);
      const double phi = liquid_fraction(i);
      k[i] = m_.conductivity_solid + phi * (m_.conductivity_liquid - m_.conductivity_solid);
    }
    flux[0] = k[0] * (Tw_ - T[0]) / (0.5 * dx_);  // into cell 0 from the wall
    for (std::size_t i = 1; i < n; i++) flux[i] = (T[i - 1] - T[i]) / (0.5 * dx_ / k[i - 1] + 0.5 * dx_ / k[i]);
    for (std::size_t i = 0; i < n; i++) e_[i] += dt * (flux[i] - flux[i + 1]) / dx_;
    q_ += dt * flux[0];
    t_ += dt;
  }
  // Steps of at most `fraction` of the stable step until `duration` has passed.
  void run(double duration, double fraction = 0.9) {
    const double h = fraction * stable_step();
    const auto steps = static_cast<std::size_t>(std::ceil(duration / h));
    if (steps == 0) return;
    const double dt = duration / static_cast<double>(steps);
    for (std::size_t k = 0; k < steps; k++) step(dt);
  }
  // Runs until the melted (or, when freezing, the frozen) depth reaches `depth`, or `limit` passes, and returns
  // the time of the crossing, interpolated linearly within the last step.
  double run_until_depth(double depth, double limit, bool frozen = false, double fraction = 0.9) {
    const double dt = fraction * stable_step();
    auto read = [&] { return frozen ? frozen_depth() : melted_depth(); };
    double before = read();
    while (t_ < limit) {
      step(dt);
      const double now = read();
      if (now >= depth) return t_ - dt * (now - depth) / (now - before);
      before = now;
    }
    return t_;
  }

 private:
  PhaseChangeMaterial m_;
  double dx_, Tw_;
  std::vector<double> e_;
  double t_ = 0, q_ = 0;
};

}  // namespace physis::continuum
