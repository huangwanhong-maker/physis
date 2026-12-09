// Heat carried at a finite speed: the Cattaneo–Vernotte law, its damped waves, and two solvers held to them.
//
// The law (Cattaneo 1948, Atti Sem. Mat. Fis. Univ. Modena 3, 83; Vernotte 1958, C. R. Acad. Sci. 246, 3154;
// Joseph and Preziosi 1989, Rev. Mod. Phys. 61, 41, eq. (2.6)–(2.8)). In one dimension, with volumetric heat
// capacity C = ρc (J/(m³ K)), conductivity κ (W/(m K)) and relaxation time τ (s), the energy balance and the
// relaxed Fourier law are
//
//   C ∂ₜT + ∂ₓq = 0,   τ ∂ₜq + q = −κ ∂ₓT,
//
// which together give the telegraph equation τ ∂ₜ²T + ∂ₜT = α ∂ₓ²T, α = κ/C. Fourier's law is τ = 0. With
// τ > 0 the system is hyperbolic with speed v = √(α/τ): a disturbance travels no faster than v, and in Riemann
// variables R = T + q/(Cv), L = T − q/(Cv) it reads
//
//   ∂ₜR + v ∂ₓR = −(R − L)/(2τ),   ∂ₜL − v ∂ₓL = (R − L)/(2τ),
//
// so a jump carried on a characteristic decays as e^{−t/(2τ)} (the jump in L vanishes across a right-moving
// front, and d[R]/dt = −[R]/(2τ)): the attenuation length of a front is 2vτ = 2√(ατ).
//
// Dispersion. A mode T ∝ e^{ikx + st} has τs² + s + αk² = 0, s± = (−1 ± √(1 − 4ταk²))/(2τ); below the critical
// wavenumber k_c = 1/(2√(ατ)) both rates are real (overdamped diffusion), above it the mode oscillates at
// |Im s| → v k, damped at 1/(2τ) whatever k.
//
// The exact mode. T = a(t) cos kx, q = b(t) sin kx solves the law when (a, b)′ = M (a, b) with
// M = [[0, −k/C], [κk/τ, −1/τ]]; its propagator is e^{Mt} = e^{−t/(2τ)} [c(t) I + s(t) (M + I/(2τ))], with
// D = 1/(4τ²) − αk²/τ, c = cosh √D t and s = sinh(√D t)/√D (cos and sin of √−D t when D < 0; 1 and t when D = 0),
// the Cayley–Hamilton form of the exponential of a 2 × 2 matrix. At τ = 0 it is a = a₀ e^{−αk²t}, b = κka.
//
// The solvers.
//  - CattaneoSlab: finite volumes on a staggered grid (temperatures at cell centres, fluxes on faces), the
//    θ-method in time for both equations, one tridiagonal (cyclic when periodic) solve a step. It holds τ = 0,
//    where at θ = ½ it is Crank–Nicolson for the heat equation (the flux at the half step then being Fourier's;
//    the flux stored at the full step is auxiliary and may alternate in sign), and it is conservative: Σ CTᵢΔx
//    changes by the heat through the ends alone, to rounding. Second order at θ = ½ for smooth data; it is not
//    built for sharp fronts, which it smears and rings about.
//  - CattaneoCharacteristics: nodes spaced by vΔt, the Riemann variables shifted one node a step (exact
//    transport at Courant number 1), the relaxation done exactly (T fixed, q multiplied by e^{−Δt/(2τ)}) in two
//    half steps about the shift (Strang). Nothing moves faster than v, so ahead of a front the medium is left
//    exactly as it was. A step at the wall leaves after n steps a front of jump
//    ΔT ((1 + e^{−Δt/(2τ)})/2)((1 + e^{−Δt/τ})/2)^{n−1} against the exact ΔT e^{−nΔt/(2τ)}, since (1 + e^{−x})/2 =
//    e^{−x/2} cosh(x/2): a relative error near Δt/(4τ) + tΔt/(8τ²), first order in Δt. Smooth solutions converge
//    at second order.
//
// Boundaries: periodic; or a left wall held at a temperature or given a heat flux (functions of time), and the
// right end insulated or transparent (CattaneoCharacteristics; the transparent end admits no incoming wave, the
// medium beyond at rest at a stated temperature). CattaneoSlab's wall is held at a temperature through half a
// cell, its right end insulated.
//
// Limits: one dimension, constant properties, the linear law (no temperature-dependent τ, no ballistic–
// diffusive or phonon-hydrodynamic corrections); a model of the transient and not of the microscopic carriers.
// The Cattaneo law does not hold of every material, and τ of most solids at room temperature is picoseconds or
// shorter; where τ is a fit, so are the speed and the attenuation.
//
// Checks: tests/check_hyperbolic_heat.cpp.
#pragma once

#include <cmath>
#include <complex>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::continuum {

struct CattaneoMedium {
  double conductivity = 0;     // κ, W/(m K)
  double heat_capacity = 0;    // C = ρc, J/(m³ K)
  double relaxation_time = 0;  // τ, s (0 for Fourier's law)

  void validate() const {
    if (!(conductivity > 0 && heat_capacity > 0 && relaxation_time >= 0)) throw std::invalid_argument("physis::continuum::CattaneoMedium: positive κ and C, τ ≥ 0");
  }
  double diffusivity() const { return conductivity / heat_capacity; }
  // v = √(α/τ) (m/s); infinite for Fourier's law.
  double wave_speed() const { return relaxation_time > 0 ? std::sqrt(diffusivity() / relaxation_time) : INFINITY; }
  // k_c = 1/(2√(ατ)) (1/m): modes of larger wavenumber oscillate.
  double critical_wavenumber() const { return relaxation_time > 0 ? 1 / (2 * std::sqrt(diffusivity() * relaxation_time)) : INFINITY; }
  // 2vτ = 2√(ατ) (m): the length over which a front's jump falls by e.
  double attenuation_length() const { return 2 * std::sqrt(diffusivity() * relaxation_time); }
  // The factor by which a front's jump has fallen after a time t, e^{−t/(2τ)} (zero for Fourier's law, which has no front).
  double front_decay(double t) const { return relaxation_time > 0 ? std::exp(-t / (2 * relaxation_time)) : 0.0; }
};

// The two rates s± of a mode e^{ikx + st}: the roots of τs² + s + αk² = 0 (τ > 0).
inline std::pair<std::complex<double>, std::complex<double>> cattaneo_rates(const CattaneoMedium& m, double k) {
  m.validate();
  if (!(m.relaxation_time > 0)) throw std::invalid_argument("physis::continuum::cattaneo_rates: τ > 0 (Fourier's law has the one rate −αk²)");
  const double tau = m.relaxation_time;
  const std::complex<double> root = std::sqrt(std::complex<double>(1 - 4 * tau * m.diffusivity() * k * k, 0));
  return {(-1.0 + root) / (2 * tau), (-1.0 - root) / (2 * tau)};
}

// The exact mode T = a(t) cos kx, q = b(t) sin kx.
struct CattaneoMode {
  CattaneoMedium medium;
  double wavenumber = 0;  // k, 1/m
  double a0 = 0, b0 = 0;  // a(0) in K, b(0) in W/m² (ignored when τ = 0, the flux then being Fourier's)

  // (a(t), b(t)).
  std::pair<double, double> at(double t) const {
    medium.validate();
    const double k = wavenumber, C = medium.heat_capacity, kap = medium.conductivity, tau = medium.relaxation_time, al = medium.diffusivity();
    if (tau == 0) {
      const double a = a0 * std::exp(-al * k * k * t);
      return {a, kap * k * a};
    }
    const double m11 = 0, m12 = -k / C, m21 = kap * k / tau, m22 = -1 / tau;
    const double D = 1 / (4 * tau * tau) - al * k * k / tau;
    double c = 1, s = t;
    if (std::fabs(D) * t * t < 1e-8) {
      c = 1 + D * t * t / 2;
      s = t * (1 + D * t * t / 6);
    } else if (D > 0) {
      const double r = std::sqrt(D);
      c = std::cosh(r * t), s = std::sinh(r * t) / r;
    } else {
      const double r = std::sqrt(-D);
      c = std::cos(r * t), s = std::sin(r * t) / r;
    }
    const double e = std::exp(-t / (2 * tau)), h = 1 / (2 * tau);
    const double p11 = e * (c + s * (m11 + h)), p12 = e * s * m12, p21 = e * s * m21, p22 = e * (c + s * (m22 + h));
    return {p11 * a0 + p12 * b0, p21 * a0 + p22 * b0};
  }
  double temperature(double x, double t) const { return at(t).first * std::cos(wavenumber * x); }
  double flux(double x, double t) const { return at(t).second * std::sin(wavenumber * x); }
};

namespace detail {
// Solves the symmetric tridiagonal system with diagonal d, off-diagonal e (e[i] joins i and i + 1) and, when
// `cyclic`, e[n − 1] joining n − 1 and 0, by Thomas's algorithm and, if cyclic, Sherman and Morrison's correction.
inline std::vector<double> solve_tridiagonal(std::vector<double> d, const std::vector<double>& e, std::vector<double> b, bool cyclic) {
  const std::size_t n = d.size();
  auto thomas = [&](std::vector<double> diag, std::vector<double> rhs) {
    std::vector<double> c(n, 0.0);
    for (std::size_t i = 0; i < n; i++) {
      const double lower = i > 0 ? e[i - 1] : 0.0;
      const double denom = diag[i] - (i > 0 ? lower * c[i - 1] : 0.0);
      c[i] = i + 1 < n ? e[i] / denom : 0.0;
      rhs[i] = (rhs[i] - (i > 0 ? lower * rhs[i - 1] : 0.0)) / denom;
    }
    for (std::size_t i = n - 1; i-- > 0;) rhs[i] -= c[i] * rhs[i + 1];
    return rhs;
  };
  if (!cyclic) return thomas(d, b);
  // A = A' + u vᵀ with u = (γ, 0, …, 0, e_c), v = (1, 0, …, 0, e_c/γ).
  const double ec = e[n - 1], gamma = -d[0];
  d[0] -= gamma;
  d[n - 1] -= ec * ec / gamma;
  std::vector<double> u(n, 0.0);
  u[0] = gamma, u[n - 1] = ec;
  const std::vector<double> y = thomas(d, b), z = thomas(d, u);
  const double vy = y[0] + ec / gamma * y[n - 1], vz = z[0] + ec / gamma * z[n - 1];
  std::vector<double> x(n);
  for (std::size_t i = 0; i < n; i++) x[i] = y[i] - vy / (1 + vz) * z[i];
  return x;
}
}  // namespace detail

// The staggered θ-method.
class CattaneoSlab {
 public:
  enum class Ends { periodic, wall };

  // Cells of width ℓ/n on [0, ℓ]; `wall` holds x = 0 at `wall_temperature(t)` (through half a cell) and insulates x = ℓ.
  CattaneoSlab(const CattaneoMedium& m, double length, std::size_t cells, Ends ends, double initial_temperature, std::function<double(double)> wall_temperature = {}, double theta = 0.5)
      : m_(m), ends_(ends), dx_(length / static_cast<double>(cells)), theta_(theta), Tw_(std::move(wall_temperature)), T_(cells, initial_temperature), q_(cells + 1, 0.0) {
    m_.validate();
    if (cells < 3 || !(length > 0) || !(theta >= 0.5 && theta <= 1)) throw std::invalid_argument("physis::continuum::CattaneoSlab: a positive length, three cells or more, ½ ≤ θ ≤ 1");
    if (ends_ == Ends::wall && !Tw_) throw std::invalid_argument("physis::continuum::CattaneoSlab: a wall needs its temperature");
  }

  std::size_t cells() const { return T_.size(); }
  double cell_width() const { return dx_; }
  double cell_centre(std::size_t i) const { return (static_cast<double>(i) + 0.5) * dx_; }
  // Face f lies at f Δx; with periodic ends face 0 and face n are one.
  double face(std::size_t f) const { return static_cast<double>(f) * dx_; }
  double time() const { return t_; }
  double temperature(std::size_t i) const { return T_[i]; }
  double flux(std::size_t f) const { return q_[f]; }
  double energy_per_area() const {
    double s = 0;
    for (double T : T_) s += m_.heat_capacity * T * dx_;
    return s;
  }
  double heat_through_wall() const { return heat_in_; }  // J/m² since the start (wall ends)

  void set_state(const std::vector<double>& T, const std::vector<double>& q) {
    if (T.size() != T_.size() || q.size() != q_.size()) throw std::invalid_argument("physis::continuum::CattaneoSlab::set_state: n temperatures, n + 1 fluxes");
    T_ = T, q_ = q;
    if (ends_ == Ends::periodic) q_[T_.size()] = q_[0];
  }

  void step(double dt) {
    if (!(dt > 0)) throw std::invalid_argument("physis::continuum::CattaneoSlab::step: a positive step");
    const std::size_t n = T_.size();
    const double th = theta_, tau = m_.relaxation_time, kap = m_.conductivity, C = m_.heat_capacity;
    const double a = tau / dt + th, A = (tau / dt - (1 - th)) / a, B = (kap / dx_) / a, beta = dt / (C * dx_);
    const bool periodic = ends_ == Ends::periodic;
    const double Tw_old = periodic ? 0 : Tw_(t_), Tw_new = periodic ? 0 : Tw_(t_ + dt);
    // Faces 0 … n − 1 (face n: periodic copy of face 0, or insulated). Face f joins cell f − 1 (left) and f (right).
    std::vector<double> d(n, 1.0), e(n, 0.0), rhs(T_), c0(n + 1, 0.0);
    for (std::size_t f = 0; f < n; f++) {
      const bool wall_face = f == 0 && !periodic;
      const double w = wall_face ? 2.0 : 1.0;
      const std::size_t r = f, l = f == 0 ? n - 1 : f - 1;
      const double Tl_old = wall_face ? Tw_old : T_[l];
      c0[f] = (th * A + 1 - th) * q_[f] - th * B * w * (1 - th) * (T_[r] - Tl_old);
      const double K = beta * th * th * B * w;
      rhs[r] += beta * c0[f];
      d[r] += K;
      if (wall_face) {
        rhs[r] += K * Tw_new;
      } else {
        rhs[l] -= beta * c0[f];
        d[l] += K;
        if (f == 0) e[n - 1] -= K;  // the cyclic corner
        else e[l] -= K;
      }
    }
    std::vector<double> T = detail::solve_tridiagonal(d, e, rhs, periodic);
    // Fluxes at the new time and the conservative update of the energy by the half-step fluxes.
    std::vector<double> Q(n + 1, 0.0), qn(n + 1, 0.0);
    for (std::size_t f = 0; f < n; f++) {
      const bool wall_face = f == 0 && !periodic;
      const double w = wall_face ? 2.0 : 1.0;
      const std::size_t r = f, l = f == 0 ? n - 1 : f - 1;
      const double Tl_old = wall_face ? Tw_old : T_[l], Tl_new = wall_face ? Tw_new : T[l];
      const double G = w * (th * (T[r] - Tl_new) + (1 - th) * (T_[r] - Tl_old));
      qn[f] = A * q_[f] - B * G;
      Q[f] = th * qn[f] + (1 - th) * q_[f];
    }
    if (periodic) qn[n] = qn[0], Q[n] = Q[0];
    for (std::size_t i = 0; i < n; i++) T_[i] += beta * (Q[i] - Q[i + 1]);
    if (!periodic) heat_in_ += dt * Q[0];
    q_ = qn;
    t_ += dt;
  }
  void run(double duration, double dt) {
    const auto steps = static_cast<std::size_t>(std::llround(std::ceil(duration / dt - 1e-9)));
    if (steps == 0) return;
    const double h = duration / static_cast<double>(steps);
    for (std::size_t k = 0; k < steps; k++) step(h);
  }

 private:
  CattaneoMedium m_;
  Ends ends_;
  double dx_, theta_;
  std::function<double(double)> Tw_;
  std::vector<double> T_, q_;
  double t_ = 0, heat_in_ = 0;
};

// Characteristics at Courant number 1, with exact relaxation split about the shift.
class CattaneoCharacteristics {
 public:
  enum class Left { temperature, flux, periodic };
  enum class Right { insulated, transparent, periodic };

  // Nodes x_j = j Δx, j = 0 … n (j = 0 … n − 1 when periodic, the domain then n Δx long), Δx = ℓ/n, Δt = Δx/v.
  // `left(t)` is the wall's temperature (K) or the heat flux into the medium (W/m²); the transparent right end
  // has the medium beyond at rest at `initial_temperature`.
  CattaneoCharacteristics(const CattaneoMedium& m, double length, std::size_t intervals, double initial_temperature, Left left, std::function<double(double)> left_value, Right right)
      : m_(m), left_(left), right_(right), f_(std::move(left_value)), ambient_(initial_temperature) {
    m_.validate();
    if (!(m_.relaxation_time > 0)) throw std::invalid_argument("physis::continuum::CattaneoCharacteristics: τ > 0 (Fourier's law has no characteristics)");
    if (intervals < 2 || !(length > 0)) throw std::invalid_argument("physis::continuum::CattaneoCharacteristics: a positive length, two intervals or more");
    if ((left_ == Left::periodic) != (right_ == Right::periodic)) throw std::invalid_argument("physis::continuum::CattaneoCharacteristics: periodic at both ends or neither");
    if (left_ != Left::periodic && !f_) throw std::invalid_argument("physis::continuum::CattaneoCharacteristics: the left end needs its temperature or flux");
    dx_ = length / static_cast<double>(intervals);
    dt_ = dx_ / m_.wave_speed();
    const std::size_t nodes = left_ == Left::periodic ? intervals : intervals + 1;
    R_.assign(nodes, initial_temperature), L_.assign(nodes, initial_temperature);
    apply_left();
  }

  std::size_t nodes() const { return R_.size(); }
  double node(std::size_t j) const { return static_cast<double>(j) * dx_; }
  double spacing() const { return dx_; }
  double time_step() const { return dt_; }
  double time() const { return t_; }
  std::size_t steps_taken() const { return steps_; }
  double temperature(std::size_t j) const { return 0.5 * (R_[j] + L_[j]); }
  double flux(std::size_t j) const { return 0.5 * (R_[j] - L_[j]) * m_.heat_capacity * m_.wave_speed(); }
  // Σ C Tⱼ Δx over the nodes (J/m²), and the heat through each end since the start (J/m², positive inward at the
  // left, outward at the right).
  double energy_per_area() const {
    double s = 0;
    for (std::size_t j = 0; j < R_.size(); j++) s += m_.heat_capacity * temperature(j) * dx_;
    return s;
  }
  double heat_through_left() const { return in_; }
  double heat_through_right() const { return out_; }

  void set_state(const std::vector<double>& T, const std::vector<double>& q) {
    if (T.size() != R_.size() || q.size() != R_.size()) throw std::invalid_argument("physis::continuum::CattaneoCharacteristics::set_state: one value a node");
    const double Cv = m_.heat_capacity * m_.wave_speed();
    for (std::size_t j = 0; j < R_.size(); j++) R_[j] = T[j] + q[j] / Cv, L_[j] = T[j] - q[j] / Cv;
  }

  void step() {
    relax(0.5 * dt_);
    const std::size_t n = R_.size();
    const double C = m_.heat_capacity;
    if (left_ == Left::periodic) {
      const double r_last = R_[n - 1], l_first = L_[0];
      for (std::size_t j = n - 1; j > 0; j--) R_[j] = R_[j - 1];
      R_[0] = r_last;
      for (std::size_t j = 0; j + 1 < n; j++) L_[j] = L_[j + 1];
      L_[n - 1] = l_first;
    } else {
      const double l_leaving = L_[0], r_leaving = R_[n - 1];
      for (std::size_t j = n - 1; j > 0; j--) R_[j] = R_[j - 1];
      for (std::size_t j = 0; j + 1 < n; j++) L_[j] = L_[j + 1];
      t_ += dt_;
      steps_++;
      L_[n - 1] = right_ == Right::insulated ? R_[n - 1] : ambient_;
      apply_left();
      in_ += C * dx_ * 0.5 * (R_[0] - l_leaving);
      out_ += C * dx_ * 0.5 * (r_leaving - L_[n - 1]);
      relax(0.5 * dt_);
      return;
    }
    t_ += dt_;
    steps_++;
    relax(0.5 * dt_);
  }
  // Whole steps until at least `duration` has passed (the time is a multiple of Δt).
  void run(double duration) {
    const auto steps = static_cast<std::size_t>(std::llround(std::ceil(duration / dt_ - 1e-9)));
    for (std::size_t k = 0; k < steps; k++) step();
  }

 private:
  void apply_left() {
    if (left_ == Left::temperature) R_[0] = 2 * f_(t_) - L_[0];
    else if (left_ == Left::flux) R_[0] = L_[0] + 2 * f_(t_) / (m_.heat_capacity * m_.wave_speed());
  }
  // T fixed, q multiplied by e^{−h/τ}: the exact solution of τ q̇ = −q over h. A node whose flux is imposed keeps it.
  void relax(double h) {
    const double e = std::exp(-h / m_.relaxation_time);
    const std::size_t n = R_.size(), first = left_ == Left::flux ? 1 : 0;
    for (std::size_t j = first; j < n; j++) {
      const double T = 0.5 * (R_[j] + L_[j]), qt = 0.5 * (R_[j] - L_[j]) * e;
      R_[j] = T + qt, L_[j] = T - qt;
    }
  }

  CattaneoMedium m_;
  Left left_;
  Right right_;
  std::function<double(double)> f_;
  double ambient_, dx_ = 0, dt_ = 0;
  std::vector<double> R_, L_;
  double t_ = 0, in_ = 0, out_ = 0;
  std::size_t steps_ = 0;
};

}  // namespace physis::continuum
