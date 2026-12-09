// Magnetisation dynamics: the Landau–Lifshitz–Gilbert equation of a macrospin with spin-transfer torque and a
// thermal field, chains of exchange-coupled spins and their spin waves, and Thiele's equation of a rigid
// texture (a skyrmion or a vortex).
//
// 1. The macrospin. A single-domain magnet of volume V and saturation magnetisation M_s is a unit vector m. Its
//    energy (J) is E = V [ −K (m·u)² + (μ₀ M_s²/2) Σ_i N_i m_i² − M_s m·B_a ], with uniaxial anisotropy K along u
//    (anisotropy field B_K = 2K/M_s), diagonal demagnetising factors N_i and an applied field B_a (T). Its
//    effective field is B_eff = −(1/(M_s V)) ∂E/∂m = B_a + B_K (m·u) u − μ₀ M_s N∘m. The Landau–Lifshitz–Gilbert
//    equation (Gilbert 2004, IEEE Trans. Magn. 40, 3443, the 1955 theory) with Slonczewski's spin-transfer torque
//    (Slonczewski 1996, J. Magn. Magn. Mater. 159, L1), both torques written as fields (T):
//
//      ṁ = −γ m × B + α m × ṁ − γ a m × (m × p) − γ b m × p,
//
//    with γ the gyromagnetic ratio (rad s⁻¹ T⁻¹), α Gilbert's damping, p the polariser, a the damping-like and b
//    the field-like torque. a > 0 pushes m towards p. Solving for ṁ gives the explicit (Landau–Lifshitz) form
//    ṁ = (T + α m × T)/(1 + α²), T the undamped torque, which is written here as a rotation ṁ = Ω × m,
//
//      Ω = γ/(1 + α²) [ B + α m × B + a m × p − α a p + b p + α b m × p ].
//
//    The thermal field (Brown 1963, Phys. Rev. 130, 1677) is a Gaussian white field added to B, of variance
//    2 α k_B T / (γ M_s V Δt) per component and step, in Stratonovich's sense.
//
//    The integrator is Heun's method carried out by rotations: Ω₁ = Ω(m), a predictor m̃ = R(Ω₁Δt) m, Ω₂ = Ω(m̃)
//    with the same thermal field, and m ← R((Ω₁ + Ω₂)Δt/2) m, R the rotation of Rodrigues. |m| = 1 is kept to
//    rounding at every step whatever the step; the deterministic error is second order in Δt; the stochastic
//    scheme converges to Stratonovich's solution with weak order one (García-Palacios and Lázaro 1998,
//    Phys. Rev. B 58, 14937, use the Euclidean Heun scheme, of the same orders).
//
//    Closed forms the checks hold it to:
//    - Larmor's precession at ω = γ B; Kittel's frequency of an ellipsoid with the field along axis z,
//      ω = γ √((B + B_K + (N_x − N_z) μ₀M_s)(B + B_K + (N_y − N_z) μ₀M_s)) (Kittel 1948, Phys. Rev. 73, 155);
//    - the damped relaxation in a fixed field along z: tan(θ/2) = tan(θ₀/2) exp(−α γ B t/(1 + α²)) (exact);
//    - the energy balance dE/dt = −α γ M_s V |m × B_eff|² / (1 + α²) without spin-transfer torque;
//    - the astroid of Stoner and Wohlfarth (1948, Phil. Trans. R. Soc. A 240, 599): a field at angle ψ to the easy
//      axis switches the magnet at h = B/B_K = (cos^{2/3}ψ + sin^{2/3}ψ)^{−3/2};
//    - switching by spin-transfer torque with p antiparallel to m on the easy axis of a magnet with no transverse
//      anisotropy: the polar angle obeys θ' = γ (a − α B_K cos θ) sin θ / (1 + α²) exactly, so the threshold is
//      a_c = α (B_K + B_a,∥) (Sun 2000, Phys. Rev. B 62, 570, for this geometry) and the time from θ₀ to θ₁ is the
//      closed-form integral stt_switching_time();
//    - the Néel–Brown relaxation: for an axially symmetric magnet, x = cos θ is a one-dimensional diffusion with
//      D(x) = (1 − x²)/(2τ_N), τ_N = (1 + α²) M_s V / (2 α γ k_B T), in the potential −σ x², σ = K V/(k_B T)
//      (Brown 1963). axial_first_passage_time() gives the exact mean first-passage time from the well's bottom to
//      the equator by quadrature of the backward equation; brown_escape_time() gives Brown's high-barrier
//      asymptote τ_N √π e^σ / (2 σ^{3/2}), to which it tends with a relative error O(1/σ). With a bias h along the
//      axis (a field, or a damping-like torque with the polariser along the axis) the potential is −σ(x² + 2hx);
//      the five-argument axial_first_passage_time() gives the mean first-passage time between any two points and
//      axial_mean() the equilibrium ⟨x⟩, both by quadrature.
//
// 2. Chains. N cells of size a along a line, each a macrospin of the same material (its damping may be set cell by
//    cell, for absorbing ends), coupled by exchange of
//    stiffness A (J/m): the exchange field of cell i is (2A/(M_s a²))(m_{i−1} + m_{i+1} − 2 m_i), the discrete
//    form of (2A/M_s) ∇²m (Brown's micromagnetics; Aharoni 2000, Introduction to the Theory of Ferromagnetism).
//    Linearised about a uniform state along a field B₀ (anisotropy B_K folded in) with no demagnetisation
//    transverse to the axis, a spin wave of wavenumber k has ω₀(k) = γ [B₀ + B_K + (4A/(M_s a²))(1 − cos ka)],
//    which tends to Herring and Kittel's γ (B₀ + B_K + (2A/M_s) k²) as ka → 0 (Herring and Kittel 1951,
//    Phys. Rev. 81, 869). The chain is stiff: its fastest mode, at ka = π, has ω_max = γ (B₀ + B_K + 8A/(M_s a²)),
//    and Heun's method amplifies an undamped oscillation by (ωΔt)⁴/8 per step, so the step must resolve ω_max
//    (chain_stable_step() gives Δt = 0.2/ω_max, a growth of 2·10⁻⁴ per step that damping or the run's length keeps
//    harmless). With damping, a drive at real frequency ω excites the complex k that solves
//    ω (1 + iα) = ω₀(k), so that amplitudes decay over the length 1/|Im k| (≈ v_g/(α ω) for α ≪ 1):
//    chain_decay_length() solves it exactly for the discrete chain.
//
// 3. Thiele's equation. A texture that keeps its shape and moves with velocity v obeys, after integration of the
//    LLG equation over the film (Thiele 1973, Phys. Rev. Lett. 30, 230), in the sign convention of the force
//    balance α D v + G ẑ × v = F: G = 4π Q M_s t_f / γ the gyrocoupling (Q the topological charge, t_f the film's
//    thickness) and D = (M_s t_f/γ) ∫ ∂_x m · ∂_x m d²x the dissipative dyadic's diagonal for an isotropic
//    texture. Its velocity is v = (α D F − G ẑ × F)/(α²D² + G²), deflected from F by the Hall angle
//    tan θ = −G/(α D). For an axially symmetric profile θ(r) with vorticity m_v, Q = (m_v/2)(cos θ(0) − cos θ(∞))
//    and D = (M_s t_f/γ) π ∫ (θ'² + sin²θ/r²) r dr; the profile of Belavin and Polyakov (1975, JETP Lett. 22,
//    245), tan(θ/2) = R/r, saturates their bound with ∫ |∇m|² = 8π, so that D = 4π M_s t_f/γ and tan θ = −Q/α
//    for |Q| = 1, exactly: 1/α for its charge Q = −1.
//
// Units: SI, fields in tesla, angles in radians, time in seconds. Limits: a macrospin has no internal modes
// (switching by domain nucleation is outside it); demagnetisation is local (a diagonal tensor per cell), so
// dipolar coupling along a chain and the dipolar part of a film's spin-wave dispersion (Kalinikos and Slavin
// 1986) are left out; spin-transfer torques are given as fields, their dependence on angle and current being
// the caller's; Thiele's equation neglects the texture's deformation and its inertia. Checks:
// tests/check_magnetisation.cpp.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <functional>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/quadrature/gauss_kronrod.hpp>
#include <calx/random/stream.hpp>

#include <physis/units/constants.hpp>

namespace physis::electromagnetism {

// Constants (CODATA 2018 recommended values; μ₀ is measured since the 2019 SI).
namespace si {
inline constexpr double vacuum_permeability = 1.25663706212e-6;           // μ₀, N A⁻²
inline constexpr double electron_gyromagnetic_ratio = 1.76085963023e11;  // |γ_e|, rad s⁻¹ T⁻¹
inline constexpr double bohr_magneton = 9.2740100783e-24;                // μ_B, J T⁻¹
inline constexpr double reduced_planck = physis::units::si::planck / (2 * std::numbers::pi);  // ħ, J s
}  // namespace si

using Vec3 = std::array<double, 3>;

inline double dot(const Vec3& a, const Vec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline Vec3 cross(const Vec3& a, const Vec3& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
inline Vec3 operator+(const Vec3& a, const Vec3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
inline Vec3 operator-(const Vec3& a, const Vec3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
inline Vec3 operator*(double s, const Vec3& a) { return {s * a[0], s * a[1], s * a[2]}; }
inline double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }
inline Vec3 normalised(const Vec3& a) {
  const double n = norm(a);
  if (!(n > 0)) throw std::invalid_argument("physis::electromagnetism::normalised: a non-zero vector");
  return (1 / n) * a;
}

// The rotation of m by the angle |w| about w (Rodrigues's formula); |R m| = |m| to rounding.
inline Vec3 rotate(const Vec3& m, const Vec3& w) {
  const double angle = norm(w);
  if (angle < 1e-300) return m;
  const Vec3 k = (1 / angle) * w;
  const double c = std::cos(angle), s = std::sin(angle);
  return c * m + s * cross(k, m) + ((1 - c) * dot(k, m)) * k;
}

// The parameters of a macrospin.
struct Macrospin {
  double saturation_magnetisation = 1e6;  // M_s, A/m
  double volume = 1e-24;                  // V, m³
  double damping = 0.01;                  // α
  double gyromagnetic_ratio = si::electron_gyromagnetic_ratio;  // γ, rad s⁻¹ T⁻¹
  double anisotropy_field = 0;            // B_K = 2K/M_s, T
  Vec3 easy_axis{0, 0, 1};                // u, unit
  Vec3 demagnetising{0, 0, 0};            // N_x, N_y, N_z (diagonal; Σ = 1 for an ellipsoid, 0 for none)
  Vec3 applied_field{0, 0, 0};            // B_a, T
  Vec3 polariser{0, 0, 1};                // p, unit
  double damping_like = 0;                // a, T: Slonczewski's torque as a field; a > 0 pushes m towards p
  double field_like = 0;                  // b, T
  double temperature = 0;                 // T, K (0: no thermal field)

  double anisotropy_constant() const { return 0.5 * saturation_magnetisation * anisotropy_field; }  // K, J/m³
  // σ = K V/(k_B T), the barrier in units of k_B T of a uniaxial magnet without shape anisotropy.
  double barrier() const { return anisotropy_constant() * volume / (physis::units::si::boltzmann * temperature); }
  // The standard deviation of each component of the thermal field over a step Δt (T).
  double thermal_field_deviation(double dt) const {
    if (temperature <= 0) return 0;
    return std::sqrt(2 * damping * physis::units::si::boltzmann * temperature / (gyromagnetic_ratio * saturation_magnetisation * volume * dt));
  }
};

inline Vec3 effective_field(const Macrospin& p, const Vec3& m) {
  const double mu = si::vacuum_permeability * p.saturation_magnetisation;
  const double mu_dot = dot(m, p.easy_axis);
  return p.applied_field + (p.anisotropy_field * mu_dot) * p.easy_axis -
         Vec3{mu * p.demagnetising[0] * m[0], mu * p.demagnetising[1] * m[1], mu * p.demagnetising[2] * m[2]};
}

// The magnet's energy, J (zero of the anisotropy at m ∥ u taken as −K V).
inline double energy(const Macrospin& p, const Vec3& m) {
  const double ms = p.saturation_magnetisation;
  const double u = dot(m, p.easy_axis);
  const double demag = 0.5 * si::vacuum_permeability * ms * ms *
                       (p.demagnetising[0] * m[0] * m[0] + p.demagnetising[1] * m[1] * m[1] + p.demagnetising[2] * m[2] * m[2]);
  return p.volume * (-p.anisotropy_constant() * u * u + demag - ms * dot(m, p.applied_field));
}

// Ω such that ṁ = Ω × m, for the field B (effective field plus any thermal field) and the torques of p.
inline Vec3 angular_velocity(const Macrospin& p, const Vec3& m, const Vec3& B) {
  const double a = p.damping, g = p.gyromagnetic_ratio / (1 + a * a);
  const Vec3 mxB = cross(m, B), mxp = cross(m, p.polariser);
  Vec3 w = B + a * mxB;
  if (p.damping_like != 0) w = w + p.damping_like * mxp - (a * p.damping_like) * p.polariser;
  if (p.field_like != 0) w = w + p.field_like * p.polariser + (a * p.field_like) * mxp;
  return g * w;
}

// ṁ, for diagnostics.
inline Vec3 derivative(const Macrospin& p, const Vec3& m) { return cross(angular_velocity(p, m, effective_field(p, m)), m); }

// One step of Heun's method by rotations; a thermal field is drawn from `noise` when the temperature is positive.
inline void step(const Macrospin& p, Vec3& m, double dt, calx::random::Stream* noise = nullptr) {
  Vec3 th{0, 0, 0};
  const double sd = p.thermal_field_deviation(dt);
  if (sd > 0) {
    if (!noise) throw std::invalid_argument("physis::electromagnetism::step: a stream for the thermal field at a positive temperature");
    th = {sd * noise->normal(), sd * noise->normal(), sd * noise->normal()};
  }
  const Vec3 w1 = angular_velocity(p, m, effective_field(p, m) + th);
  const Vec3 mp = rotate(m, dt * w1);
  const Vec3 w2 = angular_velocity(p, mp, effective_field(p, mp) + th);
  m = rotate(m, (0.5 * dt) * (w1 + w2));
}

// ---- Closed forms ----

inline double larmor_frequency(double gamma, double field) { return gamma * field; }

// Kittel's angular frequency of uniform precession, the static field B along axis `axis` (0, 1, 2) and the
// anisotropy field B_K along the same axis, demagnetising factors N, μ₀M_s.
inline double kittel_frequency(double gamma, double field, double anisotropy_field, double mu0_ms, const Vec3& N, int axis) {
  const int i = (axis + 1) % 3, j = (axis + 2) % 3;
  const double b = field + anisotropy_field;
  const double prod = (b + (N[i] - N[axis]) * mu0_ms) * (b + (N[j] - N[axis]) * mu0_ms);
  if (!(prod > 0)) throw std::invalid_argument("physis::electromagnetism::kittel_frequency: the state is not a stable equilibrium");
  return gamma * std::sqrt(prod);
}

// The polar angle at time t of a magnet relaxing in a fixed field B along its axis (exact for the LLG equation).
inline double damped_polar_angle(double theta0, double gamma, double alpha, double field, double t) {
  return 2 * std::atan(std::tan(0.5 * theta0) * std::exp(-alpha * gamma * field * t / (1 + alpha * alpha)));
}

// The astroid: the switching field, in units of B_K, of a field at angle ψ to the easy axis.
inline double stoner_wohlfarth_switching_field(double psi) {
  const double c = std::pow(std::fabs(std::cos(psi)), 2.0 / 3.0), s = std::pow(std::fabs(std::sin(psi)), 2.0 / 3.0);
  return std::pow(c + s, -1.5);
}

// The damping-like field above which spin-transfer torque destabilises the state m = u of a uniaxial magnet with
// the polariser antiparallel and no transverse anisotropy; `parallel_field` is the applied field along m.
inline double stt_critical_field(double alpha, double anisotropy_field, double parallel_field = 0) { return alpha * (anisotropy_field + parallel_field); }

// The time to go from polar angle θ₀ to θ₁ (measured from the initial easy direction) under a damping-like field
// a > a_c with the polariser antiparallel: ∫ dθ / (γ' (a − α B_K cos θ) sin θ), γ' = γ/(1 + α²), in closed form
// (partial fractions in u = cos θ). B_K includes any field along the axis.
inline double stt_switching_time(double gamma, double alpha, double anisotropy_field, double a, double theta0, double theta1) {
  const double b = alpha * anisotropy_field;
  if (!(a > b)) throw std::invalid_argument("physis::electromagnetism::stt_switching_time: a damping-like field above the threshold α B_K");
  if (!(theta0 > 0 && theta1 > theta0 && theta1 < std::numbers::pi)) throw std::invalid_argument("physis::electromagnetism::stt_switching_time: 0 < θ₀ < θ₁ < π");
  const double A = 1 / (2 * (a - b)), B = 1 / (2 * (a + b));
  auto G = [&](double u) {
    double v = -A * std::log(1 - u) + B * std::log(1 + u);
    if (b > 0) v -= (b / (b * b - a * a)) * std::log(std::fabs(a - b * u));  // C/b with C = b²/(b² − a²)
    return v;
  };
  const double gp = gamma / (1 + alpha * alpha);
  return (G(std::cos(theta0)) - G(std::cos(theta1))) / gp;
}

// Néel's time τ_N = (1 + α²) M_s V / (2 α γ k_B T).
inline double neel_time(const Macrospin& p) {
  return (1 + p.damping * p.damping) * p.saturation_magnetisation * p.volume /
         (2 * p.damping * p.gyromagnetic_ratio * physis::units::si::boltzmann * p.temperature);
}

// Brown's high-barrier asymptote of the relaxation time of a uniaxial magnet, τ_N √π e^σ / (2 σ^{3/2}).
inline double brown_escape_time(double sigma, double tau_n) { return tau_n * std::sqrt(std::numbers::pi) * std::exp(sigma) / (2 * std::pow(sigma, 1.5)); }

// The exact mean first-passage time from the bottom of the well (x = cos θ = 1) to the equator (x = 0) of an
// axially symmetric uniaxial magnet: T = 2τ_N ∫₀¹ e^{−σy²}/(1 − y²) ∫_y¹ e^{σz²} dz dy, by nested quadrature.
inline double axial_first_passage_time(double sigma, double tau_n) {
  if (!(sigma > 0 && tau_n > 0)) throw std::invalid_argument("physis::electromagnetism::axial_first_passage_time: a positive barrier and time");
  // The integrand scaled by e^{−σ} to keep it of order one; at y → 1 the ratio tends to e^{−σ}·e^{σ}/2 = 1/2.
  auto inner = [sigma](double y) {
    const auto e = calx::quadrature::integrate([sigma](double z) { return std::exp(sigma * (z * z - 1)); }, y, 1.0, 1e-15, 1e-12);
    return e.value;
  };
  auto outer = [&](double y) {
    if (1 - y < 1e-9) return 0.5 * std::exp(-sigma * y * y + sigma);  // limit of e^{σ(1−y²)} · (1 − y)/(1 − y²)
    return std::exp(-sigma * y * y + sigma) * inner(y) / (1 - y * y);
  };
  const auto r = calx::quadrature::integrate(outer, 0.0, 1.0, 1e-14, 1e-11);
  return 2 * tau_n * r.value;
}

// The same magnet with a reduced bias h along the axis, its energy in units of k_B T being u(x) = −σ(x² + 2hx). A
// field B_a along u gives h = B_a/B_K; a damping-like torque a with the polariser along u enters the polar
// dynamics exactly as the field a/α does (the noise unchanged), so it gives h = a/(α B_K) = I/I_c0, and the two
// add. Brown's equation in x, ∂P/∂t = ∂ₓ[(1 − x²)/(2τ_N)(∂ₓP + P ∂ₓu)], gives the mean first-passage time from x₀ to
// x₁ < x₀ with reflection at x = 1 (the first-passage time of a one-dimensional diffusion; Gardiner, *Stochastic
// Methods*, 2009):
//   T = 2τ_N ∫_{x₁}^{x₀} e^{u(y)}/(1 − y²) ∫_y¹ e^{−u(z)} dz dy, by nested quadrature.
// The time from below, x₁ > x₀, follows by the reflection x → −x, h → −h.
inline double axial_first_passage_time(double sigma, double bias, double tau_n, double from, double to) {
  if (!(sigma > 0 && tau_n > 0 && from >= -1 && from <= 1 && to >= -1 && to <= 1 && from != to))
    throw std::invalid_argument("physis::electromagnetism::axial_first_passage_time: a positive barrier and time, and two distinct points of [−1, 1]");
  if (to > from) return axial_first_passage_time(sigma, -bias, tau_n, -from, -to);
  auto w = [sigma, bias](double x) { return sigma * (x * x + 2 * bias * x); };  // −u
  auto outer = [&](double y) {
    if (1 - y < 1e-9) return 0.5;  // the limit of (1 − y)/(1 − y²) with the exponent at zero
    const double wy = w(y);
    const auto e = calx::quadrature::integrate([&](double z) { return std::exp(w(z) - wy); }, y, 1.0, 1e-15, 1e-12);
    return e.value / (1 - y * y);
  };
  const auto r = calx::quadrature::integrate(outer, to, from, 1e-14, 1e-11);
  return 2 * tau_n * r.value;
}

// The equilibrium mean ⟨x⟩ = ⟨m·u⟩ of the same magnet, ∫ x e^{−u} dx / ∫ e^{−u} dx on [−1, 1] (the measure dx being
// the area on the sphere), by quadrature.
inline double axial_mean(double sigma, double bias) {
  if (!(sigma >= 0)) throw std::invalid_argument("physis::electromagnetism::axial_mean: a barrier σ ≥ 0");
  const double top = sigma * (1 + 2 * std::fabs(bias));
  auto weight = [=](double x) { return std::exp(sigma * (x * x + 2 * bias * x) - top); };
  const double z = calx::quadrature::integrate(weight, -1.0, 1.0, 1e-300, 1e-12).value;
  const double m = calx::quadrature::integrate([&](double x) { return x * weight(x); }, -1.0, 1.0, 1e-300, 1e-12).value;
  return m / z;
}

// ---- Chains of exchange-coupled cells ----

struct SpinChain {
  std::size_t cells = 0;
  double cell_size = 5e-9;          // a, m
  double exchange_stiffness = 0;    // A, J/m
  Macrospin material;               // each cell (its volume is the cell's)
  bool periodic = false;
  std::vector<Vec3> drive;          // an extra field per cell (T), set by the caller between steps; empty for none
  std::vector<double> damping;      // a damping per cell (absorbing ends, say); empty for the material's everywhere

  double exchange_field_scale() const { return 2 * exchange_stiffness / (material.saturation_magnetisation * cell_size * cell_size); }
};

// The effective field of every cell.
inline std::vector<Vec3> effective_fields(const SpinChain& c, const std::vector<Vec3>& m) {
  const std::size_t n = c.cells;
  const double bx = c.exchange_field_scale();
  std::vector<Vec3> B(n);
  for (std::size_t i = 0; i < n; i++) {
    Vec3 b = effective_field(c.material, m[i]);
    Vec3 lap{0, 0, 0};
    if (i > 0 || c.periodic) lap = lap + (m[i > 0 ? i - 1 : n - 1] - m[i]);
    if (i + 1 < n || c.periodic) lap = lap + (m[i + 1 < n ? i + 1 : 0] - m[i]);
    b = b + bx * lap;
    if (!c.drive.empty()) b = b + c.drive[i];
    B[i] = b;
  }
  return B;
}

// The chain's energy (J): the cells' energies and the exchange energy A a² ... per bond, (A·S/a)|m_i − m_j|² with S the
// cell's cross-section V/a.
inline double chain_energy(const SpinChain& c, const std::vector<Vec3>& m) {
  double e = 0;
  for (std::size_t i = 0; i < c.cells; i++) e += energy(c.material, m[i]);
  const double bond = c.exchange_stiffness * c.material.volume / (c.cell_size * c.cell_size);
  const std::size_t bonds = c.periodic ? c.cells : c.cells - 1;
  for (std::size_t i = 0; i < bonds; i++) {
    const Vec3 d = m[i] - m[(i + 1) % c.cells];
    e += bond * dot(d, d);
  }
  return e;
}

// One step of every cell together (Heun by rotations); thermal fields from `noise` at a positive temperature, each
// cell's of the variance its own damping gives.
inline void step(const SpinChain& c, std::vector<Vec3>& m, double dt, calx::random::Stream* noise = nullptr) {
  const std::size_t n = c.cells;
  if (m.size() != n) throw std::invalid_argument("physis::electromagnetism::step: one vector per cell");
  if (!c.damping.empty() && c.damping.size() != n) throw std::invalid_argument("physis::electromagnetism::step: one damping per cell, or none");
  std::vector<Macrospin> mat;
  if (!c.damping.empty()) {
    mat.assign(n, c.material);
    for (std::size_t i = 0; i < n; i++) mat[i].damping = c.damping[i];
  }
  auto material = [&](std::size_t i) -> const Macrospin& { return mat.empty() ? c.material : mat[i]; };
  std::vector<Vec3> th(n, Vec3{0, 0, 0});
  if (c.material.temperature > 0) {
    if (!noise) throw std::invalid_argument("physis::electromagnetism::step: a stream for the thermal field at a positive temperature");
    for (std::size_t i = 0; i < n; i++) {
      const double sd = material(i).thermal_field_deviation(dt);
      th[i] = {sd * noise->normal(), sd * noise->normal(), sd * noise->normal()};
    }
  }
  const auto B1 = effective_fields(c, m);
  std::vector<Vec3> w1(n), mp(n);
  for (std::size_t i = 0; i < n; i++) {
    w1[i] = angular_velocity(material(i), m[i], B1[i] + th[i]);
    mp[i] = rotate(m[i], dt * w1[i]);
  }
  const auto B2 = effective_fields(c, mp);
  for (std::size_t i = 0; i < n; i++) m[i] = rotate(m[i], (0.5 * dt) * (w1[i] + angular_velocity(material(i), mp[i], B2[i] + th[i])));
}

// The discrete chain's spin-wave frequency ω₀(k) about a uniform state along a field B₀ on the easy axis (no
// transverse demagnetisation).
inline double chain_dispersion(const SpinChain& c, double field, double k) {
  return c.material.gyromagnetic_ratio * (field + c.material.anisotropy_field + 2 * c.exchange_field_scale() * (1 - std::cos(k * c.cell_size)));
}
// The fastest mode's frequency, at ka = π, and a step that resolves it.
inline double chain_max_frequency(const SpinChain& c, double field) { return chain_dispersion(c, field, std::numbers::pi / c.cell_size); }
inline double chain_stable_step(const SpinChain& c, double field) { return 0.2 / chain_max_frequency(c, field); }
// Its continuum limit, Herring and Kittel's γ (B₀ + B_K + (2A/M_s) k²).
inline double exchange_dispersion(double gamma, double field, double anisotropy_field, double exchange_stiffness, double ms, double k) {
  return gamma * (field + anisotropy_field + 2 * exchange_stiffness * k * k / ms);
}
// Its group velocity dω₀/dk.
inline double chain_group_velocity(const SpinChain& c, double k) {
  return c.material.gyromagnetic_ratio * 2 * c.exchange_field_scale() * c.cell_size * std::sin(k * c.cell_size);
}
// The real wavenumber of the undamped chain at frequency ω (rad/m), or NaN outside the band.
inline double chain_wavenumber(const SpinChain& c, double field, double omega) {
  const double cosk = 1 - (omega / c.material.gyromagnetic_ratio - field - c.material.anisotropy_field) / (2 * c.exchange_field_scale());
  if (cosk < -1 || cosk > 1) return std::nan("");
  return std::acos(cosk) / c.cell_size;
}
// The exact decay length of a wave driven at real frequency ω on the damped chain: 1/|Im k|, k solving
// ω (1 + iα) = ω₀(k).
inline double chain_decay_length(const SpinChain& c, double field, double omega) {
  const std::complex<double> w(omega, omega * c.material.damping);
  const std::complex<double> cosk = 1.0 - (w / c.material.gyromagnetic_ratio - field - c.material.anisotropy_field) / (2 * c.exchange_field_scale());
  const std::complex<double> k = std::acos(cosk) / c.cell_size;
  return 1 / std::fabs(k.imag());
}

// ---- Thiele's equation ----

// The velocity of a rigid texture under the force F (N) with gyrocoupling G and dissipation α D (N s/m):
// α D v + G ẑ × v = F.
inline std::array<double, 2> thiele_velocity(double gyrocoupling, double damped_dissipation, const std::array<double, 2>& force) {
  const double g = gyrocoupling, d = damped_dissipation, den = d * d + g * g;
  if (!(den > 0)) throw std::invalid_argument("physis::electromagnetism::thiele_velocity: a non-zero gyrocoupling or dissipation");
  return {(d * force[0] + g * force[1]) / den, (d * force[1] - g * force[0]) / den};
}
// The Hall angle of the velocity from the force: tan θ = −G/(α D).
inline double hall_angle(double gyrocoupling, double damped_dissipation) { return std::atan2(-gyrocoupling, damped_dissipation); }

// The topological charge of an axially symmetric profile θ(r) of vorticity m_v, by quadrature of (m_v/2) sin θ θ'
// over [0, r_max]: tends to (m_v/2)(cos θ(0) − cos θ(r_max)).
inline double axisymmetric_charge(const std::function<double(double)>& theta, const std::function<double(double)>& dtheta, double r_max, int vorticity = 1) {
  const auto e = calx::quadrature::integrate([&](double r) { return 0.5 * std::sin(theta(r)) * dtheta(r); }, 0.0, r_max, 1e-14, 1e-12, 4000);
  return vorticity * e.value;
}
// π ∫₀^{r_max} (θ'² + sin²θ/r²) r dr: the dissipative dyadic's diagonal in units of M_s t_f/γ (vorticity ±1).
inline double axisymmetric_dissipation(const std::function<double(double)>& theta, const std::function<double(double)>& dtheta, double r_max) {
  const auto e = calx::quadrature::integrate(
      [&](double r) {
        if (r <= 0) return 0.0;
        const double s = std::sin(theta(r)), d = dtheta(r);
        return (d * d + s * s / (r * r)) * r;
      },
      0.0, r_max, 1e-14, 1e-12, 4000);
  return std::numbers::pi * e.value;
}
// The gyrocoupling 4π Q M_s t_f/γ (N s/m).
inline double gyrocoupling(double charge, double ms, double thickness, double gamma) { return 4 * std::numbers::pi * charge * ms * thickness / gamma; }

// A rigid texture moved by a force field F(x, y, t) (N) by Thiele's equation, its position stepped by the classical
// Runge–Kutta method (fourth order).
struct ThieleTexture {
  double gyrocoupling = 0;       // G, N s/m (signed)
  double damped_dissipation = 0; // α D, N s/m
  std::array<double, 2> position{0, 0};
  double time = 0;
  template <class Force>
  void step(Force&& force, double dt) {
    auto v = [&](const std::array<double, 2>& x, double t) { return thiele_velocity(gyrocoupling, damped_dissipation, force(x[0], x[1], t)); };
    const auto k1 = v(position, time);
    const auto k2 = v({position[0] + 0.5 * dt * k1[0], position[1] + 0.5 * dt * k1[1]}, time + 0.5 * dt);
    const auto k3 = v({position[0] + 0.5 * dt * k2[0], position[1] + 0.5 * dt * k2[1]}, time + 0.5 * dt);
    const auto k4 = v({position[0] + dt * k3[0], position[1] + dt * k3[1]}, time + dt);
    for (int i = 0; i < 2; i++) position[i] += dt / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
    time += dt;
  }
};

}  // namespace physis::electromagnetism
