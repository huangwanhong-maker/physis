// Scalar waves in a one-dimensional layered medium: SH waves in a stratified solid, acoustic waves in a layered
// fluid, a string of beads of several densities, a shear Alfvén wave along a field line of varying density.
//
// The law. A displacement u(z, t) obeys ρ(z) u_tt = ∂_z(μ(z) ∂_z u), with ρ the density (kg/m³), μ the modulus
// (Pa: the shear modulus for SH waves, the tension per area for a field line), the speed c = √(μ/ρ) and the
// impedance Z = ρ c (kg m⁻² s⁻¹). Across an interface the displacement and the stress τ = μ u_z are continuous
// (welded contact). At vertical incidence this is the SH problem of Aki and Richards (2002, Quantitative
// Seismology, 2nd ed., ch. 5 and 7) and the acoustic one with pressure −τ.
//
// Interfaces. A displacement (or particle-velocity) wave incident from medium a onto medium b is reflected with
// R = (Z_a − Z_b)/(Z_a + Z_b) and transmitted with T = 2 Z_a/(Z_a + Z_b); energy is conserved, R² + (Z_b/Z_a) T² = 1.
// The stress wave is reflected with −R.
//
// The propagator. With the time dependence e^{−iωt} and the state w = (u, τ), a homogeneous layer of thickness h
// carries w(z + h) = P w(z) with
//
//   P = [[cos kh, sin kh/(μ k)], [−μ k sin kh, cos kh]],  k = ω/c,
//
// the Thomson–Haskell matrix (Thomson 1950, J. Appl. Phys. 21, 89–93; Haskell 1953, Bull. Seismol. Soc. Am. 43,
// 17–34). A stack's propagator is the product from the top down; it is real at real ω and has determinant 1. From
// it, exactly at every frequency:
// - between two half-spaces: the reflection and transmission of a wave incident from above;
// - a free surface over the stack over a half-space: the surface velocity per unit traction applied at the
//   surface (τ(0) = −τ_src, the monograph's ch. 57 convention), and the surface displacement per unit incident
//   displacement from below (the amplification of a site; for one layer of impedance Z₁ over a half-space of
//   Z_b it is 2/|cos kH − i (Z₁/Z_b) sin kH|, the quarter-wave resonance at f = c₁/(4H), Haskell 1960);
// - the eigenfrequencies of a finite stack with each end free (τ = 0) or fixed (u = 0): the zeros of one entry
//   of P (p₁₂ fixed–fixed, p₂₁ free–free, p₂₂ fixed top and free bottom, p₁₁ free top and fixed bottom), found by
//   scanning and Brent's method.
//
// The time-domain solver. In the travel-time coordinate ζ = ∫ dz/c the law is Z v_t = τ_ζ, τ_t = Z v_ζ (v = u_t),
// whose characteristics w⁺ = τ − Z v and w⁻ = τ + Z v travel down and up at unit speed. The column is cut into
// cells of one travel time Δt each (a Goupillaud medium; Goupillaud 1961, Geophysics 26, 754–760): a wave
// crosses a cell in exactly one step, and at each cell boundary the incoming pair scatters by the interface law
// above (lossless). The scheme is then exact for the medium it represents: its response to a traction impulse is
// a train of impulses at multiples of Δt whose transform equals the propagator's response, at every frequency,
// to rounding and the truncation of the train. Ends: free (τ = 0), rigid (v = 0) or absorbing (no incoming
// characteristic; exact at vertical incidence, the half-space continuing the end cell). A layer whose travel
// time is not a whole number of steps is rounded to the nearest whole number (at least one); the solver reports
// the largest relative change of thickness so made (rounding_error()), and its responses are those of the
// rounded stack (rounded_stack()).
//
// Coda-wave interferometry. When every speed changes by the same fraction ε at fixed densities, every travel
// time is divided by 1 + ε and every impedance contrast is unchanged, so the response obeys
// H_ε(ω) = H(ω/(1 + ε)) up to the factor 1/(1 + ε) of the surface impedance, exactly: the coda is stretched,
// dt/t = −ε/(1 + ε) ≈ −dv/v (Snieder, Grêt, Douma and Scales 2002, Science 295, 2253–2255). stretching_estimate()
// reads ε from two traces by the stretching method (Sens-Schönfelder and Wegler 2006, Geophys. Res. Lett. 33,
// L21302): the ε maximising the correlation of u_base(t) with u_pert(t₀ + (1 + ε)(t − t₀)) over a window, t₀ the
// source's time, which is −dv/(v + dv) for a uniform change. A change in one layer leaves every arrival that has not entered it
// unchanged, to the last bit in the solver (causality).
//
// Limits: vertical incidence only (no horizontal slowness, no conversion between wave types); no attenuation
// (a caller wanting Q multiplies a response by its own factor); welded interfaces; linear. Checks:
// tests/check_layered_waves.cpp.
#pragma once

#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include <calx/optimisation/minimise.hpp>
#include <calx/solvers/roots.hpp>

namespace physis::continuum {

struct Layer {
  double thickness = 0;  // h, m
  double density = 0;    // ρ, kg/m³
  double speed = 0;      // c, m/s
  double impedance() const { return density * speed; }
  double modulus() const { return density * speed * speed; }
  double travel_time() const { return thickness / speed; }
};

inline void require_layer(const Layer& l, bool thickness_needed = true) {
  if (!(l.density > 0) || !(l.speed > 0) || (thickness_needed && !(l.thickness > 0)))
    throw std::invalid_argument("physis::continuum: a layer needs a positive density, speed and thickness");
}

// Displacement reflection and transmission at an interface, incident from impedance Za onto Zb.
inline double interface_reflection(double Za, double Zb) { return (Za - Zb) / (Za + Zb); }
inline double interface_transmission(double Za, double Zb) { return 2 * Za / (Za + Zb); }

// A real 2 × 2 matrix, row-major: {p11, p12, p21, p22}.
using Propagator2 = std::array<double, 4>;

inline Propagator2 multiply(const Propagator2& a, const Propagator2& b) {
  return {a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2], a[2] * b[1] + a[3] * b[3]};
}

inline Propagator2 layer_propagator(const Layer& l, double omega) {
  require_layer(l);
  const double mu = l.modulus();
  if (omega == 0) return {1, l.thickness / mu, 0, 1};
  const double k = omega / l.speed, kh = k * l.thickness;
  return {std::cos(kh), std::sin(kh) / (mu * k), -mu * k * std::sin(kh), std::cos(kh)};
}

// P = P_n ⋯ P_1, the first layer at the top.
inline Propagator2 stack_propagator(std::span<const Layer> stack, double omega) {
  Propagator2 p{1, 0, 0, 1};
  for (const auto& l : stack) p = multiply(layer_propagator(l, omega), p);
  return p;
}

struct Scattering {
  std::complex<double> reflection, transmission;  // displacement amplitudes
};

// A wave incident from a half-space of impedance Z_top onto the stack resting on a half-space of Z_bottom.
inline Scattering scattering(double Z_top, std::span<const Layer> stack, double Z_bottom, double omega) {
  if (!(Z_top > 0) || !(Z_bottom > 0) || !(omega > 0)) throw std::invalid_argument("physis::continuum::scattering: positive impedances and frequency");
  const auto p = stack_propagator(stack, omega);
  const std::complex<double> i(0, 1);
  // Top: u = A + B, τ = iωZ_t (A − B); bottom: u = C, τ = iωZ_b C. x = A + B, y = A − B.
  const std::complex<double> ratio = (i * omega * Z_top * p[3] + omega * omega * Z_top * Z_bottom * p[1]) / (i * omega * Z_bottom * p[0] - p[2]);  // x/y
  Scattering s;
  s.reflection = (ratio - 1.0) / (ratio + 1.0);
  const std::complex<double> A = 1.0, B = s.reflection;
  s.transmission = p[0] * (A + B) + i * omega * Z_top * p[1] * (A - B);
  return s;
}

// A free surface over the stack over a half-space of Z_bottom: the surface particle velocity per unit traction
// source, the boundary condition being τ(0) = −τ_src.
inline std::complex<double> surface_velocity_per_traction(std::span<const Layer> stack, double Z_bottom, double omega) {
  if (!(Z_bottom > 0) || !(omega > 0)) throw std::invalid_argument("physis::continuum::surface_velocity_per_traction: a positive impedance and frequency");
  const auto p = stack_propagator(stack, omega);
  const std::complex<double> i(0, 1);
  const std::complex<double> tau0 = -1.0;
  const std::complex<double> u0 = tau0 * (i * omega * Z_bottom * p[1] - p[3]) / (p[2] - i * omega * Z_bottom * p[0]);
  return -i * omega * u0;
}

// The surface displacement per unit displacement of a wave incident from the half-space below (free surface).
inline std::complex<double> surface_amplification(std::span<const Layer> stack, double Z_bottom, double omega) {
  if (!(Z_bottom > 0) || !(omega > 0)) throw std::invalid_argument("physis::continuum::surface_amplification: a positive impedance and frequency");
  const auto p = stack_propagator(stack, omega);
  const std::complex<double> i(0, 1);
  return 2.0 / (p[0] + i * p[2] / (omega * Z_bottom));
}

enum class End { free, fixed };

// The entry of the propagator whose zeros are the eigenfrequencies of a finite stack with the given ends.
inline double eigen_function(std::span<const Layer> stack, End top, End bottom, double omega) {
  const auto p = stack_propagator(stack, omega);
  if (top == End::fixed && bottom == End::fixed) return p[1];
  if (top == End::free && bottom == End::free) return p[2] / (omega > 0 ? omega : 1.0);  // removes the rigid mode's zero at ω = 0
  if (top == End::fixed && bottom == End::free) return p[3];
  return p[0];
}

// The angular eigenfrequencies in (0, omega_max], by scanning `samples` points and refining each sign change.
inline std::vector<double> eigenfrequencies(std::span<const Layer> stack, End top, End bottom, double omega_max, std::size_t samples = 4000) {
  if (stack.empty() || !(omega_max > 0) || samples < 2) throw std::invalid_argument("physis::continuum::eigenfrequencies: a stack, a positive range and two samples");
  std::vector<double> out;
  auto f = [&](double w) { return eigen_function(stack, top, bottom, w); };
  double w0 = omega_max * 1e-9, f0 = f(w0);
  for (std::size_t k = 1; k <= samples; k++) {
    const double w1 = omega_max * static_cast<double>(k) / static_cast<double>(samples), f1 = f(w1);
    if (f0 == 0) out.push_back(w0);
    else if ((f0 < 0) != (f1 < 0) && f1 != 0) out.push_back(calx::solvers::brent(f, w0, w1, 1e-13 * omega_max).x);
    w0 = w1, f0 = f1;
  }
  if (f0 == 0) out.push_back(w0);
  return out;
}

// The time-domain solver on cells of one travel time each.
class LayeredLattice {
 public:
  enum class Boundary { free, rigid, absorbing };

  // The stack (top first) is cut into cells of travel time dt; the last layer continues below as a half-space
  // when the bottom is absorbing.
  LayeredLattice(std::span<const Layer> stack, double dt, Boundary top = Boundary::free, Boundary bottom = Boundary::absorbing) : dt_(dt), top_(top), bottom_(bottom) {
    if (stack.empty() || !(dt > 0)) throw std::invalid_argument("physis::continuum::LayeredLattice: a stack and a positive step");
    for (const auto& l : stack) {
      require_layer(l);
      const double exact = l.travel_time() / dt;
      const std::size_t n = std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(exact)));
      rounding_ = std::max(rounding_, std::fabs(static_cast<double>(n) - exact) / exact);
      Layer r = l;
      r.thickness = static_cast<double>(n) * dt * l.speed;
      rounded_.push_back(r);
      for (std::size_t k = 0; k < n; k++) Z_.push_back(l.impedance());
      first_cell_.push_back(Z_.size() - n);
    }
    down_.assign(Z_.size(), 0.0);
    up_.assign(Z_.size(), 0.0);
    top_velocity_.assign(Z_.size(), 0.0);
    top_stress_.assign(Z_.size(), 0.0);
  }

  double step_size() const { return dt_; }
  std::size_t cells() const { return Z_.size(); }
  double rounding_error() const { return rounding_; }
  const std::vector<Layer>& rounded_stack() const { return rounded_; }
  // The index of the first cell of layer m (its top).
  std::size_t first_cell(std::size_t layer) const { return first_cell_.at(layer); }
  double time() const { return static_cast<double>(n_) * dt_; }

  // One step: τ(0) = −top_traction at a free top (or a downgoing stress wave injected through an absorbing top),
  // and an upgoing stress wave from_below injected through an absorbing bottom. Readings refer to the time before
  // the step (the source acts at once); the clock then advances by dt.
  void step(double top_traction = 0, double from_below = 0) {
    const std::size_t n = Z_.size();
    std::vector<double> down_next(n), up_next(n);
    // Top.
    {
      const double wm = up_[0];
      double wp = 0;
      switch (top_) {
        case Boundary::free: wp = -wm - 2 * top_traction; break;
        case Boundary::rigid: wp = wm; break;
        case Boundary::absorbing: wp = -2 * top_traction; break;
      }
      down_next[0] = wp;
      top_velocity_[0] = (wm - wp) / (2 * Z_[0]);
      top_stress_[0] = 0.5 * (wp + wm);
    }
    // Interfaces between cell j − 1 (a) and cell j (b).
    for (std::size_t j = 1; j < n; j++) {
      const double Za = Z_[j - 1], Zb = Z_[j], wpa = down_[j - 1], wmb = up_[j];
      const double s = Za + Zb;
      const double wma = ((Zb - Za) * wpa + 2 * Za * wmb) / s;
      const double wpb = (2 * Zb * wpa + (Za - Zb) * wmb) / s;
      up_next[j - 1] = wma;
      down_next[j] = wpb;
      top_velocity_[j] = (wmb - wpb) / (2 * Zb);
      top_stress_[j] = 0.5 * (wpb + wmb);
    }
    // Bottom.
    {
      const double wp = down_[n - 1];
      double wm = 0;
      switch (bottom_) {
        case Boundary::free: wm = -wp; break;
        case Boundary::rigid: wm = wp; break;
        case Boundary::absorbing: wm = from_below; break;
      }
      up_next[n - 1] = wm;
      bottom_velocity_ = (wm - wp) / (2 * Z_[n - 1]);
    }
    down_.swap(down_next);
    up_.swap(up_next);
    n_++;
  }

  // Readings at the time before the last step.
  double surface_velocity() const { return top_velocity_[0]; }
  double surface_stress() const { return top_stress_[0]; }
  double velocity_at_cell_top(std::size_t cell) const { return top_velocity_.at(cell); }
  double stress_at_cell_top(std::size_t cell) const { return top_stress_.at(cell); }
  double bottom_velocity() const { return bottom_velocity_; }

  // The state: the downgoing stress waves arriving at each cell's bottom, then the upgoing ones arriving at each
  // cell's top (2 × cells values).
  std::vector<double> state() const {
    std::vector<double> s(down_);
    s.insert(s.end(), up_.begin(), up_.end());
    return s;
  }
  void set_state(std::span<const double> s) {
    if (s.size() != 2 * Z_.size()) throw std::invalid_argument("physis::continuum::LayeredLattice::set_state: two values per cell");
    down_.assign(s.begin(), s.begin() + static_cast<std::ptrdiff_t>(Z_.size()));
    up_.assign(s.begin() + static_cast<std::ptrdiff_t>(Z_.size()), s.end());
  }

  // The energy in the column per unit area (J/m²): each wave carries Z v² = w²/(4Z) of power, and a cell holds dt
  // of it. Constant with free and rigid ends.
  double energy() const {
    double e = 0;
    for (std::size_t j = 0; j < Z_.size(); j++) e += (down_[j] * down_[j] + up_[j] * up_[j]) / (4 * Z_[j]);
    return e * dt_;
  }

  // The surface velocity's response to a traction impulse at step 0, over `steps` steps (a free top assumed).
  static std::vector<double> impulse_response(std::span<const Layer> stack, double dt, std::size_t steps, Boundary bottom = Boundary::absorbing) {
    LayeredLattice m(stack, dt, Boundary::free, bottom);
    std::vector<double> r(steps);
    for (std::size_t k = 0; k < steps; k++) {
      m.step(k == 0 ? 1.0 : 0.0);
      r[k] = m.surface_velocity();
    }
    return r;
  }

 private:
  double dt_;
  Boundary top_, bottom_;
  std::vector<double> Z_, down_, up_, top_velocity_, top_stress_;
  std::vector<std::size_t> first_cell_;
  std::vector<Layer> rounded_;
  double rounding_ = 0, bottom_velocity_ = 0;
  std::size_t n_ = 0;
};

// The transform Σ_n r_n e^{iω n dt} of a train of impulses at multiples of dt.
inline std::complex<double> train_transform(std::span<const double> r, double dt, double omega) {
  std::complex<double> s = 0;
  for (std::size_t n = 0; n < r.size(); n++) s += r[n] * std::polar(1.0, omega * static_cast<double>(n) * dt);
  return s;
}

// Linear interpolation of a trace sampled at dt from t = 0 (zero outside).
inline double sample_at(std::span<const double> u, double dt, double t) {
  const double x = t / dt;
  if (x < 0 || x > static_cast<double>(u.size() - 1)) return 0;
  const std::size_t i = static_cast<std::size_t>(x);
  if (i + 1 >= u.size()) return u.back();
  const double f = x - static_cast<double>(i);
  return (1 - f) * u[i] + f * u[i + 1];
}

// The stretching correlation C(ε) = ∫ u_b(t) u_p(t₀ + (1 + ε)(t − t₀)) dt / (‖u_b‖ ‖u_p(…)‖) over [t1, t2], by the
// trapezoid rule on the base trace's samples, stretched about the origin t₀ (the source's time; 0 by default).
// A source wavelet emitted at t₀ is not stretched by the medium, so stretching about t = 0 instead reads the
// wavelet's delay as a shift of every arrival by t₀ ε, a bias of about t₀ ε / t in ε.
inline double stretching_correlation(std::span<const double> base, std::span<const double> perturbed, double dt, double t1, double t2, double eps, double origin = 0) {
  double sbp = 0, sbb = 0, spp = 0;
  const std::size_t i1 = static_cast<std::size_t>(std::ceil(t1 / dt)), i2 = static_cast<std::size_t>(std::floor(t2 / dt));
  for (std::size_t i = i1; i <= i2 && i < base.size(); i++) {
    const double w = (i == i1 || i == i2) ? 0.5 : 1.0;
    const double t = static_cast<double>(i) * dt, b = base[i], p = sample_at(perturbed, dt, origin + (1 + eps) * (t - origin));
    sbp += w * b * p, sbb += w * b * b, spp += w * p * p;
  }
  return sbb > 0 && spp > 0 ? sbp / std::sqrt(sbb * spp) : 0.0;
}

struct Stretch {
  double epsilon = 0;      // the stretch maximising the correlation
  double correlation = 0;  // its value
};

// The stretching estimate over |ε| ≤ eps_max: a scan of `samples` values, then Brent's maximiser about the best.
inline Stretch stretching_estimate(std::span<const double> base, std::span<const double> perturbed, double dt, double t1, double t2, double eps_max, double origin = 0, std::size_t samples = 201) {
  if (!(t2 > t1) || !(t1 >= 0) || !(eps_max > 0) || samples < 3) throw std::invalid_argument("physis::continuum::stretching_estimate: a window t1 < t2 and a positive range");
  double best = -2, at = 0;
  const double de = 2 * eps_max / static_cast<double>(samples - 1);
  for (std::size_t k = 0; k < samples; k++) {
    const double e = -eps_max + de * static_cast<double>(k), c = stretching_correlation(base, perturbed, dt, t1, t2, e, origin);
    if (c > best) best = c, at = e;
  }
  auto f = [&](double e) { return stretching_correlation(base, perturbed, dt, t1, t2, e, origin); };
  const auto m = calx::optimisation::brent_maximise(f, std::max(-eps_max, at - de), std::min(eps_max, at + de), 1e-12);
  return m.f >= best ? Stretch{m.x, m.f} : Stretch{at, best};
}

}  // namespace physis::continuum
