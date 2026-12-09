// The equivalent-barotropic vorticity equation on a doubly periodic β-plane, by the pseudo-spectral method; and a
// nudging observer of it, a model run relaxed towards sparse observations.
//
// The model (Charney 1948; Pedlosky 1987, Geophysical Fluid Dynamics, 2nd ed., §3.12–3.18; Vallis 2017, Atmospheric
// and Oceanic Fluid Dynamics, 2nd ed., §5.4–5.5 and §6.4). A streamfunction ψ(x, y, t) of a perturbation carried by a
// uniform zonal flow U has the potential vorticity
//
//   q = ∇²ψ − k_d² ψ,
//
// k_d the inverse deformation radius (0 for the pure barotropic equation), and obeys
//
//   ∂ₜq + J(ψ, q) + U ∂ₓq + Q_y ∂ₓψ = −r q + F + D(q),     J(a, b) = aₓ b_y − a_y bₓ,
//
// with Q_y the background PV gradient: β when the uniform flow translates the whole fluid (a Galilean drift; the
// default), or β + k_d² U when it is a current in the active layer over a deep layer at rest, whose sloping interface
// adds to the gradient (`mean_flow_tilts_interface`). r relaxes q linearly (a declared damping, the form of the
// monograph's verification engine; Ekman drag on relative vorticity, −r∇²ψ, is another choice, not made here); F is a
// steady forcing; D a hyperviscous damping of the smallest resolved scales, as in two_layer.hpp.
//
// Rossby waves. A mode e^{i(kx + ly − ωt)} of the linear equations has
//
//   ω = U k − Q_y k / (k² + l² + k_d²),
//
// decaying at the rate r; its group velocity is c_gx = U − Q_y (k_d² + l² − k²)/(K² + k_d²)², c_gy = 2 Q_y k l/(K² + k_d²)²,
// K² = k² + l². With U = 0 the phase moves west, and the energy moves east when k² > k_d² + l² (short waves).
// In one dimension (ny = 1, fields of x alone) the Jacobian vanishes identically: the equation is linear, its modes
// independent; any nonlinearity must come from elsewhere.
//
// Discretisation. Fourier modes on an nx × ny grid (powers of two, ny = 1 allowed); products in physical space with the
// 2/3 rule, so that the semi-discrete system is a Galerkin truncation and keeps the energy E = ½⟨|∇ψ|² + k_d² ψ²⟩ and the
// enstrophy Z = ½⟨q²⟩ exactly when r = 0, F = 0 and D = 0, with β, U and Q_y or without (each linear term is skew in
// both norms on a periodic domain); the mean (K = 0) is held at zero. The time step is the classical Runge–Kutta method,
// whose error is O((ωh)⁴) per unit time. D multiplies q̂ after each step by exp(−ρ h (K/K_c)⁸).
//
// The nudging observer (Hoke and Anthes 1976; Anthes 1974): a copy of the model whose tendency gains
// −G m(x) (q − y(x, t)), m the indicator of the stations, y the observed q there, given at the start and the end of a
// step and interpolated linearly at its stages. For the linear model (ny = 1, or the linearised equations) the error
// e = q_obs − q_true obeys ė = (L − G M) e: with every point observed every Fourier mode decays at exactly r + G; with
// stations every s_x columns and s_y rows, M couples each mode to its aliases k + j_x nx/s_x, l + j_y ny/s_y with weight
// 1/(s_x s_y), so the error splits into independent blocks D − (G/S) 1 1ᵀ (D = diag(−r − iω), S = s_x s_y), whose
// eigenvalues give the exact rates (the station lattice's offset is a diagonal unitary similarity and changes none of
// them). nudging_decay_rate() returns the slowest. Where two aliases share a frequency, the difference of their
// amplitudes is invisible to the stations (it lies in the kernel of 1ᵀ) and decays only at r, the free rate.
//
// Units are the caller's, consistently. Limits: the β-plane, a doubly periodic domain, one active layer; the closed form
// of the observer's rates is for the linear dynamics only. Checks: tests/check_barotropic.cpp.
#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/linalg/dense.hpp>
#include <calx/linalg/eigenvalues.hpp>
#include <calx/random/stream.hpp>
#include <calx/transforms/fft.hpp>

namespace physis::continuum {

class BarotropicVorticity {
 public:
  using Complex = std::complex<double>;

  struct Parameters {
    std::size_t nx = 64, ny = 64;  // powers of two; nx ≥ 8, ny = 1 or ≥ 8
    double lx = 2 * std::numbers::pi, ly = 2 * std::numbers::pi;
    double beta = 0;               // the planetary vorticity gradient
    double deformation = 0;        // k_d, the inverse deformation radius
    double U = 0;                  // the uniform zonal flow
    bool mean_flow_tilts_interface = false;  // Q_y = β + k_d² U when set, β otherwise
    double damping = 0;            // r, a linear relaxation of q
    double step = 0.01;            // h
    double hyperviscous_rate = 0;  // ρ, at the truncation wavenumber
  };

  // Relaxation towards observations during one step: the observed q at the stations at the start and at the end.
  struct Nudging {
    const std::vector<std::size_t>* stations = nullptr;  // grid indices j nx + i
    double gain = 0;                                     // G, per unit time
    const std::vector<double>* now = nullptr;
    const std::vector<double>* next = nullptr;
  };

  explicit BarotropicVorticity(const Parameters& p) : p_(p) {
    using calx::transforms::power_of_two;
    if (!power_of_two(p.nx) || !power_of_two(p.ny) || p.nx < 8 || (p.ny != 1 && p.ny < 8))
      throw std::invalid_argument("physis::continuum::BarotropicVorticity: nx a power of two ≥ 8; ny 1 or a power of two ≥ 8");
    if (!(p.lx > 0) || !(p.ly > 0) || !(p.step > 0) || p.damping < 0 || p.hyperviscous_rate < 0 || p.deformation < 0)
      throw std::invalid_argument("physis::continuum::BarotropicVorticity: positive sides and step; non-negative damping, k_d and hyperviscosity");
    const std::size_t n = p.nx * p.ny;
    k_.resize(n), l_.resize(n), K2_.resize(n), keep_.resize(n), filter_.resize(n);
    const double kmax = std::numbers::pi * static_cast<double>(p.nx) / p.lx;
    const double lmax = p.ny > 1 ? std::numbers::pi * static_cast<double>(p.ny) / p.ly : 0.0;
    const double kc = p.ny > 1 ? std::min(2.0 / 3 * kmax, 2.0 / 3 * lmax) : 2.0 / 3 * kmax;
    for (std::size_t j = 0; j < p.ny; j++)
      for (std::size_t i = 0; i < p.nx; i++) {
        const std::size_t m = j * p.nx + i;
        k_[m] = wavenumber(i, p.nx, p.lx), l_[m] = p.ny > 1 ? wavenumber(j, p.ny, p.ly) : 0.0;
        K2_[m] = k_[m] * k_[m] + l_[m] * l_[m];
        const bool kx_ok = std::fabs(k_[m]) <= 2.0 / 3 * kmax + 1e-12 && i != p.nx / 2;
        const bool ly_ok = p.ny == 1 || (std::fabs(l_[m]) <= 2.0 / 3 * lmax + 1e-12 && j != p.ny / 2);
        keep_[m] = kx_ok && ly_ok && K2_[m] > 0;
        filter_[m] = std::exp(-p.hyperviscous_rate * p.step * std::pow(std::sqrt(K2_[m]) / kc, 8));
      }
    q_.assign(n, 0.0), forcing_.assign(n, 0.0);
  }

  const Parameters& parameters() const { return p_; }
  double time() const { return t_; }
  std::size_t nx() const { return p_.nx; }
  std::size_t ny() const { return p_.ny; }
  std::size_t size() const { return p_.nx * p_.ny; }
  double pv_gradient() const { return p_.beta + (p_.mean_flow_tilts_interface ? p_.deformation * p_.deformation * p_.U : 0.0); }

  // ---- Rossby waves -----------------------------------------------------------------------------------------------------
  double frequency(double k, double l) const {
    const double kd2 = p_.deformation * p_.deformation;
    return p_.U * k - pv_gradient() * k / (k * k + l * l + kd2);
  }
  // (c_gx, c_gy).
  std::pair<double, double> group_velocity(double k, double l) const {
    const double kd2 = p_.deformation * p_.deformation, d = k * k + l * l + kd2, Q = pv_gradient();
    return {p_.U - Q * (kd2 + l * l - k * k) / (d * d), 2 * Q * k * l / (d * d)};
  }

  // ---- state ------------------------------------------------------------------------------------------------------------
  // Grids are row by row, index j nx + i at (i lx/nx, j ly/ny).
  void set_potential_vorticity(const std::vector<double>& q) {
    q_ = forward(q);
    truncate(q_);
  }
  void set_streamfunction(const std::vector<double>& psi) {
    auto a = forward(psi);
    const double kd2 = p_.deformation * p_.deformation;
    for (std::size_t m = 0; m < a.size(); m++) q_[m] = -(K2_[m] + kd2) * a[m];
    truncate(q_);
  }
  void set_forcing(const std::vector<double>& f) {
    forcing_ = forward(f);
    truncate(forcing_);
  }
  // Small random q of standard deviation `amplitude` per point, from a keyed stream, truncated.
  void perturb(double amplitude, std::uint64_t seed) {
    calx::random::Stream rng(seed, 0xBA70u, 0x7Bu, 0);
    std::vector<double> a(size());
    for (auto& v : a) v = amplitude * rng.normal();
    set_potential_vorticity(a);
  }
  std::vector<double> potential_vorticity() const { return inverse(q_); }
  std::vector<double> streamfunction() const { return inverse(invert(q_)); }
  const std::vector<Complex>& spectrum() const { return q_; }
  // The coefficient of the mode (i, j) of the grid's transform.
  Complex coefficient(std::size_t i, std::size_t j) const { return q_[j * p_.nx + i]; }
  double kx(std::size_t i) const { return wavenumber(i, p_.nx, p_.lx); }
  double ky(std::size_t j) const { return p_.ny > 1 ? wavenumber(j, p_.ny, p_.ly) : 0.0; }

  // ---- invariants -------------------------------------------------------------------------------------------------------
  double energy() const {
    const auto psi = invert(q_);
    const double kd2 = p_.deformation * p_.deformation;
    double s = 0;
    for (std::size_t m = 0; m < psi.size(); m++) s += (K2_[m] + kd2) * std::norm(psi[m]);
    return 0.5 * s / norm2();
  }
  double enstrophy() const {
    double s = 0;
    for (const auto& v : q_) s += std::norm(v);
    return 0.5 * s / norm2();
  }

  // ---- time -------------------------------------------------------------------------------------------------------------
  void step(const Nudging* nudging = nullptr) {
    const std::size_t n = q_.size();
    const double h = p_.step;
    if (nudging) check(*nudging);
    std::vector<Complex> k1(n), k2(n), k3(n), k4(n), y(n);
    tendency(q_, 0.0, nudging, k1);
    for (std::size_t m = 0; m < n; m++) y[m] = q_[m] + 0.5 * h * k1[m];
    tendency(y, 0.5, nudging, k2);
    for (std::size_t m = 0; m < n; m++) y[m] = q_[m] + 0.5 * h * k2[m];
    tendency(y, 0.5, nudging, k3);
    for (std::size_t m = 0; m < n; m++) y[m] = q_[m] + h * k3[m];
    tendency(y, 1.0, nudging, k4);
    for (std::size_t m = 0; m < n; m++) {
      q_[m] += h / 6 * (k1[m] + 2.0 * k2[m] + 2.0 * k3[m] + k4[m]);
      if (p_.hyperviscous_rate > 0) q_[m] *= filter_[m];
    }
    t_ += h;
  }
  void run(std::size_t steps) {
    for (std::size_t s = 0; s < steps; s++) step();
  }

  // ---- the observer's exact rates (linear dynamics) ---------------------------------------------------------------------
  // Stations every sx columns and sy rows, from (ox, oy).
  std::vector<std::size_t> regular_stations(std::size_t sx, std::size_t sy, std::size_t ox = 0, std::size_t oy = 0) const {
    if (sx == 0 || sy == 0 || p_.nx % sx != 0 || p_.ny % sy != 0) throw std::invalid_argument("physis::continuum::BarotropicVorticity: station spacings that divide the grid");
    std::vector<std::size_t> st;
    for (std::size_t j = oy % sy; j < p_.ny; j += sy)
      for (std::size_t i = ox % sx; i < p_.nx; i += sx) st.push_back(j * p_.nx + i);
    return st;
  }
  // The slowest decay rate of the observer's error under linear dynamics, stations every sx columns and sy rows,
  // gain G: min over alias blocks of −max Re λ(D − (G/S) 1 1ᵀ), over the modes the truncation keeps.
  double nudging_decay_rate(std::size_t sx, std::size_t sy, double gain) const {
    if (sx == 0 || sy == 0 || p_.nx % sx != 0 || p_.ny % sy != 0) throw std::invalid_argument("physis::continuum::BarotropicVorticity: station spacings that divide the grid");
    const std::size_t ax = p_.nx / sx, ay = p_.ny / sy;  // the alias period in index
    const double S = static_cast<double>(sx * sy);
    double slowest = INFINITY;
    for (std::size_t j0 = 0; j0 < ay; j0++)
      for (std::size_t i0 = 0; i0 < ax; i0++) {
        std::vector<Complex> d;
        for (std::size_t b = 0; b < sy; b++)
          for (std::size_t a = 0; a < sx; a++) {
            const std::size_t i = i0 + a * ax, j = j0 + b * ay, m = j * p_.nx + i;
            if (!keep_[m]) continue;
            d.push_back(Complex(-p_.damping, -frequency(k_[m], l_[m])));
          }
        if (d.empty()) continue;
        const std::size_t s = d.size();
        calx::linalg::Matrix R(2 * s);  // the real form [[Re M, −Im M], [Im M, Re M]] of M = D − (G/S) 1 1ᵀ
        for (std::size_t a = 0; a < s; a++)
          for (std::size_t b = 0; b < s; b++) {
            const Complex mab = (a == b ? d[a] : Complex(0, 0)) - Complex(gain / S, 0);
            R(a, b) = mab.real(), R(a, b + s) = -mab.imag(), R(a + s, b) = mab.imag(), R(a + s, b + s) = mab.real();
          }
        double top = -INFINITY;
        for (const auto& lam : calx::linalg::eigenvalues(R)) top = std::max(top, lam.real());
        slowest = std::min(slowest, -top);
      }
    return slowest;
  }

 private:
  static double wavenumber(std::size_t i, std::size_t n, double length) {
    const double m = i <= n / 2 ? static_cast<double>(i) : static_cast<double>(i) - static_cast<double>(n);
    return 2 * std::numbers::pi * m / length;
  }
  double norm2() const {
    const double n = static_cast<double>(size());
    return n * n;
  }
  void check(const Nudging& n) const {
    if (!n.stations || !n.now || !n.next || n.now->size() != n.stations->size() || n.next->size() != n.stations->size() || !(n.gain >= 0))
      throw std::invalid_argument("physis::continuum::BarotropicVorticity: nudging needs stations, a non-negative gain and one observation per station at both ends of the step");
    for (auto s : *n.stations)
      if (s >= size()) throw std::invalid_argument("physis::continuum::BarotropicVorticity: a station outside the grid");
  }
  void truncate(std::vector<Complex>& a) const {
    for (std::size_t m = 0; m < a.size(); m++)
      if (!keep_[m]) a[m] = 0;
  }
  std::vector<Complex> invert(const std::vector<Complex>& q) const {
    const double kd2 = p_.deformation * p_.deformation;
    std::vector<Complex> psi(q.size(), 0.0);
    for (std::size_t m = 0; m < q.size(); m++)
      if (keep_[m]) psi[m] = -q[m] / (K2_[m] + kd2);
    return psi;
  }
  void transform(std::vector<Complex>& a, bool inv) const {
    const std::size_t nx = p_.nx, ny = p_.ny;
    std::vector<Complex> line(nx);
    for (std::size_t j = 0; j < ny; j++) {
      for (std::size_t i = 0; i < nx; i++) line[i] = a[j * nx + i];
      calx::transforms::fft(line, inv);
      for (std::size_t i = 0; i < nx; i++) a[j * nx + i] = line[i];
    }
    if (ny == 1) return;
    line.resize(ny);
    for (std::size_t i = 0; i < nx; i++) {
      for (std::size_t j = 0; j < ny; j++) line[j] = a[j * nx + i];
      calx::transforms::fft(line, inv);
      for (std::size_t j = 0; j < ny; j++) a[j * nx + i] = line[j];
    }
  }
  std::vector<Complex> forward(const std::vector<double>& u) const {
    if (u.size() != size()) throw std::invalid_argument("physis::continuum::BarotropicVorticity: a grid of nx × ny values");
    std::vector<Complex> a(u.begin(), u.end());
    transform(a, false);
    return a;
  }
  std::vector<double> inverse(std::vector<Complex> a) const {
    transform(a, true);
    std::vector<double> u(a.size());
    for (std::size_t m = 0; m < a.size(); m++) u[m] = a[m].real();
    return u;
  }

  // dq̂/dt at the stage of fraction `theta` of the step.
  void tendency(const std::vector<Complex>& q, double theta, const Nudging* nudging, std::vector<Complex>& d) const {
    const std::size_t n = q.size();
    const auto psi = invert(q);
    d.assign(n, 0.0);
    if (p_.ny > 1) {  // −J(ψ, q)
      std::vector<Complex> u(n), v(n), qx(n), qy(n);
      for (std::size_t m = 0; m < n; m++) {
        u[m] = -Complex(0, l_[m]) * psi[m], v[m] = Complex(0, k_[m]) * psi[m];
        qx[m] = Complex(0, k_[m]) * q[m], qy[m] = Complex(0, l_[m]) * q[m];
      }
      transform(u, true), transform(v, true), transform(qx, true), transform(qy, true);
      for (std::size_t m = 0; m < n; m++) d[m] = -(u[m].real() * qx[m].real() + v[m].real() * qy[m].real());
      transform(d, false);
    }
    if (nudging && nudging->gain > 0) {
      std::vector<Complex> qp = q;
      transform(qp, true);
      std::vector<Complex> r(n, 0.0);
      const auto& st = *nudging->stations;
      for (std::size_t s = 0; s < st.size(); s++) {
        const double y = (1 - theta) * (*nudging->now)[s] + theta * (*nudging->next)[s];
        r[st[s]] = -nudging->gain * (qp[st[s]].real() - y);
      }
      transform(r, false);
      for (std::size_t m = 0; m < n; m++) d[m] += r[m];
    }
    const double Q = pv_gradient();
    for (std::size_t m = 0; m < n; m++) {
      if (!keep_[m]) {
        d[m] = 0;
        continue;
      }
      const Complex ik(0, k_[m]);
      d[m] += -ik * p_.U * q[m] - ik * Q * psi[m] - p_.damping * q[m] + forcing_[m];
    }
  }

  Parameters p_;
  double t_ = 0;
  std::vector<double> k_, l_, K2_, filter_;
  std::vector<char> keep_;
  std::vector<Complex> q_, forcing_;
};

}  // namespace physis::continuum
