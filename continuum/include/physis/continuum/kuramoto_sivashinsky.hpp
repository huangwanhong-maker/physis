// The Kuramoto–Sivashinsky equation on a periodic interval, by a pseudo-spectral method with exponential time
// differencing: the simplest partial differential equation with spatiotemporal chaos, the long-wave instability
// of flame fronts and of reaction–diffusion waves.
//
// The equation (Kuramoto and Tsuzuki 1976, Prog. Theor. Phys. 55, 356; Sivashinsky 1977, Acta Astronaut. 4,
// 1177), non-dimensional, for u(x, t) with u(x + L, t) = u(x, t):
//
//   u_t + u u_x + u_xx + u_xxxx = 0.
//
// A Fourier mode e^{ikx}, k = 2πq/L, of the linearisation grows at the rate k² − k⁴: the modes with 0 < |k| < 1 are
// unstable (the anti-diffusion u_xx), the short ones damped (the hyperdiffusion u_xxxx), the fastest at |k| = 1/√2.
// Properties used by the checks (derived here from the equation; standard, e.g. Hyman and Nicolaenko 1986,
// Physica D 18, 113):
//
//   the mean ū = (1/L)∫u dx is conserved, since u u_x = (u²/2)_x integrates to zero over a period;
//   the energy E = (1/2L)∫u² dx obeys dE/dt = (1/L)∫(u_x² − u_xx²) dx, the nonlinear term conserving it
//   (∫u·(u²/2)_x dx = ∫(u³/3)_x dx = 0);
//   Galilean invariance: if u solves the equation, so does u(x − ct, t) + c.
//
// For L = 22 the long-time dynamics is chaotic; Cvitanović, Davidchack and Siminos (2010, SIAM J. Appl. Dyn. Syst.
// 9, 1) studied this domain in detail. Its largest Lyapunov exponent is reported of the order 0.04–0.05 (the
// precise figure is not relied on here).
//
// The method. On N equally spaced points (N a power of two), u is held by its discrete Fourier coefficients û_q
// (calx's FFT). The linear operator is diagonal, L_q = k_q² − k_q⁴, and the nonlinear term N(û) = −(ik/2) FFT(u²),
// with the 2/3 rule (coefficients with |q| > N/3 set to zero in N) so that the quadratic product is free of
// aliasing. Time steps by the fourth-order exponential time differencing Runge–Kutta scheme ETDRK4 of Cox and
// Matthews (2002, J. Comput. Phys. 176, 430), whose coefficients — φ-functions of hL that cancel catastrophically
// near hL = 0 — are computed by the contour integral of Kassam and Trefethen (2005, SIAM J. Sci. Comput. 26, 1214):
// the mean over M = 64 points of a circle of radius 1 about hL. The linear part is integrated exactly. The scheme is
// of order four for non-stiff problems; on stiff ones it can lose order (Hochbruck and Ostermann 2005, SIAM J.
// Numer. Anal. 43, 1069), and here the observed order rises from about 3 at h = 0.1 towards 4 as h falls. The
// Nyquist mode is set to zero, and the coefficients are kept Hermitian after each step (the field is real).
//
// The largest Lyapunov exponent is estimated by two nearby trajectories (Benettin et al. 1980), their difference
// rescaled to a fixed size every `interval`, the logarithms of the growth averaged after a transient; the estimate
// converges as 1/√T.
//
// Limits. Periodic boundaries only; double precision; the 2/3 rule discards the top third of the modes, so N must
// resolve the dissipative range (N = 64 suffices for L = 22). Checks: tests/check_kuramoto_sivashinsky.cpp.

#pragma once

#include <cmath>
#include <complex>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/transforms/fft.hpp>

namespace physis::continuum {

class KuramotoSivashinsky {
 public:
  using Complex = std::complex<double>;

  KuramotoSivashinsky(double length, std::size_t points, double step) : L_(length), n_(points), h_(step) {
    if (!(length > 0) || !(step > 0) || !calx::transforms::power_of_two(points) || points < 8)
      throw std::invalid_argument("physis::continuum::KuramotoSivashinsky: a positive length and step, and a power of two ≥ 8 points");
    k_.resize(n_), lin_.resize(n_), g_.resize(n_), E_.resize(n_), E2_.resize(n_), Q_.resize(n_), f1_.resize(n_), f2_.resize(n_), f3_.resize(n_);
    keep_.resize(n_);
    const std::size_t M = 64;
    for (std::size_t q = 0; q < n_; q++) {
      const long long m = q < n_ / 2 ? static_cast<long long>(q) : static_cast<long long>(q) - static_cast<long long>(n_);
      const double k = 2 * std::numbers::pi * static_cast<double>(m) / L_;
      k_[q] = k;
      lin_[q] = k * k - k * k * k * k;
      g_[q] = q == n_ / 2 ? Complex(0, 0) : Complex(0, -0.5 * k);
      keep_[q] = 3 * static_cast<std::size_t>(std::llabs(m)) <= n_ ? 1.0 : 0.0;
      const double hl = h_ * lin_[q];
      E_[q] = std::exp(hl), E2_[q] = std::exp(hl / 2);
      Complex sq = 0, s1 = 0, s2 = 0, s3 = 0;
      for (std::size_t j = 1; j <= M; j++) {
        const Complex r = std::exp(Complex(0, std::numbers::pi * (static_cast<double>(j) - 0.5) / static_cast<double>(M)));
        const Complex z = hl + r, ez = std::exp(z), z3 = z * z * z;
        sq += (std::exp(z / 2.0) - 1.0) / z;
        s1 += (-4.0 - z + ez * (4.0 - 3.0 * z + z * z)) / z3;
        s2 += (2.0 + z + ez * (-2.0 + z)) / z3;
        s3 += (-4.0 - 3.0 * z - z * z + ez * (4.0 - z)) / z3;
      }
      const double Md = static_cast<double>(M);
      Q_[q] = h_ * (sq / Md).real(), f1_[q] = h_ * (s1 / Md).real(), f2_[q] = h_ * (s2 / Md).real(), f3_[q] = h_ * (s3 / Md).real();
    }
  }

  double length() const { return L_; }
  std::size_t points() const { return n_; }
  double step_size() const { return h_; }
  double wavenumber(std::size_t q) const { return k_[q]; }
  static double growth_rate(double k) { return k * k - k * k * k * k; }

  std::vector<Complex> to_spectral(const std::vector<double>& u) const {
    if (u.size() != n_) throw std::invalid_argument("physis::continuum::KuramotoSivashinsky: one value per point");
    return calx::transforms::fft(u);
  }
  std::vector<double> to_physical(std::vector<Complex> v) const {
    calx::transforms::fft(v, true);
    std::vector<double> u(n_);
    for (std::size_t i = 0; i < n_; i++) u[i] = v[i].real();
    return u;
  }

  // One ETDRK4 step on the coefficients.
  void step(std::vector<Complex>& v) const {
    const auto Nv = nonlinear(v);
    std::vector<Complex> a(n_), b(n_), c(n_);
    for (std::size_t q = 0; q < n_; q++) a[q] = E2_[q] * v[q] + Q_[q] * Nv[q];
    const auto Na = nonlinear(a);
    for (std::size_t q = 0; q < n_; q++) b[q] = E2_[q] * v[q] + Q_[q] * Na[q];
    const auto Nb = nonlinear(b);
    for (std::size_t q = 0; q < n_; q++) c[q] = E2_[q] * a[q] + Q_[q] * (2.0 * Nb[q] - Nv[q]);
    const auto Nc = nonlinear(c);
    for (std::size_t q = 0; q < n_; q++) v[q] = E_[q] * v[q] + Nv[q] * f1_[q] + 2.0 * (Na[q] + Nb[q]) * f2_[q] + Nc[q] * f3_[q];
    // The coefficients of a real field are Hermitian, v_{N−q} = conj(v_q); rounding breaks it, and its odd part,
    // which the nonlinear term (reading only the real field) never saturates, would grow at the unstable rates.
    v[0] = v[0].real();
    v[n_ / 2] = 0;
    for (std::size_t q = 1; q < n_ / 2; q++) {
      const Complex a = 0.5 * (v[q] + std::conj(v[n_ - q]));
      v[q] = a, v[n_ - q] = std::conj(a);
    }
  }
  // Steps a physical field for `duration` (a whole number of steps).
  void advance(std::vector<double>& u, double duration) const {
    auto v = to_spectral(u);
    const auto m = static_cast<std::size_t>(std::llround(duration / h_));
    for (std::size_t i = 0; i < m; i++) step(v);
    u = to_physical(std::move(v));
  }

  // ū, E = (1/2L)∫u², and dE/dt = (1/L)∫(u_x² − u_xx²), the integrals spectrally exact on the grid (Parseval).
  double mean(const std::vector<double>& u) const {
    double s = 0;
    for (double x : u) s += x;
    return s / static_cast<double>(n_);
  }
  double energy(const std::vector<double>& u) const {
    double s = 0;
    for (double x : u) s += x * x;
    return 0.5 * s / static_cast<double>(n_);
  }
  double energy_rate(const std::vector<double>& u) const {
    const auto v = to_spectral(u);
    double s = 0;
    const double N2 = static_cast<double>(n_) * static_cast<double>(n_);
    for (std::size_t q = 0; q < n_; q++) s += lin_[q] * std::norm(v[q]) / N2;
    return s;
  }

  // The largest Lyapunov exponent from u0: a transient, then `duration` with renormalisation every `interval`.
  double largest_lyapunov(std::vector<double> u0, double transient, double duration, double interval = 1.0, double size = 1e-7) const {
    advance(u0, transient);
    std::vector<double> w = u0;
    for (std::size_t i = 0; i < n_; i++) w[i] += size * std::sin(2 * std::numbers::pi * (static_cast<double>(i) + 0.3) * 3 / static_cast<double>(n_) + 0.7 * static_cast<double>(i));
    rescale(u0, w, size);
    double sum = 0;
    const auto m = static_cast<std::size_t>(std::llround(duration / interval));
    for (std::size_t j = 0; j < m; j++) {
      advance(u0, interval);
      advance(w, interval);
      sum += std::log(distance(u0, w) / size);
      rescale(u0, w, size);
    }
    return sum / (static_cast<double>(m) * interval);
  }

 private:
  std::vector<Complex> nonlinear(const std::vector<Complex>& v) const {
    std::vector<Complex> w(n_);
    for (std::size_t q = 0; q < n_; q++) w[q] = v[q] * keep_[q];
    calx::transforms::fft(w, true);
    for (auto& x : w) x = Complex(x.real() * x.real(), 0);
    calx::transforms::fft(w);
    for (std::size_t q = 0; q < n_; q++) w[q] *= g_[q] * keep_[q];
    return w;
  }
  double distance(const std::vector<double>& a, const std::vector<double>& b) const {
    double s = 0;
    for (std::size_t i = 0; i < n_; i++) s += (a[i] - b[i]) * (a[i] - b[i]);
    return std::sqrt(s / static_cast<double>(n_));
  }
  void rescale(const std::vector<double>& a, std::vector<double>& b, double size) const {
    const double d = distance(a, b);
    for (std::size_t i = 0; i < n_; i++) b[i] = a[i] + (b[i] - a[i]) * size / d;
  }

  double L_;
  std::size_t n_;
  double h_;
  std::vector<double> k_, lin_, E_, E2_, Q_, f1_, f2_, f3_, keep_;
  std::vector<Complex> g_;
};

}  // namespace physis::continuum
