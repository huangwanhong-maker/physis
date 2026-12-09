// Scalar diffraction of monochromatic fields, thin lenses and the 4f system, and the nonlinear Schrödinger equation
// of pulses in a fibre, by Fourier methods.
//
// Fields. A field in one transverse dimension (a field invariant along y) is sampled on x_j = (j − n/2) dx,
// j = 0 … n − 1, n even; in two, on x_i = (i − n_x/2) dx, y_j = (j − n_y/2) dy, row-major with rows of constant y.
// The window is periodic: what leaves one side enters the other, so it must be wide enough for the field's spread
// (the caller's choice, which the checks show). Lengths in metres; the wavelength is in the medium.
//
// Propagation over z (Goodman 2005, Introduction to Fourier Optics, 3rd ed., §3.10 and §4.2).
// - The angular spectrum: each plane wave of transverse wavenumber (k_x, k_y) is advanced by e^{i k_z z},
//   k_z = √(k² − k_x² − k_y²), and decays as e^{−|k_z| z} where k_x² + k_y² > k² (evanescent). Exact for the
//   Helmholtz equation, for the band-limited field the samples represent. Energy (Σ|u|² dx) is conserved to
//   rounding when no component is evanescent.
// - Fresnel's transfer function e^{ikz} e^{−iπλz(f_x² + f_y²)}: the paraxial approximation, whose phase differs
//   from the angular spectrum's by at most (πz/4λ) ρ⁴/(1 − ρ²) for components at ρ = λ|f| (the bound is the
//   monograph's ch32, a geometric majorant of the series of √(1 − ρ²); checked).
// - The far field (Fraunhofer) as the aperture's transform at q = k sin θ, by exact integrals over the cells of the
//   sampled aperture, so that a slit of whole cells gives a sinc exactly.
// - A thin lens of focal length f multiplies by e^{−ik(x² + y²)/(2f)} (paraxial). The field in the back focal plane of
//   a lens is the transform of that in the front focal plane, U_f(u) = (iλf)^{−1/2} ∫ U(x) e^{−2πi x u/(λf)} dx in one
//   dimension and (iλf)^{−1} ∬ in two (Goodman §5.2), sampled on du = λf/(n dx), which makes it a centred discrete
//   transform; two such planes make the 4f system, which images U(x) to −i U(−x) in one dimension and −U(−x, −y) in
//   two, a pupil function on the Fourier plane between them filtering the image.
//
// Pulses (Agrawal 2013, Nonlinear Fiber Optics, 5th ed., ch. 2–5). The envelope A(z, T) in a fibre of group-velocity
// dispersion β₂ (s²/m) and nonlinearity γ (1/(W m)) obeys ∂A/∂z = −i(β₂/2) ∂²A/∂T² + iγ|A|²A, loss left out. It is
// stepped by the symmetric split step (half a step of dispersion in the Fourier domain, a full step of the Kerr phase
// e^{iγ|A|²dz}, half a step of dispersion), of second order in dz and exactly unitary, so that Σ|A|² is conserved to
// rounding. Its fundamental soliton, √P₀ sech(T/T₀) e^{iγP₀z/2} with P₀ = |β₂|/(γT₀²) for β₂ < 0, and the broadening
// of a Gaussian pulse by dispersion alone, T₀ √(1 + (z/L_D)²) with L_D = T₀²/|β₂|, are checked.
//
// Limits: scalar fields (no polarisation, no vector E_z), one wavelength at a time (an incoherent or broadband field
// is a sum of intensities over wavelengths or realisations, the caller's); thin elements; periodic windows; no
// loss, Raman or self-steepening in the fibre.
//
// Checks: tests/check_propagation.cpp.
#pragma once

#include <cmath>
#include <complex>
#include <cstddef>
#include <functional>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/transforms/fft.hpp>

namespace physis::optics {

using Field = std::vector<std::complex<double>>;

// Spatial frequencies (cycles per metre) of n samples spaced dx, in the order of the discrete transform.
inline std::vector<double> transform_frequencies(std::size_t n, double dx) {
  std::vector<double> f(n);
  const double df = 1 / (static_cast<double>(n) * dx);
  for (std::size_t k = 0; k < n; k++) f[k] = (k < (n + 1) / 2 ? static_cast<double>(k) : static_cast<double>(k) - static_cast<double>(n)) * df;
  return f;
}
// The positions x_j = (j − n/2) dx.
inline std::vector<double> positions(std::size_t n, double dx) {
  std::vector<double> x(n);
  for (std::size_t j = 0; j < n; j++) x[j] = (static_cast<double>(j) - static_cast<double>(n / 2)) * dx;
  return x;
}

namespace propagation_detail {
inline void require_even(std::size_t n, const char* who) {
  if (n < 2 || n % 2) throw std::invalid_argument(who);
}
// The transform of a two-dimensional array, rows then columns.
inline void fft2(Field& u, std::size_t nx, std::size_t ny, bool inverse) {
  Field row(nx), col(ny);
  for (std::size_t j = 0; j < ny; j++) {
    for (std::size_t i = 0; i < nx; i++) row[i] = u[j * nx + i];
    calx::transforms::fft(row, inverse);
    for (std::size_t i = 0; i < nx; i++) u[j * nx + i] = row[i];
  }
  for (std::size_t i = 0; i < nx; i++) {
    for (std::size_t j = 0; j < ny; j++) col[j] = u[j * nx + i];
    calx::transforms::fft(col, inverse);
    for (std::size_t j = 0; j < ny; j++) u[j * nx + i] = col[j];
  }
}
// k_z for a transverse wavenumber squared; imaginary (decay) where evanescent.
inline std::complex<double> kz(double k, double kt2) {
  const double d = k * k - kt2;
  return d >= 0 ? std::complex<double>(std::sqrt(d), 0) : std::complex<double>(0, std::sqrt(-d));
}
// Rotation by n/2: between centred order and the transform's order (n even).
inline void half_rotate(Field& u) {
  const std::size_t h = u.size() / 2;
  for (std::size_t j = 0; j < h; j++) std::swap(u[j], u[j + h]);
}
inline void half_rotate2(Field& u, std::size_t nx, std::size_t ny) {
  Field v(u.size());
  for (std::size_t j = 0; j < ny; j++)
    for (std::size_t i = 0; i < nx; i++) v[((j + ny / 2) % ny) * nx + (i + nx / 2) % nx] = u[j * nx + i];
  u.swap(v);
}
}  // namespace propagation_detail

// --- One transverse dimension ---

// The angular spectrum over z, in a medium where the wavelength is `wavelength`.
inline Field angular_spectrum(Field u, double dx, double wavelength, double z) {
  propagation_detail::require_even(u.size(), "physis::optics::angular_spectrum: an even number of samples");
  const double k = 2 * std::numbers::pi / wavelength;
  const auto f = transform_frequencies(u.size(), dx);
  calx::transforms::fft(u);
  for (std::size_t j = 0; j < u.size(); j++) {
    const double kx = 2 * std::numbers::pi * f[j];
    u[j] *= std::exp(std::complex<double>(0, 1) * propagation_detail::kz(k, kx * kx) * z);
  }
  calx::transforms::fft(u, true);
  return u;
}
// Fresnel's transfer function over z.
inline Field fresnel(Field u, double dx, double wavelength, double z) {
  propagation_detail::require_even(u.size(), "physis::optics::fresnel: an even number of samples");
  const double k = 2 * std::numbers::pi / wavelength;
  const auto f = transform_frequencies(u.size(), dx);
  calx::transforms::fft(u);
  for (std::size_t j = 0; j < u.size(); j++) u[j] *= std::polar(1.0, k * z - std::numbers::pi * wavelength * z * f[j] * f[j]);
  calx::transforms::fft(u, true);
  return u;
}
// The phase difference between the angular spectrum's and Fresnel's transfer functions at ρ = λ|f| < 1, and its bound.
inline double fresnel_phase_error(double rho, double wavelength, double z) {
  return 2 * std::numbers::pi * z / wavelength * (1 - 0.5 * rho * rho - std::sqrt(1 - rho * rho));
}
inline double fresnel_phase_bound(double rho, double wavelength, double z) {
  return std::numbers::pi * z / (4 * wavelength) * std::pow(rho, 4) / (1 - rho * rho);
}
// A thin lens of focal length f (paraxial).
inline Field thin_lens(Field u, double dx, double wavelength, double focal_length) {
  const double k = 2 * std::numbers::pi / wavelength;
  const auto x = positions(u.size(), dx);
  for (std::size_t j = 0; j < u.size(); j++) u[j] *= std::polar(1.0, -k * x[j] * x[j] / (2 * focal_length));
  return u;
}
// The field in the back focal plane of a lens, from that in the front focal plane; sampled on du = λf/(n dx).
inline Field fourier_plane(Field u, double dx, double wavelength, double focal_length) {
  propagation_detail::require_even(u.size(), "physis::optics::fourier_plane: an even number of samples");
  propagation_detail::half_rotate(u);
  calx::transforms::fft(u);
  propagation_detail::half_rotate(u);
  const std::complex<double> scale = dx / std::sqrt(std::complex<double>(0, wavelength * focal_length));
  for (auto& v : u) v *= scale;
  return u;
}
inline double fourier_plane_spacing(std::size_t n, double dx, double wavelength, double focal_length) { return wavelength * focal_length / (static_cast<double>(n) * dx); }
// The 4f system: transform, multiply by the pupil (a function of the Fourier-plane coordinate u, m), transform.
inline Field four_f(const Field& u, double dx, double wavelength, double focal_length, const std::function<std::complex<double>(double)>& pupil) {
  Field g = fourier_plane(u, dx, wavelength, focal_length);
  const double du = fourier_plane_spacing(u.size(), dx, wavelength, focal_length);
  const auto uu = positions(u.size(), du);
  for (std::size_t j = 0; j < g.size(); j++) g[j] *= pupil(uu[j]);
  return fourier_plane(g, du, wavelength, focal_length);
}
// ∫ u(x) e^{−iqx} dx over the cells [x_j − dx/2, x_j + dx/2] of a piecewise-constant aperture: its far field at q = k sin θ.
inline std::complex<double> far_field(const Field& u, double dx, double q) {
  const auto x = positions(u.size(), dx);
  const double h = 0.5 * q * dx, cell = h == 0 ? dx : dx * std::sin(h) / h;
  std::complex<double> s = 0;
  for (std::size_t j = 0; j < u.size(); j++) s += u[j] * std::polar(1.0, -q * x[j]);
  return s * cell;
}
// Σ |u|² dx.
inline double power(const Field& u, double dx) {
  double s = 0;
  for (const auto& v : u) s += std::norm(v);
  return s * dx;
}
// The intensity-weighted variance of x about its centroid.
inline double second_moment(const Field& u, double dx) {
  const auto x = positions(u.size(), dx);
  double w = 0, m1 = 0, m2 = 0;
  for (std::size_t j = 0; j < u.size(); j++) {
    const double p = std::norm(u[j]);
    w += p, m1 += p * x[j], m2 += p * x[j] * x[j];
  }
  m1 /= w;
  return m2 / w - m1 * m1;
}

// --- Two transverse dimensions ---

struct Grid2 {
  std::size_t nx = 0, ny = 0;
  double dx = 0, dy = 0;
};

inline Field angular_spectrum(Field u, const Grid2& g, double wavelength, double z) {
  propagation_detail::require_even(g.nx, "physis::optics::angular_spectrum: even sizes");
  propagation_detail::require_even(g.ny, "physis::optics::angular_spectrum: even sizes");
  if (u.size() != g.nx * g.ny) throw std::invalid_argument("physis::optics::angular_spectrum: the field's size");
  const double k = 2 * std::numbers::pi / wavelength;
  const auto fx = transform_frequencies(g.nx, g.dx), fy = transform_frequencies(g.ny, g.dy);
  propagation_detail::fft2(u, g.nx, g.ny, false);
  for (std::size_t j = 0; j < g.ny; j++)
    for (std::size_t i = 0; i < g.nx; i++) {
      const double kx = 2 * std::numbers::pi * fx[i], ky = 2 * std::numbers::pi * fy[j];
      u[j * g.nx + i] *= std::exp(std::complex<double>(0, 1) * propagation_detail::kz(k, kx * kx + ky * ky) * z);
    }
  propagation_detail::fft2(u, g.nx, g.ny, true);
  return u;
}
inline Field thin_lens(Field u, const Grid2& g, double wavelength, double focal_length) {
  const double k = 2 * std::numbers::pi / wavelength;
  const auto x = positions(g.nx, g.dx), y = positions(g.ny, g.dy);
  for (std::size_t j = 0; j < g.ny; j++)
    for (std::size_t i = 0; i < g.nx; i++) u[j * g.nx + i] *= std::polar(1.0, -k * (x[i] * x[i] + y[j] * y[j]) / (2 * focal_length));
  return u;
}
// The back focal plane in two dimensions, sampled on du = λf/(n_x dx), dv = λf/(n_y dy).
inline Field fourier_plane(Field u, const Grid2& g, double wavelength, double focal_length) {
  propagation_detail::require_even(g.nx, "physis::optics::fourier_plane: even sizes");
  propagation_detail::require_even(g.ny, "physis::optics::fourier_plane: even sizes");
  propagation_detail::half_rotate2(u, g.nx, g.ny);
  propagation_detail::fft2(u, g.nx, g.ny, false);
  propagation_detail::half_rotate2(u, g.nx, g.ny);
  const std::complex<double> scale = g.dx * g.dy / std::complex<double>(0, wavelength * focal_length);
  for (auto& v : u) v *= scale;
  return u;
}
inline Grid2 fourier_plane_grid(const Grid2& g, double wavelength, double focal_length) {
  return {g.nx, g.ny, wavelength * focal_length / (static_cast<double>(g.nx) * g.dx), wavelength * focal_length / (static_cast<double>(g.ny) * g.dy)};
}
// The 4f system in two dimensions, the pupil a function of the Fourier-plane coordinates (u, v).
inline Field four_f(const Field& u, const Grid2& g, double wavelength, double focal_length, const std::function<std::complex<double>(double, double)>& pupil) {
  Field h = fourier_plane(u, g, wavelength, focal_length);
  const Grid2 gf = fourier_plane_grid(g, wavelength, focal_length);
  const auto uu = positions(gf.nx, gf.dx), vv = positions(gf.ny, gf.dy);
  for (std::size_t j = 0; j < gf.ny; j++)
    for (std::size_t i = 0; i < gf.nx; i++) h[j * gf.nx + i] *= pupil(uu[i], vv[j]);
  return fourier_plane(h, gf, wavelength, focal_length);
}
inline double power(const Field& u, const Grid2& g) {
  double s = 0;
  for (const auto& v : u) s += std::norm(v);
  return s * g.dx * g.dy;
}

// --- Pulses in a fibre ---

struct Fibre {
  double beta2 = 0;  // s²/m: group-velocity dispersion (negative: anomalous)
  double gamma = 0;  // 1/(W m): Kerr nonlinearity
};

// Advances the envelope A (sampled at spacing dt, √W) by `steps` symmetric split steps of length dz.
inline void split_step(Field& a, double dt, const Fibre& fibre, double dz, std::size_t steps) {
  const std::size_t n = a.size();
  const auto f = transform_frequencies(n, dt);
  Field half(n);
  for (std::size_t j = 0; j < n; j++) {
    const double w = 2 * std::numbers::pi * f[j];
    half[j] = std::polar(1.0, 0.5 * fibre.beta2 * w * w * 0.5 * dz);
  }
  calx::transforms::fft(a);
  for (std::size_t s = 0; s < steps; s++) {
    for (std::size_t j = 0; j < n; j++) a[j] *= half[j];
    calx::transforms::fft(a, true);
    for (auto& v : a) v *= std::polar(1.0, fibre.gamma * std::norm(v) * dz);
    calx::transforms::fft(a);
    for (std::size_t j = 0; j < n; j++) a[j] *= half[j];
  }
  calx::transforms::fft(a, true);
}
// The fundamental soliton's peak power for a width T₀ (β₂ < 0).
inline double soliton_peak_power(const Fibre& fibre, double t0) { return std::fabs(fibre.beta2) / (fibre.gamma * t0 * t0); }

}  // namespace physis::optics
