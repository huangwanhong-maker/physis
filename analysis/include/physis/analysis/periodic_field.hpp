// Fields that repeat in a cube: drawn from a spectrum, measured, and points spread onto them and read back (Hockney and
// Eastwood 1988, Computer Simulation Using Particles, ch. 5; Jing 2005, ApJ 620, 559; Sefusatti et al. 2016, MNRAS 460, 3624).
//
// A cube of side L holds n³ cells, its wavevectors k = 2πm/L. With δ_k = Σ_x δ(x) e^{−ik·x} (calx's convention), a field of
// spectrum P(k), ⟨δδ⟩ = ∫ P e^{ik·r} d³k/(2π)³, has
//
//   ⟨|δ_k|²⟩ = P(k) N²/L³, N = n³.                                                                  (1)
//
// A Gaussian field is white noise in the cells, drawn by the cell's row so that it is the same on any number of threads,
// coloured by √(P N/L³). `paired` noise has the modulus of its mean at every wavevector, which takes the cosmic variance out of its
// spectrum (Angulo and Pontzen 2016, MNRAS 462, L1); then the field is not Gaussian.
//
// Points are spread over p³ cells, p = 1 the nearest, 2 a cloud in cells, 3 a triangle's, which multiplies δ_k by
// W = Π [sin(k_iL/2n)/(k_iL/2n)]^p; the measurement divides it out, and takes the points' own noise L³/N_p away if asked. What is
// finer than the cells folds back near the last wavenumber πn/L, and is not removed: trust k below half of it.
//
// Units: any one length.
//
// Checks: tests/check_periodic_field.cpp.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/random/stream.hpp>
#include <calx/scheduler/parallel_for.hpp>
#include <calx/transforms/fft_nd.hpp>

namespace physis::analysis {

using Point3 = std::array<double, 3>;
using Coefficients = std::vector<std::complex<double>>;

struct PeriodicCube {
  std::size_t n = 0;   // cells on a side, even
  double length = 0;
  std::size_t cells() const { return n * n * n; }
  std::size_t half() const { return n / 2 + 1; }
  double fundamental() const { return 2 * std::numbers::pi / length; }
  double last() const { return std::numbers::pi * static_cast<double>(n) / length; }
  double cell() const { return length / static_cast<double>(n); }
  double volume() const { return length * length * length; }
  std::vector<std::size_t> shape() const { return {n, n, n}; }
  // the wavenumber of index i along an axis; the highest is taken as zero where a derivative is asked
  double wave(std::size_t i, bool derivative = false) const {
    if (derivative && 2 * i == n) return 0;
    const double m = static_cast<double>(i);
    return fundamental() * (2 * i > n ? m - static_cast<double>(n) : m);
  }
};

// f(i, j, l, index) for every coefficient of the half that is kept, on the pool's threads; each l < n/2 + 1.
template <class F>
void each_wave(const PeriodicCube& c, calx::scheduler::ThreadPool& pool, F&& f) {
  calx::scheduler::parallel_for(pool, c.n, 1, [&](std::size_t a, std::size_t b, std::size_t) {
    for (std::size_t i = a; i < b; i++)
      for (std::size_t j = 0; j < c.n; j++)
        for (std::size_t l = 0; l < c.half(); l++) f(i, j, l, (i * c.n + j) * c.half() + l);
  });
}

inline Coefficients gaussian_waves(const PeriodicCube& c, const std::function<double(double)>& spectrum, std::uint64_t seed, calx::scheduler::ThreadPool& pool, bool paired = false) {
  if (c.n == 0 || c.n % 2) throw std::invalid_argument("gaussian_waves: an even number of cells");
  std::vector<double> x(c.cells());
  calx::scheduler::parallel_for(pool, c.n * c.n, 64, [&](std::size_t a, std::size_t b, std::size_t) {
    for (std::size_t r = a; r < b; r++) { calx::random::Stream z(seed, static_cast<std::uint32_t>(r), 0, 0x6f); for (std::size_t l = 0; l < c.n; l++) x[r * c.n + l] = z.normal(); }
  });
  Coefficients d = calx::transforms::real_to_half(x, c.shape(), &pool);
  const double per = static_cast<double>(c.cells()) / c.volume(), white = std::sqrt(static_cast<double>(c.cells()));
  each_wave(c, pool, [&](std::size_t i, std::size_t j, std::size_t l, std::size_t at) {
    const double k = std::hypot(c.wave(i), c.wave(j), c.wave(l));
    if (k == 0) { d[at] = 0; return; }
    if (paired) { const double m = std::abs(d[at]); if (m > 0) d[at] *= white / m; }
    d[at] *= std::sqrt(std::max(0.0, spectrum(k)) * per);
  });
  return d;
}
inline std::vector<double> field_of(Coefficients d, const PeriodicCube& c, calx::scheduler::ThreadPool& pool) { return calx::transforms::half_to_real(std::move(d), c.shape(), &pool); }
inline Coefficients waves_of(const std::vector<double>& x, const PeriodicCube& c, calx::scheduler::ThreadPool& pool) { return calx::transforms::real_to_half(x, c.shape(), &pool); }

namespace detail {
// The cells a point touches along one axis, and their shares.
template <int P>
inline void shares(double u, std::size_t n, std::array<std::size_t, P>& cell, std::array<double, P>& w) {
  const double m = static_cast<double>(n);
  u -= std::floor(u / m) * m;
  if constexpr (P == 2) {
    const double f = std::floor(u), d = u - f;
    const std::size_t i = static_cast<std::size_t>(f) % n;
    cell = {i, (i + 1) % n};
    w = {1 - d, d};
  } else {
    const double f = std::floor(u + 0.5), d = u - f;
    const std::size_t i = static_cast<std::size_t>(f) % n;
    if constexpr (P == 1) { cell = {i}; w = {1}; }
    else { cell = {(i + n - 1) % n, i, (i + 1) % n}; w = {0.5 * (0.5 - d) * (0.5 - d), 0.75 - d * d, 0.5 * (0.5 + d) * (0.5 + d)}; }
  }
}
template <int P>
inline void spread(const std::vector<Point3>& x, const PeriodicCube& c, std::vector<double>& out) {
  const double to = 1 / c.cell();
  std::array<std::size_t, P> i, j, l;
  std::array<double, P> a, b, d;
  for (const Point3& p : x) {
    shares<P>(p[0] * to, c.n, i, a); shares<P>(p[1] * to, c.n, j, b); shares<P>(p[2] * to, c.n, l, d);
    for (int q = 0; q < P; q++) for (int r = 0; r < P; r++) for (int s = 0; s < P; s++) out[(i[q] * c.n + j[r]) * c.n + l[s]] += a[q] * b[r] * d[s];
  }
}
template <int P>
inline double read(const std::vector<double>& f, const Point3& p, const PeriodicCube& c) {
  const double to = 1 / c.cell();
  std::array<std::size_t, P> i, j, l;
  std::array<double, P> a, b, d;
  shares<P>(p[0] * to, c.n, i, a); shares<P>(p[1] * to, c.n, j, b); shares<P>(p[2] * to, c.n, l, d);
  double v = 0;
  for (int q = 0; q < P; q++) for (int r = 0; r < P; r++) for (int s = 0; s < P; s++) v += a[q] * b[r] * d[s] * f[(i[q] * c.n + j[r]) * c.n + l[s]];
  return v;
}
}  // namespace detail

// The density contrast of points, spread to the order p = 1, 2 or 3.
inline std::vector<double> density_contrast(const std::vector<Point3>& points, const PeriodicCube& c, int order = 2) {
  if (points.empty() || order < 1 || order > 3) throw std::invalid_argument("density_contrast: points, and an order of 1 to 3");
  std::vector<double> d(c.cells(), 0.0);
  order == 1 ? detail::spread<1>(points, c, d) : order == 2 ? detail::spread<2>(points, c, d) : detail::spread<3>(points, c, d);
  const double to = static_cast<double>(c.cells()) / static_cast<double>(points.size());
  for (double& v : d) v = v * to - 1;
  return d;
}
// A field read at a point with the same shares; a cell's value stands at its corner i L/n.
inline double read_field(const std::vector<double>& f, const Point3& p, const PeriodicCube& c, int order = 2) {
  return order == 1 ? detail::read<1>(f, p, c) : order == 2 ? detail::read<2>(f, p, c) : detail::read<3>(f, p, c);
}
// W along one axis for order one.
inline double cell_window(double k, const PeriodicCube& c) { const double x = 0.5 * k * c.cell(); return std::fabs(x) < 1e-8 ? 1 : std::sin(x) / x; }

struct MeasuredSpectrum {
  std::vector<double> k, power;         // the mean wavenumber and spectrum of each shell
  std::vector<std::size_t> waves;       // how many real numbers it rests on; its relative scatter is √(2/waves)
};
// The mean over shells one `width` (in fundamentals) wide. `order` > 0 divides the spreading's W² out, `points` > 0 takes their noise away.
inline MeasuredSpectrum measure_spectrum(const Coefficients& d, const PeriodicCube& c, int order = 0, std::size_t points = 0, double width = 1) {
  const std::size_t shells = static_cast<std::size_t>(static_cast<double>(c.n) / 2 / width);
  std::vector<double> sum(shells, 0.0), ks(shells, 0.0);
  std::vector<std::size_t> count(shells, 0);
  std::vector<double> w(c.n);
  for (std::size_t i = 0; i < c.n; i++) w[i] = std::pow(cell_window(c.wave(i), c), order);
  for (std::size_t i = 0; i < c.n; i++)
    for (std::size_t j = 0; j < c.n; j++)
      for (std::size_t l = 0; l < c.half(); l++) {
        const double k = std::hypot(c.wave(i), c.wave(j), c.wave(l)), s = k / c.fundamental() / width - 0.5 / width;
        if (k == 0 || s < 0 || s >= static_cast<double>(shells)) continue;
        const std::size_t at = static_cast<std::size_t>(s), twice = l == 0 || 2 * l == c.n ? 1 : 2;
        const double ww = w[i] * w[j] * w[l];
        sum[at] += static_cast<double>(twice) * std::norm(d[(i * c.n + j) * c.half() + l]) / (ww * ww);
        ks[at] += static_cast<double>(twice) * k;
        count[at] += twice;
      }
  MeasuredSpectrum m;
  const double N = static_cast<double>(c.cells()), to = c.volume() / (N * N), noise = points ? c.volume() / static_cast<double>(points) : 0;
  for (std::size_t s = 0; s < shells; s++) {
    if (!count[s]) continue;
    m.k.push_back(ks[s] / static_cast<double>(count[s]));
    m.power.push_back(sum[s] / static_cast<double>(count[s]) * to - noise);
    m.waves.push_back(count[s]);
  }
  return m;
}

}  // namespace physis::analysis
