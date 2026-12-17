// The gravitational waves of two bodies that circle closer and closer (Peters and Mathews 1963, Phys. Rev. 131, 435; Blanchet 2014, Living Rev.
// Relativ. 17, 2; Buonanno et al. 2009, PRD 80, 084043).
//
// Masses are given as Gm/c³, seconds, for which the Sun is 4.925 μs; M their sum, η = m₁m₂/M², and 𝓜 = η^{3/5}M the chirp mass, which alone
// rules the early inspiral. Two bodies on a circle turning f/2 times a second send waves of frequency f and, seen from above at the distance d (in
// light-seconds), of height
//
//   h₊ = h_× = (4/d) 𝓜^{5/3} (πf)^{2/3},  ḟ = (96/5) π^{8/3} 𝓜^{5/3} f^{11/3},  t = (5/256) 𝓜^{−5/3} (πf)^{−8/3} to the end,    (1)
//
// times (1 + cos²ι)/2 and cos ι seen from the side ι. On an ellipse the power goes into all harmonics n of the orbit with the shares
// g(n, e)/F(e) of Peters and Mathews' equation 20, F = (1 + 73e²/24 + 37e⁴/96)(1 − e²)^{−7/2}.
//
// The phase. Energy lost to the waves fixes Ω(t); in frequency, by stationary phase, h̃ = A f^{−7/6} e^{−iψ} with A = √(5/24) π^{−2/3} 𝓜^{5/6}/d seen
// from above, and
//
//   ψ = 2πf t_c − φ_c − π/4 + 3/(128ηv⁵) Σ_k ψ_k v^k,  v = (πMf)^{1/3},                                         (2)
//
// to v⁷ (Buonanno et al., eq. 3.18), with the spins along the orbit's axis to v⁴ (Poisson and Will 1995; Mikóczi et al. 2005) and the tides the two
// bodies raise on one another at v¹⁰, −(39/2) Λ̃ (Flanagan and Hinderer 2008). It is good while v is small, to the last stable circle at
// v = 6^{−1/2}; nearer, the waves want numerical relativity.
//
// Checks: tests/check_inspiral.cpp.

#pragma once

#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include <calx/special_functions/bessel.hpp>
#include <calx/quadrature/gauss_kronrod.hpp>

namespace physis::gravitation {

inline double symmetric_ratio(double m1, double m2) { return m1 * m2 / ((m1 + m2) * (m1 + m2)); }
inline double chirp_mass(double m1, double m2) { return std::pow(m1 * m2, 0.6) / std::pow(m1 + m2, 0.2); }

inline double circular_strain(double chirp, double f, double distance) { return 4 / distance * std::pow(chirp, 5.0 / 3) * std::pow(std::numbers::pi * f, 2.0 / 3); }
inline double frequency_drift(double chirp, double f) { return 96.0 / 5 * std::pow(std::numbers::pi, 8.0 / 3) * std::pow(chirp, 5.0 / 3) * std::pow(f, 11.0 / 3); }
inline double time_to_merger(double chirp, double f) { return 5.0 / 256 * std::pow(chirp, -5.0 / 3) * std::pow(std::numbers::pi * f, -8.0 / 3); }

inline double eccentric_enhancement(double e) { const double q = e * e; return (1 + 73.0 / 24 * q + 37.0 / 96 * q * q) / std::pow(1 - q, 3.5); }
// g(n, e): the n-th harmonic's power over a circle's all.
inline double harmonic_power(int n, double e) {
  if (n < 1 || !(e >= 0 && e < 1)) throw std::domain_error("harmonic_power: n ≥ 1 and 0 ≤ e < 1");
  if (e == 0) return n == 2 ? 1 : 0;
  const double x = n * e, q = 1 - e * e;
  const auto J = [&](int k) { return k < 0 ? (k % 2 ? -1 : 1) * calx::special_functions::bessel_j(-k, x) : calx::special_functions::bessel_j(k, x); };
  const double a = J(n - 2) - 2 * e * J(n - 1) + 2.0 / n * J(n) + 2 * e * J(n + 1) - J(n + 2), b = J(n - 2) - 2 * J(n) + J(n + 2), c = J(n);
  return std::pow(static_cast<double>(n), 4) / 32 * (a * a + q * b * b + 4.0 / (3.0 * n * n) * c * c);
}
// The time left to an orbit of semi-major axis a (light-seconds) and eccentricity e, by Peters' integral along a(e).
inline double orbit_lifetime(double m1, double m2, double a, double e) {
  const double beta = 64.0 / 5 * m1 * m2 * (m1 + m2), circle = a * a * a * a / (4 * beta);
  if (e < 1e-8) return circle;
  const auto shape = [](double x) { return std::pow(x, 12.0 / 19) / (1 - x * x) * std::pow(1 + 121.0 / 304 * x * x, 870.0 / 2299); };
  const double c0 = a / shape(e);
  // with x = e s^{19/48}: the integrand x^{29/19} is smooth at nought
  const double I = calx::quadrature::integrate([&](double s) {
    const double p = 19.0 / 48, x = e * std::pow(s, p);
    return std::pow(e, 48.0 / 19) * p * std::pow(1 + 121.0 / 304 * x * x, 1181.0 / 2299) / std::pow(1 - x * x, 1.5);
  }, 0, 1, 0, 1e-12).value;
  return 12.0 / 19 * c0 * c0 * c0 * c0 / beta * I;
}

struct BinaryWaves {       // of (2); masses in seconds, spins along the axis over m², −1 to 1
  double m1 = 0, m2 = 0, spin1 = 0, spin2 = 0, tides = 0;  // tides: Λ̃
  double total() const { return m1 + m2; }
  double ratio() const { return symmetric_ratio(m1, m2); }
  double chirp() const { return chirp_mass(m1, m2); }
  double speed(double f) const { return std::cbrt(std::numbers::pi * total() * f); }
  double last_stable_frequency() const { return 1 / (std::pow(6, 1.5) * std::numbers::pi * total()); }
  // ψ_k, k = 0 … 7; the logarithms' parts apart, multiplying ln v
  struct Series { std::array<double, 8> plain{}, log{}; };
  Series series() const {
    using std::numbers::pi;
    const double n = ratio(), n2 = n * n, a = m1 / total(), b = m2 / total();
    const double so = 4 * ((113.0 / 12 * a * a + 25.0 / 4 * n) * spin1 + (113.0 / 12 * b * b + 25.0 / 4 * n) * spin2);
    const double ss = -10 * (79.0 / 8 * n * spin1 * spin2 + 81.0 / 16 * (a * a * spin1 * spin1 + b * b * spin2 * spin2));
    Series s;
    s.plain = {1, 0, 3715.0 / 756 + 55.0 / 9 * n, -16 * pi + so, 15293365.0 / 508032 + 27145.0 / 504 * n + 3085.0 / 72 * n2 + ss, pi * (38645.0 / 756 - 65.0 / 9 * n),
               11583231236531.0 / 4694215680 - 640.0 / 3 * pi * pi - 6848.0 / 21 * (std::numbers::egamma + std::log(4)) + (-15737765635.0 / 3048192 + 2255.0 / 12 * pi * pi) * n + 76055.0 / 1728 * n2 - 127825.0 / 1296 * n2 * n,
               pi * (77096675.0 / 254016 + 378515.0 / 1512 * n - 74045.0 / 756 * n2)};
    s.log = {0, 0, 0, 0, 0, 3 * pi * (38645.0 / 756 - 65.0 / 9 * n), -6848.0 / 21, 0};
    return s;
  }
  // ψ without t_c, φ_c and π/4, to the power `order` of v
  double phase(double f, int order = 7) const {
    const Series s = series();
    const double v = speed(f), l = std::log(v);
    double sum = 0, p = 1;
    for (int k = 0; k <= order && k < 8; k++, p *= v) sum += (s.plain[static_cast<std::size_t>(k)] + s.log[static_cast<std::size_t>(k)] * l) * p;
    if (tides != 0) sum -= 39.0 / 2 * tides * std::pow(v, 10);
    return 3 / (128 * ratio() * std::pow(v, 5)) * sum;
  }
  // |h̃| seen from above, for a distance in light-seconds: 1/Hz
  double height(double f, double distance) const { return std::sqrt(5.0 / 24) * std::pow(std::numbers::pi, -2.0 / 3) * std::pow(chirp(), 5.0 / 6) * std::pow(f, -7.0 / 6) / distance; }
};

// Λ̃ of two bodies of deformabilities Λ₁, Λ₂ (Wade et al. 2014, PRD 89, 103012, eq. 5); for equal bodies Λ itself.
inline double combined_tides(double m1, double m2, double l1, double l2) {
  const double M = m1 + m2;
  return 16.0 / 13 * ((m1 + 12 * m2) * std::pow(m1, 4) * l1 + (m2 + 12 * m1) * std::pow(m2, 4) * l2) / std::pow(M, 5);
}

}  // namespace physis::gravitation
