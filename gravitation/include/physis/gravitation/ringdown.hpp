// How a black hole rings: the complex frequencies of its own waves (Leaver 1985, Proc. R. Soc. Lond. A 402, 285; Berti, Cardoso and Starinets 2009,
// CQG 26, 163001).
//
// A small wave of spin weight s about a Kerr hole, e^{−iωt + imφ} S(θ) R(r), that only enters the hole and only leaves for infinity exists at
// discrete ω alone. Leaver writes S and R as series whose coefficients obey αₙaₙ₊₁ + βₙaₙ + γₙaₙ₋₁ = 0, and they converge only if
//
//   0 = β₀ − α₀γ₁/(β₁ − α₁γ₂/(β₂ − …)),                                                                          (1)
//
// once for the angle, which fixes the constant A(aω), and once for the radius, which fixes ω. For the overtone n the fraction is
// turned over at its n-th term, where that root is the stable one. The tail is ended by its own limit (Nollert 1993). Both are solved together by
// Newton's method on ω, from the hole without spin, whose start is the expansion in 1/(ℓ + ½) of Dolan and Ottewill (2009, CQG 26, 225003), and
// carried in small steps of the spin.
//
// Mω is given, for M in seconds (GM/c³): the waves' frequency is Re ω/2π, and they fade by e in 1/|Im ω|.
//
// Checks: tests/check_ringdown.cpp.

#pragma once

#include <cmath>
#include <complex>
#include <cstdlib>
#include <stdexcept>

namespace physis::gravitation {

struct RingingMode {
  std::complex<double> omega;     // Mω
  std::complex<double> constant;  // Leaver's A
  double quality() const { return omega.real() / (2 * std::fabs(omega.imag())); }
};

namespace detail {
using Complex = std::complex<double>;

// (1) turned over at n; alpha, beta, gamma of an index.
template <class A, class B, class G>
Complex leaver_fraction(int n, A&& alpha, B&& beta, G&& gamma, int terms, Complex tail = 0) {
  Complex down = 0;  // γ_{n}α_{n−1}/(β_{n−1} − …)
  for (int i = 0; i < n; i++) down = alpha(i) * gamma(i + 1) / (beta(i) - down);
  Complex up = tail;
  for (int i = terms; i > n; i--) up = alpha(i - 1) * gamma(i) / (beta(i) - up);
  return beta(n) - down - up;
}
}  // namespace detail

// The mode (ℓ, m, n) of weight s, for a hole of spin a = J/M² with |a| < 1; s = −2 for gravitational waves.
inline RingingMode ringing_mode(int l, int m, int n, double spin, int s = -2) {
  using detail::Complex;
  if (l < std::abs(s) || std::abs(m) > l || n < 0 || !(std::fabs(spin) < 1)) throw std::domain_error("ringing_mode: ℓ ≥ |s|, |m| ≤ ℓ, n ≥ 0, |a| < 1");
  const Complex i(0, 1);
  // Leaver's units, 2M = 1
  const auto angular = [&](Complex c, Complex A) {  // c = aω
    const double k1 = 0.5 * std::abs(m - s), k2 = 0.5 * std::abs(m + s);
    const auto alpha = [&](int q) { return Complex(-2.0 * (q + 1) * (q + 2 * k1 + 1)); };
    const auto beta = [&](int q) { return static_cast<double>(q) * (q - 1) + 2.0 * q * (k1 + k2 + 1 - 2.0 * c) - (2.0 * c * (2 * k1 + s + 1) - (k1 + k2) * (k1 + k2 + 1)) - (c * c + static_cast<double>(s) * (s + 1) + A); };
    const auto gamma = [&](int q) { return 2.0 * c * (q + k1 + k2 + s); };
    return detail::leaver_fraction(l - std::max(std::abs(m), std::abs(s)), alpha, beta, gamma, 60 + l);
  };
  const auto constant = [&](Complex c, Complex A) {
    for (int it = 0; it < 60; it++) {
      const double h = 1e-6;
      const Complex f = angular(c, A), d = (angular(c, A + h) - angular(c, A - h)) / (2 * h), step = f / d;
      A -= step;
      if (std::abs(step) < 1e-13 * (1 + std::abs(A))) return A;
    }
    throw std::runtime_error("ringing_mode: the angle's constant was not found");
  };
  const auto radial = [&](Complex w, double a, Complex A) {
    const double b = std::sqrt(1 - 4 * a * a);
    const Complex g = w / 2.0 - a * m;
    const Complex c0 = 1.0 - s - i * w - 2.0 * i / b * g, c1 = -4.0 + 2.0 * i * w * (2 + b) + 4.0 * i / b * g, c2 = s + 3.0 - 3.0 * i * w - 2.0 * i / b * g;
    const Complex c3 = w * w * (4 + 2 * b - a * a) - 2.0 * a * m * w - static_cast<double>(s) - 1.0 + (2 + b) * i * w - A + (4.0 * w + 2.0 * i) / b * g;
    const Complex c4 = s + 1.0 - 2.0 * w * w - (2.0 * s + 3) * i * w - (4.0 * w + 2.0 * i) / b * g;
    const auto alpha = [&](int q) { const double x = q; return x * x + (c0 + 1.0) * x + c0; };
    const auto beta = [&](int q) { const double x = q; return -2 * x * x + (c1 + 2.0) * x + c3; };
    const auto gamma = [&](int q) { const double x = q; return x * x + (c2 - 3.0) * x + c4 - c2 + 2.0; };
    const int terms = 900 + 400 * n;
    // the tail: α γ/(β − R) with R → N²(1 ± √(−2ib ω... )/N): aₙ₊₁/aₙ → −1 + √(−2iωb)/√N, the root that shrinks
    Complex root = std::sqrt(-2.0 * i * w * b);
    if (root.real() > 0) root = -root;
    const double N = terms;
    const Complex ratio = 1.0 + root / std::sqrt(N);  // aₙ₊₁/aₙ, and −αₙaₙ₊₁/aₙ = the fraction's rest
    return detail::leaver_fraction(n, alpha, beta, gamma, terms, -alpha(terms) * ratio);
  };
  const auto settle = [&](Complex& w, Complex& A, double a) {
    const auto f = [&](Complex x) { const Complex B = constant(a * x, A); return radial(x, a, B); };
    for (int it = 0; it < 80; it++) {
      const double h = 1e-6;
      const Complex y = f(w), d = (f(w + h) - f(w - h)) / (2 * h);
      Complex step = y / d;
      if (std::abs(step) > 0.05) step *= 0.05 / std::abs(step);
      w -= step;
      A = constant(a * w, A);
      if (std::abs(step) < 1e-12) return;
    }
    throw std::runtime_error("ringing_mode: the frequency was not found");
  };
  const double L = l + 0.5, N = n + 0.5, beta = 1.0 - s * s;
  Complex w = 2.0 / std::sqrt(27.0) * (L - i * N + (beta / 3 - 5 * N * N / 36 - 115.0 / 432) / L - i * N * (beta / 9 + 235 * N * N / 3888 - 1415.0 / 15552) / (L * L));
  Complex A = static_cast<double>(l) * (l + 1) - static_cast<double>(s) * (s + 1);
  settle(w, A, 0);
  const double end = spin / 2;
  const int steps = static_cast<int>(std::ceil(std::fabs(spin) / 0.05));
  Complex before = w;
  for (int q = 1; q <= steps; q++) {
    const Complex now = w;
    if (q > 1) w += w - before;  // along the curve
    before = now;
    settle(w, A, end * q / steps);
  }
  return {w / 2.0, A};
}

}  // namespace physis::gravitation
