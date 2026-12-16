// The slow exchange of shape and tilt among planets (decision 0034).
//
// Laplace's coefficients ½ b_s^{(j)}(α) = (1/2π)∫₀^{2π} cos jψ (1 − 2α cos ψ + α²)^{−s} dψ. In the secular theory of Laplace and Lagrange, to the second order in the
// eccentricities and inclinations, the vectors (h, k) = e(sin ϖ, cos ϖ) and (p, q) = i(sin Ω, cos Ω) of the planets obey ḣ = A k, k̇ = −A h and ṗ = B q, q̇ = −B p, with
//   A_jj = ¼ n_j Σ_{k≠j} m_k/(M + m_j) α ᾱ b^{(1)}_{3/2}(α),   A_jk = −¼ n_j m_k/(M + m_j) α ᾱ b^{(2)}_{3/2}(α),   B_jj = −A_jj,  B_jk = ¼ n_j m_k/(M + m_j) α ᾱ b^{(1)}_{3/2}(α),
// α the ratio of the semi-major axes below 1, ᾱ = α for a perturber outside and 1 for one inside (Murray and Dermott 1999, Solar System Dynamics, §7.2). The motion is a sum of
// turnings at the eigenfrequencies of A and B; one of B's is 0, the choice of plane being free. Near a resonance of mean motions it fails.
//
// Checks: tests/check_secular.cpp.

#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/linalg/eigenvalues.hpp>
#include <calx/linalg/expm.hpp>

namespace physis::gravitation {

inline double laplace_coefficient(double s, int j, double alpha) {
  if (!(alpha >= 0 && alpha < 1)) throw std::invalid_argument("physis::gravitation::laplace_coefficient: 0 ≤ α < 1");
  const int n = std::clamp(static_cast<int>(80 / -std::log(std::max(alpha, 0.2))) + 4 * std::abs(j) + 16, 64, 200000);  // the trapezoidal rule: its error falls as αⁿ
  double sum = 0;
  for (int k = 0; k < n; k++) {
    const double psi = 2 * std::numbers::pi * k / n;
    sum += std::cos(j * psi) * std::pow(1 - 2 * alpha * std::cos(psi) + alpha * alpha, -s);
  }
  return 2 * sum / n;
}

struct Planet { double gm = 0, a = 0, e = 0, i = 0, periapsis = 0, node = 0; };  // ϖ = Ω + ω

struct LaplaceLagrange {
  calx::linalg::Matrix A, B;
  std::vector<double> eccentricity_frequencies, inclination_frequencies;  // rad per unit of time, ascending
  std::vector<double> h, k, p, q;

  LaplaceLagrange(double star, const std::vector<Planet>& planets) : A(planets.size()), B(A) {
    const std::size_t n = planets.size();
    for (std::size_t j = 0; j < n; j++) {
      const auto& P = planets[j];
      const double w = std::sqrt((star + P.gm) / P.a) / P.a;
      for (std::size_t l = 0; l < n; l++) {
        if (l == j) continue;
        const bool outside = planets[l].a > P.a;
        const double alpha = outside ? P.a / planets[l].a : planets[l].a / P.a, c = 0.25 * w * planets[l].gm / (star + P.gm) * alpha * (outside ? alpha : 1);
        const double b1 = laplace_coefficient(1.5, 1, alpha), b2 = laplace_coefficient(1.5, 2, alpha);
        A(j, j) += c * b1, A(j, l) = -c * b2, B(j, j) -= c * b1, B(j, l) = c * b1;
      }
      h.push_back(P.e * std::sin(P.periapsis)), k.push_back(P.e * std::cos(P.periapsis));
      p.push_back(P.i * std::sin(P.node)), q.push_back(P.i * std::cos(P.node));
    }
    for (const auto& x : calx::linalg::eigenvalues(A)) eccentricity_frequencies.push_back(x.real());
    for (const auto& x : calx::linalg::eigenvalues(B)) inclination_frequencies.push_back(x.real());
    std::sort(eccentricity_frequencies.begin(), eccentricity_frequencies.end());
    std::sort(inclination_frequencies.begin(), inclination_frequencies.end());
  }
  // The elements after a time t.
  std::vector<Planet> at(double t) const {
    const std::size_t n = h.size();
    auto turn = [&](const calx::linalg::Matrix& M, const std::vector<double>& y, const std::vector<double>& x) {
      calx::linalg::Matrix G(2 * n);
      for (std::size_t i = 0; i < n; i++)
        for (std::size_t j = 0; j < n; j++) G(i, n + j) = t * M(i, j), G(n + i, j) = -t * M(i, j);
      const auto E = calx::linalg::expm(G);
      std::vector<double> o(2 * n, 0.0);
      for (std::size_t i = 0; i < 2 * n; i++)
        for (std::size_t j = 0; j < n; j++) o[i] += E(i, j) * y[j] + E(i, n + j) * x[j];
      return o;
    };
    const auto u = turn(A, h, k), v = turn(B, p, q);
    std::vector<Planet> out(n);
    for (std::size_t i = 0; i < n; i++) {
      out[i].e = std::hypot(u[i], u[n + i]), out[i].periapsis = std::atan2(u[i], u[n + i]);
      out[i].i = std::hypot(v[i], v[n + i]), out[i].node = std::atan2(v[i], v[n + i]);
    }
    return out;
  }
};

}  // namespace physis::gravitation
