// Checks of the Kuramoto–Sivashinsky equation (kuramoto_sivashinsky.hpp), on L = 22 with 64 points.
//
// - Linear growth: a mode of amplitude 10⁻⁹ and wavenumber k = 2πq/L, q = 1 … 4, is multiplied over t = 10 by
//   exp((k² − k⁴) t), the exact rate, within 10⁻⁶ relative (the nonlinear term is O(10⁻⁹) relative).
// - The mean is conserved: a chaotic field of mean 0.3 keeps it within 10⁻¹² over t = 100.
// - The energy balance: E(t₁) − E(t₀) = ∫ (1/L)∫(u_x² − u_xx²) dx dt over t ∈ [50, 51] (Simpson's rule on 100
//   intervals) within 10⁻⁷ relative to the energy.
// - Galilean invariance: from u₀ + 0.5 and from u₀, after t = 5, u(x, t) = w(x − 0.5 t, t) + 0.5 (the shift taken
//   spectrally) within 10⁻⁸ at h = 0.005.
// - The order of ETDRK4: errors at h = 0.05 and 0.025 against h = 0.00125 over t = 4 give an order between 3 and
//   4.4: Cox and Matthews's scheme loses order on stiff problems (Hochbruck and Ostermann 2005); the observed
//   order rises from about 3 at h = 0.1 towards 4 as h falls.
// - Chaos at L = 22: the largest Lyapunov exponent (two trajectories, renormalised each unit of time, 20 000 units
//   after a transient of 500, h = 0.25) is positive and between 0.03 and 0.06, the order of the 0.04–0.05 reported
//   for this domain (Cvitanović, Davidchack and Siminos 2010); the band is the estimate's statistical spread and
//   the uncertainty of the figure recalled, not a reproduced value.

#include <physis/continuum/kuramoto_sivashinsky.hpp>

#include <calx/verification/check.hpp>

#include <cmath>
#include <numbers>
#include <vector>

using physis::continuum::KuramotoSivashinsky;

namespace {

std::vector<double> field(const KuramotoSivashinsky& ks, double mean) {
  std::vector<double> u(ks.points());
  for (std::size_t i = 0; i < u.size(); i++) {
    const double x = ks.length() * static_cast<double>(i) / static_cast<double>(u.size());
    u[i] = mean + 0.6 * std::cos(2 * std::numbers::pi * x / ks.length()) + 0.4 * std::sin(4 * std::numbers::pi * x / ks.length() + 0.3) -
           0.3 * std::cos(6 * std::numbers::pi * x / ks.length() + 1.1);
  }
  return u;
}

double max_diff(const std::vector<double>& a, const std::vector<double>& b) {
  double m = 0;
  for (std::size_t i = 0; i < a.size(); i++) m = std::max(m, std::fabs(a[i] - b[i]));
  return m;
}

}  // namespace

int main() {
  calx::verification::Suite s;
  const double L = 22;
  const std::size_t N = 64;

  {
    const KuramotoSivashinsky ks(L, N, 0.01);
    double worst = 0;
    for (int q = 1; q <= 4; q++) {
      const double k = 2 * std::numbers::pi * q / L;
      std::vector<double> u(N);
      for (std::size_t i = 0; i < N; i++) u[i] = 1e-9 * std::cos(k * L * static_cast<double>(i) / N);
      ks.advance(u, 10.0);
      const auto v = ks.to_spectral(u);
      const double amp = 2 * std::abs(v[static_cast<std::size_t>(q)]) / N;
      worst = std::max(worst, std::fabs(amp / 1e-9 / std::exp(KuramotoSivashinsky::growth_rate(k) * 10.0) - 1));
    }
    s.check("Kuramoto–Sivashinsky: a mode grows at k² − k⁴ (relative)", worst, 1e-6);
  }
  {
    const KuramotoSivashinsky ks(L, N, 0.05);
    auto u = field(ks, 0.3);
    ks.advance(u, 100.0);
    s.check("Kuramoto–Sivashinsky: the mean is conserved", ks.mean(u) - 0.3, 1e-12);
  }
  {
    const KuramotoSivashinsky ks(L, N, 0.01);
    auto u = field(ks, 0.0);
    ks.advance(u, 50.0);
    const double E0 = ks.energy(u);
    double integral = 0;
    const int m = 100;
    for (int j = 0; j <= m; j++) {
      const double w = (j == 0 || j == m) ? 1 : (j % 2 ? 4 : 2);
      integral += w * ks.energy_rate(u);
      if (j < m) ks.advance(u, 0.01);
    }
    integral *= 0.01 / 3;
    s.check("Kuramoto–Sivashinsky: energy balance dE/dt = (1/L)∫(u_x² − u_xx²) (relative)", (ks.energy(u) - E0 - integral) / E0, 1e-7);
  }
  {
    const KuramotoSivashinsky ks(L, N, 0.005);
    const double c = 0.5, t = 5;
    auto u = field(ks, c), w = field(ks, 0.0);
    ks.advance(u, t);
    ks.advance(w, t);
    auto v = ks.to_spectral(w);
    for (std::size_t q = 0; q < N; q++) v[q] *= std::exp(std::complex<double>(0, -ks.wavenumber(q) * c * t));
    v[N / 2] = 0;  // the Nyquist mode, which a shift by a non-grid distance cannot carry
    auto shifted = ks.to_physical(v);
    for (auto& x : shifted) x += c;
    s.check("Kuramoto–Sivashinsky: Galilean invariance u(x,t) = w(x − ct, t) + c", max_diff(u, shifted), 1e-8);
  }
  {
    const auto run = [&](double h) {
      const KuramotoSivashinsky ks(L, N, h);
      auto u = field(ks, 0.0);
      ks.advance(u, 4.0);
      return u;
    };
    const auto ref = run(0.00125), a = run(0.05), b = run(0.025);
    const double order = std::log2(max_diff(a, ref) / max_diff(b, ref));
    s.require("Kuramoto–Sivashinsky: ETDRK4's observed order in [3, 4.4]", order >= 3 && order <= 4.4, calx::verification::exponential(order));
  }
  {
    const KuramotoSivashinsky ks(L, N, 0.25);
    const double lambda = ks.largest_lyapunov(field(ks, 0.0), 500, 20000, 1.0);
    s.require("Kuramoto–Sivashinsky: L = 22 is chaotic, λ₁ in [0.03, 0.06]", lambda > 0.03 && lambda < 0.06, calx::verification::exponential(lambda));
  }
  return s.done();
}
