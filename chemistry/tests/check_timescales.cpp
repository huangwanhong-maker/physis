// Checks of the elimination of fast variables (timescales.hpp), on Michaelis and Menten's enzyme (k₁ = k₋₁ =
// k₂ = 1, s₀ = 1, K_M = 2) in Segel and Slemrod's scaling and on a linear system.
//
// - The slow manifold found by Newton's method is c = e₀ s/(K_M + s) (closed form) within 10⁻¹²; it attracts.
// - The first correction h₁ found by central differences equals the closed form (k₂/k₁) K_M (s₀ + K_M) x/(s₀x + K_M)⁴
//   within 10⁻⁶ relative (the differences' error).
// - The reduced flow is the Michaelis–Menten law, whose solution is Lambert's W (Schnell and Mendoza 1997):
//   within 10⁻⁹ at T = 0.5 and 1.5 (the step's error).
// - Tikhonov: from s = s₀, c = 0 (an initial layer), the full system leaves the reduced solution by O(ε): the
//   error's order in ε from ε = 0.01 and 0.005 is 1 within 0.15.
// - From the corrected manifold, the reduced flow of order 0 is off by O(ε) (order 1 within 0.15) and that of
//   order 1 by O(ε²) (order 2 within 0.25), and the corrected error is under a tenth of the uncorrected at ε = 0.005.
// - A linear system x′ = Ax + By, εy′ = Cx + Dy: the reduced field f(x, h₀(x)) equals dynamics/elimination.hpp's
//   Markovian limit (A − BD⁻¹C)x, an independent computation, within 10⁻⁹.

#include <physis/chemistry/timescales.hpp>
#include <physis/dynamics/elimination.hpp>

#include <calx/verification/check.hpp>

#include <cmath>
#include <vector>

namespace pc = physis::chemistry;

namespace {

// Lambert's W on z > 0 by Halley's iteration.
double lambert_w(double z) {
  double w = std::log1p(z);
  for (int i = 0; i < 100; i++) {
    const double ew = std::exp(w), f = w * ew - z;
    const double dw = f / (ew * (w + 1) - (w + 2) * f / (2 * w + 2));
    w -= dw;
    if (std::fabs(dw) < 1e-16 * (1 + std::fabs(w))) break;
  }
  return w;
}

// The full system's slow variable at T from (x0, y0), with a step resolving ε.
double full_at(const pc::FastSlow& sys, double x0, double y0, double T) {
  std::vector<double> z{x0, y0};
  const std::size_t n = static_cast<std::size_t>(std::ceil(T / (sys.epsilon() / 40)));
  for (std::size_t i = 0; i < n; i++) sys.step_full(z, T / static_cast<double>(n));
  return z[0];
}
double reduced_at(const pc::FastSlow& sys, double x0, double T, int order, std::size_t steps = 400) {
  std::vector<double> x(1, x0);
  std::vector<double> y = sys.slow_manifold(x, std::vector<double>(1, 0.5));
  for (std::size_t i = 0; i < steps; i++) sys.step_reduced(x, y, T / static_cast<double>(steps), order);
  return x[0];
}

}  // namespace

int main() {
  calx::verification::Suite s;
  pc::MichaelisMenten mm;
  mm.e0 = 0.03;  // ε = 0.01
  const auto sys = mm.system();

  {
    double worst = 0, worst1 = 0;
    bool attracts = true;
    for (double x : {0.1, 0.4, 0.8, 1.0}) {
      const std::vector<double> xs{x};
      const auto h0 = sys.slow_manifold(xs, std::vector<double>{0.3});
      worst = std::max(worst, std::fabs(h0[0] - mm.manifold(x)));
      attracts = attracts && sys.attracting(xs, h0);
      worst1 = std::max(worst1, std::fabs(sys.first_correction(xs, h0)[0] / mm.correction(x) - 1));
    }
    s.check("timescales: slow manifold c = e₀s/(K_M + s)", worst, 1e-12);
    s.require("timescales: the manifold attracts (g_y < 0)", attracts);
    s.check("timescales: first correction h₁ against its closed form (relative)", worst1, 1e-6);
  }
  {
    const double K = mm.michaelis_constant();
    double worst = 0;
    for (double T : {0.5, 1.5}) {
      const double exact = (K / mm.s0) * lambert_w((mm.s0 / K) * std::exp((mm.s0 - (mm.s0 + K) * T) / K));
      worst = std::max(worst, std::fabs(reduced_at(sys, 1.0, T, 0) - exact));
    }
    s.check("timescales: reduced flow = Lambert-W solution of Michaelis–Menten", worst, 1e-9);
  }
  {
    // Tikhonov from an initial layer.
    double err[2];
    int i = 0;
    for (double e0 : {0.03, 0.015}) {
      pc::MichaelisMenten m = mm;
      m.e0 = e0;
      const auto sy = m.system();
      err[i++] = std::fabs(full_at(sy, 1.0, 0.0, 1.0) - reduced_at(sy, 1.0, 1.0, 0));
    }
    s.check("timescales: Tikhonov, full − reduced = O(ε) after the layer (order − 1)", std::log2(err[0] / err[1]) - 1, 0.15);
  }
  {
    double e0r[2], e1r[2];
    int i = 0;
    for (double e0 : {0.03, 0.015}) {
      pc::MichaelisMenten m = mm;
      m.e0 = e0;
      const auto sy = m.system();
      const double y0 = m.manifold(1.0) + m.epsilon() * m.correction(1.0);
      const double full = full_at(sy, 1.0, y0, 1.0);
      e0r[i] = std::fabs(full - reduced_at(sy, 1.0, 1.0, 0));
      e1r[i] = std::fabs(full - reduced_at(sy, 1.0, 1.0, 1));
      i++;
    }
    s.check("timescales: order 0 on the corrected manifold, error O(ε) (order − 1)", std::log2(e0r[0] / e0r[1]) - 1, 0.15);
    s.check("timescales: order 1, error O(ε²) (order − 2)", std::log2(e1r[0] / e1r[1]) - 2, 0.25);
    s.require("timescales: the first correction gains a factor ten at ε = 0.005", e1r[1] < 0.1 * e0r[1],
              calx::verification::exponential(e1r[1] / e0r[1]));
  }
  {
    physis::dynamics::LinearElimination L;
    L.A = calx::linalg::Matrix(2);
    L.A(0, 0) = -0.3, L.A(0, 1) = 0.2, L.A(1, 0) = 0.1, L.A(1, 1) = -0.5;
    L.D = calx::linalg::Matrix(2);
    L.D(0, 0) = -2.0, L.D(0, 1) = 0.5, L.D(1, 0) = 0.3, L.D(1, 1) = -1.5;
    L.B = calx::linalg::Rectangular(2, 2);
    L.B(0, 0) = 1.0, L.B(0, 1) = -0.4, L.B(1, 0) = 0.2, L.B(1, 1) = 0.7;
    L.C = calx::linalg::Rectangular(2, 2);
    L.C(0, 0) = 0.6, L.C(0, 1) = 0.1, L.C(1, 0) = -0.3, L.C(1, 1) = 0.8;
    const pc::FastSlow lin(
        2, 2,
        [&](std::span<const double> x, std::span<const double> y, std::span<double> o) {
          for (std::size_t i = 0; i < 2; i++) o[i] = L.A(i, 0) * x[0] + L.A(i, 1) * x[1] + L.B(i, 0) * y[0] + L.B(i, 1) * y[1];
        },
        [&](std::span<const double> x, std::span<const double> y, std::span<double> o) {
          for (std::size_t i = 0; i < 2; i++) o[i] = L.C(i, 0) * x[0] + L.C(i, 1) * x[1] + L.D(i, 0) * y[0] + L.D(i, 1) * y[1];
        },
        0.01);
    const auto M = L.markovian();
    const std::vector<double> x{0.7, -0.4};
    const auto h0 = lin.slow_manifold(x, std::vector<double>{0.0, 0.0});
    const auto fx = lin.f(x, h0);
    s.check("timescales: linear reduction = elimination's Markovian limit A − BD⁻¹C",
            std::hypot(fx[0] - (M(0, 0) * x[0] + M(0, 1) * x[1]), fx[1] - (M(1, 0) * x[0] + M(1, 1) * x[1])), 1e-9);
  }
  return s.done();
}
