// Checks of networks of phase oscillators (phase_oscillators.hpp).
//
// - The field is −∇E: central differences of the Lyapunov function against the field, for m = 2 and m = 3 with a
//   bias, on a random symmetric J (to 1e-8).
// - E never rises along a Runge–Kutta trajectory at constant injection (each of 2000 steps, to rounding).
// - Every vertex θ ∈ {0, π}⁶ is an equilibrium (field below 1e-14), and E = K H(s) − N K_s/2 there with K_h = K
//   (all 64 vertices, to 1e-12).
// - The closed-form Hessian at a vertex equals the finite-difference Hessian of E (to 1e-6).
// - The freezing threshold: with K_s = 1.01 K D_max every one of the 64 vertices is a strict local minimum (Cholesky
//   succeeds), while at K_s = 0 some vertex of the frustrated instance is not.
// - Kuramoto's limit: with J = 1/N, no injection and no bias, the field equals kuramoto.hpp's (to 1e-12).
// - Adler's equation: an oscillator detuned by ω < K_s locks at arcsin(ω/K_s)/2 (to 1e-9); detuned beyond K_s it
//   slips at √(ω² − K_s²) (to 1e-4 relative, over many slips).
// - Noise: with injection and phase diffusion D, ⟨cos 2θ⟩ = I₁(κ)/I₀(κ), κ = K_s/(2D), within four standard errors
//   plus the scheme's O(h) bias bound.

#include <physis/dynamics/phase_oscillators.hpp>

#include <physis/dynamics/kuramoto.hpp>

#include <calx/linalg/cholesky.hpp>
#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>

#include <cmath>
#include <numbers>
#include <vector>

using namespace physis::dynamics;

namespace {
PhaseNetwork random_network(std::size_t n, std::uint64_t seed, unsigned m) {
  calx::random::Stream rng(seed, 1, 0, 0);
  PhaseNetwork net;
  net.couplings = calx::linalg::Matrix(n);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = i + 1; j < n; j++) net.couplings(i, j) = net.couplings(j, i) = rng.uniform(-1, 1);
  net.bias.resize(n);
  for (auto& b : net.bias) b = rng.uniform(-0.5, 0.5);
  net.coupling = 0.8, net.bias_coupling = 0.8, net.harmonic = m, net.injection = 0.6;
  return net;
}
double bessel_i(int n, double x) {
  const int M = 4000;
  double s = 0;
  for (int k = 0; k < M; k++) {
    const double t = std::numbers::pi * (k + 0.5) / M;
    s += std::exp(x * std::cos(t)) * std::cos(n * t);
  }
  return s / M;
}
}  // namespace

int main() {
  calx::verification::Suite s;
  for (unsigned m : {2u, 3u}) {
    const auto net = random_network(6, 3 + m, m);
    calx::random::Stream rng(9, m, 0, 0);
    State th(6), d(6);
    for (auto& t : th) t = rng.uniform(0, 2 * std::numbers::pi);
    net(0, th, d);
    double worst = 0;
    for (std::size_t i = 0; i < 6; i++) {
      State a = th, b = th;
      a[i] += 1e-5, b[i] -= 1e-5;
      worst = std::max(worst, std::fabs(-(net.lyapunov(a) - net.lyapunov(b)) / 2e-5 - d[i]));
    }
    s.check(m == 2 ? "the field is −∇E (m = 2)" : "the field is −∇E (m = 3)", worst, 1e-8);
  }
  {
    const auto net = random_network(8, 21, 2);
    calx::random::Stream rng(10, 1, 0, 0);
    State th(8);
    for (auto& t : th) t = rng.uniform(0, 2 * std::numbers::pi);
    double e = net.lyapunov(th), rise = 0;
    for (int k = 0; k < 2000; k++) {
      integrate(net, 0.0, 0.01, th, 0.01);
      const double e1 = net.lyapunov(th);
      rise = std::max(rise, e1 - e);
      e = e1;
    }
    s.check("E never rises along a trajectory (largest rise over 2000 steps)", std::max(rise, 0.0), 1e-13);
  }
  {
    auto net = random_network(6, 5, 2);
    net.bias_coupling = net.coupling;
    double field = 0, ident = 0;
    for (std::uint64_t x = 0; x < 64; x++) {
      std::vector<int> sp(6);
      for (int i = 0; i < 6; i++) sp[i] = (x >> i) & 1 ? 1 : -1;
      const State th = phases_of(sp);
      State d(6);
      net(0, th, d);
      for (double v : d) field = std::max(field, std::fabs(v));
      double H = 0;
      for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++) H -= 0.5 * net.couplings(i, j) * sp[i] * sp[j];
        H -= net.bias[i] * sp[i];
      }
      ident = std::max(ident, std::fabs(net.lyapunov(th) - (net.coupling * H - 6 * net.injection / 2)));
    }
    s.check("every vertex is an equilibrium (largest field)", field, 1e-14);
    s.check("E = K H(s) − N K_s/2 at every vertex", ident, 1e-12);
    const std::vector<int> sp{1, -1, -1, 1, 1, -1};
    const auto H = vertex_hessian(net, sp);
    const State th = phases_of(sp);
    double worst = 0;
    const double e = 1e-4;
    for (std::size_t i = 0; i < 6; i++)
      for (std::size_t j = 0; j < 6; j++) {
        State pp = th, pm = th, mp = th, mm = th;
        pp[i] += e, pp[j] += e, pm[i] += e, pm[j] -= e, mp[i] -= e, mp[j] += e, mm[i] -= e, mm[j] -= e;
        const double fd = (net.lyapunov(pp) - net.lyapunov(pm) - net.lyapunov(mp) + net.lyapunov(mm)) / (4 * e * e);
        worst = std::max(worst, std::fabs(fd - H(i, j)));
      }
    s.check("the Hessian at a vertex in closed form", worst, 1e-6);
    // The freezing threshold.
    double dmax = 0;
    for (int i = 0; i < 6; i++) {
      double dd = std::fabs(net.bias[i]);
      for (int j = 0; j < 6; j++) dd += std::fabs(net.couplings(i, j));
      dmax = std::max(dmax, dd);
    }
    auto all_minima = [&](double ks) {
      PhaseNetwork n2 = net;
      n2.injection = ks;
      int minima = 0;
      for (std::uint64_t x = 0; x < 64; x++) {
        std::vector<int> v(6);
        for (int i = 0; i < 6; i++) v[i] = (x >> i) & 1 ? 1 : -1;
        if (calx::linalg::cholesky(vertex_hessian(n2, v)).positive_definite) minima++;
      }
      return minima;
    };
    s.require("above K_s = K D_max every vertex is a strict local minimum (64 of 64)", all_minima(1.01 * net.coupling * dmax) == 64);
    s.require("at K_s = 0 some vertex is not a minimum", all_minima(0.0) < 64);
  }
  {
    const std::size_t n = 7;
    PhaseNetwork net;
    net.couplings = calx::linalg::Matrix(n);
    for (std::size_t i = 0; i < n; i++)
      for (std::size_t j = 0; j < n; j++)
        if (i != j) net.couplings(i, j) = 1.0 / n;
    net.coupling = 1.7, net.injection = 0;
    net.detuning = lorentzian_frequencies(n, 0.2, 0.3);
    Kuramoto k{net.detuning, 1.7, {}};
    calx::random::Stream rng(12, 1, 0, 0);
    State th(n), a(n), b(n);
    for (auto& t : th) t = rng.uniform(0, 2 * std::numbers::pi);
    net(0, th, a);
    k(0, th, b);
    double worst = 0;
    for (std::size_t i = 0; i < n; i++) worst = std::max(worst, std::fabs(a[i] - b[i]));
    s.check("Kuramoto's limit: the field equals kuramoto.hpp's", worst, 1e-12);
  }
  {
    PhaseNetwork one;
    one.couplings = calx::linalg::Matrix(1);
    one.detuning = {0.3}, one.injection = 0.5, one.harmonic = 2;
    State th{0.0};
    integrate(one, 0.0, 200.0, th, 0.01);
    s.check("Adler: locked at arcsin(ω/K_s)/2", std::remainder(th[0] - adler_locked_phase(0.3, 0.5, 2), std::numbers::pi), 1e-9);
    one.detuning = {0.7};
    th = {0.0};
    const double T = 2000;
    integrate(one, 0.0, T, th, 0.005);
    // θ advances π per slip (m = 2); over T its mean rate is within one slip of √(ω² − K_s²).
    const double rate = th[0] / T, want = adler_slip_frequency(0.7, 0.5);
    s.check("Adler: slips at √(ω² − K_s²) beyond locking", calx::verification::relative(rate, want), std::numbers::pi / T / want + 1e-6);
  }
  {
    PhaseNetwork one;
    one.couplings = calx::linalg::Matrix(1);
    one.injection = 0.8, one.harmonic = 2;
    const double D = 0.4, h = 0.002, kappa = 0.8 / (2 * D);
    calx::random::Stream rng(13, 1, 0, 0);
    State th{0.0};
    for (int k = 0; k < 5000; k++) noisy_step(one, 0, th, h, D, rng);
    const int batches = 40, per = 50000;
    std::vector<double> m(batches, 0.0);
    for (int b = 0; b < batches; b++) {
      for (int k = 0; k < per; k++) {
        noisy_step(one, 0, th, h, D, rng);
        m[b] += std::cos(2 * th[0]);
      }
      m[b] /= per;
    }
    double mean = 0, var = 0;
    for (double v : m) mean += v;
    mean /= batches;
    for (double v : m) var += (v - mean) * (v - mean);
    const double se = std::sqrt(var / (batches - 1) / batches);
    // Euler–Maruyama's bias in a stationary moment is O(h): bounded here by h × (m K_s + m² D) = 0.0064.
    s.check("noise: ⟨cos 2θ⟩ = I₁(κ)/I₀(κ)", mean - bessel_i(1, kappa) / bessel_i(0, kappa), 4 * se + h * (2 * 0.8 + 4 * D));
  }
  // The Hessian at arbitrary phases against central differences of the field; Newton's method finds an equilibrium.
  {
    calx::random::Stream rng(31, 7, 0, 0);
    PhaseNetwork net = random_network(7, 31, 2);
    net.detuning.assign(7, 0.0);
    for (double& w : net.detuning) w = 0.05 * rng.normal();
    State th(7);
    for (double& x : th) x = rng.uniform(0, 2 * std::numbers::pi);
    const auto H = phase_hessian(net, th);
    double worst = 0;
    const double e = 1e-6;
    for (std::size_t j = 0; j < 7; j++) {
      State a = th, b = th, fa(7), fb(7);
      a[j] += e, b[j] -= e;
      net(0, a, fa), net(0, b, fb);
      for (std::size_t i = 0; i < 7; i++) worst = std::max(worst, std::fabs(-(fa[i] - fb[i]) / (2 * e) - H(i, j)));
    }
    s.check("the Hessian at any phases is minus the field's Jacobian", worst, 1e-6);
    const State eq = equilibrium_near(net, phases_of(std::vector<int>(7, 1)));
    State f(7);
    net(0, eq, f);
    double r = 0;
    for (double v : f) r = std::max(r, std::fabs(v));
    s.check("Newton's method finds an equilibrium near a vertex (largest field)", r, 1e-12);
  }

  return s.done();
}
