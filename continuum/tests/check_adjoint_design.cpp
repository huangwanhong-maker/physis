// Checks of the heterogeneous damped wave and its discrete adjoint (adjoint_design.hpp).
//
// - In a uniform medium the scheme is physis's Basin (waves.hpp), step for step (10⁻¹² of the largest height),
//   with Basin's γ = μ/2 and c² = a.
// - Undamped, in a medium whose coefficient varies tenfold, the discrete energy E^{n+½} is constant to rounding
//   (10⁻¹¹ relative over 600 steps); damped, it never rises.
// - Reciprocity: with a uniform damping, the height at B after an impulse at A equals the height at A after the
//   same impulse at B, at every step (10⁻¹² relative), D being symmetric.
// - The gradient of a quadratic functional (the energy at two probes over a window, minus a target) with respect
//   to the coefficient and to the damping of single cells agrees with centred finite differences of J, step 10⁻⁵
//   of the value (relative error below 10⁻⁶; the difference's own error is of order 10⁻⁹).
// - For a functional linear in η, J is linear in the sources, so ∂J/∂s_i^m = h² λ_i^{m+1} must equal J of a unit
//   source at (i, m) exactly (10⁻¹² relative).
// - A step above 2/√ρ(−D) is refused.

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>
#include <physis/continuum/adjoint_design.hpp>
#include <physis/continuum/waves.hpp>

using calx::verification::Suite;
using physis::continuum::HeterogeneousWave;
using Vector = std::vector<double>;

namespace {

HeterogeneousWave medium(double damping, std::uint64_t seed, double contrast = 10) {
  const std::size_t nx = 12, ny = 10;
  calx::random::Stream rng(seed, 3, 0, 0);
  Vector a(nx * ny), mu(nx * ny, damping);
  for (std::size_t j = 0; j < ny; j++)
    for (std::size_t i = 0; i < nx; i++) {
      const double x = (i + 0.5) / nx, y = (j + 0.5) / ny;
      a[j * nx + i] = 9.81 * 0.1 * (1 + (contrast - 1) * 0.5 * (1 + std::sin(5 * x + 3 * y))) / contrast + 0.02 * rng.uniform();
    }
  return HeterogeneousWave({nx, ny, 0.6, 0.5, 0}, a, mu);
}

}  // namespace

int main() {
  Suite s;

  // Uniform medium against Basin.
  {
    const std::size_t nx = 16, ny = 12;
    const double c = 0.9, mu = 0.6;
    physis::continuum::Basin basin({nx, ny, 0.8, 0.6, c, mu / 2, 0});
    HeterogeneousWave w({nx, ny, 0.8, 0.6, basin.step_size()}, Vector(nx * ny, c * c), Vector(nx * ny, mu));
    Vector src(nx * ny, 0.0), before(nx * ny, 0.0), now(nx * ny, 0.0), next;
    double err = 0, peak = 0;
    for (std::size_t n = 0; n < 300; n++) {
      std::fill(src.begin(), src.end(), 0.0);
      src[3 * nx + 4] = std::sin(0.2 * n);
      basin.step(&src);
      w.step(before, now, next, &src);
      before = now, now = next;
      for (std::size_t k = 0; k < nx * ny; k++) err = std::max(err, std::abs(now[k] - basin.surface()[k])), peak = std::max(peak, std::abs(now[k]));
    }
    s.check("uniform medium: the scheme is Basin's, step for step", err / peak, 1e-12);
  }

  // Energy.
  {
    const HeterogeneousWave w = medium(0.0, 1);
    Vector before(w.cells(), 0.0), now(w.cells(), 0.0), next;
    for (std::size_t c = 0; c < w.cells(); c++) now[c] = std::exp(-0.05 * static_cast<double>((c % 12 - 5) * (c % 12 - 5) + (c / 12 - 4) * (c / 12 - 4)));
    before = now;
    w.step(before, now, next);
    const double e0 = w.energy(now, next);
    double drift = 0;
    for (std::size_t n = 0; n < 600; n++) {
      before = now, now = next;
      w.step(before, now, next);
      drift = std::max(drift, std::abs(w.energy(now, next) / e0 - 1));
    }
    s.check("undamped: the discrete energy is constant over 600 steps", drift, 1e-11);
  }
  {
    const HeterogeneousWave w = medium(1.5, 2);
    Vector before(w.cells(), 0.0), now(w.cells(), 0.0), next;
    now[40] = 1, before = now;
    w.step(before, now, next);
    double e = w.energy(now, next);
    bool falls = true;
    for (std::size_t n = 0; n < 400; n++) {
      before = now, now = next;
      w.step(before, now, next);
      const double e1 = w.energy(now, next);
      falls = falls && e1 <= e * (1 + 1e-13);
      e = e1;
    }
    s.require("damped: the discrete energy never rises", falls);
  }

  // Reciprocity.
  {
    const HeterogeneousWave w = medium(0.8, 3);
    const std::size_t A = 2 * 12 + 3, B = 7 * 12 + 9;
    auto impulse = [&](std::size_t at) { return w.run(250, [&](std::size_t n, Vector& src) { if (n == 0) src[at] = 1; }); };
    const auto ea = impulse(A), eb = impulse(B);
    double err = 0, peak = 0;
    for (std::size_t n = 0; n <= 250; n++) err = std::max(err, std::abs(ea[n][B] - eb[n][A])), peak = std::max(peak, std::abs(ea[n][B]));
    s.check("reciprocity: G(B ← A) = G(A ← B) at every step", err / peak, 1e-12);
  }

  // The gradient of a quadratic functional against finite differences.
  {
    const std::size_t N = 220, P1 = 4 * 12 + 10, P2 = 8 * 12 + 2;
    auto forcing = [](std::size_t n, Vector& src) { src[5 * 12 + 1] = std::sin(0.35 * static_cast<double>(n)) * (n < 120 ? 1.0 : 0.0); };
    auto J = [&](const HeterogeneousWave& w) {
      const auto eta = w.run(N, forcing);
      double j = 0;
      for (std::size_t n = 100; n <= N; n++) j += eta[n][P1] * eta[n][P1] - 0.5 * eta[n][P2] * eta[n][P2];
      return j;
    };
    const HeterogeneousWave w = medium(0.7, 4);
    const auto eta = w.run(N, forcing);
    const auto grad = w.gradient(eta, [&](std::size_t n, const Vector& e, Vector& g) {
      if (n >= 100) g[P1] = 2 * e[P1], g[P2] = -e[P2];
    });
    double worst_a = 0, worst_mu = 0;
    for (std::size_t c : {13ul, 30ul, 57ul, 66ul, 101ul}) {
      auto a = w.coefficient();
      const double da = 1e-5 * a[c];
      a[c] += da;
      const double jp = J(HeterogeneousWave({12, 10, 0.6, 0.5, w.step_size()}, a, w.damping()));
      a[c] -= 2 * da;
      const double jm = J(HeterogeneousWave({12, 10, 0.6, 0.5, w.step_size()}, a, w.damping()));
      const double fd = (jp - jm) / (2 * da);
      worst_a = std::max(worst_a, std::abs(grad.coefficient[c] - fd) / std::abs(fd));
      auto mu = w.damping();
      const double dm = 1e-5 * mu[c];
      mu[c] += dm;
      const double kp = J(HeterogeneousWave({12, 10, 0.6, 0.5, w.step_size()}, w.coefficient(), mu));
      mu[c] -= 2 * dm;
      const double km = J(HeterogeneousWave({12, 10, 0.6, 0.5, w.step_size()}, w.coefficient(), mu));
      const double fdm = (kp - km) / (2 * dm);
      worst_mu = std::max(worst_mu, std::abs(grad.damping[c] - fdm) / std::abs(fdm));
    }
    s.check("adjoint: ∂J/∂a_i against centred differences (five cells)", worst_a, 1e-6);
    s.check("adjoint: ∂J/∂μ_i against centred differences (five cells)", worst_mu, 1e-6);
  }

  // A linear functional: the source gradient is the response to a unit source, exactly.
  {
    const HeterogeneousWave w = medium(0.5, 5);
    const std::size_t N = 150, probe = 6 * 12 + 6, at = 2 * 12 + 2, m = 17;
    auto Jlin = [&](const std::vector<Vector>& eta) {
      double j = 0;
      for (std::size_t n = 1; n <= N; n++) j += eta[n][probe] * std::cos(0.1 * static_cast<double>(n));
      return j;
    };
    const auto eta0 = w.run(N, [](std::size_t, Vector&) {});
    const auto grad = w.gradient(eta0, [&](std::size_t n, const Vector&, Vector& g) { g[probe] = std::cos(0.1 * static_cast<double>(n)); });
    const double unit = Jlin(w.run(N, [&](std::size_t n, Vector& src) { if (n == m) src[at] = 1; }));
    s.check("adjoint: ∂J/∂s_i^m = J of a unit source at (i, m), J linear", grad.source[m][at] / unit - 1, 1e-12);
  }

  // A step above the stable limit is refused.
  {
    bool refused = false;
    try {
      HeterogeneousWave w({8, 8, 1, 1, 1.0}, Vector(64, 1.0), Vector(64, 0.0));
    } catch (const std::invalid_argument&) {
      refused = true;
    }
    s.require("a step above 2/√ρ(−D) is refused", refused);
  }
  return s.done();
}
