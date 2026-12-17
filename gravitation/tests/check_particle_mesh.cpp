// Checks of matter gathering in a cube: a plane wave against Zel'dovich's exact motion, the second order against its solution for
// two crossed waves, large scales against linear growth, and momentum.

#include <algorithm>
#include <cmath>
#include <numbers>

#include <calx/verification/check.hpp>
#include <physis/gravitation/particle_mesh.hpp>

namespace pg = physis::gravitation;
namespace pa = physis::analysis;

int main() {
  calx::verification::Suite s;
  calx::scheduler::ThreadPool pool(4);
  const pg::Universe eds(2e-18, {pg::matter(1)}), flat(2e-18, {pg::matter(0.3), pg::cosmological_constant(0.7)});
  const pg::Growth ge(eds, 1), gf(flat, 0.3);
  const auto range = [](double a, double b, int n) { std::vector<double> v(static_cast<std::size_t>(n) + 1); for (int i = 0; i <= n; i++) v[static_cast<std::size_t>(i)] = a * std::pow(b / a, static_cast<double>(i) / n); return v; };
  const auto short_way = [](double d, double L) { return d - L * std::round(d / L); };
  {
    // δ = A cos(kx) with paths crossing at a = 1/A: x = q − D (A/k) sin(kq)
    const pa::PeriodicCube c{32, 1.0};
    const double A = 1.25, k = c.fundamental();
    std::vector<double> x(c.cells());
    for (std::size_t i = 0; i < x.size(); i++) x[i] = A * std::cos(k * static_cast<double>(i / (c.n * c.n)) * c.cell());
    const auto d = pa::waves_of(x, c, pool);
    auto m = pg::lagrangian_particles(d, c, eds, ge, 0.02, pool);
    const auto error = [&](const pg::Particles& p, double a) {
      double w = 0;
      for (std::size_t i = 0; i < p.x.size(); i++) { const double q = static_cast<double>(i / (c.n * c.n)) * c.cell(); w = std::max(w, std::fabs(short_way(p.x[i][0] - q + a * A / k * std::sin(k * q), c.length))); }
      return w / (a * A / k);
    };
    s.check("Zel'dovich's places, from the wave (of the displacement)", error(m, 0.02), 1e-9);
    double p = 0;
    for (std::size_t i = 0; i < m.p.size(); i++) { const double q = static_cast<double>(i / (c.n * c.n)) * c.cell(); p = std::max(p, std::fabs(m.p[i][0] + std::pow(0.02, 1.5) * A / k * std::sin(k * q))); }
    s.check("and momenta a² dx/dt = a^{3/2} dx/da in a universe of matter (of the largest)", p / (std::pow(0.02, 1.5) * A / k), 1e-9);
    const pa::PeriodicCube mesh{64, 1.0};
    pg::gather(m, mesh, eds, ge, 1, range(0.02, 0.6, 40), pool);
    s.check("the mesh keeps to it until three quarters of the way to the crossing (of the displacement)", error(m, 0.6), 0.05);
  }
  {
    // φ₁ for δ = A(cos kx + cos ky): ∇²φ₂ = φ,xx φ,yy = A² cos kx cos ky, φ₂ = −(A²/2k²) cos kx cos ky
    const pa::PeriodicCube c{16, 1.0};
    const double A = 0.1, k = c.fundamental();
    std::vector<double> x(c.cells());
    for (std::size_t i = 0; i < x.size(); i++) x[i] = A * (std::cos(k * static_cast<double>(i / 256) * c.cell()) + std::cos(k * static_cast<double>(i / 16 % 16) * c.cell()));
    const auto m = pg::lagrangian_particles(pa::waves_of(x, c, pool), c, eds, ge, 1, pool);
    double w = 0;
    for (std::size_t i = 0; i < m.x.size(); i++) {
      const double a = k * static_cast<double>(i / 256) * c.cell(), b = k * static_cast<double>(i / 16 % 16) * c.cell();
      const double want = a / k - A / k * std::sin(a) - 3.0 / 7 * A * A / (2 * k) * std::sin(a) * std::cos(b);
      w = std::max(w, std::fabs(short_way(m.x[i][0] - want, 1)));
    }
    s.check("second order for two crossed waves, D₂ = −3/7 (of the second displacement)", w / (3.0 / 7 * A * A / (2 * k)), 1e-6);
  }
  {
    // a weak random field grown by ten steps: every large wave by D
    const pa::PeriodicCube c{32, 400}, mesh{64, 400};
    const auto d = pa::gaussian_waves(c, [](double q) { return 60 * std::exp(-q * q * 100); }, 5, pool, true);
    for (const bool growing : {true, false}) {
      auto m = pg::lagrangian_particles(d, c, flat, gf, 0.1, pool);
      const auto steps = range(0.1, 1, growing ? 10 : 60);
      pg::gather(m, mesh, flat, gf, 0.3, steps, pool, {.growing = growing});
      const auto f = pa::measure_spectrum(pa::waves_of(pa::density_contrast(m.x, mesh, 2), mesh, pool), mesh, 2);
      const auto g = pa::measure_spectrum(d, c);
      double w = 0;
      for (std::size_t i = 0; i < 2; i++) w = std::max(w, std::fabs(std::sqrt(f.power[i] / g.power[i]) - 1));
      s.check(growing ? "ten steps with the growing factors: the two largest waves grow as D (relative)" : "sixty plain steps do so too (relative)", w, 0.015);
      double total = 0, size = 0;
      for (const auto& p : m.p) { total += p[0]; size += std::fabs(p[0]); }
      s.check("momentum is kept (of its size)", std::fabs(total) / size, 1e-3);
    }
  }
  return s.done();
}
