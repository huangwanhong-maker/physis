// Checks of fields that repeat in a cube: the spectrum put in is the one measured, points spread are conserved and read back.

#include <algorithm>
#include <cmath>
#include <numbers>

#include <calx/verification/check.hpp>
#include <physis/analysis/periodic_field.hpp>

namespace pa = physis::analysis;

int main() {
  calx::verification::Suite s;
  calx::scheduler::ThreadPool pool(4), one(1);
  const pa::PeriodicCube c{64, 100};
  const auto P = [](double k) { return 50 * std::pow(k / 0.3, -1.5); };
  const auto d = pa::gaussian_waves(c, P, 7, pool);
  {
    const auto e = pa::gaussian_waves(c, P, 7, one);
    double w = 0;
    for (std::size_t i = 0; i < d.size(); i++) w = std::max(w, std::abs(d[i] - e[i]));
    s.check("the same field on one thread and on four", w, 0);
    const auto m = pa::measure_spectrum(d, c);
    double chi = 0, n = 0;
    for (std::size_t i = 2; i < m.k.size(); i++) { const double r = (m.power[i] / P(m.k[i]) - 1) / std::sqrt(2.0 / static_cast<double>(m.waves[i])); chi += r * r; n++; }
    s.check("the spectrum put in, within the scatter of its waves (χ² a shell, less one)", std::fabs(chi / n - 1), 3 * std::sqrt(2 / n));
    const auto x = pa::field_of(d, c, pool);
    double v = 0, sum = 0;
    for (const double q : x) v += q * q;
    for (std::size_t i = 0; i < c.n; i++) for (std::size_t j = 0; j < c.n; j++) for (std::size_t l = 0; l < c.half(); l++) sum += (l == 0 || 2 * l == c.n ? 1.0 : 2.0) * std::norm(d[(i * c.n + j) * c.half() + l]);
    const double N = static_cast<double>(c.cells());
    s.check("Parseval (relative)", std::fabs(v / N / (sum / N / N) - 1), 1e-12);
    const auto f = pa::measure_spectrum(pa::gaussian_waves(c, [](double) { return 3.0; }, 7, pool, true), c);
    double worst = 0;
    for (const double p : f.power) worst = std::max(worst, std::fabs(p / 3 - 1));
    s.check("paired noise has the spectrum itself at every shell (relative)", worst, 1e-12);
  }
  for (int order : {1, 2, 3}) {
    // a plane wave of points: 96³ on a lattice, weakly displaced, so that δ ≃ A cos kx
    const std::size_t n = 96;
    const double A = 0.01, k = 5 * c.fundamental();
    std::vector<pa::Point3> x(n * n * n);
    for (std::size_t i = 0; i < x.size(); i++) {
      const double q = static_cast<double>(i / (n * n)) * c.length / n;
      x[i] = {q - A / k * std::sin(k * q), static_cast<double>(i / n % n) * c.length / n, static_cast<double>(i % n) * c.length / n};
    }
    const auto f = pa::density_contrast(x, c, order);
    double mean = 0;
    for (const double v : f) mean += v;
    s.check("order " + std::to_string(order) + ": nothing is lost (mean contrast)", std::fabs(mean) / static_cast<double>(c.cells()), 1e-12);
    const auto w = pa::waves_of(f, c, pool);
    const double amp = 2 * std::abs(w[5 * c.n * c.half()]) / static_cast<double>(c.cells()) / std::pow(pa::cell_window(k, c), order);
    if (order > 1)  // points on a lattice barely moved stay nearest to their own cell
      s.check("order " + std::to_string(order) + ": the wave's height once the cells' blurring is divided out (relative)", std::fabs(amp / A - 1), 3e-3);
    std::vector<double> ones(c.cells(), 1.0);
    s.check("order " + std::to_string(order) + ": the shares add to one", std::fabs(pa::read_field(ones, {99.97, 0.01, 50.3}, c, order) - 1), 1e-14);
  }
  {
    std::vector<pa::Point3> x(40000);
    calx::random::Stream z(3, 0, 0, 0);
    for (auto& p : x) for (double& v : p) v = z.uniform(0, c.length);
    const auto m = pa::measure_spectrum(pa::waves_of(pa::density_contrast(x, c, 3), c, pool), c, 3, x.size());
    const double noise = c.volume() / 4e4;
    double chi = 0, n = 0;
    for (std::size_t i = 0; i < m.k.size() / 2; i++) { const double r = m.power[i] / noise / std::sqrt(2.0 / static_cast<double>(m.waves[i])); chi += r * r; n++; }
    s.check("scattered points have their own noise alone, which is taken away (χ² a shell, less one)", std::fabs(chi / n - 1), 3 * std::sqrt(2 / n));
  }
  return s.done();
}
