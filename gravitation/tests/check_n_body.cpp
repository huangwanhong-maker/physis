// Checks of physis/gravitation/n_body.hpp: the integrals kept; the figure of eight closed after its period; Wisdom and Holman's map against DOP853, of second order in the
// step, its error in proportion to the planets' masses, its energy bounded and its path retraced; Hermite's scheme of fourth order, on a cluster; MEGNO on a quiet system
// and on a crowded one.

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>
#include <physis/gravitation/n_body.hpp>

#include <numbers>

using namespace physis::gravitation;
using calx::verification::relative;
constexpr double pi = std::numbers::pi;

static double apart(const System& a, const System& b) {
  double w = 0;
  for (std::size_t i = 0; i < a.size(); i++) w = std::max(w, norm({a[i].r[0] - b[i].r[0], a[i].r[1] - b[i].r[1], a[i].r[2] - b[i].r[2]}));
  return w;
}
static System planets(double eps, std::vector<double> as, double e = 0.05) {
  System s{{1, {0, 0, 0}, {0, 0, 0}}};
  for (std::size_t k = 0; k < as.size(); k++) {
    physis::mechanics::Elements o;
    o.e = e, o.p = as[k] * (1 - e * e), o.i = 0.02 * (k + 1), o.raan = 1.0 * k, o.argp = 2.0 * k, o.nu = 1.3 * k;
    const auto x = physis::mechanics::state(o, 1 + eps);
    s.push_back({eps / (k + 1), x[0], x[1]});
  }
  to_centre_of_mass(s);
  return s;
}

int main() {
  calx::verification::Suite s;
  {
    const auto f = figure_eight();
    const double T = 6.32591398;
    s.check("the figure of eight closes after its period", apart(move<3>(f, T), f), 2e-7);
    const auto third = move<3>(f, T / 3);
    double best = 9;
    for (int shift = 1; shift < 3; shift++) {
      System g(3);
      for (int i = 0; i < 3; i++) g[i] = f[(i + shift) % 3];
      best = std::min(best, apart(third, g));
    }
    s.check("  each where the next was after a third", best, 2e-7);
    const auto a = integrals(f), b = integrals(move<3>(f, 10 * T));
    s.check("  its energy over ten turns", b.energy - a.energy, 1e-9);
    s.check("  its angular momentum, none", norm(b.angular_momentum), 1e-11);
  }
  {
    const auto p = planets(1e-3, {1, 1.8, 3.1});
    const auto e = move<4>(p, 50, {1e-14, 1e-14});
    const double h = 2 * pi / 40;
    const std::size_t n = static_cast<std::size_t>(std::lround(50 / h));
    const auto ex = move<4>(p, n * h, {1e-14, 1e-14});
    const double d1 = apart(wisdom_holman(p, h, n), ex), d2 = apart(wisdom_holman(p, h / 2, 2 * n), ex);
    s.check("Wisdom and Holman against DOP853, 8 revolutions", d1, 1e-4);
    s.require("  of second order", std::log2(d1 / d2) > 1.9 && std::log2(d1 / d2) < 2.1, std::to_string(std::log2(d1 / d2)));
    const auto q = planets(1e-5, {1, 1.8, 3.1});
    const double small = apart(wisdom_holman(q, h, n), move<4>(q, n * h, {1e-14, 1e-14}));
    s.require("  its error as the planets' masses", d1 / small > 70 && d1 / small < 140, std::to_string(d1 / small));
    s.check("  its path retraced backwards", apart(wisdom_holman(wisdom_holman(p, h, 5000), -h, 5000), p), 1e-9);
    const double E0 = integrals(p).energy;
    double early = 0, late = 0;
    wisdom_holman(p, h, 400000, 20, [&](std::size_t k, const System& x) {
      const double d = std::fabs(integrals(x).energy / E0 - 1);
      (k <= 40000 ? early : late) = std::max(k <= 40000 ? early : late, d);
    });
    s.check("  its energy over 10,000 revolutions", late, 2e-6);
    s.require("  within the bound of the first thousand", late < 1.5 * early, std::to_string(late / early));
    (void)e;
  }
  {
    // A cluster of 24 stars by Plummer's law, in N-body units.
    calx::random::Stream g(11, 0, 0, 0);
    System c;
    auto direction = [&](double n) {
      const double z = 2 * g.uniform() - 1, a = 2 * pi * g.uniform(), w = std::sqrt(1 - z * z);
      return Vec3{n * w * std::cos(a), n * w * std::sin(a), n * z};
    };
    for (int i = 0; i < 24; i++) {
      const double r = 1 / std::sqrt(std::pow(0.02 + 0.95 * g.uniform(), -2.0 / 3) - 1);
      double q, y;
      do q = g.uniform(), y = 0.1 * g.uniform(); while (y > q * q * std::pow(1 - q * q, 3.5));
      c.push_back({1.0 / 24, direction(r), direction(q * std::sqrt(2.0) * std::pow(1 + r * r, -0.25))});
    }
    to_centre_of_mass(c);
    const auto a = hermite(c, 1, 0.02), b = hermite(c, 1, 0.005), e = hermite(c, 1, 0.0002);
    const double ratio = apart(a.system, e.system) / apart(b.system, e.system), steps = double(b.steps) / a.steps;
    s.require("Hermite's scheme: the error falls as the fourth power of the step", std::log(ratio) / std::log(steps) > 3.3, std::to_string(std::log(ratio) / std::log(steps)));
    s.check("  the cluster's energy", relative(integrals(b.system).energy, integrals(c).energy), 1e-6);
  }
  {
    const auto quiet = megno<3>(planets(1e-4, {1, 2.2}), 2 * pi * 2000);
    s.check("MEGNO tends to 2 on a quiet system", quiet.mean - 2, 0.1);
    const auto crowded = megno<3>(planets(1e-3, {1, 1.15}, 0.02), 2 * pi * 400);
    s.require("  and grows on a crowded one", crowded.mean > 4, std::to_string(crowded.mean) + ", λ ≈ " + std::to_string(crowded.lyapunov));
    s.check("Gladman's separation for two Earths about the Sun, 0.0436", hill_stability_separation(3e-6, 3e-6, 1) - 0.04364, 1e-4);
  }
  return s.done();
}
