// Checks of physis/gravitation/secular.hpp: Laplace's coefficients by their series; Jupiter and Saturn as Murray and Dermott (1999, §7.3) give them; the eccentricities of two planets over a
// secular cycle against their motion by Wisdom and Holman's map.

#include <calx/verification/check.hpp>
#include <physis/gravitation/n_body.hpp>
#include <physis/gravitation/secular.hpp>

using namespace physis::gravitation;
using calx::verification::relative;
constexpr double pi = std::numbers::pi, deg = pi / 180;

int main() {
  calx::verification::Suite s;
  {
    double worst = 0;
    for (double a : {0.1, 0.5, 0.9})
      for (int j : {0, 1, 3}) {
        // ½b = (s)_j/j! αʲ ₂F₁(s, s + j; j + 1; α²)
        const double q = 1.5;
        double lead = 1, term = 1, sum = 1;
        for (int k = 0; k < j; k++) lead *= (q + k) / (k + 1) * a;
        for (int k = 0; k < 2000; k++) term *= (q + k) * (q + j + k) / ((j + 1.0 + k) * (k + 1.0)) * a * a, sum += term;
        worst = std::max(worst, relative(laplace_coefficient(q, j, a), 2 * lead * sum));
      }
    s.check("Laplace's coefficients against their series", worst, 1e-12);
  }
  {
    const double star = std::pow(0.9856076686 * 365.25 * deg, 2);  // au³/yr²
    const LaplaceLagrange L(star, {{star * 9.54786e-4, 5.202545, 0.0474622, 1.30667 * deg, 13.983865 * deg, 100.0381 * deg}, {star * 2.85837e-4, 9.554841, 0.0575481, 2.48795 * deg, 88.719425 * deg, 113.1334 * deg}});
    // Their mean motions are the observed ones, 4 parts in 10⁴ from Kepler's law at these semi-major axes.
    s.check("Jupiter and Saturn: A₁₁ = 0.00203738° a year", relative(L.A(0, 0) / deg, 0.00203738), 6e-4);
    s.check("  A₂₁ = −0.00328007°", relative(L.A(1, 0) / deg, -0.00328007), 6e-4);
    s.check("  g₁ = 9.63435e-4° a year", relative(L.eccentricity_frequencies[0] / deg, 9.63435e-4), 6e-4);
    s.check("  g₂ = 6.09908e-3°", relative(L.eccentricity_frequencies[1] / deg, 6.09908e-3), 6e-4);
    s.check("  f₁ = −7.06251e-3°, the other none", relative(L.inclination_frequencies[0] / deg, -7.06251e-3) + std::fabs(L.inclination_frequencies[1] / deg), 6e-4);
    const auto a = L.at(0), b = L.at(7e4);
    s.check("  at the epoch, the elements given", std::fabs(a[1].e - 0.0575481) + std::fabs(a[0].i - 1.30667 * deg), 1e-14);
    const auto c = [&](const std::vector<Planet>& p) {  // the deficit of angular momentum
      return 9.54786e-4 * std::sqrt(5.202545) * p[0].e * p[0].e + 2.85837e-4 * std::sqrt(9.554841) * p[1].e * p[1].e;
    };
    s.check("  the deficit of angular momentum kept, nearly (the two-body masses)", relative(c(b), c(a)), 2e-3);
  }
  {
    const double m = 3e-5;
    const std::vector<Planet> p{{m, 1, 0.02, 0.01, 0.4, 0.2}, {2 * m, 2.3, 0.01, 0.02, 2.5, 1.2}};
    const LaplaceLagrange L(1, p);
    System x{{1, {0, 0, 0}, {0, 0, 0}}};
    for (const auto& q : p) {
      physis::mechanics::Elements o;
      o.e = q.e, o.p = q.a * (1 - q.e * q.e), o.i = q.i, o.raan = q.node, o.argp = q.periapsis - q.node, o.nu = 1;
      const auto r = physis::mechanics::state(o, 1 + q.gm);
      x.push_back({q.gm, r[0], r[1]});
    }
    to_centre_of_mass(x);
    const double T = 2 * pi / (L.eccentricity_frequencies[1] - L.eccentricity_frequencies[0]), h = 2 * pi / 20;
    const std::size_t n = static_cast<std::size_t>(T / h);
    double worst = 0, least = 1, most = 0;
    wisdom_holman(x, h, n, n / 100, [&](std::size_t k, const System& y) {
      const auto e = L.at(k * h);
      for (int i = 0; i < 2; i++) {
        const auto& b = y[i + 1];
        const Vec3 r{b.r[0] - y[0].r[0], b.r[1] - y[0].r[1], b.r[2] - y[0].r[2]}, v{b.v[0] - y[0].v[0], b.v[1] - y[0].v[1], b.v[2] - y[0].v[2]};
        const double ecc = physis::mechanics::elements(r, v, 1 + b.gm).e;
        worst = std::max(worst, std::fabs(ecc - e[i].e));
        if (i == 0) least = std::min(least, ecc), most = std::max(most, ecc);
      }
    });
    s.require("two planets exchange their eccentricities over a secular cycle", most - least > 0.003, std::to_string(least) + " to " + std::to_string(most) + " in " + std::to_string(int(T / (2 * pi))) + " revolutions");
    s.check("  as Laplace and Lagrange say", worst, 6e-4);
  }
  return s.done();
}
