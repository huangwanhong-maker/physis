// Checks of light about a hole and of the disc it shows: the bending against an elliptic integral, capture at the shadow's edge, the disc's power against
// its efficiency, and the redshifts against closed forms.

#include <algorithm>
#include <cmath>

#include <calx/quadrature/gauss_kronrod.hpp>
#include <calx/verification/check.hpp>
#include <physis/gravitation/kerr_light.hpp>

namespace pg = physis::gravitation;

int main() {
  using std::numbers::pi;
  calx::verification::Suite s;
  {
    double w = 0;
    for (double b : {5.3, 6.0, 10.0, 100.0}) {
      const auto t = pg::trace(0, pi / 2, -b, 0);
      // φ = 2∫₀^{u₁} du/√(1/b² − u² + 2u³), u₁ its least root
      const double u1 = calx::solvers::brent([&](double u) { return 1 / (b * b) - u * u + 2 * u * u * u; }, 0, 1.0 / 3, 1e-16).x;
      const double f = 2 * calx::quadrature::integrate([&](double q) { const double u = u1 * (1 - q * q), P = 2 * (u * u + u * u1 + u1 * u1) - (u + u1); return 2 * u1 * q / std::sqrt(std::max(1e-300, -(u1 * q * q) * P)); }, 0, 1, 0, 1e-12).value;
      w = std::max(w, std::fabs(std::fabs(t.turned) / f - 1));
    }
    s.check("without spin light turns as the integral says, from 5.3 M to 100 M (relative)", w, 3e-8);
    const double b = 2000;
    s.check("and bends by 4M/b + 15πM²/4b² far out (of that)", std::fabs((std::fabs(pg::trace(0, pi / 2, -b, 0, 4, 1e-12).turned) - pi) / (4 / b + 15 * pi / (4 * b * b)) - 1), 1e-4);
    s.check("it is caught within √27 M and not without", pg::trace(0, 1, 0, std::sqrt(27.0) - 1e-4, 99).captured && !pg::trace(0, 1, 0, std::sqrt(27.0) + 1e-4, 99).captured ? 0 : 1, 0);
  }
  {
    // the edge of the shadow of a fast hole: its spherical photon orbits
    const physis::spacetime::Kerr k{1.0, 0.94};
    const double th = 1.2;
    int wrong = 0;
    for (double r : {1.6, 2.0, 2.6, 3.2}) {
      const auto o = pg::spherical_photon_orbit(k, r);
      const double al = -o.xi / std::sin(th), b2 = o.eta + 0.94 * 0.94 * std::pow(std::cos(th), 2) - std::pow(o.xi / std::tan(th), 2);
      if (!(b2 > 0)) continue;
      const double be = std::sqrt(b2), c = 1.5;  // a point within
      wrong += !pg::trace(0.94, th, c + (al - c) * 0.999, be * 0.999, 99).captured || pg::trace(0.94, th, c + (al - c) * 1.001, be * 1.001, 99).captured;
    }
    s.check("with spin 0.94 the shadow ends on its spherical orbits", wrong, 0);
  }
  for (double a : {0.0, 0.7, 0.998}) {
    const pg::ThinDisc d(a);
    const double r0 = d.inner();
    const double L = calx::quadrature::integrate([&](double q) { const double r = r0 / (q * q); return 4 * pi * r * d.energy(r) * d.flux(r) * 2 * r0 / (q * q * q); }, 1e-9, 1, 0, 1e-11).value;
    s.check("the disc's light is the energy its matter loses: 1 − E_ms at spin " + std::to_string(a).substr(0, 5) + " (relative)", std::fabs(L / d.efficiency() - 1), 2e-7);
    s.check("and far out 3Ṁ/8πr³ (relative)", std::fabs(d.flux(1e8) * 8 * pi * 1e24 / 3 - 1), 1e-3);
  }
  {
    const pg::ThinDisc d(0);
    s.check("seen from above a ring at r is redder by √(1 − 3/r)", std::fabs(d.redshift(10, 0) - std::sqrt(0.7)), 1e-14);
    const double g = std::sqrt(1 - 0.3) / (1 - std::sqrt(0.1) * 1.0 / std::sqrt(1 - 0.2));
    s.check("and edge-on, toward the eye along its path, by √(1 − 3/r)/(1 − √(1/r)/√(1 − 2/r))", std::fabs(d.redshift(10, 10 / std::sqrt(0.8)) - g), 1e-14);
    const double b = 20.0, r = pg::trace(0, 1e-3, b, 0).crossings.at(0).radius;
    s.check("from above, the ring of radius r stands at b = r + 1 nearly (Gralla and Lupsasca)", std::fabs(b - r - 1), 0.1);
  }
  {
    calx::scheduler::ThreadPool pool(4);
    const pg::ThinDisc d(0, 40);
    const auto v = pg::view_disc(d, 80 * pi / 180, 45, 90, 60, pool);
    double left = 0, right = 0;
    int dark = 0, second = 0;
    for (std::size_t j = 0; j < v.height; j++) for (std::size_t i = 0; i < v.width; i++) {
      const auto& p = v.pixels[j * v.width + i];
      dark += p.shadow; second += p.order == 1;
      if (p.order == 0) (i < v.width / 2 ? left : right) += std::pow(p.redshift, 4) * d.flux(p.radius);
    }
    s.check("Luminet's picture: the side that comes toward the eye is the brighter, several times (inverted)", right / left, 0.4);
    s.check("with a dark heart and the disc's underside about it", dark > 0 && second > 0 ? 0 : 1, 0);
    // from the equator's far side one sees over the hole: the top of the image is the far disc
    const auto& top = v.pixels[(v.height / 2 - 8) * v.width + v.width / 2];
    s.check("and above the hole the far side of the disc, lifted (its azimuth less π)", std::fabs(std::fabs(std::remainder(top.azimuth, 2 * pi)) - pi), 0.3);
    const auto line = pg::line_profile(pg::ThinDisc(0, 20), 30 * pi / 180, [](double r) { return std::pow(r, -3); }, 0, 1.6, 160, pool, 160);
    double lo = 9, hi = 0, mean = 0;
    std::size_t peak = 0;
    for (std::size_t k = 0; k < line.size(); k++) { const double g = (static_cast<double>(k) + 0.5) * 0.01; if (line[k] > 0) { lo = std::min(lo, g); hi = std::max(hi, g); } mean += g * line[k]; if (line[k] > line[peak]) peak = k; }
    s.check("a line from 6 to 20 M at 30°: from 0.56 to 1.07 of its energy (Fabian et al. 1989; greatest difference)", std::max(std::fabs(lo - 0.565), std::fabs(hi - 1.07)), 0.03);
    s.check("its blue horn the taller", peak > line.size() * mean / 1.6 ? 0 : 1, 0);
  }
  return s.done();
}
