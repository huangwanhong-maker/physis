// Checks of a black hole's ringing against the tables of Leaver (1985) and of Berti, Cardoso and Starinets (2009).

#include <algorithm>
#include <cmath>

#include <calx/verification/check.hpp>
#include <physis/gravitation/ringdown.hpp>

namespace pg = physis::gravitation;

int main() {
  calx::verification::Suite s;
  const auto off = [](std::complex<double> a, double re, double im) { return std::max(std::fabs(a.real() - re), std::fabs(a.imag() - im)); };
  s.check("without spin, (2, 2, 0): Mω = 0.373672 − 0.088962i", off(pg::ringing_mode(2, 2, 0, 0).omega, 0.373672, -0.088962), 1e-6);
  s.check("its overtones, 0.346711 − 0.273915i and 0.301053 − 0.478277i", std::max(off(pg::ringing_mode(2, 2, 1, 0).omega, 0.346711, -0.273915), off(pg::ringing_mode(2, 2, 2, 0).omega, 0.301053, -0.478277)), 1e-6);
  s.check("(3, 3, 0): 0.599443 − 0.092703i", off(pg::ringing_mode(3, 3, 0, 0).omega, 0.599443, -0.092703), 1e-6);
  s.check("light's (1, 0, 0): 0.248263 − 0.092488i", off(pg::ringing_mode(1, 0, 0, 0, -1).omega, 0.248263, -0.092488), 1e-6);
  s.check("a scalar's (0, 0, 0): 0.110455 − 0.104896i", off(pg::ringing_mode(0, 0, 0, 0, 0).omega, 0.110455, -0.104896), 1e-6);
  s.check("spin 0.7, (2, 2, 0): 0.532600 − 0.080793i", off(pg::ringing_mode(2, 2, 0, 0.7).omega, 0.532600, -0.080793), 1e-6);
  {
    const auto p = pg::ringing_mode(2, -2, 0, 0.4).omega, q = pg::ringing_mode(2, 2, 0, -0.4).omega;
    s.check("turning against the hole: m → −m is a → −a", std::abs(p - q), 1e-10);
  }
  {
    // Echeverria's fit (1989) as Berti, Cardoso and Will (2006) give it: f₁ + f₂(1 − a)^f₃
    double w = 0;
    for (double a : {0.1, 0.5, 0.8, 0.95}) { const auto m = pg::ringing_mode(2, 2, 0, a); w = std::max({w, std::fabs(m.omega.real() / (1.5251 - 1.1568 * std::pow(1 - a, 0.1292)) - 1), std::fabs(m.quality() / (0.7 + 1.4187 * std::pow(1 - a, -0.499)) - 1)}); }
    s.check("along the spin against the fit of Berti, Cardoso and Will (relative)", w, 0.04);
  }
  {
    // waves of high ℓ ride the circle of light: Mω → (ℓ + ½ − i/2)/√27
    const auto m = pg::ringing_mode(12, 12, 0, 0).omega;
    s.check("high ℓ rings at the circle of light (relative)", std::max(std::fabs(m.real() * std::sqrt(27.0) / 12.5 - 1), std::fabs(m.imag() * std::sqrt(27.0) / -0.5 - 1)), 0.01);
  }
  return s.done();
}
