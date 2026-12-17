// Checks of the waves of an inspiral: the quadrupole's closed forms, Peters' ellipses, and the phase derived again from the energy and the flux.

#include <algorithm>
#include <array>
#include <cmath>

#include <calx/integrators/dop853.hpp>
#include <calx/verification/check.hpp>
#include <physis/gravitation/inspiral.hpp>

namespace pg = physis::gravitation;

int main() {
  using std::numbers::pi;
  calx::verification::Suite s;
  constexpr double sun = 4.925490947641267e-6;
  {
    const double c = pg::chirp_mass(1.4 * sun, 1.4 * sun), f = 100, h = 1e-3;
    s.check("ḟ is −1/(dt/df) of the time left (relative)", std::fabs(pg::frequency_drift(c, f) * (pg::time_to_merger(c, f - h) - pg::time_to_merger(c, f + h)) / (2 * h) - 1), 1e-8);
    // in the orbit's terms: f = Ω/π, Ω² = M/a³, h = 4 m₁m₂/(a d)
    const double m1 = 3 * sun, m2 = 1.2 * sun, a = 1e-3, om = std::sqrt((m1 + m2) / (a * a * a));
    s.check("the strain is 4m₁m₂/(ad) (relative)", std::fabs(pg::circular_strain(pg::chirp_mass(m1, m2), om / pi, 7.0) / (4 * m1 * m2 / (a * 7)) - 1), 1e-13);
    s.check("the time left is Peters' a⁴/4β (relative)", std::fabs(pg::time_to_merger(pg::chirp_mass(m1, m2), om / pi) / pg::orbit_lifetime(m1, m2, a, 0) - 1), 1e-13);
  }
  {
    double w = 0;
    for (double e : {0.1, 0.5, 0.8}) { double sum = 0; for (int n = 1; n < 400; n++) sum += pg::harmonic_power(n, e); w = std::max(w, std::fabs(sum / pg::eccentric_enhancement(e) - 1)); }
    s.check("the harmonics' power adds to F(e) (relative)", w, 1e-10);
    // Hulse and Taylor's pulsar: 1.4398 and 1.3886 M_☉, 7.7519 h, e = 0.6171: Ṗ = −2.402 × 10⁻¹², merging in 3 × 10⁸ years
    const double m1 = 1.4398 * sun, m2 = 1.3886 * sun, P = 27906.9795865, e = 0.6171334, a = std::cbrt((m1 + m2) * std::pow(P / (2 * pi), 2));
    const double pdot = -192 * pi / 5 * std::pow(2 * pi * pg::chirp_mass(m1, m2) / P, 5.0 / 3) * pg::eccentric_enhancement(e);
    s.check("the pulsar of Hulse and Taylor quickens by 2.4025 × 10⁻¹² (Weisberg and Huang 2016; relative)", std::fabs(pdot / -2.40263e-12 - 1), 3e-4);
    s.check("and has 301 million years left (Myr)", std::fabs(pg::orbit_lifetime(m1, m2, a, e) / 3.15576e13 - 301), 2);
    // the integral against a and e followed by Peters' equations
    const double beta = 64.0 / 5 * m1 * m2 * (m1 + m2), T = pg::orbit_lifetime(m1, m2, 1e-2, 0.7);
    const auto r = calx::integrators::dop853<2>([&](double, const calx::integrators::Vec<2>& y, calx::integrators::Vec<2>& d) {
      const double q = 1 - y[1] * y[1];
      d[0] = -beta / (y[0] * y[0] * y[0] * std::pow(q, 3.5)) * (1 + 73.0 / 24 * y[1] * y[1] + 37.0 / 96 * std::pow(y[1], 4));
      d[1] = -19.0 / 12 * beta * y[1] / (std::pow(y[0], 4) * std::pow(q, 2.5)) * (1 + 121.0 / 304 * y[1] * y[1]);
    }, 0, {1e-2, 0.7}, 0.9 * T, {.absolute = 1e-14, .relative = 1e-12}, [](const auto&) { return true; });
    s.check("an ellipse's end by the integral and by following it (relative)", std::fabs(0.9 + pg::orbit_lifetime(m1, m2, r.x[0], r.x[1]) / T - 1), 1e-9);
  }
  {
    // ψ″(f) = 2π dt/df·…: d²ψ/dΩ² = −2 (dE/dΩ)/F as series in v (Damour, Iyer and Sathyaprakash 2001). With E and F (Blanchet 2014, eqs. 232, 314) the series of
    // E′/F = −(5M/32η) v^{−9} Σ c_k v^k gives ψ_k = c_k · 40/((k − 5)(k − 8)); at k = 5 and at v⁶ ln v the logarithms
    double worst = 0;
    for (double eta : {0.25, 0.16, 0.05}) {
      const double p2 = pi * pi;
      std::array<double, 8> e{1, 0, -(9 + eta) / 12, 0, -(81 - 57 * eta + eta * eta) / 24, 0, -(675.0 / 64 - (34445.0 / 576 - 205 * p2 / 96) * eta + 155.0 / 96 * eta * eta + 35.0 / 5184 * eta * eta * eta), 0};
      const double L = 1712.0 / 105;  // of −ln v at v⁶
      const std::array<double, 8> f{1, 0, -(1247.0 / 336 + 35.0 / 12 * eta), 4 * pi, -44711.0 / 9072 + 9271.0 / 504 * eta + 65.0 / 18 * eta * eta, -(8191.0 / 672 + 583.0 / 24 * eta) * pi,
                                    6643739519.0 / 69854400 + 16 * p2 / 3 - L * (std::numbers::egamma + std::log(4)) + (41 * p2 / 48 - 134543.0 / 7776) * eta - 94403.0 / 3024 * eta * eta - 775.0 / 324 * eta * eta * eta,
                                    (-16285.0 / 504 + 214745.0 / 1728 * eta + 193385.0 / 3024 * eta * eta) * pi};
      std::array<double, 8> inv{}, c{};
      inv[0] = 1;
      for (std::size_t k = 1; k < 8; k++) for (std::size_t j = 1; j <= k; j++) inv[k] -= f[j] * inv[k - j];
      for (std::size_t k = 0; k < 8; k++) for (std::size_t j = 0; j <= k; j++) c[k] += e[j] * (2 + static_cast<double>(j)) / 2 * inv[k - j];
      const pg::BinaryWaves b{0.5 * (1 + std::sqrt(1 - 4 * eta)), 0.5 * (1 - std::sqrt(1 - 4 * eta))};
      const auto psi = b.series();
      for (int k : {0, 2, 3, 4, 7}) worst = std::max(worst, std::fabs(psi.plain[static_cast<std::size_t>(k)] - c[static_cast<std::size_t>(k)] * 40 / ((k - 5.0) * (k - 8.0))) / (1 + std::fabs(psi.plain[static_cast<std::size_t>(k)])));
      worst = std::max(worst, std::fabs(psi.log[5] / (-40.0 / 3 * c[5]) - 1));
      // at k = 6: with c₆ + L ln v, ψ₆ = 40/(1·−2)[c₆ + L ln v + L·(derivative)], v^q ln v integrated twice in v³
      const double g = -20;
      worst = std::max(worst, std::fabs(psi.log[6] / (g * L) - 1));
      const double shift = -(1.0 / (6 - 5) + 1.0 / (6 - 8));
      worst = std::max(worst, std::fabs(psi.plain[6] / (g * (c[6] + L * shift)) - 1));
    }
    s.check("every ψ_k from the energy and the flux (relative)", worst, 1e-11);
  }
  {
    const pg::BinaryWaves a{1, 1e-9, 0.6, 0}, b{1, 1, 0, 0, 400};
    s.check("spin of a great mass: 113χ/3 at v³, −405χ²/8 at v⁴", std::max(std::fabs(a.series().plain[3] + 16 * pi - 113.0 / 3 * 0.6), std::fabs(a.series().plain[4] - 15293365.0 / 508032 + 405.0 / 8 * 0.36)), 1e-6);
    const pg::BinaryWaves n{1, 1};
    const double f = 1e-3, v = n.speed(f);
    s.check("tides: −(39/2)Λ̃ v¹⁰", std::fabs((b.phase(f) - n.phase(f)) / (-3 / (128 * 0.25) * 19.5 * 400 * std::pow(v, 5)) - 1), 1e-9);
    s.check("Λ̃ of equal bodies is Λ", std::fabs(pg::combined_tides(1, 1, 300, 300) - 300), 1e-12);
  }
  return s.done();
}
