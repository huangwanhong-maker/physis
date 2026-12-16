// Checks of physis/gravitation/post_newtonian.hpp: Mercury's 42.98″ a century, in closed form and integrated; the double pulsar's own of B1913+16 with its loss of period and the years it has
// left; Einstein, Infeld and Hoffmann's equations against the test body's and, for two comparable masses, against the closed form; frame dragging for LAGEOS and the gyroscopes of Gravity
// Probe B; light bent and delayed; the clocks of GPS.

#include <calx/verification/check.hpp>
#include <physis/gravitation/post_newtonian.hpp>

using namespace physis::gravitation;
using calx::verification::relative;
namespace me = physis::mechanics;
namespace dy = physis::dynamics;
constexpr double pi = std::numbers::pi, arcsec = pi / 648000, au = 149597870700.0, gm_sun = 1.32712440041e20, year = 365.25 * 86400;

int main() {
  calx::verification::Suite s;
  {
    const double a = 0.38709893 * au, e = 0.20563069, P = 2 * pi * std::sqrt(a * a * a / gm_sun);
    const double each = periapsis_advance(a, e, gm_sun);
    s.check("Mercury's perihelion, 42.98″ a century", each / P * 100 * year / arcsec - 42.98, 0.005, "″");
    auto f = [&](double, const std::array<double, 6>& x) {
      const std::array<double, 3> r{x[0], x[1], x[2]}, v{x[3], x[4], x[5]};
      const double k = -1 / std::pow(dot(r, r), 1.5);
      const auto g = relativistic_acceleration<double>(r, v, 1, 100);
      return std::array<double, 6>{x[3], x[4], x[5], k * r[0] + g[0], k * r[1] + g[1], k * r[2] + g[2]};
    };
    // In units with c = 100, periapsis to periapsis.
    const double q = 1 - 0.2056;
    const auto p = dy::flow_until<6>(f, 0, {q, 0, 0, 0, std::sqrt(1.2056 / q), 0}, 20, [](double, const std::array<double, 6>& x) { return x[0] * x[3] + x[1] * x[4]; }, calx::integrators::Crossing::rising, 1, {1e-14, 1e-14});
    s.check("  integrated, to the next order", relative(std::atan2(p.x[1], p.x[0]), periapsis_advance(1, 0.2056, 1, 100)), 2e-3);
  }
  {
    const double P = 27906.979586, e = 0.6171340, g1 = 1.438 * gm_sun, g2 = 1.390 * gm_sun, a = std::cbrt((g1 + g2) * P * P / (4 * pi * pi));
    s.check("PSR B1913+16: the periastron, 4.2266° a year", periapsis_advance(a, e, g1 + g2) / P * year * 180 / pi - 4.2266, 0.003, "deg");
    s.check("  the period's loss, −2.4026e-12", relative(period_decay(a, e, g1, g2), -2.40263e-12), 1e-3);
    const double left = merger_time(a, e, g1, g2);
    s.check("  about 300 million years left", left / year / 1e6 - 301, 4, "Myr");
    // Followed down by the rates themselves, in log a.
    auto f = [&](double, const std::array<double, 2>& x) { const auto d = radiation_decay(x[0] * a, x[1], g1, g2); return std::array<double, 2>{d.a / a * left, d.e * left}; };
    const auto h = dy::flow<2>(f, 0, {1, e}, 0.7, {1e-12, 1e-12}).x;
    s.check("  as the rates themselves say", relative(0.7 * left + merger_time(h[0] * a, h[1], g1, g2), left), 1e-9);
    s.check("  a circle's quarter-power law", relative(merger_time(a, 1e-7, g1, g2), a * a * a * a / (4 * -radiation_decay(a, 0, g1, g2).a * a * a * a)), 1e-6);
  }
  {
    const Vec3 r{0.8, 0.3, -0.2}, v{0.2, 1.1, 0.1};
    const System t{{1, {0, 0, 0}, {0, 0, 0}}, {0, r, v}};
    const auto a = einstein_infeld_hoffmann(t, 50);
    const auto b = relativistic_acceleration<double>(r, v, 1, 50);
    const double k = 1 / std::pow(dot(r, r), 1.5);
    s.check("Einstein, Infeld and Hoffmann, for a body of no mass", norm({a[1][0] + k * r[0] - b[0], a[1][1] + k * r[1] - b[1], a[1][2] + k * r[2] - b[2]}), 1e-15);
    const double m1 = 0.6, m2 = 0.4, e = 0.3, q = 1 - e, w = std::sqrt((1 + e) / q), c = 200;
    auto f = [&](double, const std::array<double, 12>& x) {
      const System y = unpack<2>(x, {m1, m2});
      const auto g = einstein_infeld_hoffmann(y, c);
      std::array<double, 12> d;
      for (int k2 = 0; k2 < 6; k2++) d[k2] = x[k2 + 6], d[k2 + 6] = g[k2 / 3][k2 % 3];
      return d;
    };
    const System y{{m1, {-m2 * q, 0, 0}, {0, -m2 * w, 0}}, {m2, {m1 * q, 0, 0}, {0, m1 * w, 0}}};
    const auto p = dy::flow_until<12>(f, 0, pack<2>(y), 20, [](double, const std::array<double, 12>& x) { return (x[3] - x[0]) * (x[9] - x[6]) + (x[4] - x[1]) * (x[10] - x[7]); }, calx::integrators::Crossing::rising, 1, {1e-14, 1e-14});
    s.check("  for masses 0.6 and 0.4, the periapsis's advance", relative(std::atan2(p.x[4] - p.x[1], p.x[3] - p.x[0]), periapsis_advance(1, e, 1, c)), 2e-3);
  }
  {
    const double mu = 3.986004415e14, j = 9.80e8;
    s.check("LAGEOS's node dragged, 30.7 mas a year", lense_thirring_node_rate(12270e3, 0.0045, mu, j) * year / arcsec * 1e3 - 30.7, 0.3, "mas");
    s.check("Gravity Probe B's gyroscopes, 6.61″ a year by the mass", geodetic_precession_rate(7027.4e3, mu) * year / arcsec - 6.61, 0.01, "″");
    // The node's rate integrated, on a polar orbit, j made large.
    const double c = 100, J = 0.5;
    auto f = [&](double, const std::array<double, 6>& x) {
      const Vec3 r{x[0], x[1], x[2]}, v{x[3], x[4], x[5]};
      const double k = -1 / std::pow(dot(r, r), 1.5);
      const auto g = frame_dragging_acceleration(r, v, 1, {0, 0, J}, c);
      return std::array<double, 6>{x[3], x[4], x[5], k * r[0] + g[0], k * r[1] + g[1], k * r[2] + g[2]};
    };
    const double T = 2 * pi * 50;
    const auto x = dy::flow<6>(f, 0, {1, 0, 0, 0, 0, 1}, T, {1e-14, 1e-14}).x;
    const auto o = me::elements({x[0], x[1], x[2]}, {x[3], x[4], x[5]}, 1);
    s.check("  frame dragging integrated over 50 revolutions", relative(std::remainder(o.raan, 2 * pi) / T, lense_thirring_node_rate(1, 0, 1, J, c)), 1e-2);
  }
  {
    s.check("light at the Sun's limb, 1.751″", light_deflection(6.957e8, gm_sun) / arcsec - 1.751, 1e-3, "″");
    // Shapiro's delay is the integral of 2μ/(c³r) along the line.
    const Vec3 A{-3, 0.2, 0}, B{5, 0.4, 0};
    const double d = norm({B[0] - A[0], B[1] - A[1], 0});
    const double I = calx::quadrature::integrate([&](double x) { return 2 * d / std::hypot(A[0] + x * (B[0] - A[0]), A[1] + x * (B[1] - A[1])); }, 0, 1, 0, 1e-12).value;
    s.check("Shapiro's delay is the potential's integral along the ray", relative(shapiro_delay(norm(A), norm(B), d, 1, 1), I), 1e-10);
    const double gps = orbital_clock_rate(26561.75e3, 3.986004415e14) + 6.969290134e-10;  // beside a clock on the geoid, its rate W₀/c²
    s.check("a GPS clock gains 4.4647e-10", relative(gps, 4.4647e-10), 1e-4);
    s.check("  and wavers by 45.8 ns at e = 0.02", orbital_clock_periodic(26561.75e3, 0.02, -pi / 2, 3.986004415e14) * 1e9 - 45.79, 0.05, "ns");
  }
  return s.done();
}
