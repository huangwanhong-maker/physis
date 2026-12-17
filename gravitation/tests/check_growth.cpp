// Checks of growth under gravity and of a sphere's collapse (growth.hpp).
//
// - Flat matter with a cosmological constant against mpmath's hypergeometric function (D and f, Ω_m from 0.1 to
//   1, a from 0.01 to 3), and Heath's integral against it and against the equation in curved universes;
// - matter with light alone: Mészáros's D = a + (2/3) a_eq; the second order −(3/7) D² with matter alone;
// - f near Ω_m(a)^{0.55}; the second order near −(3/7) Ω_m^{−1/143} D² (Bouchet et al. 1995);
// - a sphere with matter alone: δ_c = (3/20)(12π)^{2/3}, Δ = 18π², (3π/4)² at its turning, half the radius;
// - with a cosmological constant: Bryan and Norman's fit of Δ (1998, ApJ 495, 80, eq. 6), Nakamura and Suto's
//   of δ_c (1997), and a sphere integrated in time from a small contrast to its collapse.

#include <cmath>
#include <numbers>
#include <vector>

#include <calx/verification/check.hpp>
#include <physis/gravitation/growth.hpp>

namespace pg = physis::gravitation;

int main() {
  calx::verification::Suite s;
  const double pi = std::numbers::pi, H = pg::hubble_rate(70);
  const auto off = [](double a, double b) { return std::fabs(a / b - 1); };
  {
    struct Row { double om, a, d, f; };
    std::vector<Row> rows;
#define U(h0, om, orad, ode, w0, wa)
#define Z(z, dc, dm, dl, b, t, a, v)
#define G(om, a, d, f) rows.push_back({om, a, d, f});
#include "fixtures/universe-reference.inc"
#undef U
#undef Z
#undef G
    double d = 0, f = 0, h = 0, linder = 0, second = 0;
    for (const auto& r : rows) {
      const pg::Growth g(pg::Universe(H, {pg::matter(r.om), pg::cosmological_constant(1 - r.om)}), r.om, 3);
      d = std::max(d, off(g.raw(r.a), r.d));
      f = std::max(f, off(g.rate(r.a), r.f));
      h = std::max(h, off(pg::heath_growth(r.om, 1 - r.om, r.a), r.d));
      if (r.a <= 1) linder = std::max(linder, off(g.rate(r.a), std::pow(g.matter_share(r.a), 0.55)));
      if (r.a <= 1) second = std::max(second, off(g.second(r.a), -3.0 / 7 * std::pow(g.matter_share(r.a), -1.0 / 143) * g.factor(r.a) * g.factor(r.a)));
    }
    s.check("flat matter with Λ: D against ₂F₁(1/3, 1; 11/6; −a³Ω_Λ/Ω_m) (relative)", d, 1e-8);
    s.check("and f = d ln D/d ln a (relative)", f, 1e-8);
    s.check("Heath's integral against it (relative)", h, 1e-12);
    s.check("f within 4% of Ω_m(a)^0.55, down to Ω_m = 0.1 (relative)", linder, 4e-2);
    s.check("D₂ within three thousandths of −(3/7) Ω_m^{−1/143} D² (relative)", second, 3e-3);
  }
  {
    double curved = 0;
    for (const auto& o : std::vector<std::pair<double, double>>{{0.3, 0.0}, {0.4, 0.9}, {1.5, 0.0}}) {
      const pg::Growth g(pg::Universe(H, {pg::matter(o.first), pg::cosmological_constant(o.second)}), o.first);
      for (double a : {0.001, 0.3, 1.0}) curved = std::max(curved, off(g.raw(a), pg::heath_growth(o.first, o.second, a)));
    }
    s.check("curved universes: the equation against Heath's integral (relative)", curved, 1e-8);
    const double om = 0.999, eq = (1 - om) / om;
    const pg::Growth g(pg::Universe(H, {pg::matter(om), pg::radiation(1 - om)}), om);
    double m = 0;
    for (double a : {1e-5, 1e-3, 0.1, 1.0}) m = std::max(m, off(g.raw(a), a + 2 * eq / 3));
    s.check("matter with light: Mészáros's D = a + (2/3) a_eq (relative)", m, 1e-9);
    const pg::Growth e(pg::Universe(H, {pg::matter(1)}), 1);
    double two = 0;
    for (double a : {1e-5, 0.01, 1.0}) two = std::max({two, off(e.factor(a), a), off(e.rate(a), 1), off(e.second(a), -3 * a * a / 7), off(e.second_rate(a), 2)});
    s.check("matter alone: D = a, f = 1, D₂ = −(3/7) a² and its rate 2 (relative)", two, 1e-8);
  }
  {
    const auto e = pg::spherical_collapse(1);
    s.check("a sphere with matter alone: δ_c = (3/20)(12π)^{2/3} = 1.68647 (relative)", off(e.linear_contrast, 0.15 * std::pow(12 * pi, 2.0 / 3)), 1e-12);
    s.check("at rest 18π² = 177.65 times the mean, at half its greatest radius (relative)", std::max(off(e.virial_over_mean, 18 * pi * pi), off(e.radius_ratio, 0.5)), 1e-11);
    s.check("at its turning (3π/4)² = 5.55 times the mean (relative)", off(e.turnaround_contrast, 9 * pi * pi / 16), 1e-11);
    double bryan = 0, suto = 0;
    for (double o : {0.15, 0.3, 0.5, 0.8, 0.99}) {
      const auto c = pg::spherical_collapse(o);
      bryan = std::max(bryan, off(c.virial_over_critical, 18 * pi * pi + 82 * (o - 1) - 39 * (o - 1) * (o - 1)));
      suto = std::max(suto, off(c.linear_contrast, 0.15 * std::pow(12 * pi, 2.0 / 3) * (1 + 0.012299 * std::log10(o))));
    }
    s.check("with Λ: Bryan and Norman's fit of Δ over the critical density (relative)", bryan, 1.1e-2);
    s.check("and Nakamura and Suto's of δ_c (relative)", suto, 1e-3);
  }
  {
    // r and a integrated together from a small contrast; the sphere's collapse at a = 1, δ_c read off the growth
    const double o = 0.3, w = (1 - o) / o;
    const auto c = pg::spherical_collapse(o);
    const double k = c.linear_contrast / (0.6 * pg::heath_growth(o, 1 - o, 1)), a0 = 1e-5;
    // r² ṙ² …: in the variable q with dt = r dq the collapse is smooth: r′² = r + ωr⁴ − κr²
    const double r0 = a0 * (1 - k * a0 / 5);
    calx::integrators::Vec<3> y{r0, std::sqrt(r0 + w * std::pow(r0, 4) - k * r0 * r0), a0};
    const auto f = [&](double, const calx::integrators::Vec<3>& v, calx::integrators::Vec<3>& d) {
      d[0] = v[1];
      d[1] = 0.5 * (1 + 4 * w * v[0] * v[0] * v[0] - 2 * k * v[0]);
      d[2] = v[0] * std::sqrt(1 / v[2] + w * v[2] * v[2]);
    };
    // r touches nothing as the square of q: it is r′ that turns from falling to rising there
    const auto end = calx::integrators::dop853_until<3>(f, 0, y, 100, [](double, const calx::integrators::Vec<3>& v) { return v[1]; }, calx::integrators::Crossing::rising);
    s.check("a sphere integrated from a contrast of 10⁻⁵ falls to nothing when a = 1 (less 1)", std::fabs(end.x[2] - 1), 1e-5);
  }
  int refused = 0;
  const auto refuses = [&](auto&& f) { try { f(); } catch (const std::exception&) { refused++; } };
  refuses([] { pg::spherical_collapse(0); });
  refuses([] { pg::spherical_collapse(1.2); });
  refuses([&] { pg::Growth(pg::Universe(H, {pg::matter(1)}), 0); });
  refuses([&] { pg::Growth(pg::Universe(H, {pg::matter(1)}), 1).factor(2); });
  s.check("shares outside (0, 1], no matter and a later time than asked for are refused (failures)", 4 - refused, 0);
  return s.done();
}
