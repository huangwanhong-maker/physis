// Checks of physis/mechanics/perturbations.hpp and regularisation.hpp: zonal accelerations against the gradient of the potential; the third body against the
// plain difference; the shadow's cone at its edges; the secular rates of J₂, the frozen orbit and the decay by drag against the motion integrated; a sun-synchronous
// orbit; Lidov and Kozai's cycles, averaged and integrated whole; Kustaanheimo and Stiefel's motion through near-collisions and collisions.

#include <calx/verification/check.hpp>
#include <physis/dynamics/transition.hpp>
#include <physis/mechanics/perturbations.hpp>
#include <physis/mechanics/regularisation.hpp>

#include <algorithm>
#include <vector>

using namespace physis::mechanics;
namespace dy = physis::dynamics;
using calx::verification::relative;
constexpr double pi = std::numbers::pi, deg = pi / 180;

static double slope(const std::vector<double>& t, const std::vector<double>& y) {
  double mt = 0, my = 0, a = 0, b = 0;
  for (std::size_t i = 0; i < t.size(); i++) mt += t[i] / t.size(), my += y[i] / t.size();
  for (std::size_t i = 0; i < t.size(); i++) a += (t[i] - mt) * (y[i] - my), b += (t[i] - mt) * (t[i] - mt);
  return a / b;
}

int main() {
  calx::verification::Suite s;
  const double mu = 3.986004415e14, R = 6378136.3, J2 = 1.0826e-3;
  {
    const std::vector<double> J{0.1, -0.03, 0.02, 0.05, -0.01};
    auto U = [&](const Vec3& r) {
      const double n = norm(r), x = r[2] / n;
      const double P[7] = {1, x, (3 * x * x - 1) / 2, (5 * x * x * x - 3 * x) / 2, (35 * std::pow(x, 4) - 30 * x * x + 3) / 8, (63 * std::pow(x, 5) - 70 * x * x * x + 15 * x) / 8,
                           (231 * std::pow(x, 6) - 315 * std::pow(x, 4) + 105 * x * x - 5) / 16};
      double u = 0;
      for (int k = 2; k <= 6; k++) u += J[k - 2] * std::pow(1 / n, k) * P[k] / n;
      return -u;  // the acceleration is its gradient
    };
    const Vec3 r{1.1, -0.7, 0.9};
    const auto a = zonal_acceleration<double>(r, 1, 1, J);
    double worst = 0;
    for (int k = 0; k < 3; k++) {
      auto d = [&](double h) { Vec3 p = r, m = r; p[k] += h; m[k] -= h; return (U(p) - U(m)) / (2 * h); };
      worst = std::max(worst, std::fabs(a[k] - (4 * d(1e-3) - d(2e-3)) / 3));
    }
    s.check("zonal accelerations are the potential's gradient", worst, 1e-11);
    const Vec3 b{3, -8, 2}, x{0.5, 0.4, -0.3};
    const Vec3 d{x[0] - b[0], x[1] - b[1], x[2] - b[2]};
    const auto t = third_body_acceleration<double>(x, b, 2);
    double w = 0;
    for (int k = 0; k < 3; k++) w = std::max(w, std::fabs(t[k] + 2 * (d[k] / std::pow(norm(d), 3) + b[k] / std::pow(norm(b), 3))));
    s.check("the third body's tide", w, 1e-16);
  }
  {
    const double au = 1.495978707e11, Rs = 6.957e8;
    const Vec3 sun{au, 0, 0};
    s.check("full sun before the Earth", sunlight({7e6, 0, 0}, sun, R, Rs) - 1, 0);
    s.check("darkness behind it", sunlight({-7e6, 0, 0}, sun, R, Rs), 0);
    const double umbra = R * au / (Rs - R);
    s.check("the umbra ends at 1.384 million km", umbra / 1e9 - 1.384, 1e-3, "million km");
    s.require("  dark within it, a ring beyond", sunlight({-0.999 * umbra, 0, 0}, sun, R, Rs) == 0 && sunlight({-1.01 * umbra, 0, 0}, sun, R, Rs) > 0 && sunlight({-1.01 * umbra, 0, 0}, sun, R, Rs) < 0.05);
    s.check("half the disc at the geometric edge, nearly", sunlight({-std::sqrt(4.2e7 * 4.2e7 - R * R), R, 0}, sun, R, Rs) - 0.5, 0.02);
    // The overlap of discs against counting points of the Sun's.
    const Vec3 r{-4.2e7, 6.3e6, 0};
    int seen = 0, all = 0;
    for (int i = -400; i <= 400; i++)
      for (int j = -400; j <= 400; j++) {
        const Vec3 p{au, Rs * i / 400.0, Rs * j / 400.0};
        if (i * i + j * j > 160000) continue;
        all++;
        const Vec3 d{p[0] - r[0], p[1] - r[1], p[2] - r[2]};
        const double q = norm(cross(r, d)) / norm(d);
        seen += q > R || dot(r, d) > 0;
      }
    s.check("  the part in sight against the Sun's points", sunlight(r, sun, R, Rs) - double(seen) / all, 2e-3);
  }
  {
    // J₂'s secular rates, at a J₂ small enough for the second order not to count.
    const double small = 1e-6, a = 1.4, e = 0.2, i = 50 * deg;
    Elements o;
    o.e = e, o.p = a * (1 - e * e), o.i = i, o.raan = 1, o.argp = 0.5, o.nu = 0.3;
    const auto x = state(o, 1);
    const std::array<double, 1> J{small};
    auto f = [&](double, const std::array<double, 6>& y) {
      const Vec3 r{y[0], y[1], y[2]};
      const auto c = central_acceleration<double>(r, 1), z = zonal_acceleration<double>(r, 1, 1, J);
      return std::array<double, 6>{y[3], y[4], y[5], c[0] + z[0], c[1] + z[1], c[2] + z[2]};
    };
    const double T = 2 * pi * std::sqrt(a * a * a);
    std::vector<double> t, at, node, peri;
    for (int k = 0; k < 400 * 32; k++) t.push_back(T * k / 32);
    dy::flow_through<6>(f, 0, {x[0][0], x[0][1], x[0][2], x[1][0], x[1][1], x[1][2]}, t, [&](std::size_t, double tt, const std::array<double, 6>& y) {
      const auto q = elements({y[0], y[1], y[2]}, {y[3], y[4], y[5]}, 1);
      at.push_back(tt), node.push_back(q.raan), peri.push_back(q.argp);
    }, {1e-13, 1e-13});
    const auto rates = j2_rates(a, e, i, 1, 1, small);
    s.check("J₂ turns the node at its rate", relative(slope(at, node), rates.node), 1e-3);
    s.check("  and the periapsis", relative(slope(at, peri), rates.periapsis), 1e-3);
    const double year = 2 * pi / (365.2421897 * 86400);
    s.check("a sun-synchronous orbit at 800 km: 98.60°", *inclination_for_node_rate(R + 8e5, 0, year, mu, R, J2) / deg - 98.60, 0.01, "deg");
    s.require("  none above 6,000 km", !inclination_for_node_rate(R + 6.1e6, 0, year, mu, R, J2));
    s.check("the critical inclination 63.4349°", critical_inclination() / deg - 63.4349, 1e-4, "deg");
  }
  {
    // A frozen orbit keeps its eccentricity vector; one started elsewhere circles it.
    const double i = 98.5 * deg, a = R + 7e5, J3 = -2.5324e-6, ef = frozen_eccentricity(a, i, R, J2, J3);
    s.check("the frozen eccentricity at 700 km, 1.04e-3", ef - 1.042e-3, 5e-6);
    const std::array<double, 2> J{J2, J3};
    auto f = [&](double, const std::array<double, 6>& y) {
      const Vec3 r{y[0], y[1], y[2]};
      const auto c = central_acceleration<double>(r, mu), z = zonal_acceleration<double>(r, mu, R, J);
      return std::array<double, 6>{y[3], y[4], y[5], c[0] + z[0], c[1] + z[1], c[2] + z[2]};
    };
    auto wander = [&](double e0, double w0) {
      Elements o;
      o.e = e0, o.p = a * (1 - e0 * e0), o.i = i, o.argp = w0, o.nu = -w0;
      const auto x = state(o, mu);
      // the mean eccentricity vector of each revolution; its extent over 120 days
      const double T = 2 * pi * std::sqrt(a * a * a / mu);
      std::vector<double> t;
      const int revs = 1600, per = 12;
      for (int k = 0; k < revs * per; k++) t.push_back(T * k / per);
      std::vector<std::array<double, 2>> m(revs, {0, 0});
      dy::flow_through<6>(f, 0, {x[0][0], x[0][1], x[0][2], x[1][0], x[1][1], x[1][2]}, t, [&](std::size_t k, double, const std::array<double, 6>& y) {
        const auto q = elements({y[0], y[1], y[2]}, {y[3], y[4], y[5]}, mu);
        m[k / per][0] += q.e * std::cos(q.argp) / per;
        m[k / per][1] += q.e * std::sin(q.argp) / per;
      }, {1e-3, 1e-11});
      std::array<double, 2> c{0, 0};
      double worst = 0;
      for (const auto& v : m) c[0] += v[0] / revs, c[1] += v[1] / revs;
      for (const auto& v : m) worst = std::max(worst, std::hypot(v[0] - c[0], v[1] - c[1]));
      return std::array<double, 3>{worst, c[0], c[1]};
    };
    const auto off = wander(5e-3, 0);
    s.check("the eccentricity vector circles the frozen point", std::hypot(off[1], off[2] - ef), 4e-4);
    s.require("  which one started near hardly leaves", wander(ef, pi / 2)[0] < 0.25 * off[0]);
  }
  {
    // Decay by drag in an exponential atmosphere.
    const double a = 1.1, e = 0.05, H = 0.02, B = 1e-3;
    auto rho = [&](double r) { return 1e-3 * std::exp(-(r - 1.045) / H); };
    auto f = [&](double, const std::array<double, 6>& y) {
      const auto c = central_acceleration<double>({y[0], y[1], y[2]}, 1), d = drag_acceleration<double>({y[3], y[4], y[5]}, rho(std::hypot(y[0], y[1], y[2])), B);
      return std::array<double, 6>{y[3], y[4], y[5], c[0] + d[0], c[1] + d[1], c[2] + d[2]};
    };
    Elements o;
    o.e = e, o.p = a * (1 - e * e), o.i = 0.5, o.nu = pi;
    const auto x = state(o, 1);
    const auto y = dy::flow<6>(f, 0, {x[0][0], x[0][1], x[0][2], x[1][0], x[1][1], x[1][2]}, 2 * pi * std::sqrt(a * a * a), {1e-15, 1e-14}).x;
    const auto q = elements({y[0], y[1], y[2]}, {y[3], y[4], y[5]}, 1);
    const auto d = drag_per_revolution(a, e, B, rho);
    s.check("drag's loss of a in a revolution", relative(q.a() - a, d.semi_major_axis), 1e-4);
    s.check("  and of e", relative(q.e - e, d.eccentricity), 1e-4);
  }
  {
    // Lidov and Kozai: j·n̂, the energy, the greatest eccentricity; and the whole motion with a third body 25 times as far.
    const double i0 = 75 * deg, e0 = 1e-3;
    const double kappa = lidov_kozai_rate(1, 1, 1, 25, 0);
    auto start = [&](double w) {
      Elements o;
      o.e = e0, o.p = 1 - e0 * e0, o.i = i0, o.argp = w;
      return state(o, 1);
    };
    const auto x = start(pi / 4);
    const Vec3 h = cross(x[0], x[1]);
    const Vec3 vh = cross(x[1], h);
    std::array<double, 6> y{h[0], h[1], h[2], vh[0] - x[0][0] / norm(x[0]), vh[1] - x[0][1] / norm(x[0]), vh[2] - x[0][2] / norm(x[0])};
    const double end = 40 / kappa;
    double greatest = 0, when = 0, keep = 0;
    std::vector<double> t;
    for (int k = 0; k <= 4000; k++) t.push_back(end * k / 4000);
    dy::flow_through<6>(LidovKozai{kappa}, 0, y, t, [&](std::size_t, double tt, const std::array<double, 6>& z) {
      const double e = std::hypot(z[3], z[4], z[5]);
      if (e > greatest + 1e-9) greatest = e, when = tt;
      keep = std::max({keep, std::fabs(z[2] - y[2]), std::fabs(z[0] * z[0] + z[1] * z[1] + z[2] * z[2] + e * e - 1), std::fabs(z[0] * z[3] + z[1] * z[4] + z[2] * z[5])});
    });
    s.check("Lidov–Kozai: j·n̂, j² + e² = 1 and j·e = 0 kept", keep, 1e-9);
    s.check("  the greatest eccentricity √(1 − 5/3 cos² i)", greatest - lidov_kozai_greatest_eccentricity(i0), 1e-4);
    auto f = [&](double tt, const std::array<double, 6>& z) {
      const double n3 = std::sqrt(2 / std::pow(25.0, 3));
      const auto c = central_acceleration<double>({z[0], z[1], z[2]}, 1), d = third_body_acceleration<double>({z[0], z[1], z[2]}, {25 * std::cos(n3 * tt), 25 * std::sin(n3 * tt), 0}, 1);
      return std::array<double, 6>{z[3], z[4], z[5], c[0] + d[0], c[1] + d[1], c[2] + d[2]};
    };
    double full = 0;
    std::vector<double> u;
    for (int k = 0; k < 8000; k++) u.push_back(1.5 * when * k / 8000);
    dy::flow_through<6>(f, 0, {x[0][0], x[0][1], x[0][2], x[1][0], x[1][1], x[1][2]}, u, [&](std::size_t, double, const std::array<double, 6>& z) {
      full = std::max(full, elements({z[0], z[1], z[2]}, {z[3], z[4], z[5]}, 1).e);
    }, {.absolute = 1e-11, .relative = 1e-11, .maximum_steps = 10000000});
    s.check("  reached by the whole motion, not averaged", full - greatest, 0.01);
  }
  {
    auto none = [](double, const Vec3&, const Vec3&) { return Vec3{0, 0, 0}; };
    // An orbit of eccentricity 0.999999: after one revolution, home.
    Elements o;
    o.e = 0.999999, o.p = 1 - o.e * o.e, o.i = 1, o.raan = 2, o.argp = 0.4, o.nu = 3.14;
    const auto x = state(o, 1);
    const auto k0 = to_ks(x[0], x[1], 1);
    const auto back = from_ks(k0);
    s.check("KS there and back", std::hypot(back.r[0] - x[0][0], back.r[1] - x[0][1], back.r[2] - x[0][2]) + std::hypot(back.v[0] - x[1][0], back.v[1] - x[1][1], back.v[2] - x[1][2]), 1e-14);
    s.check("  its bilinear relation", ks_bilinear(k0), 1e-15);
    int calls = 0;
    auto counted = [&](double a, const KsState& z) { calls++; return ks_field(none)(a, z); };
    const double S = 2 * pi / std::sqrt(-2 * k0[8]);  // u turns by half at twice the period of r
    const auto e = from_ks(dy::flow<10>(counted, 0, k0, S, {1e-13, 1e-13}).x);
    s.check("a revolution at e = 0.999999 closes", std::hypot(e.r[0] - x[0][0], e.r[1] - x[0][1], e.r[2] - x[0][2]), 1e-11);
    s.check("  in Kepler's period", e.t - 2 * pi / std::pow(-2 * k0[8], 1.5), 1e-11);
    s.require("  at little cost", calls < 600, std::to_string(calls) + " evaluations");
    // Falling to the centre, and through.
    const auto f = from_ks(dy::flow<10>(ks_field(none), 0, to_ks({1, 0.5, -0.3}, {0, 0, 0}, 1), 4.0, {1e-13, 1e-13}).x);
    const double a = norm({1, 0.5, -0.3}) / 2, E = f.t / std::pow(a, 1.5);
    double ec = E + pi;
    for (int k = 0; k < 100; k++) ec -= (ec - std::sin(ec) - (E + pi)) / (1 - std::cos(ec) + 1e-30);
    s.check("a fall from rest goes through the centre and back out", norm(f.r) - a * (1 - std::cos(ec)), 1e-10);
    // With a perturbation, against the Cartesian motion.
    auto P = [](double t, const Vec3& r, const Vec3& v) { return Vec3{1e-2 * std::cos(t) + 1e-3 * v[1], 1e-2 * r[0], -1e-2 * r[2]}; };
    auto cart = [&](double t, const std::array<double, 6>& y) {
      const auto c = central_acceleration<double>({y[0], y[1], y[2]}, 1);
      const auto p = P(t, {y[0], y[1], y[2]}, {y[3], y[4], y[5]});
      return std::array<double, 6>{y[3], y[4], y[5], c[0] + p[0], c[1] + p[1], c[2] + p[2]};
    };
    o.e = 0.6, o.p = 1 - 0.36;
    const auto z = state(o, 1);
    const auto g = from_ks(dy::flow<10>(ks_field(P), 0, to_ks(z[0], z[1], 1), 9, {1e-13, 1e-13}).x);
    const auto w = dy::flow<6>(cart, 0, {z[0][0], z[0][1], z[0][2], z[1][0], z[1][1], z[1][2]}, g.t, {1e-13, 1e-13}).x;
    s.check("perturbed, against Cartesian coordinates", std::hypot(g.r[0] - w[0], g.r[1] - w[1], g.r[2] - w[2]), 1e-10);
  }
  return s.done();
}
