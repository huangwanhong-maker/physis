// Checks of physis/gravitation/extended_body.hpp: the sum of spherical harmonics against point masses whose coefficients are known exactly, with its gradient by jets and at a pole; the
// zonal part against mechanics'; a cube's potential in closed form, Poisson's equation within and without, the gradient against differences, the far field against MacCullagh's.

#include <calx/differentiation/jet.hpp>
#include <calx/verification/check.hpp>
#include <physis/gravitation/extended_body.hpp>
#include <physis/mechanics/perturbations.hpp>
#include <physis/mechanics/rigid_body.hpp>

#include <algorithm>

using namespace physis::gravitation;
using calx::verification::relative;
using V3 = std::array<double, 3>;

static double size(const V3& a) { return std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]); }

int main() {
  calx::verification::Suite s;
  {
    const std::vector<std::pair<double, V3>> masses{{0.5, {0.1, 0.2, -0.1}}, {0.3, {-0.2, 0.1, 0.3}}, {0.2, {0.2, -0.3, -0.1}}};
    const int N = 60;
    auto f = GravityField::point(1, 1, N);
    for (int n = 0; n <= N; n++)
      for (int m = 0; m <= n; m++) {
        double c = 0, d = 0, norm2 = (m ? 2 : 1) * (2.0 * n + 1);
        for (int k = n - m + 1; k <= n + m; k++) norm2 /= k;
        for (const auto& [gm, r] : masses) {
          const double l = size(r), lon = std::atan2(r[1], r[0]), w = gm * std::pow(l, n) * std::sqrt(norm2) * std::assoc_legendre(unsigned(n), unsigned(m), r[2] / l) / (2 * n + 1);
          c += w * std::cos(m * lon), d += w * std::sin(m * lon);
        }
        f.set(n, m, c, d);
      }
    double worst = 0, wp = 0;
    for (const V3& x : {V3{0.9, 0.5, 0.4}, V3{-0.3, 1.2, -0.9}, V3{0, 0, 1.3}, V3{1e-9, 0, -1.1}}) {
      V3 a{0, 0, 0};
      double u = 0;
      for (const auto& [gm, r] : masses) {
        const V3 d{r[0] - x[0], r[1] - x[1], r[2] - x[2]};
        const double l = size(d);
        u += gm / l;
        for (int k = 0; k < 3; k++) a[k] += gm * d[k] / (l * l * l);
      }
      const auto g = attraction<double>(f, x);
      wp = std::max(wp, std::fabs(g.potential - u));
      for (int k = 0; k < 3; k++) worst = std::max(worst, std::fabs(g.acceleration[k] - a[k]));
    }
    s.check("harmonics to degree 60 against three masses: potential", wp, 1e-13);
    s.check("  the attraction, at the poles too", worst, 1e-12);
    using J = calx::differentiation::Dual<3>;
    const auto j = attraction<J>(f, calx::differentiation::variables<3, 1>({0.9, 0.5, 0.4}));
    double w = 0, trace = 0;
    for (int k = 0; k < 3; k++) {
      w = std::max(w, std::fabs(j.potential.d[k] - j.acceleration[k].v)), trace += j.acceleration[k].d[k];
      for (int l = 0; l < 3; l++) w = std::max(w, std::fabs(j.acceleration[k].d[l] - j.acceleration[l].d[k]));
    }
    s.check("  it is the potential's gradient, and symmetric in turn", w, 1e-12);
    s.check("  free of sources", trace, 1e-12);
  }
  {
    auto f = GravityField::point(2, 1, 4);
    f.set(2, 0, -0.1 / std::sqrt(5.0)), f.set(3, 0, 0.02 / std::sqrt(7.0)), f.set(4, 0, -0.03 / 3);
    const V3 r{1.1, 0.4, -0.8};
    const auto a = attraction<double>(f, r, -1, false).acceleration;
    const std::array<double, 3> Jn{f.zonal(2), f.zonal(3), f.zonal(4)};
    const auto b = physis::mechanics::zonal_acceleration<double>(r, 2, 1, Jn);
    s.check("the zonal part against the closed form", size({a[0] - b[0], a[1] - b[1], a[2] - b[2]}), 1e-15);
  }
  {
    std::vector<V3> p;
    for (int k = 0; k < 8; k++) p.push_back({k & 1 ? 0.5 : -0.5, k & 2 ? 0.5 : -0.5, k & 4 ? 0.5 : -0.5});
    const std::vector<std::array<std::size_t, 3>> t{{0, 2, 1}, {1, 2, 3}, {4, 5, 6}, {5, 7, 6}, {0, 1, 4}, {1, 5, 4}, {2, 6, 3}, {3, 6, 7}, {0, 4, 2}, {2, 4, 6}, {1, 3, 5}, {3, 7, 5}};
    const Polyhedron cube(p, t, 1);
    const auto c = cube.at({0, 0, 0});
    s.check("a cube's volume", cube.volume() - 1, 1e-15);
    s.check("  its potential at the centre, 3 ln((√3 + 1)/(√3 − 1)) − π/2", c.potential - (3 * std::log((std::sqrt(3.0) + 1) / (std::sqrt(3.0) - 1)) - std::numbers::pi / 2), 1e-14);
    s.check("  no attraction there", size(c.acceleration), 1e-14);
    s.check("  Poisson within", c.laplacian + 4 * std::numbers::pi, 1e-13);
    s.check("  Laplace without", cube.at({0.7, 0.2, 0.1}).laplacian, 1e-13);
    s.require("  and so it knows its inside", cube.at({0.49, 0.49, 0.49}).inside && !cube.at({0.51, 0.49, 0.49}).inside);
    // An uneven body: against differences, and against the sum of its moments far off.
    auto q = p;
    q[7] = {1.1, 0.9, 1.4}, q[0] = {-0.9, -0.4, -0.6};
    const Polyhedron rock(q, t, 1);
    double worst = 0, hess = 0;
    for (const V3& x : {V3{0.1, 0.2, 0.1}, V3{1.5, -0.4, 0.9}}) {
      const auto g = rock.at(x);
      const double h = 1e-3;
      for (int k = 0; k < 3; k++) {
        auto at = [&](double d) { V3 y = x; y[k] += d; return rock.at(y); };
        const auto a = at(h), b = at(-h), a2 = at(2 * h), b2 = at(-2 * h);
        worst = std::max(worst, std::fabs((8 * (a.potential - b.potential) - (a2.potential - b2.potential)) / (12 * h) - g.acceleration[k]));
        for (int l = 0; l < 3; l++) hess = std::max(hess, std::fabs((8 * (a.acceleration[l] - b.acceleration[l]) - (a2.acceleration[l] - b2.acceleration[l])) / (12 * h) - g.gradient[l][k]));
      }
    }
    s.check("an uneven body's attraction against differences", worst, 1e-10);
    s.check("  and its gradient", hess, 1e-10);
    const auto m = physis::mechanics::solid_polyhedron(q, t, 1 / rock.volume());
    auto mac = [&](const V3& x) {
      const V3 d{x[0] - m.centre[0], x[1] - m.centre[1], x[2] - m.centre[2]};
      const double r = size(d);
      double tr = 0, I = 0;
      for (int k = 0; k < 3; k++) { tr += m.inertia[k][k]; for (int l = 0; l < 3; l++) I += m.inertia[k][l] * d[k] * d[l] / (r * r); }
      return 1 / r + (tr - 3 * I) / (2 * r * r * r);
    };
    const double near = std::fabs(rock.at({8, 6, 0}).potential - mac({8, 6, 0})), far = std::fabs(rock.at({16, 12, 0}).potential - mac({16, 12, 0}));
    s.require("  far off it is MacCullagh's, the rest falling as r⁻⁴", near / far > 12 && near / far < 24, std::to_string(near / far));
    bool refused = false;
    try { Polyhedron(p, {t.begin(), t.end() - 1}, 1); } catch (const std::invalid_argument&) { refused = true; }
    s.require("an open surface is refused", refused);
  }
  s.check("Roche's limit for Saturn and ice", roche_limit(60268e3, 687, 930) / 1e6 - 133.8, 0.5, "Mm");
  s.check("the geostationary radius", synchronous_radius(3.986004415e14, 7.292115e-5) / 1e3 - 42164.17, 0.05, "km");
  return s.done();
}
