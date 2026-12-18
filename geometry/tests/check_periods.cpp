#include <physis/geometry/periods.hpp>
#include <calx/verification/check.hpp>

namespace {
using namespace physis::geometry;
using Mesh = SurfaceGeometry::Mesh;
using Path = SurfacePeriods::Path;
using calx::verification::Suite;
template <class F> bool rejects(F f) {
  try {
    f();
  } catch (const std::exception&) {
    return true;
  }
  return false;
}
struct Ring {
  Mesh data;
  Path a, b;
  Ring(size_t n, size_t m, bool distort = false) {
    const auto id = [&](size_t i, size_t j) { return (i % n) * m + j % m; };
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j < m; ++j) {
        const double u = 2 * std::numbers::pi * i / n, v = 2 * std::numbers::pi * j / m;
        const double radius = 2.4 + std::cos(v), x = radius * std::cos(u), y = radius * std::sin(u), z = std::sin(v);
        data.points.push_back(distort ? Vec3{1.3 * x, y, .7 * z + .35 * x} : Vec3{x, y, z});
        data.triangles.push_back({id(i, j), id(i + 1, j), id(i + 1, j + 1)});
        data.triangles.push_back({id(i, j), id(i + 1, j + 1), id(i, j + 1)});
      }
    for (size_t i = 0; i <= n; ++i)
      a.push_back(id(i, 0));
    for (size_t j = 0; j <= m; ++j)
      b.push_back(id(0, j));
  }
};
Mesh sum(Mesh a, Mesh b) {
  auto t = a.triangles.back(), u = b.triangles.back();
  a.triangles.pop_back();
  b.triangles.pop_back();
  std::vector<size_t> image(b.points.size(), a.points.size() + b.points.size());
  for (size_t i = 0; i < 3; ++i)
    image[u[i]] = t[2 - i];
  for (size_t i = 0; i < b.points.size(); ++i)
    if (image[i] >= a.points.size()) {
      image[i] = a.points.size();
      a.points.push_back(b.points[i] + Vec3{7.4, 2., .62});
    }
  for (auto face : b.triangles) {
    for (auto& j : face)
      j = image[j];
    a.triangles.push_back(face);
  }
  return a;
}
void audit(Suite& s, const SurfacePeriods& p, size_t genus) {
  s.require("genus and rank", p.genus() == genus && p.harmonic_basis().size() == 2 * genus);
  double per = 0, div = 0, closed = 0, cup = 0;
  bool integral = true, minimal = true;
  for (size_t i = 0; i < 2 * genus; ++i) {
    const auto& a = p.integral_basis()[i];
    const auto& x = p.harmonic_basis()[i];
    integral &= p.closure(a) == 0;
    closed = std::max(closed, p.closure(x));
    div = std::max(div, p.divergence(x));
    minimal &= p.inner(x, x) > 0 && p.inner(x, x) <= p.inner(a, a) + 1e-11;
    for (size_t j = 0; j < 2 * genus; ++j) {
      const auto& b = p.integral_basis()[j];
      integral &= p.integrate(a, p.cycles()[j]) == double(i == j);
      per = std::max(per, std::abs(p.integrate(x, p.cycles()[j]) - double(i == j)));
      cup = std::max(cup, std::abs(p.wedge(x, p.harmonic_basis()[j]) - p.wedge(a, b)));
    }
  }
  s.require("integer cocycles dual to homology cycles", integral);
  s.require("energy minimization", minimal);
  s.check("periods unchanged", per, 2e-12);
  s.check("harmonic weak divergence", div, 2e-10);
  s.check("closed on each triangle", closed, 1e-13);
  s.check("cup pairing independent of representative", cup, 1e-12);
}
} // namespace
int main() {
  Suite s;
  Ring ring(13, 9, true);
  SurfacePeriods p{SurfaceGeometry(ring.data)};
  audit(s, p, 1);
  auto chart = p.torus(ring.a, ring.b);
  s.check("positive degree", p.wedge(chart.du, chart.dv) - 1., 2e-13);
  s.check("first period", p.integrate(chart.du, ring.a) - 1., 2e-13);
  s.check("second period", p.integrate(chart.dv, ring.b) - 1., 2e-13);
  s.check("cross period", p.integrate(chart.dv, ring.a), 2e-13);
  s.check("Dirichlet energy vs labeled SciPy solve", p.inner(chart.du, chart.du) - .3630475723259292, 1e-11);
  s.check("mixed energy vs SciPy", p.inner(chart.du, chart.dv) - 6.26540650145898e-5, 1e-11);
  s.check("companion energy vs SciPy", p.inner(chart.dv, chart.dv) - 2.9216873734994357, 1e-11);
  s.check("period ratio vs SciPy", std::abs(chart.tau - std::complex<double>(-2.1444479509642476e-5, .3525046869907396)),
          2e-12);
  s.check("conformal defect vs SciPy", chart.area_excess - .029908493080214704, 2e-12);
  s.require("face areas", chart.min_area_ratio > 0 && chart.min_area_ratio < 1 && chart.max_area_ratio > 1);
  double jump = 0;
  for (size_t i = 0; i < chart.du.size(); ++i) {
    auto [a, b] = p.surface().edges()[i].ends;
    for (int j = 0; j < 2; ++j) {
      const auto d = chart.uv[b][j] - chart.uv[a][j] - (j == 0 ? chart.du[i] : chart.dv[i]);
      jump = std::max(jump, std::abs(d - std::round(d)));
    }
  }
  s.check("integral seam jumps", jump, 1e-13);
  Path sum_loop = ring.a;
  sum_loop.insert(sum_loop.end(), ring.b.begin() + 1, ring.b.end());
  s.check("modular shift", std::abs(p.torus(ring.a, sum_loop).tau - chart.tau - 1.), 2e-12);
  auto back = ring.a;
  std::reverse(back.begin(), back.end());
  s.check("modular inversion", std::abs(p.torus(ring.b, back).tau + 1. / chart.tau), 2e-12);
  auto twice = ring.a;
  twice.insert(twice.end(), ring.a.begin() + 1, ring.a.end());
  s.require("dependent or nonprimitive loops rejected",
            rejects([&] { p.torus(ring.a, ring.a); }) && rejects([&] { p.torus(twice, ring.b); }));
  s.require("paths must use mesh edges", rejects([&] { p.integrate(chart.du, Path{0, 5, 0}); }));
  s.require("incomplete or invalid input", rejects([&] { p.harmonic(std::array{1.}); }) &&
                                               rejects([&] { p.closure(std::array{0., 1.}); }) &&
                                               rejects([&] { p.torus(ring.b, Path{0, 1}); }));
  auto reversed = ring.data;
  for (auto& t : reversed.triangles)
    std::swap(t[0], t[1]);
  for (auto& point : reversed.points)
    point = 1e-60 * point;
  SurfacePeriods q{SurfaceGeometry(reversed)};
  s.check("orientation reversal and scale", std::abs(q.torus(ring.a, ring.b).tau - std::conj(chart.tau)), 2e-11);
  SurfacePeriods g2{SurfaceGeometry(sum(Ring(7, 5).data, Ring(8, 6).data))};
  audit(s, g2, 2);
  std::array<double, 4> targets{1.5, -2., .125, -.7};
  auto prescribed = g2.harmonic(targets);
  for (size_t i = 0; i < 4; ++i)
    s.check("prescribed real periods", g2.integrate(prescribed, g2.cycles()[i]) - targets[i], 1e-11);
  prescribed[0] += .25;
  s.check("tamper with a single edge", g2.closure(prescribed) - .25, 1e-12);
  auto pair = [&](size_t i, size_t j) { return g2.wedge(g2.integral_basis()[i], g2.integral_basis()[j]); };
  s.check("integral cup pairing unimodular",
          std::abs(pair(0, 1) * pair(2, 3) - pair(0, 2) * pair(1, 3) + pair(0, 3) * pair(1, 2)) - 1., 0.);
  s.require("higher genus has no two-period chart", rejects([&] { g2.torus(ring.a, ring.b); }));
  Mesh sphere{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {0, 3, 2}}};
  SurfacePeriods spherical{SurfaceGeometry(sphere)};
  s.require("sphere has no periods", spherical.genus() == 0 && spherical.harmonic_basis().empty());
  sphere.triangles.pop_back();
  s.require("open surface rejected", rejects([&] { SurfacePeriods disk{SurfaceGeometry(sphere)}; }));
  double error = 1;
  for (auto n : {8, 16, 32}) {
    Ring test(2 * n, n);
    SurfacePeriods surface{SurfaceGeometry(test.data)};
    const auto tau = surface.torus(test.a, test.b).tau;
    const auto current = std::abs(tau - std::complex<double>{0, 1 / std::sqrt(2.4 * 2.4 - 1)});
    s.require("refinement toward smooth modulus", current < error * .4);
    error = current;
  }
  s.check("torus of revolution", error, .003);
  return s.done();
}
