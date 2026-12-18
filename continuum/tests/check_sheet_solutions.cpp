#include <physis/continuum/shallow_water_2d.hpp>
#include <physis/continuum/shallow_water.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <cmath>
#include <numbers>

using namespace physis::continuum::sheet;
using calx::verification::Suite;

namespace {
constexpr double g = 9.81;
using Cells = std::vector<State>;
using Terrain = std::vector<Bed>;

// Unit-height dam in a 10 m long channel. Integrate for 0.5 s, before
// the fastest front can reach a wall.
struct Error {
  double depth, momentum;
};
Error dam_break(Suite& test, std::size_t n, double right) {
  constexpr double t = .5;
  Grid grid{2, n, 10. / n, 1.3};
  Basin b(grid, Terrain(grid.size()));
  Cells start(grid.size());
  for (std::size_t i = 0; i < start.size(); ++i) {
    start[i].h = i % n < n / 2 ? 1. : right;
    start[i].tracer = start[i].h * .3;
  }
  physis::continuum::DamBreak exact(1., right, g);
  auto result = b.advance(start, t);
  Error e{};
  double uniform = 0, tag = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const auto reference = exact.at((i + .5) * grid.dx - 5., t);
    auto w = result.cells[i];
    e.depth += std::abs(w.h - reference.h) / n;
    e.momentum += std::abs(w.qx - reference.u * reference.h) / (n * std::sqrt(g));
    uniform = std::max({uniform, std::abs(w.h - result.cells[i + n].h), std::abs(w.qy)});
    tag = std::max(tag, std::abs(w.tracer - .3 * w.h));
  }
  test.check("constant transverse sections", uniform, 2e-14);
  test.check("tag carried through rarefaction and front", tag, 4e-14);
  test.check("dam-break water volume", b.stored(result.cells).water - b.stored(start).water, 3e-12);
  return e;
}

// A translating disk on z=k(x²+y²). Its free surface is planar and
// -g grad(h+z) = -omega² * centre is exactly the acceleration.
struct Disk {
  double centre, depth, momentum;
};
Disk rotating(Suite& test, std::size_t n) {
  const double omega = 2, radius = 1.2, offset = .4, k = omega * omega / (2 * g), t = std::numbers::pi / (2 * omega);
  const Grid grid{n, n, 4. / n, 4. / n};
  Terrain bed(grid.size());
  Cells start(grid.size()), finish(grid.size());
  auto depth = [=](double x, double y) { return k * std::max(0., radius * radius - x * x - y * y); };
  for (std::size_t i = 0; i < grid.size(); ++i) {
    double x = (i % n + .5) * grid.dx - 2, y = (i / n + .5) * grid.dy - 2;
    bed[i].elevation = k * (x * x + y * y);
    double a = depth(x - offset, y), b = depth(x, y - offset);
    start[i] = {a, 0, omega * offset * a, a};
    finish[i] = {b, -omega * offset * b, 0, b};
  }
  Basin basin(grid, bed);
  auto result = basin.advance(start, t);
  double mass = 0, err = 0, px = 0, py = 0, dq = 0, tag = 0;
  for (std::size_t i = 0; i < grid.size(); ++i) {
    double x = (i % n + .5) * grid.dx - 2, y = (i / n + .5) * grid.dy - 2;
    auto w = result.cells[i], z = finish[i];
    mass += w.h;
    px += x * w.h;
    py += y * w.h;
    err += std::abs(w.h - z.h);
    dq += std::hypot(w.qx - z.qx, w.qy - z.qy);
    tag = std::max(tag, std::abs(w.tracer - w.h));
  }
  test.check("moving shoreline conserves mass", basin.stored(result.cells).water - basin.stored(start).water, 4e-14);
  test.check("tracer never left behind on dry bed", tag, 4e-14);
  test.check("initial volume quadrature on disk",
             mass * grid.dx * grid.dy - std::numbers::pi * k * std::pow(radius, 4) / 2, .002);
  return {std::hypot(px / mass, py / mass - offset), err / mass, dq / (mass * omega * offset)};
}

void uniform(Suite& test) {
  constexpr double n = .06, t = 3.;
  const State w{.3, -.7, .4, .12};
  Grid grid{1, 1, 1.2, 2.1};
  std::vector<Boundary> edges;
  for (auto side : {Side::east, Side::west, Side::south, Side::north})
    edges.push_back({0, side, Kind::open});
  Basin b(grid, {{-.2, n}}, {}, edges);
  auto r = b.advance(Cells{w}, t);
  double decay = 1 / (1 + t * g * n * n * std::hypot(w.qx, w.qy) / std::pow(w.h, 7. / 3));
  test.check("exact uniform Manning drag, x", r.cells[0].qx - w.qx * decay, 3e-15);
  test.check("exact uniform Manning drag, y", r.cells[0].qy - w.qy * decay, 3e-15);
  test.check("open boundaries balance", r.boundary.in.water - r.boundary.out.water, 2e-14);
  test.check("open boundaries carry incoming tracer", r.boundary.in.tracer - .4 * r.boundary.in.water, 2e-14);
  test.require("identify inflow directions", r.by_face[0].in.water > 0 && r.by_face[3].in.water > 0 &&
                                                 r.by_face[1].in.water == 0 && r.by_face[2].in.water == 0);
  test.check("outflow aspect ratio", r.by_face[1].out.water / r.by_face[2].out.water + grid.dy * w.qx / (grid.dx * w.qy),
             4e-14);
}

// A diagonal supercritical stream. Constant pressure and velocity give
// the exact finite-volume flux of a piecewise-constant pigment at t=0.
// For positive speeds both operators are one-sided upwind, so their
// two-stage response to a central unit pulse is a six-cell polynomial.
void pigment(Suite& test) {
  Grid grid{5, 5, 2., 3.};
  Cells start(grid.size(), State{.2, .8, .6});
  start[12].tracer = 1;
  std::vector<Boundary> edges;
  for (std::size_t i = 0; i < 5; ++i) {
    edges.push_back({i * 5, Side::west, Kind::supplied, start[0]});
    edges.push_back({i * 5 + 4, Side::east, Kind::open});
    edges.push_back({i, Side::north, Kind::supplied, start[0]});
    edges.push_back({i + 20, Side::south, Kind::open});
  }
  Basin b(grid, Terrain(25), {}, edges);
  auto r = b.step(start, .08);
  double x = r.elapsed * 4 / grid.dx, y = r.elapsed * 3 / grid.dy, z = 1 - x - y;
  std::vector<double> expected(25);
  expected[12] = .5 * (1 + z * z);
  expected[13] = x * z;
  expected[17] = y * z;
  expected[14] = .5 * x * x;
  expected[18] = x * y;
  expected[22] = .5 * y * y;
  double err = 0;
  for (std::size_t i = 0; i < 25; ++i)
    err = std::max(err, std::abs(r.cells[i].tracer - expected[i]));
  test.check("diagonal advection against explicit convolution", err, 3e-15);
  test.check("all tracer stays inside the sheet", b.stored(r.cells).tracer - 6, 2e-14);
  test.check("no tag enters at fixed ghost cells", r.boundary.in.tracer, 0);
}
} // namespace

int main() {
  Suite s;
  uniform(s);
  pigment(s);
  for (double right : {0., .1}) {
    auto a = dam_break(s, 120, right), b = dam_break(s, 240, right);
    s.check(right == 0 ? "Ritter depth L1" : "Stoker depth L1", b.depth, .008);
    s.check("depth refinement ratio", b.depth / a.depth, .85);
    s.check("momentum L1", b.momentum, .006);
    s.check("momentum refinement ratio", b.momentum / a.momentum, .85);
  }
  auto a = rotating(s, 32), b = rotating(s, 64);
  s.check("quarter-period disk centre", b.centre, .035, "m");
  s.check("centre refinement", b.centre / a.centre, .8);
  s.check("disk depth relative L1", b.depth, .065);
  s.check("depth refinement", b.depth / a.depth, .8);
  s.check("disk momentum relative L1", b.momentum, .15);
  s.check("momentum refinement", b.momentum / a.momentum, .8);
  return s.done();
}
