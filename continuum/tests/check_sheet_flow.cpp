#include <physis/continuum/shallow_water_2d.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <random>

using namespace physis::continuum::sheet;
using calx::verification::Suite;
namespace {
using Cells = std::vector<State>;
using Terrain = std::vector<Bed>;

void budget(Suite& test, const Basin& b, const Cells& w, const Result& r) {
  auto a = b.stored(w), z = b.stored(r.cells);
  Exchange ports;
  for (auto f : r.by_face)
    ports += f;
  test.check("volume change plus net exports", z.water - a.water + r.boundary.out.water - r.boundary.in.water, 2e-11,
             "m³");
  test.check("tracer change plus net exports", z.tracer - a.tracer + r.boundary.out.tracer - r.boundary.in.tracer, 2e-11,
             "kg");
  test.check("inlet volumes sum", ports.in.water - r.boundary.in.water, 1e-12);
  test.check("outlet tracer masses sum", ports.out.tracer - r.boundary.out.tracer, 1e-12);
}

void lake(Suite& test) {
  Grid g{6, 11, 0.6, 1.25};
  Terrain bed(g.size());
  Cells initial(g.size());
  for (std::size_t i = 0; i < g.size(); ++i) {
    bed[i] = {.09 * double(i * 17 % 31) - .7, .035, i != 10 && i != 22};
    if (bed[i].active) {
      double depth = std::max(0., 1.1 - bed[i].elevation);
      initial[i] = {depth, 0, 0, depth * (i % 4)};
    }
  }
  Basin b(g, bed, {{1, 2, 2.}, {13, 14}, {18, 29, 2.}, {0, 11, 1.9}});
  auto r = b.advance(initial, 3);
  test.require("several adaptive steps", r.steps > 50 && r.elapsed == 3);
  double v = 0, h = 0, t = 0;
  for (std::size_t i = 0; i < r.cells.size(); ++i) {
    State w = r.cells[i];
    v = std::max(v, std::hypot(w.qx, w.qy));
    h = std::max(h, std::abs(w.h - initial[i].h));
    t = std::max(t, std::abs(w.tracer - initial[i].tracer));
  }
  test.check("still water around islands and barriers", v, 2e-13, "m²/s");
  test.check("lake retains depth", h, 1e-13, "m");
  test.check("stationary gradients of passive concentration", t, 1e-12, "kg/m²");
  budget(test, b, initial, r);
}

void rotation(Suite& test) {
  Grid g{5, 7, 0.7, 1.35}, t{7, 5, 1.35, 0.7};
  auto rotate = [&](std::size_t i) { return (i % g.columns) * g.rows + (g.rows - 1 - i / g.columns); };
  Terrain a(g.size()), b(t.size());
  Cells x(g.size()), y(t.size());
  std::mt19937 engine(587);
  std::uniform_real_distribution<double> uniform(0., 1.);
  for (std::size_t i = 0; i < g.size(); ++i) {
    b[rotate(i)] = a[i] = {uniform(engine) * .1, .012 + .05 * uniform(engine), i != 12};
    if (i % 4 && a[i].active) {
      x[i] = {.05 + uniform(engine), uniform(engine) - .55, uniform(engine) - .25, uniform(engine)};
      y[rotate(i)] = {x[i].h, -x[i].qy, x[i].qx, x[i].tracer};
    }
  }
  Basin one(g, a, {{2, 3}, {19, 26, .25}},
            {{1, Side::north, Kind::supplied, {.12, .35, .2, .7}}, {34, Side::east, Kind::outfall}});
  Basin two(t, b, {{rotate(2), rotate(3)}, {rotate(19), rotate(26), .25}},
            {{rotate(1), Side::east, Kind::supplied, {.12, -.2, .35, .7}}, {rotate(34), Side::south, Kind::outfall}});
  auto r = one.advance(x, .4), s = two.advance(y, .4);
  budget(test, one, x, r);
  budget(test, two, y, s);
  double error = 0;
  for (std::size_t i = 0; i < g.size(); ++i) {
    auto p = r.cells[i], q = s.cells[rotate(i)];
    error = std::max(
        {error, std::abs(p.h - q.h), std::abs(p.tracer - q.tracer), std::abs(p.qx - q.qy), std::abs(p.qy + q.qx)});
  }
  test.check("rotate bed, walls, non-square cells and forcing a quarter turn", error, 5e-13);
  test.check("rotated supply", r.by_face[0].in.tracer - s.by_face[0].in.tracer, 1e-13);
  test.check("rotated exports", r.by_face[1].out.water - s.by_face[1].out.water, 1e-13);
  test.require("no inflow from dry outfall", r.by_face[1].out.water > 0 && r.by_face[1].in.water == 0);
}

void links(Suite& test) {
  Grid g{1, 4, 1.5, .9};
  Basin b(g, Terrain(4), {{0, 1, .4}, {2, 1}, {2, 3}});
  Cells x{{.32, 0, 0, .8}, {}, {}, {.64, 0, 0, 2}};
  auto r = b.advance(x, .2);
  test.check("no flow below sill", r.cells[1].h, 0);
  test.check("wall in either link orientation", r.cells[2].h, 0);
  x[0] = {.75, 0, 0, 1.875};
  r = b.advance(x, .2);
  budget(test, b, x, r);
  test.require("sill overtopped and adjacent wall respected", r.cells[1].h > 0 && r.cells[2].h == 0);
  test.check("water carries donor concentration over sill", r.cells[1].tracer / r.cells[1].h - 2.5, 2e-14);
  Basin dry(g, Terrain(4), {}, {{0, Side::west, Kind::supplied, {.8, .15, 0, 3.2}}, {3, Side::east, Kind::outfall}});
  Cells empty(4);
  r = dry.advance(empty, 4.);
  budget(test, dry, empty, r);
  test.require("water moves across dry domain",
               r.by_face[0].in.water > r.by_face[1].out.water && r.by_face[1].out.water > 0);
  for (auto z : r.cells)
    test.check("no concentration extremum", z.tracer / z.h - 4, 3e-14);
  Basin vacuum(g, Terrain(4));
  r = vacuum.step(empty, 1e8);
  test.require("empty sheet takes full step", r.elapsed == 1e8 && r.steps == 1);
  empty[3] = {1e-12, 1e-12, 0, 1e-5};
  r = vacuum.step(empty, .02);
  test.check("film momentum suppressed", r.cells[3].qx, 0);
  test.check("film volume survives", vacuum.stored(r.cells).water - 1.35e-12, 1e-26);
  test.check("film tracer survives", vacuum.stored(r.cells).tracer - 1.35e-5, 1e-18);
}

// Independent HLL formula using the two physical fluxes and jump in
// conserved variables. Reinsert the bed pressure on each side.
void jump(Suite& test) {
  std::mt19937 engine(1456763);
  std::uniform_real_distribution<double> unit(0., 1.);
  double water = 0, momentum = 0, concentration = 0, donor = 0;
  for (unsigned tick = 0; tick < 4096; ++tick) {
    double ha = .01 + unit(engine), hb = .01 + unit(engine);
    double ua = 10 * (unit(engine) - .5), ub = 10 * (unit(engine) - .5);
    double za = unit(engine), zb = unit(engine), crest = std::max(za, zb) + .2 * unit(engine);
    double ta = unit(engine), tb = unit(engine);
    State a{ha, ha * ua, .4 * ha, ha * ta}, b{hb, hb * ub, -.3 * hb, hb * tb};
    auto value =
        detail::riemann(detail::trace(a, crest - za, true, 1, {}), detail::trace(b, crest - zb, true, 1, {}), a, b);
    double l = std::max(0., ha + za - crest), r = std::max(0., hb + zb - crest);
    if (l + r == 0) {
      water = std::max(water, std::abs(value.water));
      continue;
    }
    auto pressure = [](double h) { return 9.81 * h * h / 2; };
    double cl = std::sqrt(9.81 * l), cr = std::sqrt(9.81 * r);
    double low = l == 0 ? ub - 2 * cr : r == 0 ? ua - cl : std::min(ua - cl, ub - cr);
    double high = r == 0 ? ua + 2 * cl : l == 0 ? ub + cr : std::max(ua + cl, ub + cr);
    auto flux = [&](double left, double right, double f, double g) {
      if (low >= 0) return f;
      if (high <= 0) return g;
      return (high * f - low * g + low * high * (right - left)) / (high - low);
    };
    double q = flux(l, r, ua * l, ub * r), m = flux(l * ua, r * ub, l * ua * ua + pressure(l), r * ub * ub + pressure(r));
    water = std::max(water, std::abs(q - value.water));
    momentum = std::max({momentum, std::abs(m - pressure(l) - value.left), std::abs(m - pressure(r) - value.right)});
    concentration = std::max({concentration, std::abs(q * (q < 0 ? tb : ta) - value.tracer),
                              std::abs(q * (q < 0 ? -.3 : .4) - value.transverse)});
    donor = std::max({donor, value.water - ha * value.speed, -value.water - hb * value.speed});
  }
  test.check("4096 wet, dry and overtopping HLL fluxes", water, 1e-14);
  test.check("left and right bed pressure corrections", momentum, 5e-14);
  test.check("donor transverse and tracer fluxes", concentration, 1e-14);
  test.check("outgoing water flux respects donor depth bound", donor, 1e-15);
}

// Near-CFL-limit trials with both dry cells and large Froude numbers.
void stress(Suite& test) {
  std::mt19937 engine(714);
  std::uniform_real_distribution<double> u(0., 1.);
  Grid grid{6, 8, .72, 1.8};
  double violation = 0, volume = 0, tracer = 0;
  for (int k = 0; k < 64; ++k) {
    Terrain bed(grid.size());
    Cells x(grid.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
      bed[i] = {.5 * u(engine), .07 * u(engine)};
      double h = u(engine) > .25 ? std::pow(10., -6 * u(engine)) : 0;
      x[i] = {h, h * (u(engine) - .5) * 20, h * (u(engine) - .5) * 10, h * (.2 + .6 * u(engine))};
    }
    Basin basin(grid, bed, {{9, 10, .52}, {2, 3}, {17, 25}}, {}, {9.81, .999});
    auto a = basin.stored(x);
    for (int i = 0; i < 6; ++i) {
      auto r = basin.step(x, .1);
      for (auto w : r.cells)
        violation = std::max({violation, .2 * w.h - w.tracer, w.tracer - .8 * w.h, -w.h});
      x = std::move(r.cells);
    }
    auto z = basin.stored(x);
    volume = std::max(volume, std::abs(z.water - a.water));
    tracer = std::max(tracer, std::abs(z.tracer - a.tracer));
  }
  test.check("64 basins respect concentration bounds", violation, 2e-15);
  test.check("64 basins conserve water at CFL 0.999", volume, 1e-14);
  test.check("64 basins conserve tracer at CFL 0.999", tracer, 1e-14);
}

void errors(Suite& s) {
  auto rejects = [&](const char* name, auto f) {
    bool caught = false;
    try {
      f();
    } catch (const std::invalid_argument&) {
      caught = true;
    }
    s.require(name, caught);
  };
  const double nan = std::numeric_limits<double>::quiet_NaN();
  Grid g{2, 3, 1., 2.};
  Terrain a(6);
  Cells w(6, State{1});
  Basin b(g, a);
  rejects("empty grid", [] { (void)Grid{1, 0, 1, 1}.size(); });
  rejects("overflowing grid", [] { (void)Grid{std::numeric_limits<std::size_t>::max(), 3, 1, 1}.size(); });
  rejects("missing bed", [&] { Basin z(g, Terrain(3)); });
  rejects("not a number", [&] { Basin z(g, Terrain(6, {nan})); });
  rejects("negative friction", [&] { Basin z(g, Terrain(6, {0, -.1})); });
  rejects("invalid CFL", [&] { Basin z(g, a, {}, {}, {9.81, 1.2}); });
  rejects("duplicate obstacle", [&] { Basin z(g, a, {{3, 4}, {4, 3, .2}}); });
  rejects("row wraparound", [&] { Basin z(g, a, {{2, 3}}); });
  rejects("crest below bed", [&] { Basin z(g, a, {{3, 4, -.02}}); });
  rejects("false exit", [&] { Basin z(g, a, {}, {{2, Side::west, Kind::open}}); });
  rejects("repeated face", [&] { Basin z(g, a, {}, {{2, Side::east, Kind::open}, {2, Side::east, Kind::outfall}}); });
  rejects("ignored ghost", [&] { Basin z(g, a, {}, {{2, Side::east, Kind::open, {1}}}); });
  rejects("bad ghost", [&] { Basin z(g, a, {}, {{2, Side::east, Kind::supplied, {0, 1}}}); });
  rejects("missing state", [&] { (void)b.advance({}, 1); });
  rejects("negative depth", [&] { (void)b.step(Cells(6, State{-.2}), 1); });
  rejects("tracer without water", [&] { (void)b.step(Cells(6, State{0, 0, 0, 1}), 1); });
  rejects("invalid momentum", [&] { (void)b.step(Cells(6, State{.2, 0, nan}), 1); });
  rejects("invalid tracer", [&] { (void)b.step(Cells(6, State{.2, 0, 0, -1}), 1); });
  rejects("negative interval", [&] { (void)b.advance(w, -1); });
  rejects("zero cap", [&] { (void)b.step(w, 0); });
  a[4].active = false;
  rejects("interior solid cannot be an outlet", [&] { Basin z(g, a, {}, {{1, Side::south, Kind::outfall}}); });
  rejects("water in masked cell", [&] { (void)Basin(g, a).advance(w, 0); });
  s.require("zero duration accepted", b.advance(w, 0, 0).steps == 0);
  bool caught = false;
  try {
    (void)b.advance(w, 10, 1);
  } catch (const std::runtime_error&) {
    caught = true;
  }
  s.require("finite step budget", caught);
}
} // namespace

int main() {
  Suite s;
  lake(s);
  rotation(s);
  links(s);
  jump(s);
  stress(s);
  errors(s);
  return s.done();
}
