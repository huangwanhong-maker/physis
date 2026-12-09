// Checks of the one-dimensional Saint-Venant equations (shallow_water.hpp).
//
// - The lake at rest: over a bed with a submerged bump and an island standing out of the water, a still layer stays
//   still to rounding (|q| ≤ 1e−12 m²/s, |η − η₀| ≤ 1e−12 m over 400 steps at second order): the well-balanced property.
// - Volume: in a closed channel a dam break over a bumpy bed with quadratic friction keeps Σ h dx to 1e−13 relative.
// - The exact dam break: Stoker's solution satisfies the momentum jump condition across its shock to 1e−12 (the
//   solver imposes the Riemann invariant and the mass condition; this one is independent).
// - Stoker's dam break, h_l = 1 m, h_r = 0.1 m: the plateau's depth within 0.5% at its middle; the L1 error of h
//   falls at least as dx^0.8 from 200 to 400 cells (first order is the scheme's order at a shock).
// - Ritter's dry dam break: at the dam's site the depth is 4h_l/9 and the velocity 2c_l/3 for all t > 0 (within 0.5%
//   and 1% at 800 cells; the dam's site is the fan's sonic point, where HLL is first order, and the error there falls
//   at least as dx^0.8 from 400 cells); the L1 error falls at least as dx^0.6 (the dry front degrades the order).
// - Small waves: the first standing mode of a closed basin, amplitude 1e−4 of the depth, has the period 2L/√(gh)
//   (relative 2e−3).
// - Quadratic drag: a uniform flow decays as 1/q(t) = 1/q₀ + C_f t/h², which the implicit drag gives exactly
//   (relative 1e−12).
// - The energy Σ(q²/2h + gh²/2 + ghb)dx of a dam break in a closed channel decreases (the shock dissipates).
// - A level boundary fills a closed channel, initially at rest at 1 m, to its level 1.1 m (within 1e−3 m, with
//   linear drag damping the seiches).

#include <physis/continuum/shallow_water.hpp>

#include <calx/verification/check.hpp>

#include <algorithm>
#include <cmath>
#include <vector>

using physis::continuum::DamBreak;
using physis::continuum::SaintVenant1D;
using physis::continuum::ShallowBoundary;
using physis::continuum::ShallowFriction;

namespace {

double l1_dam_break(std::size_t cells, double hl, double hr, double t, double g) {
  SaintVenant1D::Options o;
  o.cells = cells, o.length = 10, o.gravity = g;
  o.left = o.right = ShallowBoundary::open;
  SaintVenant1D sw(o);
  std::vector<double> h(cells);
  for (std::size_t i = 0; i < cells; i++) h[i] = sw.centre(i) < 5 ? hl : hr;
  sw.set(h);
  sw.advance(t);
  const DamBreak exact(hl, hr, g);
  double e = 0;
  for (std::size_t i = 0; i < cells; i++) e += std::fabs(sw.depth()[i] - exact.at(sw.centre(i) - 5, t).h);
  return e * sw.dx() / (hl * o.length);
}

}  // namespace

int main() {
  calx::verification::Suite s;
  const double g = 9.81;

  {  // The lake at rest.
    SaintVenant1D::Options o;
    o.cells = 200, o.length = 10, o.gravity = g;
    o.bed.resize(o.cells);
    SaintVenant1D probe(o);
    for (std::size_t i = 0; i < o.cells; i++) {
      const double x = probe.centre(i);
      o.bed[i] = 0.6 * std::exp(-std::pow((x - 3) / 0.6, 2)) + 1.2 * std::exp(-std::pow((x - 7) / 0.4, 2));
    }
    SaintVenant1D sw(o);
    std::vector<double> h(o.cells);
    for (std::size_t i = 0; i < o.cells; i++) h[i] = std::max(0.0, 1.0 - o.bed[i]);
    sw.set(h);
    for (int k = 0; k < 400; k++) sw.step(0.004);
    double qmax = 0, emax = 0;
    for (std::size_t i = 0; i < o.cells; i++) {
      qmax = std::max(qmax, std::fabs(sw.discharge()[i]));
      if (sw.depth()[i] > 0) emax = std::max(emax, std::fabs(sw.level(i) - 1.0));
    }
    s.check("lake at rest: |q| stays at rounding over a bump and an island (m²/s)", qmax, 1e-12);
    s.check("lake at rest: the level stays at 1 m where wet (m)", emax, 1e-12);
  }

  {  // Volume and energy in a closed channel.
    SaintVenant1D::Options o;
    o.cells = 200, o.length = 10, o.gravity = g;
    o.friction = ShallowFriction::quadratic, o.friction_coefficient = 0.01;
    o.bed.resize(o.cells);
    SaintVenant1D probe(o);
    for (std::size_t i = 0; i < o.cells; i++) o.bed[i] = 0.2 * std::sin(1.3 * probe.centre(i)) + 0.2;
    SaintVenant1D sw(o);
    std::vector<double> h(o.cells);
    for (std::size_t i = 0; i < o.cells; i++) h[i] = std::max(0.0, (sw.centre(i) < 4 ? 1.0 : 0.5) - o.bed[i]);
    sw.set(h);
    const double v0 = sw.volume(), e0 = sw.energy();
    sw.advance(2.0);
    s.check("volume: a dam break in a closed channel keeps Σ h dx (relative)", sw.volume() / v0 - 1, 1e-13);
    s.require("energy: the dam break's energy decreases", sw.energy() < e0);
  }

  {  // The exact solution's momentum jump.
    const DamBreak d(1.0, 0.1, g);
    const double hm = d.plateau_depth(), um = d.plateau_velocity(), sp = d.shock_speed(), hr = 0.1;
    const double jump = sp * (hm * um) - (hm * um * um + 0.5 * g * hm * hm - 0.5 * g * hr * hr);
    s.check("Stoker: the shock satisfies the momentum jump condition (m³/s²)", jump, 1e-12);
  }

  {  // Stoker's wet dam break.
    const double t = 0.5;
    SaintVenant1D::Options o;
    o.cells = 400, o.length = 10, o.gravity = g;
    o.left = o.right = ShallowBoundary::open;
    SaintVenant1D sw(o);
    std::vector<double> h(o.cells);
    for (std::size_t i = 0; i < o.cells; i++) h[i] = sw.centre(i) < 5 ? 1.0 : 0.1;
    sw.set(h);
    sw.advance(t);
    const DamBreak exact(1.0, 0.1, g);
    const double tail = exact.plateau_velocity() - std::sqrt(g * exact.plateau_depth());
    const double xmid = 5 + 0.5 * (tail + exact.shock_speed()) * t;
    const std::size_t i = static_cast<std::size_t>(xmid / sw.dx());
    s.check("Stoker: the plateau's depth at its middle (relative)", sw.depth()[i] / exact.plateau_depth() - 1, 5e-3);
    const double e200 = l1_dam_break(200, 1.0, 0.1, t, g), e400 = l1_dam_break(400, 1.0, 0.1, t, g);
    s.require("Stoker: the L1 error falls at least as dx^0.8", calx::verification::order(e200, e400) >= 0.8,
              "orders " + calx::verification::exponential(calx::verification::order(e200, e400)));
  }

  {  // Ritter's dry dam break.
    const double t = 0.4, hl = 1.0;
    // The depth and velocity at the dam's site, which lies on the face between the two middle cells.
    auto at_dam = [&](std::size_t cells, double& h0, double& u0) {
      SaintVenant1D::Options o;
      o.cells = cells, o.length = 10, o.gravity = g;
      o.left = o.right = ShallowBoundary::open;
      SaintVenant1D sw(o);
      std::vector<double> h(o.cells);
      for (std::size_t i = 0; i < o.cells; i++) h[i] = sw.centre(i) < 5 ? hl : 0.0;
      sw.set(h);
      sw.advance(t);
      const std::size_t m = cells / 2;
      h0 = 0.5 * (sw.depth()[m - 1] + sw.depth()[m]), u0 = 0.5 * (sw.velocity(m - 1) + sw.velocity(m));
    };
    double h4, u4, h8, u8;
    at_dam(400, h4, u4), at_dam(800, h8, u8);
    const double eh4 = h4 / (4 * hl / 9) - 1, eh8 = h8 / (4 * hl / 9) - 1;
    const double eu8 = u8 / (2 * std::sqrt(g * hl) / 3) - 1;
    s.check("Ritter: the depth at the dam is 4 h_l / 9 (relative, 800 cells)", eh8, 5e-3);
    s.check("Ritter: the velocity at the dam is 2 c_l / 3 (relative, 800 cells)", eu8, 1e-2);
    s.require("Ritter: the error at the dam (a sonic point) falls at least as dx^0.8 from 400 to 800 cells",
              calx::verification::order(std::fabs(eh4), std::fabs(eh8)) >= 0.8,
              "order " + calx::verification::exponential(calx::verification::order(std::fabs(eh4), std::fabs(eh8))));
    const double e200 = l1_dam_break(200, hl, 0.0, t, g), e400 = l1_dam_break(400, hl, 0.0, t, g);
    s.require("Ritter: the L1 error falls at least as dx^0.6", calx::verification::order(e200, e400) >= 0.6,
              "orders " + calx::verification::exponential(calx::verification::order(e200, e400)));
  }

  {  // The period of the first standing mode.
    const double depth = 1.0, a = 1e-4 * depth, L = 10;
    SaintVenant1D::Options o;
    o.cells = 200, o.length = L, o.gravity = g;
    SaintVenant1D sw(o);
    std::vector<double> h(o.cells);
    for (std::size_t i = 0; i < o.cells; i++) h[i] = depth + a * std::cos(M_PI * sw.centre(i) / L);
    sw.set(h);
    const double period = 2 * L / std::sqrt(g * depth);
    std::vector<double> crossings;
    double prev = sw.depth()[0] - depth, tprev = 0;
    while (sw.time() < 1.2 * period && crossings.size() < 2) {
      sw.step(0.5 * sw.stable_step());
      const double now = sw.depth()[0] - depth;
      if ((prev > 0) != (now > 0)) crossings.push_back(tprev + (sw.time() - tprev) * prev / (prev - now));
      prev = now, tprev = sw.time();
    }
    const double half = crossings.size() == 2 ? crossings[1] - crossings[0] : 0.0;
    s.check("small waves: the first mode's period is 2L/√(gh) (relative)", 2 * half / period - 1, 2e-3);
  }

  {  // Quadratic drag on a uniform flow.
    const double h0 = 0.5, q0 = 0.4, cf = 0.01;
    SaintVenant1D::Options o;
    o.cells = 20, o.length = 1, o.gravity = g;
    o.left = o.right = ShallowBoundary::open;
    o.friction = ShallowFriction::quadratic, o.friction_coefficient = cf;
    SaintVenant1D sw(o);
    sw.set(std::vector<double>(o.cells, h0), std::vector<double>(o.cells, q0));
    sw.advance(10.0);
    const double exact = 1 / (1 / q0 + cf * sw.time() / (h0 * h0));
    double worst = 0;
    for (double q : sw.discharge()) worst = std::max(worst, std::fabs(q / exact - 1));
    s.check("quadratic drag: 1/q = 1/q₀ + C_f t/h² (relative)", worst, 1e-12);
  }

  {  // A level boundary fills a closed channel.
    SaintVenant1D::Options o;
    o.cells = 100, o.length = 10, o.gravity = g;
    o.left = ShallowBoundary::level, o.right = ShallowBoundary::wall;
    o.friction = ShallowFriction::linear, o.friction_coefficient = 0.5;
    SaintVenant1D sw(o);
    sw.set(std::vector<double>(o.cells, 1.0));
    sw.set_left_value(1.1);
    sw.advance(60.0);
    double worst = 0;
    for (std::size_t i = 0; i < o.cells; i++) worst = std::max(worst, std::fabs(sw.level(i) - 1.1));
    s.check("level boundary: the channel fills to the given level (m)", worst, 1e-3);
  }

  return s.done();
}
