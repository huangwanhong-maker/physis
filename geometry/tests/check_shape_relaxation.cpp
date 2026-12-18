#include <physis/geometry/shape_relaxation.hpp>
#include "bending_common.hpp"
#include "bending_values.hpp"

namespace {
// Independent multiplication G = M (I - ell^2 Delta)^2 using nodal values.
ShapeField metric_product(const SurfaceGeometry& g, const ShapeField& f, double ell) {
  auto v = f;
  for (std::size_t a = 0; a < 3; ++a) {
    std::vector<double> q;
    for (auto p : f)
      q.push_back(p[a]);
    for (int i = 0; i < 2; ++i) {
      auto lap = g.laplacian(q);
      for (std::size_t j = 0; j < f.size(); ++j)
        q[j] -= ell * ell * lap[j];
    }
    for (std::size_t j = 0; j < f.size(); ++j)
      v[j][a] = g.mass()[j] * q[j];
  }
  return v;
}
} // namespace

int main() {
  Suite check;
  BendingSurface s(example()), oct(sphere());
  const auto& g = s.surface();
  double ell = .42;
  ShapeMetric metric(g, ell);
  auto f = s.variation(law()).gradient;
  auto d = projected_descent(s, f, metric);
  check.require("independent area and volume", !d.dependent);
  check.check("dense KKT velocity", error(d.velocity, std::span(reference::velocity).first<18>()), 5e-14);
  check.check("dense KKT area multiplier", d.area_multiplier - reference::velocity[18], 3e-13);
  check.check("dense KKT volume multiplier", d.volume_multiplier - reference::velocity[19], 1e-12);
  check.check("dense KKT slope", d.slope + 2.3926940295181045, 4e-14);
  check.check("tangent to fixed area", pairing(s.area_gradient(), d.velocity), 2e-14);
  check.check("tangent to fixed volume", pairing(s.volume_gradient(), d.velocity), 5e-15);
  check.check("energy decreases at projected norm squared", d.slope + d.projected_norm * d.projected_norm, 4e-14);
  check.require("projection decreases norm", d.full_norm > d.projected_norm);
  auto residual = metric_product(g, d.velocity, ell);
  auto a = s.area_gradient(), v = s.volume_gradient();
  for (std::size_t i = 0; i < f.size(); ++i)
    residual[i] = residual[i] + f[i] + d.area_multiplier * a[i] + d.volume_multiplier * v[i];
  check.check("optimality residual", difference(residual, ShapeField(6)), 2e-14);
  check.check("inverse of weak bi-Laplacian metric", difference(metric_product(g, metric.inverse(f), ell), f), 7e-15);
  ShapeMetric mass(g, 0);
  check.check("zero length gives inverse lumped mass", difference(metric_product(g, mass.inverse(f), 0), f), 4e-15);
  check.check("unconstrained direction",
              difference(projected_descent(s, f, metric, {false, false}).velocity, metric.inverse(f), -1.), 1e-15);

  RelaxationOptions o;
  o.max_steps = 15;
  o.smoothing_length = ell;
  o.initial_step = 2;
  auto flow = relax_bending(s, law(), o);
  check.require("accepted requested step count", flow.status == RelaxationStatus::step_limit && flow.history.size() == 16);
  check.check("example energy after 15 steps", flow.final.energy(law()) - 29.239248722908, 2e-9);
  double ea = 0, ev = 0;
  bool armijo = true;
  std::size_t backtracks = 0, corrections = 0;
  for (std::size_t i = 1; i < flow.history.size(); ++i) {
    auto p = flow.history[i - 1], q = flow.history[i];
    ea = std::max(ea, std::abs(q.area - s.measures().area));
    ev = std::max(ev, std::abs(q.volume - s.measures().volume));
    armijo = armijo && q.energy < p.energy && q.energy <= p.energy + 1e-4 * q.step * q.slope;
    backtracks += q.backtracks;
    corrections += q.corrections;
  }
  check.check("area restored throughout", ea, 8e-11);
  check.check("volume restored throughout", ev, 2.2e-11);
  check.require("Armijo decrease at each accepted state", armijo);
  check.require("both backtracking and Newton corrections exercised", backtracks > 0 && corrections > 0);
  check.require("connectivity preserved", g.mesh().triangles == flow.final.surface().mesh().triangles);
  o.max_steps = 2;
  auto dual = relax_bending(BendingSurface(example(), DualArea::circumcentric), law(), o);
  check.require("dual area preserved across steps",
                dual.history.size() == 3 && dual.final.dual_area() == DualArea::circumcentric);

  using Status = RelaxationStatus;
  o.max_backtracks = 0;
  o.max_corrections = 0;
  auto rejected = relax_bending(s, law(), o);
  check.require("unrestored step rejected", rejected.status == Status::line_search_failed && rejected.history.size() == 1);
  check.check("failed step leaves initial state", difference(rejected.final.surface().mesh().points, g.mesh().points), 0);
  check.require("symmetric mesh dependent gradients", relax_bending(oct, law()).status == Status::dependent_constraints);
  o = {};
  o.preserve.volume = false;
  check.require("symmetric mesh stationary with only area fixed",
                relax_bending(oct, law(), o).status == Status::stationary);
  o.max_steps = 3;
  o.preserve = {false, true};
  auto volume = relax_bending(s, law(), o);
  check.require("volume-only optimization progresses",
                volume.history.size() == 4 && std::abs(volume.final.measures().area - s.measures().area) > 1e-5);
  check.check("volume-only target", volume.final.measures().volume - s.measures().volume, 2.2e-11);
  o.preserve = {false, false};
  auto shrink = relax_bending(oct, {0, 0, 0, 1}, o);
  check.require("unconstrained surface tension contracts", shrink.final.measures().area < oct.measures().area);
  o.min_area_ratio = 1;
  o.max_backtracks = 3;
  auto safeguarded = relax_bending(oct, {0, 0, 0, 1}, o);
  check.require("triangle area guard rejects shrinkage", safeguarded.status == Status::line_search_failed);
  o.max_steps = 0;
  check.require("zero iterations returns initial state", relax_bending(s, law(), o).history.size() == 1);
  o.min_area_ratio = 1.1;
  check.require("invalid controls rejected even if zero steps", rejects([&] { relax_bending(s, law(), o); }));
  check.require("bad smoothing length rejected", rejects([&] { ShapeMetric bad(g, -1); }));
  check.require("band budget enforced", rejects<std::length_error>([&] { ShapeMetric bad(g, 1, 6); }));
  check.require("constraint tolerance checked", rejects([&] { projected_descent(s, f, metric, {true, false, 0}); }));
  check.require("different field size rejected", rejects([&] { metric.inverse(direction(4)); }));
  return check.done();
}
