#include <physis/geometry/circle_bending.hpp>
#include "bending_common.hpp"
#include "bending_values.hpp"

int main() {
  Suite check;
  BendingSurface s(example());
  auto v = direction(6), w = direction(6, 2);
  auto x = circle_variation(s, v);
  auto measure = circle_bending(s);
  check.check("explicit circumcenter value", x.energy - .10453631040018681, 8e-15);
  check.check("explicit circumcenter gradient", error(x.gradient, reference::circle_gradient), 3e-14);
  check.check("explicit circumcenter Hessian action", error(x.hessian_action, reference::circle_action), 3e-14);
  check.check("edge and vertex energy agree",
              std::accumulate(measure.edge_angles.begin(), measure.edge_angles.end(), 0.) - 6 * pi - x.energy, 5e-15);
  check.require("nonnegative vertex excess",
                *std::min_element(measure.vertex_excess.begin(), measure.vertex_excess.end()) >= 0);
  check.require("one angle per hinge", measure.edge_angles.size() == s.hinges().size());
  check.check("Hessian symmetry", pairing(w, x.hessian_action) - pairing(v, circle_variation(s, w).hessian_action), 2e-14);
  double dt = 2e-6;
  auto plus = circle_variation(BendingSurface(moved(example(), v, dt)));
  auto minus = circle_variation(BendingSurface(moved(example(), v, -dt)));
  check.check("directional derivative", pairing(v, x.gradient) - (plus.energy - minus.energy) / (2 * dt), 1e-9);
  check.check("finite difference Hessian action", difference(central(plus.gradient, minus.gradient, dt), x.hessian_action),
              2e-9);
  check.check("dilation derivative", pairing(s.surface().mesh().points, x.gradient), 5e-15);

  auto inversion = example();
  Vec3 center{2.7, -.3, .5};
  ShapeField transformed;
  for (std::size_t i = 0; i < 6; ++i) {
    Vec3 r = inversion.points[i] - center;
    double rr = dot(r, r);
    inversion.points[i] = (1 / rr) * r;
    transformed.push_back(rr * x.gradient[i] - (2 * dot(x.gradient[i], r)) * r);
  }
  auto inv = circle_variation(BendingSurface(inversion));
  check.check("inversion energy", inv.energy - x.energy, 5e-15);
  check.check("inversion gradient via Jacobian", difference(inv.gradient, transformed), 8e-14);

  Vec3 a{.5, -.3, .7};
  ShapeField mobius;
  for (auto p : example().points)
    mobius.push_back(dot(p, p) * a - (2 * dot(p, a)) * p);
  check.check("infinitesimal special conformal field", pairing(mobius, x.gradient), 3e-15);
  auto transformed_mesh = example();
  for (auto& p : transformed_mesh.points)
    p = Vec3{2., 1., 1.5} + 3. * Vec3{-p[0], p[1], p[2]};
  check.check("reflection and similarity", circle_bending(BendingSurface(transformed_mesh)).energy - x.energy, 5e-15);

  auto oct = circle_variation(BendingSurface(sphere()));
  check.check("inscribed octahedron is stationary", difference(oct.gradient, ShapeField(6)), 3e-15);
  check.check("refined cospherical triangulation", circle_bending(BendingSurface(sphere(4))).energy, 5e-13);
  BendingSurface t(torus(32));
  auto tor = circle_bending(t);
  check.check("torus approximation", tor.energy - 2 * pi * pi, .09);
  check.check("changing cyclic diagonals", circle_bending(BendingSurface(torus(32, true))).energy - tor.energy, 2e-12);
  check.require("cocircular diagnostic", tor.min_sine < 1e-14);
  check.require("cocircular derivative rejected", rejects<std::domain_error>([&] { circle_variation(t); }));
  check.require("size checked", rejects([&] { circle_variation(s, direction(7)); }));
  return check.done();
}
