#include "bending_common.hpp"
#include "bending_values.hpp"

namespace {
void derivatives(Suite& check, DualArea dual) {
  BendingSurface s(example(), dual);
  auto v = direction(6), w = direction(6, 5);
  auto x = s.variation(law(), v);
  if (dual == DualArea::barycentric) {
    check.check("high precision Helfrich energy", x.energy - 30.3845626817879, 1e-13);
    check.check("high precision shape gradient", error(x.gradient, reference::gradient), 5e-14);
    check.check("high precision Hessian action", error(x.hessian_action, reference::action), 1e-13);
  }
  double dt = 2e-6;
  BendingSurface plus(moved(example(), v, dt), dual), minus(moved(example(), v, -dt), dual);
  auto gp = plus.variation(law()), gm = minus.variation(law());
  check.check("partition of area", std::accumulate(s.cells().begin(), s.cells().end(), 0.) - s.measures().area, 4e-15);
  check.check("directional energy derivative", pairing(v, x.gradient) - (gp.energy - gm.energy) / (2 * dt), 7e-9);
  check.check("directional gradient derivative", difference(central(gp.gradient, gm.gradient, dt), x.hessian_action),
              8e-9);
  check.check("Hessian symmetry", pairing(w, x.hessian_action) - pairing(v, s.variation(law(), w).hessian_action), 8e-14);
  check.check("first and second order passes agree", difference(x.gradient, s.variation(law()).gradient), 3e-14);
  check.check("area derivative", pairing(v, s.area_gradient()) - (plus.measures().area - minus.measures().area) / (2 * dt),
              1e-9);
  check.check("volume derivative",
              pairing(v, s.volume_gradient()) - (plus.measures().volume - minus.measures().volume) / (2 * dt), 1e-9);
  check.check("Schlaefli derivative",
              pairing(v, s.moment_gradient()) - (plus.measures().moment - minus.measures().moment) / (2 * dt), 3e-9);

  const auto& coords = s.surface().mesh().points;
  auto scale = s.variation({}, coords);
  check.check("dilation leaves Willmore energy stationary", pairing(scale.gradient, coords), 8e-14);
  check.check("dilation field Hessian action", difference(scale.gradient, scale.hessian_action, -1), 1e-13);
  check.check("translation null mode",
              difference(s.variation(law(), ShapeField(6, {.5, -.4, .3})).hessian_action, ShapeField(6)), 1e-13);
  ShapeField spin, torque;
  for (auto p : coords)
    spin.push_back(cross({.2, -.3, .4}, p));
  for (auto p : x.gradient)
    torque.push_back(cross({.2, -.3, .4}, p));
  check.check("rotation invariance", pairing(spin, x.gradient), 3e-14);
  check.check("rotated gradient", difference(s.variation(law(), spin).hessian_action, torque), 1e-13);
  check.check("constant topology term has zero gradient", difference(s.variation({0, 0, 1}).gradient, ShapeField(6)), 0);
  check.check("area term matches cotan formula", difference(s.variation({0, 0, 0, 1}).gradient, s.area_gradient()), 5e-15);
  check.check("pressure term has negative volume gradient",
              difference(s.variation({0, 0, 0, 0, 1}).gradient, s.volume_gradient(), -1), 2e-15);
  auto f = s.variation({0, 0, 0, 0, 0, 1, s.measures().moment - 1}).gradient;
  check.check("moment penalty matches Schlaefli formula", difference(f, s.moment_gradient()), 9e-15);
}

// Torus cells have planar diagonals and concave edges on the inner ring.
// The signed angle remains smooth as a planar hinge bends through zero.
void signed_angle(Suite& check) {
  auto mesh = torus(8, true);
  auto v = direction(mesh.points.size());
  double dt = 1e-6;
  for (auto dual : {DualArea::barycentric, DualArea::circumcentric}) {
    BendingSurface s(mesh, dual), a(moved(mesh, v, dt), dual), b(moved(mesh, v, -dt), dual);
    auto x = s.variation(law(), v);
    auto plus = a.variation(law()), minus = b.variation(law());
    check.check("nonconvex torus derivative", pairing(v, x.gradient) - (plus.energy - minus.energy) / (2 * dt), 2e-7);
    check.check("zero-angle hinge Hessian", difference(x.hessian_action, central(plus.gradient, minus.gradient, dt)),
                1e-6);
  }
}

void refinement(Suite& check) {
  auto coarse = BendingSurface(sphere(3)).measures();
  auto fine = BendingSurface(sphere(4)).measures();
  check.require("second order sphere Willmore error",
                std::abs(fine.willmore - 4 * pi) < .27 * std::abs(coarse.willmore - 4 * pi));
  check.check("integral of twice mean on unit sphere", fine.moment - 8 * pi, .03);
  auto uniform = torus(32), alternating = torus(32, true);
  BendingSurface a(uniform), b(alternating), c(uniform, DualArea::circumcentric), d(alternating, DualArea::circumcentric);
  check.check("torus Euler characteristic", a.measures().gaussian, 0);
  check.check("torus signed volume", a.measures().volume - 2 * pi * pi * std::numbers::sqrt2, .24);
  check.check("diagonals leave integrated mean unchanged", a.measures().moment - b.measures().moment, 2e-12);
  check.check("uniform torus approximation", a.measures().willmore - 2 * pi * pi, .013);
  check.require("alternating barycentric bias", b.measures().willmore > 2 * pi * pi + 2.4);
  check.check("circumcentric torus approximation", c.measures().willmore - 2 * pi * pi, .004);
  check.check("cyclic trapezoid diagonals leave circumcentric energy unchanged",
              c.measures().willmore - d.measures().willmore, 2e-12);
  check.require("negative curvature on inner ring",
                *std::min_element(c.measures().twice_mean.begin(), c.measures().twice_mean.end()) < 0);
}
} // namespace

int main() {
  Suite check;
  const BendingSurface oct(sphere());
  auto m = oct.measures();
  double theta = std::acos(1. / 3);
  check.check("octahedron area", m.area - 4 * std::sqrt(3.), 5e-15);
  check.check("octahedron signed volume", m.volume - 4. / 3, 5e-16);
  check.check("octahedron Gaussian integral", m.gaussian - 4 * pi, 0);
  check.check("octahedron signed curvature", m.moment - 12 * std::sqrt(2.) * theta, 1e-14);
  check.check("octahedron constant mean curvature", m.willmore - m.moment * m.moment / (4 * m.area), 2e-14);
  check.check("Helfrich to Willmore factor", oct.energy() - 2 * m.willmore, 1e-14);
  auto reverse = example();
  for (auto& face : reverse.triangles)
    std::swap(face[1], face[2]);
  auto flipped = BendingSurface(reverse).measures(), original = BendingSurface(example()).measures();
  check.check("orientation reverses volume", flipped.volume + original.volume, 2e-15);
  check.check("orientation reverses mean", flipped.moment + original.moment, 8e-15);
  check.check("orientation preserves squared curvature", flipped.willmore - original.willmore, 1e-14);
  auto translated = sphere();
  for (auto& x : translated.points)
    x = x + Vec3{1e12, 1e12, -1e12};
  check.check("far translated pressure Hessian",
              difference(BendingSurface(translated).variation(law(), direction(6)).hessian_action,
                         oct.variation(law(), direction(6)).hessian_action),
              1e-14);

  for (auto dual : {DualArea::barycentric, DualArea::circumcentric})
    derivatives(check, dual);
  refinement(check);
  signed_angle(check);
  auto open = sphere();
  open.triangles.pop_back();
  check.require("boundary rejected", rejects([&] { BendingSurface s(open); }));
  auto split = sphere();
  for (auto p : sphere().points)
    split.points.push_back(p + Vec3{3, 0, 0});
  for (auto [i, j, k] : sphere().triangles)
    split.triangles.push_back({i + 6, j + 6, k + 6});
  check.require("two components rejected", rejects([&] { BendingSurface s(split); }));
  auto folded = sphere();
  folded.points[0] = folded.points[1];
  check.require("angle branch cut rejected", rejects<std::domain_error>([&] { BendingSurface s(folded); }));
  folded.points[0] = folded.points[2];
  check.require("collapsed triangle rejected", rejects<std::domain_error>([&] { BendingSurface s(folded); }));
  folded.points[0] = {2, .1, .1};
  check.require("nonpositive dual cell rejected",
                rejects<std::domain_error>([&] { BendingSurface s(folded, DualArea::circumcentric); }));
  check.require("negative rigidity rejected", rejects([&] { oct.energy({-1}); }));
  check.require("nonfinite coefficients rejected", rejects([&] { oct.energy({1, NAN}); }));
  check.require("direction size checked", rejects([&] { oct.variation({}, direction(5)); }));
  check.require("nonfinite direction rejected",
                rejects<std::domain_error>([&] { oct.variation({}, ShapeField(6, {NAN, 1, 1})); }));
  return check.done();
}
