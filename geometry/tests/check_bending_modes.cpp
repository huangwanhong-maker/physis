#include <physis/geometry/bending_modes.hpp>
#include "bending_common.hpp"
#include "bending_values.hpp"

namespace {
void verify(Suite& check, const BendingSurface& s, ShapeConstraints c) {
  auto spectrum = bending_modes(s, law(), {c});
  auto& modes = spectrum.modes;
  auto l = law();
  l.tension += spectrum.area_multiplier;
  l.pressure -= spectrum.volume_multiplier;
  check.require("dimension after constraints and rigid motions",
                modes.size() == 3 * s.surface().size() - 6 - c.area - c.volume);
  auto area = s.area_gradient(), volume = s.volume_gradient();
  double tangency = 0, rotation = 0, translation = 0, orthogonality = 0, residual = 0;
  for (std::size_t i = 0; i < modes.size(); ++i) {
    const auto& x = modes[i];
    auto action = s.variation(l, x).hessian_action;
    if (c.area) tangency = std::max(tangency, std::abs(pairing(area, x)));
    if (c.volume) tangency = std::max(tangency, std::abs(pairing(volume, x)));
    ShapeField mass = x;
    Vec3 shift{}, spin{};
    for (std::size_t j = 0; j < mass.size(); ++j) {
      mass[j] = s.surface().mass()[j] * x[j];
      shift = shift + mass[j];
      spin = spin + cross(s.surface().mesh().points[j], mass[j]);
    }
    translation = std::max(translation, norm(shift));
    rotation = std::max(rotation, norm(spin));
    for (std::size_t j = 0; j < modes.size(); ++j) {
      double diag = (i == j);
      orthogonality = std::max(orthogonality, std::abs(pairing(mass, modes[j]) - diag));
      residual = std::max(residual, std::abs(pairing(action, modes[j]) - diag * spectrum.eigenvalues[i]));
    }
  }
  check.check("constraint tangent modes", tangency, 5e-15);
  check.check("orthogonal to translations", translation, 5e-15);
  check.check("orthogonal to rotations", rotation, 5e-15);
  check.check("mass orthonormality", orthogonality, 7e-15);
  check.check("reduced Lagrangian eigen equation", residual, 3e-12);
  check.check("symmetry before averaging", spectrum.asymmetry, 3e-14);
}
} // namespace

int main() {
  Suite check;
  using calx::verification::max_difference;
  BendingSurface oct(sphere()), s(example());
  auto result = bending_modes(oct, law());
  check.check("stationary residual", result.projected_norm, 6e-15);
  check.check("area multiplier from independent solve", result.area_multiplier - .4643444222836451, 5e-15);
  check.check("high precision constrained spectrum", max_difference(result.eigenvalues, reference::spectrum), 4e-13);
  check.require("positive definite constrained Hessian", result.eigenvalues.front() > 1.8);
  auto free_rigid = bending_modes(oct, law(), {{true, false}, false});
  check.require("retained rigid directions", free_rigid.modes.size() == 17);
  check.check("six rigid zero modes", std::max(std::abs(free_rigid.eigenvalues[0]), std::abs(free_rigid.eigenvalues[5])),
              1e-12);
  check.check("nonrigid spectrum unchanged",
              max_difference(std::span(free_rigid.eigenvalues).subspan(6), reference::spectrum), 1e-12);
  verify(check, oct, {true, false});
  verify(check, s, {true, true});
  verify(check, BendingSurface(example(), DualArea::circumcentric), {false, true});
  auto deformed = bending_modes(s, law(), {{true, true}});
  check.require("off-equilibrium diagnostic", deformed.projected_norm > 1 && deformed.eigenvalues.front() < 0);
  auto rigid = example();
  for (auto& p : rigid.points)
    p = Vec3{p[2], p[0], p[1]} + Vec3{1, -1, .5};
  check.check(
      "invariance under rigid transform",
      max_difference(deformed.eigenvalues, bending_modes(BendingSurface(rigid), law(), {{true, true}}).eigenvalues),
      1e-12);
  check.require("full unrestricted Hessian", bending_modes(s, law(), {{false, false}, false}).modes.size() == 18);
  check.require("dense budget enforced", rejects<std::length_error>([&] { bending_modes(s, law(), {{}, true, 17}); }));
  check.require("dependent area and volume rejected",
                rejects<std::domain_error>([&] { bending_modes(oct, law(), {{true, true}}); }));
  return check.done();
}
