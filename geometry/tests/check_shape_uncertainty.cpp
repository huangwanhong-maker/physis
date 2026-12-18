#include <physis/geometry/shape_uncertainty.hpp>
#include "bending_common.hpp"
namespace {
auto factors(double sigma) {
  auto f = std::array{direction(6), direction(6, 9)};
  for (auto& v : f)
    for (auto& x : v)
      x = sigma * x;
  return f;
}

// Three-point Gauss-Hermite tensor product for two standard normals.
// Evaluate complete nonlinear functionals, independently of their jets.
struct Moments {
  double mean, variance, cov;
};
Moments quadrature(double sigma) {
  auto f = factors(sigma);
  double E = BendingSurface(example()).energy(law());
  double Q = circle_bending(BendingSurface(example())).energy;
  double a = 0, b = 0, c = 0, d = 0;
  std::array z{-std::sqrt(3.), 0., std::sqrt(3.)};
  std::array w{1. / 6, 2. / 3, 1. / 6};
  for (std::size_t i = 0; i < 3; ++i)
    for (std::size_t j = 0; j < 3; ++j) {
      BendingSurface s(moved(moved(example(), f[0], z[i]), f[1], z[j]));
      double weight = w[i] * w[j];
      double x = s.energy(law()) - E, y = circle_bending(s).energy - Q;
      a += weight * x;
      b += weight * y;
      c += weight * x * x;
      d += weight * x * y;
    }
  return {E + a, c - a * a, d - a * b};
}
} // namespace

int main() {
  Suite check;
  BendingSurface s(example());
  double sigma = .03;
  auto radial = example().points;
  for (auto& x : radial)
    x = sigma * x;
  std::array scale{radial, ShapeField(6, {.01, .03, -.04})};
  auto area = shape_uncertainty(s, scale, {0, 0, 0, 1});
  auto volume = shape_uncertainty(s, scale, {0, 0, 0, 0, -1});
  double a = s.measures().area, v = s.measures().volume, t = sigma * sigma;
  // Area at x + z sigma x is exactly A (1 + sigma z)^2.
  check.check("area nominal", area.value - a, 2e-15);
  check.check("area change with scale", area.linear[0] - 2 * a * sigma, 5e-16);
  check.check("translation leaves area unchanged", area.linear[1], 4e-17);
  check.check("area shift", area.mean_shift - a * t, 1e-17);
  check.check("area expectation", area.quadratic_mean - a * (1 + t), 2e-15);
  check.check("exact area variance", area.quadratic_variance - a * a * (4 * t + 2 * t * t), 4e-16);
  check.check("edge diagnostic ignores translation", area.max_rms_edge_fraction - sigma, 1e-17);
  // Volume has an extra cubic term outside the quadratic surrogate.
  check.check("volume expectation", volume.quadratic_mean - v * (1 + 3 * t), 1e-15);
  check.check("volume linear variance", volume.linear_variance - 9 * v * v * t, 3e-17);
  check.check("volume surrogate variance", volume.quadratic_variance - v * v * (9 * t + 18 * t * t), 4e-17);
  auto av = shape_covariance(area, volume);
  check.check("joint linear area-volume covariance", av.linear - 6 * a * v * t, 8e-17);
  check.check("joint quadratic area-volume covariance", av.quadratic - 6 * a * v * (t + t * t), 8e-17);
  check.check("dilation and translation leave bending unchanged", shape_uncertainty(s, scale).quadratic_variance, 1e-29);
  check.check("dilation and translation leave conformal energy unchanged", circle_uncertainty(s, scale).quadratic_variance,
              1e-30);

  auto f = factors(.005);
  auto u = shape_uncertainty(s, f, law()), q = circle_uncertainty(s, f);
  check.check("skew before uncertainty matrix symmetrization", u.asymmetry, 1e-18);
  auto covariance = shape_covariance(u, q);
  auto ref = quadrature(.005);
  check.check("full nonlinear quadrature mean", u.quadratic_mean - ref.mean, 1.4e-8);
  check.check("full nonlinear quadrature variance", u.quadratic_variance - ref.variance, 2.6e-8);
  check.check("full nonlinear quadrature covariance", covariance.quadratic - ref.cov, 1.5e-8);
  auto coarse = quadrature(.01);
  double err = shape_uncertainty(s, factors(.01), law()).quadratic_mean - coarse.mean;
  check.check("halving error scale gives fourth order mean agreement", err / (u.quadratic_mean - ref.mean) - 16, .02);

  auto rotated = f;
  for (std::size_t i = 0; i < 6; ++i) {
    rotated[0][i] = .6 * f[0][i] + .8 * f[1][i];
    rotated[1][i] = .8 * f[0][i] - .6 * f[1][i];
  }
  auto other = shape_uncertainty(s, rotated, law());
  check.check("factor rotation preserves mean shift", other.mean_shift - u.mean_shift, 1e-18);
  check.check("factor rotation preserves joint covariance",
              shape_covariance(other, circle_uncertainty(s, rotated)).quadratic - covariance.quadratic, 3e-19);
  auto fixed = shape_uncertainty(s, {}, law());
  check.check("no factors means zero variance", fixed.quadratic_variance, 0);
  check.check("no factors preserves nominal", fixed.quadratic_mean - u.value, 0);
  check.require("incompatible factors rejected", rejects([&] { shape_covariance(fixed, u); }));
  check.require("rank budget enforced", rejects<std::length_error>([&] { shape_uncertainty(s, f, law(), 1); }));
  check.require("nonsmooth conformal functional rejected", rejects<std::domain_error>([&] {
                  circle_uncertainty(BendingSurface(torus(8)), std::array<ShapeField, 1>{direction(128)});
                }));
  f[0].pop_back();
  check.require("invalid factor field rejected", rejects([&] { shape_uncertainty(s, f); }));
  return check.done();
}
