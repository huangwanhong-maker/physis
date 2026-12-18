#include <physis/geometry/flat_torus.hpp>
#include <calx/verification/check.hpp>
#include <algorithm>
#include <string>
namespace {
using physis::geometry::FlatTorus;
using C = FlatTorus::Complex;
using calx::verification::Suite;
constexpr double pi = std::numbers::pi;
template <class F> bool rejects(F f) {
  try {
    f();
  } catch (const std::exception&) {
    return true;
  }
  return false;
}
} // namespace
int main() {
  Suite s;
  auto compare = [&](const std::string& key, C got, C expect, double eps = 4e-13) {
    s.check(key, std::abs(got - expect) / std::max(1., std::abs(expect)), eps);
  };
  C a(1.2, -.3), b(.693, 1.191), z(.081, -.339), u(.371, .216), i(0, 1);
  FlatTorus t(a, b);
  auto f = t.elliptic(z);
  // mpmath, 60 decimal digits, log derivatives of theta_1 (see flat_torus.md).
  compare("theta double derivative", f.wp, {-7.310762989363772137, 3.466407292473385265});
  compare("theta third derivative", f.derivative, {31.68642938964976486, 35.82484765550722337});
  compare("theta first derivative", f.zeta, {.6969860729276911743, 2.802498846406374965});
  compare("Klein j", t.j_invariant(), {329.4791635233576672, -574.6225351369510615});
  compare("Green product normalization", t.green(z).potential, .09123045347346977994);
  compare("fundamental area", t.area(), std::imag(std::conj(a) * b));
  compare("square lattice", FlatTorus(i).j_invariant(), 1728.);
  compare("lemniscatic g3", FlatTorus(i).g3(), 0.);
  compare("hexagonal lattice", FlatTorus(std::polar(1., pi / 3)).g2(), 0.);
  for (auto alt : {FlatTorus(b, -a), FlatTorus(a, -b), FlatTorus(a + b, a + 2. * b), FlatTorus(a, b + 30. * a)}) {
    compare("basis change, j", alt.j_invariant(), t.j_invariant());
    compare("basis change, wp", alt.elliptic(z).wp, f.wp);
    compare("basis change, zeta", alt.elliptic(z).zeta, f.zeta);
    compare("basis change, Green", alt.green(z).potential, t.green(z).potential);
    compare("basis change, gradient", alt.green(z).gradient, t.green(z).gradient);
  }
  for (C p : {a, b, a * 4. - b * 7.}) {
    compare("periodic value", t.elliptic(z + p).wp, f.wp);
    compare("periodic derivative", t.elliptic(z + p).derivative, f.derivative);
    compare("periodic Green", t.green(z + p).potential, t.green(z).potential);
    compare("quasi-period independent of origin", t.elliptic(u + p).zeta - t.elliptic(u).zeta,
            t.elliptic(z + p).zeta - f.zeta);
  }
  compare("Legendre relation", b * (t.elliptic(z + a).zeta - f.zeta) - a * (t.elliptic(z + b).zeta - f.zeta), 2. * pi * i);
  compare("cubic differential equation", f.derivative * f.derivative, 4. * f.wp * f.wp * f.wp - t.g2() * f.wp - t.g3());
  auto g = t.elliptic(u);
  compare("chord addition", t.elliptic(z + u).wp,
          -f.wp - g.wp + std::pow(.5 * (f.derivative - g.derivative) / (f.wp - g.wp), 2));
  compare("half period critical point", t.elliptic((a + b) * .5).derivative, 0.);
  compare("Laurent leading term", t.elliptic(1.e-12).wp, 1.e24);
  compare("logarithmic singularity", t.green(1.e-11).potential - t.green(2.e-11).potential, std::log(2.));
  const double h = 1.e-5;
  auto potential = [&](C shift) { return t.green(z + shift).potential; };
  auto dx = (potential(h) - potential(-h)) / (2 * h), dy = (potential(i * h) - potential(-i * h)) / (2 * h);
  auto gh = t.green(z);
  compare("Hessian x column", (t.green(z + h).gradient - t.green(z - h).gradient) / (2 * h), C(gh.xx, gh.xy), 2e-9);
  compare("Hessian y column", (t.green(z + i * h).gradient - t.green(z - i * h).gradient) / (2 * h), C(gh.xy, gh.yy),
          2e-9);
  compare("trace of the Hessian", gh.xx + gh.yy, 2 * pi / t.area());
  auto stationary = [&](const FlatTorus& lattice, C p, bool minimum) {
    auto value = lattice.green(p);
    compare("critical point", value.gradient, 0.);
    auto det = value.xx * value.yy - value.xy * value.xy;
    s.require(minimum ? "minimum" : "saddle", minimum ? det > 0 && value.xx > 0 : det < 0);
  };
  FlatTorus square(i);
  stationary(square, .5, false);
  stationary(square, .5 * i, false);
  stationary(square, (1. + i) / 2., true);
  auto tau = std::polar(1., pi / 3);
  FlatTorus hex(tau);
  for (C p : {C(.5), tau * .5, (1. + tau) * .5})
    stationary(hex, p, false);
  stationary(hex, (1. + tau) / 3., true);
  stationary(hex, -(1. + tau) / 3., true);
  compare("gradient by real variations", t.green(z).gradient, C(dx, dy), 2e-9);
  compare("Poisson equation",
          (potential(h) + potential(-h) + potential(i * h) + potential(-i * h) - 4. * potential(0.)) / (h * h),
          2 * pi / t.area(), 2e-6);
  compare("zeta differential", (t.elliptic(z + h).zeta - t.elliptic(z - h).zeta) / (2 * h), -f.wp, 2e-9);
  // Trapezoidal quadrature around each circle, followed by Gaussian quadrature
  // in height. The exact horizontal average is a quadratic Bernoulli polynomial.
  double avg = 0;
  for (double v : {.5 - .5 / std::sqrt(3.), .5 + .5 / std::sqrt(3.)})
    for (int k = 0; k < 64; ++k)
      avg += t.green(b * v + a * (k / 64.)).potential / 128;
  compare("zero mean", avg, 0.);
  C scale(-.03, 7.);
  FlatTorus r(a * scale, b * scale);
  compare("rescaled derivative", r.elliptic(z * scale).derivative, f.derivative / std::pow(scale, 3));
  compare("rescaled gradient", r.green(z * scale).gradient, t.green(z).gradient / std::conj(scale));
  FlatTorus tiny(1.e-60, i * 1.e-60);
  compare("square symmetry before rescaling", tiny.g3(), 0.);
  compare("stationary value before rescaling", tiny.elliptic(5.e-61).derivative, 0.);
  compare("stationary gradient before rescaling", tiny.green(i * 5.e-61).gradient, 0.);
  compare("square center symmetry", tiny.elliptic(C(5.e-61, 5.e-61)).wp, 0.);
  auto large = FlatTorus(C(.125, 113.)).j_invariant();
  compare("large finite j components", large / 1.e308, C(1.579577614725908, -1.579577614725908), 2e-12);
  FlatTorus elongated(20. * i);
  auto small = 8 * pi * pi * std::exp(-20 * pi);
  compare("tiny positive curvature", elongated.green(.5 + 10. * i).xx / small, 1.);
  compare("tiny negative curvature", elongated.green(10. * i).xx / small, -1.);
  compare("rotated tiny curvature", FlatTorus(i, -20.).green(-10. + .5 * i).yy / small, 1.);
  FlatTorus tall(8000. * i);
  compare("cylinder limit", tall.elliptic(3990. * i).wp, -pi * pi / 3);
  compare("tall cell midpoint potential", tall.green(4000. * i).potential, -pi * 8000 / 12);
  compare("tall cell midpoint gradient", tall.green(4000. * i).gradient, 0.);
  s.require("j overflow isolated", rejects([&] { tall.j_invariant(); }));
  s.require("collinear", rejects([&] { FlatTorus bad(1., 2.); }));
  s.require("zero period", rejects([&] { FlatTorus bad(0., i); }));
  s.require("nonfinite", rejects([&] { FlatTorus bad(i, NAN); }));
  s.require("invalid coordinate", rejects([&] { t.green(INFINITY); }));
  s.require("excessive shift", rejects([&] { t.green(1.e18 * a); }));
  s.require("exact pole", rejects([&] { t.elliptic(0.); }));
  s.require("translated pole", rejects([&] { t.green(2. * a - 3. * b); }));
  s.require("value overflow", rejects([&] { t.elliptic(1.e-116); }));
  return s.done();
}
