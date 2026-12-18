#include <physis/geometry/conformal.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace pg = physis::geometry;

namespace {
using enum pg::Index;

double error(double a, double b, double scale = 1) {
  double x = std::abs(a - scale * b);
  return std::isfinite(x) ? x : std::numeric_limits<double>::infinity();
}

template <class T, std::size_t n>
double error(const std::array<T, n>& a, const std::array<T, n>& b, double scale = 1) {
  double dev = 0;
  for (std::size_t i = 0; i < n; i++) dev = std::max(dev, error(a[i], b[i], scale));
  return dev;
}

template <class F>
bool rejected(F f) {
  try { f(); }
  catch (const std::domain_error&) { return true; }
  return false;
}

// Graph of z=xy in R³ in the coordinates x,y.
struct Saddle {
  static constexpr std::size_t n = 2;
  template <class T>
  pg::Matrix<T, n> operator()(const std::array<T, n>& p) const {
    const auto& [x, y] = p;
    return {{{1. + y*y, x*y}, {x*y, 1. + x*x}}};
  }
};

// Product of the saddle and a 1+1 flat spacetime in null coordinates.
// Has off-diagonal timelike block and nonzero Weyl tensor.
struct Product {
  static constexpr std::size_t n = 4;
  template <class T>
  pg::Matrix<T, n> operator()(const std::array<T, n>& p) const {
    pg::Matrix<T, n> g{};
    g[0][1] = g[1][0] = -1.;
    const auto s = Saddle{}(std::array<T, 2>{p[2], p[3]});
    for (int a = 0; a < 2; a++)
      for (int b = 0; b < 2; b++) g[a+2][b+2] = s[a][b];
    return g;
  }
};

struct Flat {
  static constexpr std::size_t n = 4;
  template <class T>
  pg::Matrix<T, n> operator()(const std::array<T, n>& p) const {
    auto g = pg::Euclidean<n>{}(p);
    g[0][0] = -1.;
    return g;
  }
};

struct Bad {
  static constexpr std::size_t n = 2;
  template <class T>
  pg::Matrix<T, n> operator()(const std::array<T, n>& p) const {
    auto g = pg::Euclidean<n>{}(p);
    g[0][1] = p[0] * p[0];
    return g;
  }
};

void polar(calx::verification::Suite& s) {
  pg::Point<2> p{1.8, -.23};
  const auto c = pg::levi_civita(pg::PolarPlane{}, p);
  const auto translation = []<class T>(const std::array<T, 2>& x) {
    using std::sin;
    using std::cos;
    return std::array<T, 2>{cos(x[1]), -sin(x[1])/x[0]};
  };
  const auto v = pg::covariant_differential<upper>(c, translation);
  s.check("Cartesian translation in polar coordinates, parallel", error(v.first, {}), 2e-15);
  s.check("Cartesian translation in polar coordinates, second derivative", error(v.second, {}), 2e-15);
  const auto dilation = pg::covariant_differential<upper>(c, []<class T>(const std::array<T, 2>& x) {
    return std::array<T, 2>{x[0], 0.};
  });
  const auto g = pg::covariant_differential<lower, lower>(c, pg::PolarPlane{});
  s.check("Dilation divergence", pg::divergence(dilation) - 2, 1e-15);
  s.check("Lie derivative of polar metric along dilation", error(pg::lie_derivative(dilation, g), c.g, 2), 3e-15);
  s.check("Dilation is conformal", error(pg::conformal_killing_residual(c, dilation), {}), 3e-15);
  s.check("Lie bracket [dilation, translation]", error(pg::lie_derivative(dilation, v), v.value, -1), 1e-15);
  const auto f = pg::covariant_differential(c, [](const auto& x) { return x[0]*x[0]; });
  s.check("Polar squared radius Hessian", error(f.second, c.g, 2), 3e-15);
  s.check("Polar squared radius Laplace-Beltrami trace", pg::laplacian(c, f) - 4, 1e-15);
  s.check("Directional derivative of scalar", pg::lie_derivative(dilation, f) - 2*f.value, 1e-15);
}

void sphere(calx::verification::Suite& s) {
  const pg::RoundSphere sphere{1.7};
  const pg::Point<2> p{.53, .42};
  const auto c = pg::levi_civita(sphere, p);
  const double radius2 = sphere.radius * sphere.radius;
  const auto f = pg::scalar_differential(c, [](const auto& x) {
    using std::cos;
    return cos(x[0]);
  });
  s.check("Spherical harmonic Hessian", error(f.hessian, c.g, -f.value / radius2), 1e-15);
  s.check("Spherical harmonic Laplacian", f.laplacian + 2*f.value / radius2, 1e-15);
  s.check("Raised gradient on sphere", error(f.gradient, {-std::sin(p[0]) / radius2, 0.}), 1e-15);
  const auto v = pg::covariant_differential<upper>(c, []<class T>(const std::array<T, 2>&) {
    return std::array<T, 2>{0., 1.};
  });
  const auto g = pg::covariant_differential<lower, lower>(c, sphere);
  s.check("Axial Killing field", error(pg::lie_derivative(v, g), {}), 1e-15);
  s.check("Rough Laplacian of axial field", error(pg::laplacian(c, v), v.value, -1 / radius2), 1e-15);
  const auto a = pg::covariant_differential<lower>(c, []<class T>(const std::array<T, 2>& p) {
    using std::sin;
    return std::array<T, 2>{p[0]*p[1], sin(p[1])};
  });
  const auto R = pg::curvature(sphere, p).Riemann;
  double dev = 0;
  for (int i = 0; i < 2; i++) {
    double plus = 0, minus = 0;
    for (int j = 0; j < 2; j++) {
      plus += R[i][j][0][1] * v.value[j];
      minus -= R[j][i][0][1] * a.value[j];
    }
    dev = std::max({dev, error(v.second[0][1][i] - v.second[1][0][i], plus),
                        error(a.second[0][1][i] - a.second[1][0][i], minus)});
  }
  s.check("Opposite curvature actions on vectors and covectors", dev, 2e-15);
}

void graph(calx::verification::Suite& s) {
  const pg::Point<2> p{1., 2.};
  const auto c = pg::levi_civita(Saddle{}, p);
  const auto k = pg::curvature(Saddle{}, p);
  s.check("Connection against curvature module", error(c.Gamma, k.Gamma), 1e-15);
  s.check("Negative scalar curvature of saddle", k.scalar + 1./18, 1e-15);
  auto h = pg::covariant_differential<lower, lower>(c, Saddle{});
  s.check("Metric compatibility on non-orthogonal coordinates", error(h.first, {}), 2e-15);
  s.check("Second covariant derivative of metric", error(h.second, {}), 2e-15);
  const auto t = pg::covariant_differential<upper, lower>(c, []<class T>(const std::array<T, 2>& z) {
    const auto& [x, y] = z;
    return pg::Matrix<T, 2>{{{x*x, x+y*y}, {x*y, x*x+2.*y}}};
  });
  // Independent exact symbolic entries from covariant_reference.py.
  pg::Tensor4<2> exact{};
  exact[0][0] = {{{29./9, -67./36}, {17./18, 7./9}}};
  exact[0][1] = {{{-19./12, -25./18}, {-2./3, -1./12}}};
  exact[1][0] = {{{-7./9, -11./18}, {-1./3, -8./9}}};
  exact[1][1] = {{{-19./18, 89./18}, {-11./18, 19./18}}};
  s.check("SymPy mixed tensor second covariant derivatives", error(t.second, exact), 8e-15);
  const auto u = [](const auto& x) { return x[0]*x[1]/3.; };
  const auto hbar = pg::conformal_curvature(k, p, u);
  s.check("SymPy conformally rescaled scalar curvature", hbar.scalar - std::exp(-4./3)/54., 2e-15);
  s.check("Direct two-dimensional conformal curvature",
          error(hbar.Riemann, pg::curvature(pg::conformal_metric(Saddle{}, u), p).Riemann), 4e-15);
  const auto v = pg::covariant_differential<upper>(c, [](const auto& z) { return z; });
  s.require("Coordinate dilation fails the conformal Killing equation on the saddle",
            error(pg::conformal_killing_residual(c, v), {}) > 0.1);
  // Euler field commutes with the identity. For any mixed tensor of type
  // (1,1), the two slot terms cancel in the partial-derivative expression.
  s.check("Mixed Lie derivative in saddle chart", error(pg::lie_derivative(v, t), {{{2., 9.}, {4., 6.}}}), 8e-15);
  auto triple = pg::covariant_differential<lower, upper, lower>(c, []<class T>(const std::array<T, 2>& x) {
    pg::Components<T, 2, 3> q{};
    for (int i = 0; i < 2; i++)
      for (int j = 0; j < 2; j++) q[i][j][j] = x[i];
    return q;
  });
  auto form = pg::covariant_differential<lower>(c, [](const auto& x) { return x; });
  double dev = 0;
  for (int a = 0; a < 2; a++)
    for (int b = 0; b < 2; b++)
      for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++)
          for (int r = 0; r < 2; r++)
            dev = std::max(dev, error(triple.second[a][b][i][j][r], form.second[a][b][i], j == r));
  s.check("Rank-three tensor with parallel identity factor", dev, 3e-15);
}

void conformal(calx::verification::Suite& s) {
  const pg::Point<4> p{-.73, .32, -.8, .45};
  const auto k = pg::curvature(Product{}, p);
  const auto u = [](const auto& z) {
    using std::sin;
    return z[0]*z[2] + z[0]*z[1] + sin(z[1]*z[3]) + z[2]*z[2]*z[3];
  };
  const auto h = pg::conformal_curvature(k, p, u);
  const auto actual = pg::curvature(pg::conformal_metric(Product{}, u), p);
  s.check("Direct conformal metric, inverse and derivative", std::max({
    error(h.g, actual.g), error(h.ginv, actual.ginv), error(h.dg, actual.dg)}), 3e-14);
  s.check("Direct conformal connection", error(h.Gamma, actual.Gamma), 2e-14);
  s.check("All conformal Riemann components", error(h.Riemann, actual.Riemann), 2e-14);
  s.check("All conformal Ricci, scalar and Einstein components", std::max({
    error(h.Ricci, actual.Ricci), error(h.scalar, actual.scalar), error(h.Einstein, actual.Einstein)}), 5e-14);
  s.require("Product has nonzero Weyl tensor", error(pg::weyl(k), {}) > .01);
  s.check("All-lower Weyl tensor has conformal weight two",
          error(pg::weyl(actual), pg::weyl(k), std::exp(2*u(p))), 8e-14);
  const auto f = [](const auto& z) { return z[0]*z[1] + z[1]*z[2]*z[3] + z[3]*z[3]; };
  const auto weighted = [&](const auto& z) {
    using std::exp;
    return exp(-u(z))*f(z);
  };
  s.check("Four-dimensional conformal Laplacian covariance",
          pg::conformal_laplacian(actual, p, weighted) - std::exp(-3*u(p))*pg::conformal_laplacian(k, p, f), 1e-14);
  const auto spherical = pg::conformal_curvature(pg::curvature(pg::Euclidean<4>{}, p), p,
      [](const auto& x) {
        using std::log;
        return std::log(2.) - log(1. + x[0]*x[0] + x[1]*x[1] + x[2]*x[2] + x[3]*x[3]);
      });
  s.check("Round S4 in stereographic coordinates", spherical.scalar - 12., 2e-14);
  const auto flat = pg::curvature(Flat{}, p);
  const auto wave = pg::scalar_differential(flat, p, [](const auto& x) { return x[0]*x[0]; });
  s.check("Timelike d'Alembertian sign", wave.laplacian + 2., 1e-15);
  const auto de_sitter = pg::conformal_curvature(flat, p, [](const auto& x) {
    using std::log;
    return -log(-x[0]);
  });
  s.check("de Sitter Ricci tensor", error(de_sitter.Ricci, de_sitter.g, 3.), 3e-15);
  s.check("de Sitter Kretschmann invariant", pg::kretschmann(de_sitter) - 24., 6e-14);
}

void invalid_inputs(calx::verification::Suite& s) {
  s.require("Degenerate metric rejected", rejected([] { pg::levi_civita(pg::PolarPlane{}, {0., 1.}); }));
  s.require("Asymmetric second metric jet rejected", rejected([] { pg::levi_civita(Bad{}, {0., 1.}); }));
  s.require("Nonfinite coordinate rejected", rejected([] {
    pg::levi_civita(pg::Euclidean<1>{}, {std::numeric_limits<double>::quiet_NaN()});
  }));
  const auto c = pg::levi_civita(pg::Euclidean<1>{}, {0.});
  s.require("Nonfinite derivative at origin rejected", rejected([&] {
    pg::covariant_differential(c, [](const auto& x) { using std::sqrt; return sqrt(x[0]); });
  }));
  const auto k = pg::curvature(pg::Euclidean<2>{}, {});
  s.require("Overflowing scale or inverse rejected", rejected([&] {
    pg::conformal_curvature(k, {}, [](const auto&) { return 1000.; });
  }) && rejected([] {
    pg::conformal_metric(pg::Euclidean<2>{}, [](const auto&) { return -1000.; })(pg::Point<2>{});
  }));
}
}  // namespace

int main() {
  calx::verification::Suite s;
  polar(s);
  sphere(s);
  graph(s);
  conformal(s);
  invalid_inputs(s);
  return s.done();
}
