#include <physis/geometry/jacobian.hpp>
#include <physis/geometry/riemann_theta.hpp>
#include <physis/geometry/flat_torus.hpp>
#include <calx/verification/check.hpp>
#include <numbers>
#include <random>

namespace {
using namespace physis::geometry;
using Mesh = SurfaceGeometry::Mesh;
using Path = SurfacePeriods::Path;
using C = PeriodMatrix::Scalar;
using P = PeriodMatrix::Point;
using Rows = SymplecticMarking::Rows;
using Matrix = calx::linalg::Matrix;
using calx::verification::Suite;
constexpr double pi = std::numbers::pi;
template <class F> bool rejected(F f) {
  try {
    f();
  } catch (const std::exception&) {
    return true;
  }
  return false;
}

// Two independently marked parameter grids. A puncture away from both seams
// allows gluing with reversed orientation and no relabelling of the paths.
struct Ring {
  Mesh mesh;
  Path a, b;
  std::size_t puncture;
  Ring(std::size_t n, std::size_t m, bool skew) {
    const auto id = [&](std::size_t i, std::size_t j) { return (i % n) * m + j % m; };
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < m; ++j) {
        const double u = 2 * pi * i / n, v = 2 * pi * j / m;
        const double r = 2.4 + std::cos(v), x = r * std::cos(u), y = r * std::sin(u), z = std::sin(v);
        mesh.points.push_back(skew ? Vec3{1.3 * x, y, .7 * z + .35 * x} : Vec3{x, y, z});
        if (i == 2 && j == 2) puncture = mesh.triangles.size();
        mesh.triangles.push_back({id(i, j), id(i + 1, j), id(i + 1, j + 1)});
        mesh.triangles.push_back({id(i, j), id(i + 1, j + 1), id(i, j + 1)});
      }
    for (std::size_t i = 0; i <= n; ++i)
      a.push_back(id(i, 0));
    for (std::size_t j = 0; j <= m; ++j)
      b.push_back(id(0, j));
  }
};

struct DoubleRing {
  Mesh mesh;
  std::vector<Path> paths;
  DoubleRing() {
    Ring first(7, 5, false), second(8, 6, true);
    mesh = first.mesh;
    const auto t = mesh.triangles[first.puncture], u = second.mesh.triangles[second.puncture];
    mesh.triangles.erase(mesh.triangles.begin() + first.puncture);
    second.mesh.triangles.erase(second.mesh.triangles.begin() + second.puncture);
    Path image(second.mesh.points.size(), 0);
    for (std::size_t k = 0; k < 3; ++k)
      image[u[k]] = t[2 - k];
    for (std::size_t i = 0; i < image.size(); ++i)
      if (!image[i]) {
        image[i] = mesh.points.size();
        mesh.points.push_back(second.mesh.points[i] + Vec3{7.4, 2., .62});
      }
    for (auto face : second.mesh.triangles) {
      for (auto& i : face)
        i = image[i];
      mesh.triangles.push_back(face);
    }
    for (auto& i : second.a)
      i = image[i];
    for (auto& i : second.b)
      i = image[i];
    paths = {first.a, second.a, first.b, second.b};
  }
};

void markings(Suite& s) {
  std::mt19937 gen(27182);
  bool valid = true, changed = true;
  for (std::size_t g = 1; g <= 5; ++g)
    for (int sample = 0; sample < 12; ++sample) {
      const auto n = 2 * g;
      Rows forms(n, SymplecticMarking::Row(n)), cycles = forms;
      for (std::size_t i = 0; i < n; ++i)
        forms[i][i] = cycles[i][i] = 1;
      for (std::size_t step = 0; step < 3 * n; ++step) {
        const auto i = gen() % n, j = gen() % n;
        if (i == j) continue;
        const int c = static_cast<int>(gen() % 5) - 2;
        for (std::size_t k = 0; k < n; ++k) {
          forms[i][k] += c * forms[j][k];
          cycles[j][k] -= c * cycles[i][k];
        }
      }
      Rows w(n, SymplecticMarking::Row(n));
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
          for (std::size_t k = 0; k < g; ++k)
            w[i][j] += forms[i][k] * forms[j][k + g] - forms[j][k] * forms[i][k + g];
      const auto automatic = symplectic_marking(w);
      // Convert canonical cycles back into coordinates of the starting basis.
      Rows paths(n, SymplecticMarking::Row(n));
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
          paths[i][j] = forms[j][i];
      const auto given = symplectic_marking(w, paths);
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
          changed &= given.forms[i][j] == cycles[j][i] && given.cycles[i][j] == paths[i][j];
          std::int64_t pairing = 0, dual = 0;
          for (std::size_t k = 0; k < n; ++k) {
            dual += automatic.cycles[i][k] * automatic.forms[j][k];
            for (std::size_t h = 0; h < n; ++h)
              pairing += automatic.forms[i][k] * w[k][h] * automatic.forms[j][h];
          }
          valid &= dual == (i == j) && pairing == int(i + g == j) - int(j + g == i);
        }
    }
  s.require("sixty integral skew forms reduce to oriented unimodular pairs", valid);
  s.require("externally marked cycles recover their dual basis exactly", changed);
  // Pfaffian 4 - 9 + 6 = 1, yet no off-diagonal entry is a unit.
  const Rows hard{{0, 2, 3, 2}, {-2, 0, 3, 3}, {-3, -3, 0, 2}, {-2, -3, -2, 0}};
  const auto bezout = symplectic_marking(hard);
  s.require("Euclidean pivot creation and marking round trip",
            symplectic_marking(hard, bezout.cycles).forms == bezout.forms);
  s.require("ragged prescribed basis rejected", rejected([&] { symplectic_marking(hard, {{1}, {2}, {3}, {4}}); }));
  s.require("intermediate integer growth checked", rejected([] {
              constexpr auto m = std::int64_t(1) << 51;
              symplectic_marking({{0, 1}, {-1, 0}}, {{m, m}, {m - 1, m}});
            }));
  s.require("missing and odd ranks rejected",
            rejected([] { symplectic_marking({}); }) && rejected([] { symplectic_marking({{0}}); }));
  s.require("ragged pairing rejected", rejected([] { symplectic_marking({{0, 1}, {-1}}); }));
  s.require("alternating pairing required", rejected([] { symplectic_marking({{1, 1}, {-1, 0}}); }));
  s.require("nonprimitive and degenerate forms rejected", rejected([] { symplectic_marking({{0, 2}, {-2, 0}}); }) &&
                                                              rejected([] { symplectic_marking({{0, 0}, {0, 0}}); }));
  s.require("oversized signed integer checked before negation",
            rejected([] { symplectic_marking({{0, 1}, {std::numeric_limits<std::int64_t>::min(), 0}}); }));
}

void projections(Suite& s) {
  // Compatible metric built from independent symmetric real part X and positive
  // imaginary part Y. A scalar energy distortion preserves the polar complex structure.
  Matrix X(3), Y(3);
  X.a = {.2, .15, -.3, .15, -.4, .05, -.3, .05, .1};
  Y.a = {1.7, .1, -.7, .1, .6, .12, -.7, .12, 1.3};
  const auto D = calx::linalg::solve(Y, Matrix::identity(3)), C0 = -1. * (X * D), A = Y + X * D * X;
  Matrix G(6);
  for (std::size_t i = 0; i < 3; ++i)
    for (std::size_t j = 0; j <= i; ++j) {
      G(i, j) = G(j, i) = A(i, j);
      G(i + 3, j + 3) = G(j + 3, i + 3) = D(i, j);
    }
  for (std::size_t i = 0; i < 3; ++i)
    for (std::size_t j = 0; j < 3; ++j)
      G(i, j + 3) = G(j + 3, i) = C0(i, j);
  for (double scale : {1., 1.4, 1.e-60, 1.e60}) {
    const auto p = project_periods(scale * G);
    double period = 0, sigma = 0;
    for (std::size_t i = 0; i < 3; ++i)
      for (std::size_t j = 0; j < 3; ++j)
        period = std::max(period, std::abs(p.periods(i, j) - C(X(i, j), Y(i, j))));
    for (double x : p.singular_values)
      sigma = std::max(sigma, std::abs(x * scale - 1));
    s.check("genus-three polar projection recovers supplied periods", period, 3e-13);
    s.check("recovers compatible metric", calx::linalg::norm1(p.metric - G), 3e-13);
    s.check("raw star singular values measure energy rescaling", sigma, 3e-13);
    s.check("star squared equals negative identity", p.residual, 3e-13);
  }
  s.require("energy dimension checked", rejected([] { project_periods(Matrix(3)); }));
  s.require("energy storage checked", rejected([] {
              Matrix g(2);
              g.a.pop_back();
              project_periods(g);
            }));
  s.require("energy must be symmetric", rejected([] {
              auto g = Matrix::identity(2);
              g(0, 1) = .1;
              project_periods(g);
            }));
  s.require("energy must be positive", rejected([] { project_periods(Matrix(2)); }));
  s.require("unresolved energy refused", rejected([] {
              auto g = Matrix::identity(2);
              g(0, 0) = 1e-16;
              project_periods(g);
            }));
  s.require("orders near size limit refused without wrapping", rejected([] {
              Matrix g;
              g.n = std::numeric_limits<std::size_t>::max() - 1;
              project_periods(g);
            }));
}

void genus_one(Suite& s) {
  Ring grid(13, 9, true);
  SurfacePeriods surface{SurfaceGeometry(grid.mesh)};
  const auto exact = surface.torus(grid.a, grid.b);
  const SurfaceJacobian jac(surface, {grid.a, grid.b});
  s.check("genus-one projection agrees with torus minimization", std::abs(jac.periods()(0, 0) - exact.tau), 3e-13);
  s.check("conformal area excess from raw star", 1 / jac.projection().singular_values[0] - 1 - exact.area_excess, 3e-13);
  s.check("A loop normalized", std::abs(jac.integrate(grid.a)[0] - 1.), 2e-12);
  s.check("B loop normalized", std::abs(jac.integrate(grid.b)[0] - exact.tau), 2e-12);
  Path sum = grid.a;
  sum.insert(sum.end(), grid.b.begin() + 1, grid.b.end());
  const SurfaceJacobian twist(surface, {grid.a, sum});
  s.check("change of marking by Dehn twist", std::abs(twist.periods()(0, 0) - exact.tau - 1.), 3e-12);
  auto reversed = grid.a;
  std::reverse(reversed.begin(), reversed.end());
  const SurfaceJacobian inverse(surface, {grid.b, reversed});
  s.check("exchange of cycles", std::abs(inverse.periods()(0, 0) + 1. / exact.tau), 3e-12);
  s.require("reversed orientation rejected", rejected([&] { SurfaceJacobian bad(surface, {grid.b, grid.a}); }));
  s.require("wrong cycle count rejected", rejected([&] { SurfaceJacobian bad(surface, {grid.a}); }));
  s.require("dependent cycles rejected", rejected([&] { SurfaceJacobian bad(surface, {grid.a, grid.a}); }));
  s.require("open marking rejected", rejected([&] { SurfaceJacobian bad(surface, {grid.a, {0, 1}}); }));
  s.require("path must use edges", rejected([&] { jac.integrate(Path{0, 3}); }));
  double previous = 1;
  for (std::size_t m : {6, 12, 24}) {
    Ring refined(2 * m, m, false);
    const SurfaceJacobian trial(SurfacePeriods{SurfaceGeometry(refined.mesh)}, {refined.a, refined.b});
    const auto error = std::abs(trial.periods()(0, 0) - C{0, 1 / std::sqrt(2.4 * 2.4 - 1)});
    s.require("mesh refinement to analytic conformal modulus", error < .4 * previous);
    previous = error;
  }
  s.check("fine ring mesh modulus", previous, .005);
  Mesh sphere{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {0, 3, 2}}};
  s.require("sphere has no positive-dimensional period matrix",
            rejected([&] { SurfaceJacobian empty(SurfacePeriods{SurfaceGeometry(sphere)}); }));
}

void genus_two(Suite& s) {
  DoubleRing mesh;
  SurfacePeriods data{SurfaceGeometry(mesh.mesh)};
  const SurfaceJacobian jac(data, mesh.paths), automatic(data);
  const auto& tau = jac.periods();
  s.require("two handles and a canonical symplectic marking",
            automatic.genus() == 2 && automatic.marking().cycles.size() == 4);
  s.check("cross energy vs independent chart gradients", jac.energy()(0, 3) - .002581964144971495, 2e-12);
  s.check("first energy vs independent chart gradients", jac.energy()(0, 0) - .5043838602395895, 2e-12);
  s.check("last energy vs independent chart gradients", jac.energy()(3, 3) - 3.518923561538989, 2e-12);
  s.check("first modulus vs SciPy generalized eigensystem",
          std::abs(tau(0, 0) - C(-.012483340195635238, .437386761700995)), 3e-12);
  s.check("second modulus vs SciPy generalized eigensystem",
          std::abs(tau(1, 1) - C(-.020444020677817875, .3544248407019584)), 3e-12);
  s.check("coupling vs SciPy generalized eigensystem", std::abs(tau(0, 1) - C(.0013057898762720982, -.00186411041421157)),
          3e-12);
  s.require("symmetric and positive", tau(0, 1) == tau(1, 0) && tau(0, 0).imag() > 0 &&
                                          tau(0, 0).imag() * tau(1, 1).imag() > std::pow(tau(0, 1).imag(), 2));
  s.check("raw star invariant under marking",
          calx::verification::max_difference(jac.projection().singular_values, automatic.projection().singular_values),
          3e-12);
  double holomorphic = 0, wedge = 0, periods = 0, closure = 0;
  for (std::size_t k = 0; k < 4; ++k) {
    const auto& forms = jac.harmonic_basis();
    const auto lift = jac.integrate(mesh.paths[k]);
    for (std::size_t j = 0; j < 4; ++j)
      wedge = std::max(wedge, std::abs(data.wedge(forms[k], forms[j]) - int(k + 2 == j) + int(j + 2 == k)));
    for (std::size_t j = 0; j < 2; ++j) {
      const auto omega = [&](std::size_t h) { return h < 2 ? C(h == j) : tau(j, h - 2); };
      periods = std::max(periods, std::abs(lift[j] - omega(k)));
      C value = C(0, 1) * omega(k);
      for (std::size_t t = 0; t < 4; ++t)
        value += jac.projection().star(k, t) * omega(t);
      holomorphic = std::max(holomorphic, std::abs(value));
    }
  }
  for (const auto& f : mesh.mesh.triangles)
    for (auto v : jac.integrate(Path{f[0], f[1], f[2], f[0]}))
      closure = std::max(closure, std::abs(v));
  s.check("star omega equals minus i omega", holomorphic, 4e-12);
  s.check("canonical harmonic wedge", wedge, 5e-12);
  s.check("all A and B integrals", periods, 4e-12);
  s.check("Abel integral closes around every face", closure, 4e-12);
  double lattice = 0;
  for (const auto& path : data.cycles())
    for (auto z : tau.reduce(jac.integrate(path)).point)
      lattice = std::max(lattice, std::abs(z));
  s.check("every tree-cotree loop maps to a lattice period", lattice, 4e-12);
  const auto open = jac.integrate(Path{0, 1, 2});
  auto longer = mesh.paths[0];
  longer.insert(longer.end(), {1, 2});
  const auto lift = jac.integrate(longer);
  const auto reduced = tau.reduce(open), other = tau.reduce(lift);
  s.check("two paths give the same Abel-Jacobi point",
          std::max(std::abs(reduced.point[0] - other.point[0]), std::abs(reduced.point[1] - other.point[1])), 4e-12);
  s.require("lift records the extra A cycle", other.a[0] - reduced.a[0] == 1);
  // Simultaneous A/B exchange gives tau' = -tau^{-1}, testing the off-diagonal.
  auto paths = mesh.paths;
  std::rotate(paths.begin(), paths.begin() + 2, paths.end());
  std::reverse(paths[2].begin(), paths[2].end());
  std::reverse(paths[3].begin(), paths[3].end());
  const SurfaceJacobian exchanged(data, paths);
  double modular = 0;
  for (std::size_t i = 0; i < 2; ++i)
    for (std::size_t j = 0; j < 2; ++j)
      modular = std::max(modular, std::abs(tau(i, 0) * exchanged.periods()(0, j) + tau(i, 1) * exchanged.periods()(1, j) +
                                           double(i == j)));
  s.check("genus-two Siegel inversion", modular, 4e-12);
  for (auto& x : mesh.mesh.points)
    x = 1.e-60 * x;
  for (auto& f : mesh.mesh.triangles)
    std::swap(f[1], f[2]);
  auto reversed = mesh.paths;
  std::reverse(reversed[2].begin(), reversed[2].end());
  std::reverse(reversed[3].begin(), reversed[3].end());
  const SurfaceJacobian reflection(SurfacePeriods{SurfaceGeometry(mesh.mesh)}, reversed);
  double reflected = 0;
  for (std::size_t i = 0; i < 2; ++i)
    for (std::size_t j = 0; j < 2; ++j)
      reflected = std::max(reflected, std::abs(reflection.periods()(i, j) + std::conj(tau(i, j))));
  s.check("orientation reversal and length rescaling", reflected, 5e-12);
  const auto theta = riemann_theta(tau, {{.12, .05}, {-.33, .12}}, {{1, 0}, {1, 1}});
  s.check("mesh theta value vs 70-digit rectangular sum",
          std::abs(theta.scaled_value - C(-.60045099139460148, -.024159093779022668)), 2e-12);
  s.check("mesh theta mixed derivative vs independent sum",
          std::abs(theta.scaled_hessian[1][0] - C(17.274455145574204, 3.3544341949729286)), 3e-11);
}
// Three-square L origami. The horizontal side gluings exchange tiles 0 and 1,
// the vertical ones exchange tiles 0 and 2. Every tile corner has one image.
// Coincident extrinsic points simply encode equal edge lengths on distinct sheets.
SurfaceJacobian origami(std::size_t m, double aspect = 1.) {
  Mesh mesh;
  const auto vertex = [&](std::size_t s, std::size_t i, std::size_t j) {
    if (i == m) {
      i = 0;
      if (s != 2) s = 1 - s;
    }
    if (j == m) {
      j = 0;
      if (s != 1) s = 2 - s;
    }
    if (i == 0 && j == 0) return std::size_t(0);
    return s * (m * m - 1) + i * m + j;
  };
  mesh.points.resize(3 * m * m - 2);
  for (std::size_t h = 0; h < 3; ++h)
    for (std::size_t i = 0; i < m; ++i)
      for (std::size_t j = 0; j < m; ++j) {
        const auto a = vertex(h, i, j), b = vertex(h, i + 1, j), c = vertex(h, i + 1, j + 1), d = vertex(h, i, j + 1);
        mesh.points[a] = Vec3{double(i % 2) / m, aspect * (j % 2) / m, 0};
        mesh.triangles.push_back({a, b, c});
        mesh.triangles.push_back({a, c, d});
      }
  std::vector<Path> paths(4, Path{0});
  for (auto h : {0, 1})
    for (std::size_t i = 1; i <= m; ++i)
      paths[0].push_back(vertex(h, i, 0));
  for (std::size_t i = 1; i <= m; ++i) {
    paths[1].push_back(vertex(2, i, 0));
    paths[2].push_back(vertex(1, 0, i));
  }
  for (auto h : {0, 2})
    for (std::size_t i = 1; i <= m; ++i)
      paths[3].push_back(vertex(h, 0, i));
  for (std::size_t i = m; i > 0; --i)
    paths[3].push_back(vertex(1, 0, i - 1));
  return SurfaceJacobian(SurfacePeriods{SurfaceGeometry(std::move(mesh))}, paths);
}

void translation_surface(Suite& s) {
  double defect = 1, previous = 0, change = 1;
  for (std::size_t m : {4, 8, 16, 32}) {
    const auto square = origami(m);
    const auto& p = square.periods();
    // Equivalent to Rodriguez (2012), Remark 9, by a shear and diagonal addition.
    const auto error =
        std::max({std::abs(p(0, 0) - C(0, 2. / 3)), std::abs(p(0, 1) - C(0, -1. / 3)), std::abs(p(1, 1) - C(0, 5. / 3))});
    s.check("three-square L period matrix", error, 4e-11);
    const auto& sigma = square.projection().singular_values;
    s.check("pullback of the square-torus form has singular value one", sigma.back() - 1., 5e-11);
    s.require("raw star defect shrinks under refinement", 1. - sigma.front() < defect);
    defect = 1. - sigma.front();
    const auto stretched = origami(m, 1.4);
    const auto& q = stretched.periods();
    double pullback = 0;
    for (std::size_t j = 0; j < 2; ++j)
      pullback = std::max(pullback, std::abs(2. * q(0, j) + q(1, j) - C(0, 1.4)));
    s.check("stretched cover has the correct periods on the base torus", pullback, 4e-11);
    if (m > 4) {
      const auto delta = std::abs(previous - q(0, 0).imag());
      s.require("remaining modulus settles on nonsquare meshes", delta < .5 * change);
      change = delta;
    }
    previous = q(0, 0).imag();
  }
}

PeriodMatrix coupled() {
  const C xy(.28, .91);
  return PeriodMatrix({{{.17, 1.3}, xy}, {xy, {-.37, 1.12}}});
}
const P point{{.15, -.23}, {-.47, .36}};
const ThetaCharacteristic characteristic{{1, 1}, {0, 1}};

void jet(Suite& s) {
  const auto t = coupled();
  const auto j = riemann_theta(t, point, characteristic);
  s.check("Gaussian normalization vs mpmath", j.log_scale - 1.89338120455815209, 3e-15);
  s.check("coupled theta vs high precision rectangle",
          std::abs(j.scaled_value - C(.30196304606232643, .42108380727811361)), 5e-15);
  s.check("first gradient entry", std::abs(j.scaled_gradient[0] - C(-4.67325665692128, -.49073732540616915)), 3e-14);
  s.check("second gradient entry", std::abs(j.scaled_gradient[1] - C(4.9320743349107983, .90157811251635806)), 3e-14);
  s.check("first Hessian diagonal", std::abs(j.scaled_hessian[0][0] - C(13.035818639220634, -44.73010691958562)), 2e-13);
  s.check("second Hessian diagonal", std::abs(j.scaled_hessian[1][1] - C(17.391676008770634, -49.65204491680411)), 2e-13);
  s.check("mixed Hessian", std::abs(j.scaled_hessian[0][1] - C(-14.288168340584393, 45.85423008500157)), 2e-13);
  s.require("Hessian symmetry", j.scaled_hessian[1][0] == j.scaled_hessian[0][1]);
  s.require("node count, term count, absolute mass",
            j.nodes > j.terms && j.terms > 1 && j.mass >= std::abs(j.scaled_value));
  s.require("tail budgets for each derivative order",
            std::all_of(j.tail_bound.begin(), j.tail_bound.end(), [](double b) { return b > 0 && b <= 1.e-13; }));
  const auto rough = riemann_theta(t, point, characteristic, {.05});
  std::array<double, 3> omitted{};
  std::size_t count = 0;
  for (int i = -12; i <= 12; ++i)
    for (int k = -12; k <= 12; ++k) {
      const double a = i + .5, b = k + .5;
      const auto q =
          1.3 * a * a + 1.82 * a * b + 1.12 * b * b + 2 * (a * point[0].imag() + b * point[1].imag()) + j.log_scale / pi;
      if (q <= rough.radius * rough.radius) {
        ++count;
        continue;
      }
      const auto w = std::exp(-pi * q), scale = 2 * pi * std::max(std::abs(a), std::abs(b));
      omitted[0] += w;
      omitted[1] += w * scale;
      omitted[2] += w * scale * scale;
    }
  s.require("ellipsoid membership vs direct quadratic form", rough.terms == count && rough.terms < j.terms);
  s.require("omitted absolute masses obey the three analytic bounds",
            omitted[0] <= rough.tail_bound[0] && omitted[1] <= rough.tail_bound[1] && omitted[2] <= rough.tail_bound[2]);
  s.check("observed value error within requested tail estimate", std::abs(rough.scaled_value - j.scaled_value),
          rough.tail_bound[0] + 1e-15);
  s.check("observed second derivative truncation", std::abs(rough.scaled_hessian[0][1] - j.scaled_hessian[0][1]),
          rough.tail_bound[2] + 1e-13);
  const auto negative = riemann_theta(t, {-point[0], -point[1]}, characteristic);
  s.check("odd characteristic parity", std::abs(negative.scaled_value + j.scaled_value), 3e-15);
  s.check("even gradient of an odd characteristic", std::abs(negative.scaled_gradient[1] - j.scaled_gradient[1]), 3e-14);
  s.check("odd Hessian", std::abs(negative.scaled_hessian[1][1] + j.scaled_hessian[1][1]), 3e-13);

  // Independent symmetric period variables. Perturb only real entries so the
  // Gaussian scale stays fixed. Use a five-point central difference.
  for (std::size_t a = 0; a < 2; ++a)
    for (std::size_t b = 0; b <= a; ++b) {
      const auto shifted = [&](double h) {
        auto rows = t.rows();
        rows[a][b] += h;
        rows[b][a] = rows[a][b];
        return riemann_theta(PeriodMatrix(rows), point, characteristic).scaled_value;
      };
      const double h = 1.e-4;
      const auto partial = (shifted(-2 * h) - 8. * shifted(-h) + 8. * shifted(h) - shifted(2 * h)) / (12 * h);
      s.check("heat equation derivative including off-diagonal factor", std::abs(partial - j.scaled_period_partial(a, b)),
              2e-10);
    }
}

void shifts(Suite& s) {
  const auto t = coupled();
  const auto j = riemann_theta(t, point, characteristic);
  const std::array<double, 2> a{-3, 2}, b{4, -2};
  auto z = point;
  double phase = 0;
  for (std::size_t i = 0; i < 2; ++i) {
    z[i] += a[i];
    phase += a[i] * characteristic.epsilon[i] - b[i] * (2 * point[i].real() + characteristic.delta[i]);
    for (std::size_t k = 0; k < 2; ++k) {
      z[i] += t(i, k) * b[k];
      phase -= b[i] * t(i, k).real() * b[k];
    }
  }
  const auto reduced = t.reduce(z), base = t.reduce(point);
  bool same = true;
  double difference = 0;
  for (std::size_t i = 0; i < 2; ++i) {
    difference = std::max(difference, std::abs(reduced.point[i] - base.point[i]));
    same &= reduced.a[i] - base.a[i] == a[i] && reduced.b[i] - base.b[i] == b[i];
  }
  s.check("representative modulo coupled lattice", difference, 4e-15);
  s.require("integer parts of period shift", same);
  const auto factor = std::polar(1., pi * phase);
  const auto w = riemann_theta(t, z, characteristic);
  s.check("quasiperiodic multiplier with characteristic", std::abs(w.scaled_value - factor * j.scaled_value), 2e-14);
  double first = 0, second = 0;
  for (std::size_t i = 0; i < 2; ++i) {
    C u(0, -2 * pi * b[i]);
    first = std::max(first, std::abs(w.scaled_gradient[i] - factor * (j.scaled_gradient[i] + u * j.scaled_value)));
    for (std::size_t k = 0; k < 2; ++k) {
      C v(0, -2 * pi * b[k]);
      const auto expected =
          j.scaled_hessian[i][k] + u * j.scaled_gradient[k] + v * j.scaled_gradient[i] + u * v * j.scaled_value;
      second = std::max(second, std::abs(w.scaled_hessian[i][k] - factor * expected));
    }
  }
  s.check("shift of scaled holomorphic gradients", first, 1.e-12);
  s.check("shift of scaled holomorphic Hessian", second, 2.e-11);
  const PeriodMatrix square(PeriodMatrix::Rows{{C(0, 1)}});
  const auto origin = riemann_theta(square, {.25}), distant = riemann_theta(square, {C(.25, 1000)});
  s.require("scaled sum exists far past unscaled overflow", distant.log_scale > 3.e6 && std::isfinite(distant.mass));
  s.check("large Gaussian translation", std::abs(origin.scaled_value - distant.scaled_value), 3e-13);
  s.check("large translation derivative",
          std::abs(origin.scaled_gradient[0] - C(0, 2000 * pi) * origin.scaled_value - distant.scaled_gradient[0]), 1e-9);
  const auto tie = square.reduce({{.5, -.5}});
  s.require("half-open fractional cell", tie.a[0] == 1 && tie.b[0] == 0 && tie.point[0] == C(-.5, -.5));
}
void identities(Suite& s) {
  const PeriodMatrix t = coupled();
  double parity = 0;
  int odd = 0;
  for (unsigned mask = 0; mask < 16; ++mask) {
    const ThetaCharacteristic c{{mask & 1, (mask >> 1) & 1}, {(mask >> 2) & 1, (mask >> 3) & 1}};
    const auto j = riemann_theta(t, P(2), c);
    if (c.odd()) {
      ++odd;
      parity = std::max(parity, std::abs(j.scaled_value));
    } else
      for (auto x : j.scaled_gradient)
        parity = std::max(parity, std::abs(x));
  }
  s.require("six odd, ten even genus-two characteristics", odd == 6);
  s.check("parity at zero for all characteristics", parity, 2e-14);
  // Direct products collapse to products of elliptic theta functions.
  const PeriodMatrix one(PeriodMatrix::Rows{{C(.16, .58)}}), two(PeriodMatrix::Rows{{C(-.2, 1.21)}});
  const PeriodMatrix split({{one(0, 0), 0.}, {0., two(0, 0)}});
  const auto a = riemann_theta(one, {point[0]}, {{1}, {0}}), b = riemann_theta(two, {point[1]}, {{1}, {1}});
  const auto product = riemann_theta(split, point, characteristic);
  s.check("split value", std::abs(product.scaled_value - a.scaled_value * b.scaled_value), 2e-14);
  s.check("split mixed partial", std::abs(product.scaled_hessian[1][0] - a.scaled_gradient[0] * b.scaled_gradient[0]),
          2e-13);
  const auto null = riemann_theta(split, P(2), {{1, 1}, {1, 1}});
  s.check("an even theta null vanishes on the product locus", std::abs(null.scaled_value), 2e-14);
  s.require("the mixed derivative can still be nonzero", std::abs(null.scaled_hessian[1][0]) > 1.e-4);
  const FlatTorus torus(one(0, 0));
  const auto log_second = [&](C p) {
    const auto j = riemann_theta(one, {p}, {{1}, {1}});
    return j.scaled_hessian[0][0] / j.scaled_value - std::pow(j.scaled_gradient[0] / j.scaled_value, 2);
  };
  s.check(
      "theta log derivative against Weierstrass differences",
      std::abs(log_second(point[1]) - log_second(point[0]) - torus.elliptic(point[0]).wp + torus.elliptic(point[1]).wp),
      3e-12);
  // Poisson summation at the origin for a narrow tilted Gaussian.
  const double det = .09 * 2.1 - .36 * .36;
  const C I(0, 1);
  const PeriodMatrix zero({{.09 * I, .36 * I}, {.36 * I, 2.1 * I}});
  const PeriodMatrix reciprocal({{2.1 / det * I, -.36 / det * I}, {-.36 / det * I, .09 / det * I}});
  s.check("Poisson inversion at zero",
          std::abs(riemann_theta(zero, P(2)).scaled_value * std::sqrt(det) - riemann_theta(reciprocal, P(2)).scaled_value),
          1.e-13);
  // Genus-three Riemann addition formula by parity of lattice differences.
  PeriodMatrix::Rows rows{{{.12, 1.3}, {.08, .1}, {.17, -.23}},
                          {{.08, .1}, {-.19, .95}, {-.09, .03}},
                          {{.17, -.23}, {-.09, .03}, {.25, 1.13}}};
  const PeriodMatrix tau(rows);
  for (auto& r : rows)
    for (auto& x : r)
      x *= 2.;
  const PeriodMatrix doubled(rows);
  const P z{{-.03, .21}, {.17, -.08}, {.23, .14}}, w{{.15, -.13}, {.29, .18}, {-.07, -.25}};
  P x(3), y(3), z2(3), w2(3);
  for (std::size_t i = 0; i < 3; ++i) {
    x[i] = z[i] + w[i];
    y[i] = z[i] - w[i];
    z2[i] = 2. * z[i];
    w2[i] = 2. * w[i];
  }
  C rhs{};
  for (unsigned mask = 0; mask < 8; ++mask) {
    const ThetaCharacteristic c{{mask & 1, (mask >> 1) & 1, (mask >> 2) & 1}, {0, 0, 0}};
    rhs += riemann_theta(doubled, z2, c).scaled_value * riemann_theta(doubled, w2, c).scaled_value;
  }
  s.check("genus-three addition formula with common Gaussian scaling",
          std::abs(rhs - riemann_theta(tau, x).scaled_value * riemann_theta(tau, y).scaled_value), 4.e-14);
}

void limits(Suite& s) {
  const auto t = coupled();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  s.require("positive genus required", rejected([] { PeriodMatrix p(PeriodMatrix::Rows{}); }));
  s.require("ragged matrix refused", rejected([] { PeriodMatrix p({{C(0, 1), C(0, 0)}, {C(0, 1)}}); }));
  s.require("asymmetric matrix refused", rejected([&] {
              auto a = t.rows();
              a[0][1] += 1.;
              PeriodMatrix p(a);
            }));
  s.require("indefinite imaginary part refused",
            rejected([] { PeriodMatrix p({{C(0, 1), C(0, 1)}, {C(0, 1), C(0, .8)}}); }));
  s.require("unresolved positive matrix refused", rejected([] { PeriodMatrix p({{C(0, 1), 0.}, {0., C(0, 1.e-14)}}); }));
  s.require("nonfinite period refused", rejected([&] {
              auto a = t.rows();
              a[0][0] = C(nan, 1);
              PeriodMatrix p(a);
            }));
  s.require("invalid argument dimension", rejected([&] { riemann_theta(t, {0}); }));
  s.require("nonfinite argument refused", rejected([&] { riemann_theta(t, {0, C(nan, 0)}); }));
  s.require("invalid characteristic length", rejected([&] { riemann_theta(t, point, {{1}, {1}}); }));
  s.require("invalid characteristic bit", rejected([&] { riemann_theta(t, point, {{1, 2}, {1, 0}}); }));
  s.require("invalid second half", rejected([&] { riemann_theta(t, point, {{1, 0}, {}}); }));
  s.require("invalid tolerance",
            rejected([&] { riemann_theta(t, point, {}, {0}); }) && rejected([&] { riemann_theta(t, point, {}, {nan}); }));
  s.require("zero node budget refused", rejected([&] { riemann_theta(t, point, {}, {1.e-13, 0}); }));
  s.require("incomplete traversal cannot return a partial result",
            rejected([&] { riemann_theta(t, point, {}, {1.e-13, 1}); }));
  s.require("shift outside exact phase range refused", rejected([&] { riemann_theta(t, {C(0, 1.e9), .3}); }));
  s.require("excessively wide Gaussian refused before integer conversion", rejected([] {
              const PeriodMatrix wide(PeriodMatrix::Rows{{C(0, 1.e-32)}});
              riemann_theta(wide, {0.});
            }));
  s.require("unresolved period count refused", rejected([&] { t.reduce({C(0, 1.e20), .3}); }));
  const PeriodMatrix tall(PeriodMatrix::Rows{{C(0, 1.e4)}});
  const auto tiny = riemann_theta(tall, {0.}, {{1}, {0}});
  s.require("empty ellipsoid with bounded tail", tiny.terms == 0 && tiny.mass == 0 && tiny.tail_bound[0] < 1.e-13);
}

} // namespace
int main() {
  Suite s;
  markings(s);
  projections(s);
  genus_one(s);
  genus_two(s);
  translation_surface(s);
  jet(s);
  shifts(s);
  identities(s);
  limits(s);
  return s.done();
}
