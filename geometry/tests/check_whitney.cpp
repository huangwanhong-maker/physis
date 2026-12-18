#include <physis/geometry/whitney.hpp>
#include <physis/geometry/periods.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace {
using namespace physis::geometry;
using calx::verification::Suite;
using Mesh = SurfaceGeometry::Mesh;
using W = WhitneySurface;
using Boundary = W::Boundary;
using Form = W::Form;
using View = W::View;
constexpr double pi = std::numbers::pi;

template <class F> bool rejects(F f) {
  try {
    f();
  } catch (const std::logic_error&) {
    return true;
  }
  return false;
}
double maxabs(View a) {
  double r = 0;
  for (double value : a)
    r = std::max(r, std::abs(value));
  return r;
}
Form add(View a, View b, double scale = 1) {
  if (a.size() != b.size()) throw std::logic_error("invalid test vectors");
  Form x(a.begin(), a.end());
  for (std::size_t i = 0; i < a.size(); ++i)
    x[i] += scale * b[i];
  return x;
}
double diff(View a, View b) { return maxabs(add(a, b, -1)); }
Form values(std::size_t n) {
  Form v(n);
  for (std::size_t i = 0; i < n; ++i)
    v[i] = (static_cast<int>((7 * i) % 13) - 5) / 7.;
  return v;
}

Mesh grid(std::size_t n) {
  Mesh mesh;
  for (std::size_t j = 0; j <= n; ++j)
    for (std::size_t i = 0; i <= n; ++i)
      mesh.points.push_back({double(i) / n, double(j) / n, 0});
  for (std::size_t j = 0; j < n; ++j)
    for (std::size_t i = 0; i < n; ++i) {
      auto a = j * (n + 1) + i, b = a + 1, d = a + n + 1, c = d + 1;
      mesh.triangles.push_back({a, b, c});
      mesh.triangles.push_back({a, c, d});
    }
  return mesh;
}
Mesh folded() {
  return {{{0, 0, 0}, {2, 0, 0}, {2, 1, .5}, {0, 1, 0}, {.32, .21, .16}}, {{0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}}};
}
Mesh ring() {
  Mesh m{{{0, 0, 0}, {3, 0, 0}, {3, 3, 0}, {0, 3, 0}, {1, 1, 0}, {2, 1, 0}, {2, 2, 0}, {1, 2, 0}}, {}};
  for (std::size_t i = 0; i < 4; ++i) {
    const auto j = (i + 1) % 4;
    m.triangles.push_back({i, j, j + 4});
    m.triangles.push_back({i, j + 4, i + 4});
  }
  return m;
}
Mesh torus() {
  Mesh m;
  constexpr std::size_t n = 6, p = 5;
  auto id = [](auto i, auto j) { return (i % n) * p + j % p; };
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < p; ++j) {
      const double a = 2 * pi * i / n, b = 2 * pi * j / p, r = 2.3 + std::cos(b);
      m.points.push_back({r * std::cos(a), r * std::sin(a), std::sin(b)});
      m.triangles.push_back({id(i, j), id(i + 1, j), id(i + 1, j + 1)});
      m.triangles.push_back({id(i, j), id(i + 1, j + 1), id(i, j + 1)});
    }
  return m;
}

void verify(Suite& s, const W& w) {
  const auto u = values(w.size(0)), v = values(w.size(1)), z = values(w.size(2));
  s.check("d squared", maxabs(w.d(1, w.d(0, u))), 1e-14);
  s.check("delta squared", maxabs(w.delta(1, w.delta(2, z))), 2e-11);
  s.check("adjoint 0-1", w.inner(1, w.d(0, u), v) - w.inner(0, u, w.delta(1, v)), 2e-12);
  s.check("adjoint 1-2", w.inner(2, w.d(1, v), z) - w.inner(1, v, w.delta(2, z)), 2e-12);
  s.check("discrete Leibniz 0-1",
          diff(w.d(1, w.wedge(0, u, 1, v)), add(w.wedge(1, w.d(0, u), 1, v), w.wedge(0, u, 2, w.d(1, v)))), 1e-13);
  s.check("Leibniz 0-0", diff(w.d(0, w.wedge(0, u, 0, u)), add(w.wedge(0, u, 1, w.d(0, u)), w.wedge(1, w.d(0, u), 0, u))),
          1e-13);
  s.check("Hodge energy",
          w.inner(1, v, w.laplacian(1, v)) - w.inner(2, w.d(1, v), w.d(1, v)) - w.inner(0, w.delta(1, v), w.delta(1, v)),
          1e-10);
  for (unsigned k = 0; k < 3; ++k) {
    const auto x = values(w.size(k));
    s.check("mass solve", diff(w.inverse_mass(k, w.mass(k, x)), x), 1e-12);
    s.check("boundary restriction", diff(w.restrict_form(k, w.extend(k, x)), x), 1e-14);
    if (k < 2) s.check("Laplacian commutes with d", diff(w.laplacian(k + 1, w.d(k, x)), w.d(k, w.laplacian(k, x))), 2e-11);
  }

  const auto h = w.decompose(v);
  s.check("Hodge reconstruction", diff(add(h.exact, add(h.coexact, h.harmonic)), v), 1e-13);
  s.check("closed harmonic", maxabs(w.d(1, h.harmonic)), 2e-11);
  s.check("co-closed harmonic", maxabs(w.delta(1, h.harmonic)), 2e-11);
  s.check("exact and coexact", w.inner(1, h.exact, h.coexact), 2e-12);
  s.check("harmonic and exact", w.inner(1, h.harmonic, h.exact), 2e-12);
  s.check("harmonic and coexact", w.inner(1, h.harmonic, h.coexact), 2e-12);
  s.check("curvature retained by coexact", diff(w.d(1, v), w.d(1, h.coexact)), 2e-11);

  const auto a = w.spectrum(0), b = w.spectrum(1), c = w.spectrum(2);
  Form expected(b.betti);
  for (const auto* part : {&a, &c})
    expected.insert(expected.end(), part->eigenvalues.begin() + part->betti, part->eigenvalues.end());
  std::sort(expected.begin(), expected.end());
  s.check("positive Hodge spectra pair", diff(expected, b.eigenvalues), 1e-9);
  unsigned degree = 0;
  for (const auto* part : {&a, &b, &c}) {
    std::size_t nullity = 0;
    double residual = 0, orthogonality = 0;
    for (std::size_t i = 0; i < part->modes.size(); ++i) {
      auto& x = part->modes[i];
      const double lambda = part->eigenvalues[i];
      if (std::abs(lambda) < 1e-10) ++nullity;
      residual = std::max(residual, maxabs(add(w.laplacian(degree, x), x, -lambda)));
      for (std::size_t j = 0; j <= i; ++j)
        orthogonality = std::max(orthogonality, std::abs(w.inner(degree, x, part->modes[j]) - (i == j ? 1 : 0)));
    }
    s.check("mass orthonormality", orthogonality, 1e-10);
    s.check("generalized eigen residual", residual, 1e-9);
    s.require("Betti from nullspace", nullity == part->betti);
    ++degree;
  }
}

void planar(Suite& s) {
  auto mesh = grid(2);
  W w{SurfaceGeometry(mesh)};
  Form x, y, one(w.size(0), 1);
  for (auto p : mesh.points) {
    x.push_back(p[0]);
    y.push_back(p[1]);
  }
  const auto dx = w.d(0, x), dy = w.d(0, y);
  const auto volumes = w.wedge(1, dx, 1, dy);
  for (std::size_t i = 0; i < w.size(2); ++i) {
    s.check("oriented area", volumes[i] - w.surface().faces()[i].area, 1e-14);
    s.check("affine reconstruction", norm(w.evaluate(dx, i, {.37, .22, .41}) - Vec3{1, 0, 0}), 1e-14);
  }
  s.check("wedge anticommutativity", maxabs(add(volumes, w.wedge(1, dy, 1, dx))), 1e-14);
  s.check("consistent vertex mass reproduces lumping on constants", diff(w.mass(0, one), w.surface().mass()), 1e-14);
  s.check("linear mass product", w.inner(0, x, y) - .25, 1e-13);
  s.check("quadratic mass product", w.inner(0, x, x) - 1. / 3, 1e-13);
  s.check("Whitney unit area", w.inner(2, volumes, volumes) - 1, 1e-14);
  s.check("constant projected star", diff(w.star(dx), dy), 1e-13);
  s.check("star square on constant fields", maxabs(add(w.star(w.star(dy)), dy)), 1e-13);
  auto v = values(w.size(1));
  s.check("skew adjoint projected star", w.inner(1, v, w.star(dx)) + w.inner(1, w.star(v), dx), 1e-13);
  s.require("star squared differs from negative identity in general", maxabs(add(w.star(w.star(v)), v)) > 1e-3);
  s.check("face projection drops normal components", diff(w.project_faces(std::vector<Vec3>(w.size(2), {1, 0, 5})), dx),
          1e-13);
  std::vector<Vec3> rotation;
  for (auto p : mesh.points)
    rotation.push_back({-p[1], p[0], 0});
  auto swirl = w.integrate_edges(rotation);
  s.check("exact curl of planar rotation", diff(w.d(1, swirl), add(volumes, volumes)), 1e-13);
  const auto field = w.evaluate(swirl, 0, {.4, .4, .2});
  s.check("nonconstant vector reconstruction", norm(field - Vec3{-.1, .3, 0}), 1e-13);

  for (auto& face : mesh.triangles)
    std::swap(face[0], face[1]);
  W reversed{SurfaceGeometry(mesh)};
  s.check("orientation reverses star", maxabs(add(w.star(v), reversed.star(v))), 1e-13);
  s.check("orientation reverses curl", maxabs(add(w.d(1, v), reversed.d(1, v))), 1e-13);
  s.check("orientation preserves one-form energy", w.inner(1, v, v) - reversed.inner(1, v, v), 1e-13);
}

void reference(Suite& s) {
  W w{SurfaceGeometry(folded())};
  verify(s, w);
  bool obtuse = false;
  for (const auto& edge : w.surface().edges())
    obtuse |= edge.weight < 0;
  s.require("test has negative cotangent", obtuse);
  const auto v = values(w.size(1));
  s.check("independent one-form energy", w.inner(1, v, v) - 2.3359943432083696, 1e-12);
  const Form lambda{2.847361402608,   9.6555313375611,  9.6577188075732,  13.5055162024229,
                    14.4301903785455, 18.8284943512029, 41.4363906135393, 93.7268835505126};
  s.check("SciPy generalized eigenvalues", diff(w.spectrum(1).eigenvalues, lambda), 1e-10);
  const Form exact{-.3763871734064, -.7767572645437, -.5693143709686, .0875552855558,
                   -.1929271975622, -.4879253766931, -.280482483118,  .2074428935751};
  s.check("SciPy exact projection", diff(w.decompose(v).exact, exact), 1e-12);
  s.check("contractible patch", maxabs(w.decompose(v).harmonic), 1e-12);
  const auto u = values(w.size(0));
  s.check("cotangent energy",
          diff(w.mass(0, w.laplacian(0, u)),
               [&] {
                 auto result = w.surface().laplacian(u);
                 for (std::size_t i = 0; i < u.size(); ++i)
                   result[i] *= -w.surface().mass()[i];
                 return result;
               }()),
          1e-12);

  auto scaled = folded();
  for (auto& p : scaled.points)
    p = 3. * p;
  W other{SurfaceGeometry(scaled)};
  s.check("one-form conformal energy scale", other.inner(1, v, v) - w.inner(1, v, v), 1e-13);
  s.check("inverse squared eigen scale", other.spectrum(1).eigenvalues[0] * 9 - lambda[0], 1e-11);
}

void topology(Suite& s) {
  for (auto boundary : {Boundary::absolute, Boundary::relative}) {
    const bool relative = boundary == Boundary::relative;
    W annulus(SurfaceGeometry(ring()), boundary);
    verify(s, annulus);
    s.require("annulus topology",
              annulus.betti() == std::array<std::size_t, 3>{relative ? 0u : 1u, 1, relative ? 1u : 0u});
    const auto v = values(annulus.size(1));
    const auto h = annulus.decompose(v);
    s.check("annulus energy", annulus.inner(1, v, v) - (relative ? 2.691609977324262 : 3.3775510204081622), 1e-12);
    if (relative) {
      s.check("relative harmonic radial mode", diff(h.harmonic, Form(8, -1. / 12)), 1e-12);
      s.require("no interior vertices", annulus.size(0) == 0 && h.potential.empty());
    } else {
      const Form expected{1, -1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, -1, 1, 1};
      s.check("absolute harmonic loop", maxabs(add(h.harmonic, expected, -.09375)), 1e-12);
    }
    W square(SurfaceGeometry(grid(3)), boundary);
    verify(s, square);
    if (relative) {
      const auto full = square.extend(1, values(square.size(1)));
      for (std::size_t i = 0; i < full.size(); ++i)
        if (square.surface().edges()[i].boundary) s.require("relative trace", full[i] == 0);
    }
    auto mixed = grid(1);
    mixed.points.insert(mixed.points.end(), {{3, 0, 0}, {4, 0, 0}, {3, 1, 0}, {3, 0, 1}});
    mixed.triangles.insert(mixed.triangles.end(), {{4, 5, 6}, {4, 7, 5}, {5, 7, 6}, {6, 7, 4}});
    W disconnected(SurfaceGeometry(mixed), boundary);
    verify(s, disconnected);
    s.require("one closed and one open component",
              disconnected.betti() == std::array<std::size_t, 3>{relative ? 1u : 2u, 0, relative ? 2u : 1u});
  }
  W empty(SurfaceGeometry({{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, {{0, 1, 2}}}), Boundary::relative);
  verify(s, empty);
  s.require("empty relative edge space", empty.size(1) == 0 && empty.spectrum(1).modes.empty());
  W t{SurfaceGeometry(torus())};
  s.require("closed genus-one Betti numbers", t.betti() == std::array<std::size_t, 3>{1, 2, 1});
  const SurfacePeriods periods(t.surface());
  for (const auto& h : periods.harmonic_basis()) {
    s.check("existing period representative is harmonic", maxabs(t.delta(1, h)), 1e-10);
    s.check("unchanged harmonic representative", diff(t.decompose(h).harmonic, h), 1e-10);
    s.check("Whitney agrees with closed-form period energy", t.inner(1, h, h) - periods.inner(h, h), 1e-10);
  }
  const auto modes = t.spectrum(1);
  s.require("closed torus numerical nullity", std::abs(modes.eigenvalues[1]) < 1e-10 && modes.eigenvalues[2] > .01);
}

void convergence(Suite& s) {
  for (auto boundary : {Boundary::absolute, Boundary::relative}) {
    const bool relative = boundary == Boundary::relative;
    double prev0 = 1e6, prev2 = 1e6;
    for (unsigned n : {2, 4, 8}) {
      W w(SurfaceGeometry(grid(n)), boundary);
      const auto a = w.spectrum(0), b = w.spectrum(2);
      const double err0 = std::abs(a.eigenvalues[a.betti] - (relative ? 2 : 1) * pi * pi);
      const double err2 = std::abs(b.eigenvalues[b.betti] - (relative ? 1 : 2) * pi * pi);
      s.require("square zero-form spectral refinement", err0 < prev0 / 3.2);
      s.require("square top-form spectral refinement", err2 < prev2 / 3.0);
      prev0 = err0;
      prev2 = err2;
    }
  }
}

void guards(Suite& s) {
  W w{SurfaceGeometry(grid(1))};
  auto q = values(w.size(1));
  s.require("degree", rejects([&] { w.d(2, q); }));
  s.require("adjoint degree", rejects([&] { w.delta(0, q); }));
  s.require("empty edge input", rejects([&] { w.star({}); }));
  s.require("incompatible wedge", rejects([&] { w.wedge(1, q, 2, {}); }));
  s.require("negative barycentric", rejects([&] { w.evaluate(q, 0, {-1, 2, 0}); }));
  s.require("nonunit barycentric", rejects([&] { w.evaluate(q, 0, {1, 1, 1}); }));
  s.require("face index", rejects([&] { w.evaluate(q, 4, {1, 0, 0}); }));
  s.require("wrong fields", rejects([&] { w.project_faces({}); }) && rejects([&] { w.integrate_edges({}); }));
  s.require("dense cap", rejects([&] { w.spectrum(1, 2); }) && rejects([&] { w.decompose(q, 1); }));
  s.require("band cap", rejects([&] { W empty(SurfaceGeometry(grid(2)), Boundary::absolute, 2); }));
  q[1] = std::numeric_limits<double>::infinity();
  s.require("nonfinite cochains", rejects([&] { w.laplacian(1, q); }));
}
} // namespace
int main() {
  Suite s;
  planar(s);
  reference(s);
  topology(s);
  convergence(s);
  guards(s);
  return s.done();
}
