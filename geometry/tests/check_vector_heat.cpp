#include <physis/geometry/vector_heat.hpp>
#include <calx/verification/check.hpp>

#include <array>
#include <cmath>
#include <algorithm>
#include <limits>
#include <map>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace {
using namespace physis::geometry;
using calx::verification::Suite;
using V = VectorHeat;
using Mesh = SurfaceGeometry::Mesh;
using C = V::Tangent;
using Field = V::Field;
using Source = V::Source;
constexpr double pi = std::numbers::pi;

Mesh sphere(int n) {
  Mesh mesh;
  std::map<std::array<int, 3>, std::size_t> ids;
  for (int x : {1, -1})
    for (int y : {1, -1})
      for (int z : {1, -1}) {
        auto point = [&](int i, int j) {
          const std::array<int, 3> key = {x * i, y * j, z * (n - i - j)};
          auto [at, created] = ids.emplace(key, mesh.points.size());
          if (created) mesh.points.push_back(unit(Vec3{double(key[0]), double(key[1]), double(key[2])}));
          return at->second;
        };
        auto add = [&](std::size_t a, std::size_t b, std::size_t c) {
          if (x * y * z < 0) std::swap(b, c);
          mesh.triangles.push_back({a, b, c});
        };
        for (int i = 0; i < n; ++i)
          for (int j = 0; j < n - i; ++j) {
            const auto a = point(i, j), b = point(i + 1, j), c = point(i, j + 1);
            add(a, b, c);
            if (i + j + 2 <= n) add(b, point(i + 1, j + 1), c);
          }
      }
  return mesh;
}

template <class F> bool rejects(F f) {
  try {
    f();
  } catch (const std::logic_error&) {
    return true;
  }
  return false;
}

Mesh cone(double height = .6) {
  Mesh mesh;
  mesh.points.push_back({0, 0, height});
  for (std::size_t i = 0; i < 6; ++i) {
    const double angle = i * pi / 3;
    mesh.points.push_back({std::cos(angle), std::sin(angle), 0});
    mesh.triangles.push_back({0, i + 1, (i + 1) % 6 + 1});
  }
  return mesh;
}

C flat_vector(const V& v, std::size_t i, C physical) {
  const auto& p = v.surface().mesh().points;
  auto edge = unit(p[v.reference_neighbor(i)] - p[i]);
  return physical * std::conj(C(edge[0], edge[1]));
}

void planar(Suite& s) {
  const V v{SurfaceGeometry(cone(0))};
  auto result = v.transport(2, flat_vector(v, 2, {.8, -1.6}));
  Field parallel;
  for (std::size_t i = 0; i < result.size(); ++i) {
    const auto exact = flat_vector(v, i, {.8, -1.6});
    parallel.push_back(exact);
    s.require("reachable point", result[i].defined());
    s.check("planar transport including boundary", std::abs(result[i].value - exact), 2e-13);
    s.check("planar coherence", result[i].coherence - 1, 2e-13);
  }
  auto difference = v.stiffness(parallel), evolved = v.diffuse(parallel);
  double stiffness = 0, change = 0;
  for (std::size_t i = 0; i < result.size(); ++i) {
    stiffness = std::max(stiffness, std::abs(difference[i]));
    change = std::max(change, std::abs(evolved[i] - parallel[i]));
  }
  s.check("constant planar field has zero connection energy", stiffness, 1e-13);
  s.check("stationary parallel field", change, 1e-13);
  const std::array<std::size_t, 5> path{1, 2, 3, 0, 1};
  s.check("flat holonomy", std::abs(v.along(path, 1.) - 1.), 1e-14);

  const auto plus = flat_vector(v, 1, 1.), minus = flat_vector(v, 4, -1.);
  const std::array<Source, 2> opposite{{{1, plus}, {4, minus}}};
  auto interpolated = v.extend(opposite);
  s.require("opposing directions cancel at midpoint",
            interpolated[0].status == V::Status::cancellation && std::isnan(interpolated[0].value.real()));
  s.check("magnitude separated from ambiguity", interpolated[0].magnitude - 1, 1e-14);
  V lines{SurfaceGeometry(cone(0)), 1, 2};
  auto axial = lines.extend(opposite);
  s.check("opposite representatives agree for line fields", std::abs(axial[0].value - lines.encode(flat_vector(v, 0, 1.))),
          1e-13);
  s.check("order two representative", std::abs(lines.encode(lines.representative(axial[3].value)) - axial[3].value),
          1e-13);
  s.require("exact zero source", v.transport(1, 0.)[4].status == V::Status::zero);
  const auto tiny = v.transport(1, std::numeric_limits<double>::min() / 64);
  s.require("subnormal heat does not define a direction",
            tiny[4].status == V::Status::underflow && !tiny[4].defined() && std::isnan(tiny[4].value.real()));
}

void comparison(Suite& s) {
  const V v{SurfaceGeometry(cone()), .7};
  const std::array<Source, 2> sources{{{1, {1, .7}, .8}, {4, {-.3, .4}, 2.1}}};
  const auto result = v.extend(sources);
  const std::array<C, 7> expected = {C(-.17271488141539, .67712122546548), C(.90609913729852, .42999352771122),
                                     C(.49577398894, -.62146251155557),    C(-.54447018833687, -.30644236742433),
                                     C(-.38503262962149, .38230695358701), C(-.06941043635148, .62091617942015),
                                     C(.36585951316389, .70580048031006)};
  const std::array<double, 7> support{.7055748431869,   1.07022805486922, .64946056021846, .84398562405541,
                                      2.08382961006906, .84398562405541,  .64946056021846};
  const std::array<double, 7> coherence{.70608204646716, .86262530769987, .66824911980905, .68471911392553,
                                        .87679871247,    .7877374372296,  .77767339291595};
  for (std::size_t i = 0; i < result.size(); ++i) {
    s.check("SciPy complex solve", std::abs(result[i].value - expected[i]), 1e-12);
    s.check("SciPy scalar support", result[i].support - support[i], 1e-12);
    s.check("SciPy direction coherence", result[i].coherence - coherence[i], 1e-12);
  }
  s.check("component diffusion time", v.times()[0] - .8211666326391709, 1e-14);
  std::array<std::size_t, 4> loop{0, 1, 2, 0};
  s.check("triangle holonomy", std::abs(v.along(loop, 1.) - C(.9870693967240683, .16029349971469112)), 1e-13);
  const auto angle = v.surface().angle_defect()[0];
  s.check("total curvature around an interior cone point",
          std::abs(v.along(std::array<std::size_t, 7>{1, 2, 3, 4, 5, 6, 1}, 1.) - std::polar(1., angle)), 1e-13);
  for (const auto& e : v.surface().edges()) {
    const auto [i, j] = e.ends;
    s.check("inverse transport", std::abs(v.rotation(i, j) * v.rotation(j, i) - 1.), 1e-14);
    s.check("edge direction transported", std::abs(v.rotation(i, j) * v.direction(i, j) + v.direction(j, i)), 1e-14);
  }
}

void invariance(Suite& s) {
  std::vector<double> gauge{.23, .8, -1.3, 2.2, 1.4, -.23, 2.1};
  for (unsigned symmetry : {1, 2, 4}) {
    V v{SurfaceGeometry(cone()), .7, symmetry}, rotated{SurfaceGeometry(cone()), .7, symmetry, gauge};
    std::array<Source, 2> sources{{{1, {1, .7}, .8}, {4, {-.3, .4}, 2.1}}};
    const auto original = v.extend(sources);
    for (auto& seed : sources)
      seed.vector *= std::polar(1., -gauge[seed.vertex]);
    auto transformed = rotated.extend(sources);
    double error = 0, agreement = 0;
    for (std::size_t i = 0; i < original.size(); ++i) {
      error = std::max(error,
                       std::abs(transformed[i].value - std::polar(1., -double(symmetry) * gauge[i]) * original[i].value));
      agreement = std::max(agreement, std::abs(transformed[i].coherence - original[i].coherence));
    }
    s.check("gauge covariant result", error, 1e-12);
    s.check("gauge invariant coherence", agreement, 1e-12);
  }
  V v{SurfaceGeometry(cone())};
  Field field{{.7, .5}, {.1, -.4}, {.3, -.9}, 1., 0., {-.8, .5}, -.3};
  auto after = v.diffuse(field);
  auto k = v.stiffness(after);
  double before_norm = 0, after_norm = 0, residual = 0;
  C form{};
  for (std::size_t i = 0; i < field.size(); ++i) {
    const double m = v.surface().mass()[i];
    before_norm += m * std::norm(field[i]);
    after_norm += m * std::norm(after[i]);
    residual = std::max(residual, std::abs(m * (after[i] - field[i]) + v.times()[0] * k[i]));
    form += std::conj(after[i]) * k[i];
  }
  double energy = 0;
  for (auto e : v.surface().edges()) {
    auto [i, j] = e.ends;
    energy += e.weight * std::norm(after[j] - v.rotation(i, j) * after[i]);
  }
  s.check("backward Euler residual", residual, 1e-13);
  s.check("Hermitian connection energy", std::abs(form - energy), 1e-13);
  s.require("dissipation", after_norm < before_norm);

  Mesh disconnected = cone();
  const auto m = cone();
  for (auto p : m.points)
    disconnected.points.push_back(3. * p + Vec3{5, 0, 0});
  for (auto [i, j, k] : m.triangles)
    disconnected.triangles.push_back({i + 7, j + 7, k + 7});
  V multiple{SurfaceGeometry(disconnected)};
  auto result = multiple.transport(0, 1.);
  s.require("unseeded component", result[7].status == V::Status::unseeded && !result[7].defined());
  s.check("component-wise time scale", multiple.times()[1] / multiple.times()[0] - 9, 1e-13);
  auto both = multiple.extend(std::array<Source, 2>{{{0, 1.}, {7, 1.}}});
  s.check("uniform scaling preserves field", std::abs(both[4].value - both[11].value), 1e-12);
  s.check("inverse area support scaling", both[4].support / both[11].support - 9, 1e-12);
}

double sphere_error(Suite& s, int n, double scale) {
  V v{SurfaceGeometry(sphere(n)), scale};
  const auto& points = v.surface().mesh().points;
  auto basis = [&](std::size_t i) {
    const auto& q = points[v.reference_neighbor(i)];
    return unit(q - dot(q, points[i]) * points[i]);
  };
  const auto start = basis(0);
  const auto estimate = v.transport(0, 1.);
  double sum = 0, w = 0;
  bool valid = true;
  for (std::size_t i = 0; i < points.size(); ++i) {
    const auto y = points[i];
    const double d = dot(points[0], y);
    if (d < -.999999999) s.require("antipodal ambiguity", estimate[i].status == V::Status::cancellation);
    if (d < -.25) continue;
    valid &= estimate[i].defined();
    const auto xi = basis(i);
    const auto exact = start - (dot(start, y) / (1 + d)) * (points[0] + y);
    const auto approx = estimate[i].value.real() * xi + estimate[i].value.imag() * cross(y, xi);
    const auto e = norm(exact - approx);
    sum += v.surface().mass()[i] * e * e;
    w += v.surface().mass()[i];
  }
  s.require("all points away from cut locus resolved", valid);
  return std::sqrt(sum / w);
}

void guards(Suite& s) {
  V v{SurfaceGeometry(cone())};
  s.require("reject negative weights",
            rejects([] { V bad{SurfaceGeometry({{{0, 0, 0}, {1, 0, 0}, {.3, .1, 0}}, {{0, 1, 2}}})}; }));
  s.require("scale", rejects([] { V bad{SurfaceGeometry(cone()), 0}; }));
  s.require("symmetry", rejects([] { V bad{SurfaceGeometry(cone()), 1, 0}; }));
  s.require("gauge", rejects([] { V bad{SurfaceGeometry(cone()), 1, 1, std::array{0.}}; }));
  s.require("band budget", rejects([] { V bad{SurfaceGeometry(cone()), 1, 1, {}, 4}; }));
  s.require("invalid edge", rejects([&] { v.rotation(1, 4); }));
  s.require("missing path", rejects([&] { v.along({}, 1.); }));
  s.require("missing sources", rejects([&] { v.extend({}); }));
  s.require("duplicate source", rejects([&] { v.extend(std::array<Source, 2>{{{0, 1.}, {0, -1.}}}); }));
  s.require("zero source weight", rejects([&] { v.extend(std::array<Source, 1>{{{0, 1., 0.}}}); }));
  s.require("source range", rejects([&] { v.transport(100, 1.); }));
  s.require("nonfinite source", rejects([&] { v.transport(1, std::numeric_limits<double>::infinity()); }));
  s.require("cancellation threshold", rejects([&] { v.transport(1, 1., 1.); }));
  s.require("wrong field length", rejects([&] { v.diffuse(Field(3)); }));
}
} // namespace
int main() {
  Suite s;
  planar(s);
  comparison(s);
  invariance(s);
  guards(s);
  double previous = 1;
  // Mean edge h is O(1/n). At time n h², both time and h²/time tend to zero.
  for (int n : {2, 4, 8, 16}) {
    const double error = sphere_error(s, n, n);
    s.require("refinement improves spherical transport", error < .6 * previous);
    previous = error;
  }
  s.check("1026 vertex sphere RMS", previous, .0002);
  // A constant scale need not improve monotonically on this mesh family.
  for (auto [n, rms] :
       std::array<std::pair<int, double>, 4>{{{2, .0124768}, {4, .00457147}, {8, .00202191}, {16, .00276167}}})
    s.check("sphere RMS at fixed scale", sphere_error(s, n, 1) - rms, 1e-7);
  return s.done();
}
