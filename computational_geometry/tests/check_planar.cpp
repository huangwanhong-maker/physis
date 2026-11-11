// Checks of the faces of a plane graph (planar.hpp).
//
// - A 3 × 2 grid of unit squares: six bounded faces of area 1, simple, traversed counter-clockwise, and one
//   outer face of area −6; V − E + F = 12 − 17 + 7 = 2.
// - A dead end inside a square: the square's face visits the corner twice (not simple), its area still 1.
// - Edges as polylines: a square whose sides bow outwards by a polyline point each has the area of the
//   polygon through all the points; a digon of two bowed edges is a simple face of two vertices.
// - Two components: V − E + F = 2 × 2 with F the face orbits, an outer walk each.
// - Polylines: length, the point at an arc length, a cut into two whose lengths add, the nearest point, a ring's
//   area, crossing segments (and touching ones that do not cross), a point inside a ring.
// - Rings triangulated by ears (a rectangle, an L, a comb, collinear vertices, a star): n − 2 counter-clockwise triangles whose
//   areas sum to the ring's; and by the constrained Delaunay triangulation: none degenerate, every diagonal locally Delaunay, the
//   smallest angle no smaller than the ears'; on a convex octagon, the largest smallest angle of all 132 triangulations.

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include <calx/verification/check.hpp>
#include <physis/computational_geometry/planar.hpp>

using calx::verification::Suite;
namespace cg = physis::computational_geometry;

int main() {
  Suite s;
  {
    std::vector<cg::Point2> P;
    for (int y = 0; y <= 2; y++)
      for (int x = 0; x <= 3; x++) P.push_back({double(x), double(y)});
    std::vector<cg::PlaneEdge> E;
    for (int y = 0; y <= 2; y++)
      for (int x = 0; x < 3; x++) E.push_back({std::size_t(y * 4 + x), std::size_t(y * 4 + x + 1), {}});
    for (int y = 0; y < 2; y++)
      for (int x = 0; x <= 3; x++) E.push_back({std::size_t(y * 4 + x), std::size_t((y + 1) * 4 + x), {}});
    const auto F = cg::plane_faces(P, E);
    std::size_t bounded = 0, simple = 0;
    double worst = 0, outer = 0;
    for (const auto& f : F) {
      if (f.area > 0) bounded++, simple += f.simple, worst = std::max(worst, std::fabs(f.area - 1));
      else outer = f.area;
    }
    s.require("a 3 × 2 grid: six bounded faces, all simple, and one outer", bounded == 6 && simple == 6 && F.size() == 7);
    s.check("each of area 1", worst, 1e-15);
    s.check("the outer face of area −6", outer + 6, 1e-15);
    s.require("Euler: V − E + F = 2", static_cast<long>(P.size()) - static_cast<long>(E.size()) + static_cast<long>(F.size()) == 2);
  }
  {
    std::vector<cg::Point2> P{{0, 0}, {1, 0}, {1, 1}, {0, 1}, {0.5, 0.5}};
    std::vector<cg::PlaneEdge> E{{0, 1, {}}, {1, 2, {}}, {2, 3, {}}, {3, 0, {}}, {0, 4, {}}};
    const auto F = cg::plane_faces(P, E);
    const cg::PlaneFace* inner = nullptr;
    for (const auto& f : F)
      if (f.area > 0) inner = &f;
    s.require("a dead end inside a square: the face visits a corner twice", inner && !inner->simple && inner->vertices.size() == 6);
    s.check("and its area is still 1", inner ? inner->area - 1 : 1, 1e-15);
  }
  {
    std::vector<cg::Point2> P{{0, 0}, {2, 0}, {2, 2}, {0, 2}};
    std::vector<cg::PlaneEdge> E{{0, 1, {{0, 0}, {1, -0.5}, {2, 0}}}, {1, 2, {{2, 0}, {2.5, 1}, {2, 2}}}, {2, 3, {{2, 2}, {1, 2.5}, {0, 2}}}, {3, 0, {{0, 2}, {-0.5, 1}, {0, 0}}}};
    const auto F = cg::plane_faces(P, E);
    double area = 0;
    for (const auto& f : F)
      if (f.area > 0) area = f.area;
    s.check("a square with bowed sides: the area of the polygon through all its points, 4 + 4 × 0.5", area - 6, 1e-14);
    std::vector<cg::PlaneEdge> D{{0, 1, {{0, 0}, {1, -0.5}, {2, 0}}}, {1, 0, {{2, 0}, {1, 0.5}, {0, 0}}}};
    const auto G = cg::plane_faces(P, D);
    bool digon = false;
    for (const auto& f : G)
      if (f.area > 0) digon = f.simple && f.vertices.size() == 2 && std::fabs(f.area - 1) < 1e-14;
    s.require("a digon of two bowed edges is a simple face of two vertices, of area 1", digon);
  }
  {
    std::vector<cg::Point2> P{{0, 0}, {1, 0}, {0, 1}, {5, 5}, {6, 5}, {5, 6}};
    std::vector<cg::PlaneEdge> E{{0, 1, {}}, {1, 2, {}}, {2, 0, {}}, {3, 4, {}}, {4, 5, {}}, {5, 3, {}}};
    const auto F = cg::plane_faces(P, E);
    std::size_t outers = 0;
    for (const auto& f : F) outers += f.area < 0;
    s.require("two components: V − E + F = 2 × 2 with F the face orbits, an outer walk each", 6 - 6 + static_cast<long>(F.size()) == 4 && outers == 2);
  }
  {
    const std::vector<cg::Point2> l{{0, 0}, {3, 0}, {3, 4}};
    s.check("a polyline's length", cg::polyline_length(l) - 7, 1e-15);
    const auto p = cg::point_at(l, 5);
    s.check("the point at arc length 5", std::hypot(p[0] - 3, p[1] - 2), 1e-15);
    const auto [a, b] = cg::split_polyline(l, 5);
    s.check("cut at 5, its pieces' lengths add up", cg::polyline_length(a) - 5 + cg::polyline_length(b) - 2, 1e-15);
    s.require("and meet at the cut", a.back() == b.front() && a.size() == 3 && b.size() == 2);
    const auto [at, dist] = cg::nearest_on_polyline(l, {4, 1});
    s.check("the nearest point to (4, 1) is at arc length 4, distance 1", std::fabs(at - 4) + std::fabs(dist - 1), 1e-15);
    s.check("a ring's area", cg::ring_area({{0, 0}, {2, 0}, {2, 3}, {0, 3}}) - 6, 1e-15);
    s.require("crossing segments cross; touching ones do not", cg::segments_cross({0, 0}, {2, 2}, {0, 2}, {2, 0}) && !cg::segments_cross({0, 0}, {1, 1}, {1, 1}, {2, 0}));
    s.require("a point inside a ring, and one outside", cg::inside_ring({{0, 0}, {2, 0}, {2, 3}, {0, 3}}, {1, 1}) && !cg::inside_ring({{0, 0}, {2, 0}, {2, 3}, {0, 3}}, {3, 1}));
  }
  {
    // Ear clipping: n − 2 counter-clockwise triangles whose areas sum to the ring's, for convex, concave and clockwise rings, a
    // comb of many reflex vertices, and a ring with collinear vertices.
    const auto check_ring = [&](const std::vector<cg::Point2>& r, const std::string& name) {
      const auto T = cg::triangulate_ring(r);
      double sum = 0;
      bool ccw = true;
      for (const auto& t : T) {
        const double a = cg::ring_area({r[t[0]], r[t[1]], r[t[2]]});
        ccw = ccw && a >= -1e-12;
        sum += a;
      }
      s.require("triangulate_ring (" + name + "): n − 2 triangles, all counter-clockwise", T.size() == r.size() - 2 && ccw, std::to_string(T.size()));
      s.check("triangulate_ring (" + name + "): their areas sum to the ring's", sum - std::fabs(cg::ring_area(r)), 1e-9 * (1 + std::fabs(cg::ring_area(r))));
    };
    check_ring({{0, 0}, {4, 0}, {4, 3}, {0, 3}}, "a rectangle");
    check_ring({{0, 0}, {4, 0}, {4, 1}, {1, 1}, {1, 4}, {0, 4}}, "an L");
    check_ring({{0, 0}, {0, 3}, {4, 3}, {4, 0}}, "a clockwise rectangle");
    std::vector<cg::Point2> comb{{0, 0}};
    for (int k = 0; k < 10; k++) { comb.push_back({2.0 * k + 1, 5}); comb.push_back({2.0 * k + 2, 1}); }
    comb.push_back({21, 0});
    check_ring(comb, "a comb of ten teeth");
    check_ring({{0, 0}, {1, 0}, {2, 0}, {3, 0}, {3, 2}, {0, 2}}, "collinear vertices on an edge");
    std::vector<cg::Point2> star;
    for (int k = 0; k < 24; k++) {
      const double r = k % 2 ? 1.0 : 2.5, a = 2 * 3.141592653589793 * k / 24;
      star.push_back({r * std::cos(a), r * std::sin(a)});
    }
    check_ring(star, "a star of twelve points");

    // The constrained Delaunay triangulation of the same rings.
    const auto min_angle = [](const std::vector<cg::Point2>& r, const std::vector<std::array<std::size_t, 3>>& T) {
      double m = 180;
      for (const auto& t : T)
        for (int k = 0; k < 3; k++) {
          const auto &a = r[t[k]], &b = r[t[(k + 1) % 3]], &c = r[t[(k + 2) % 3]];
          const double ux = b[0] - a[0], uy = b[1] - a[1], vx = c[0] - a[0], vy = c[1] - a[1];
          m = std::min(m, std::atan2(std::fabs(ux * vy - uy * vx), ux * vx + uy * vy) * 180 / 3.141592653589793);
        }
      return m;
    };
    const auto check_delaunay = [&](const std::vector<cg::Point2>& r, const std::string& name) {
      const auto T = cg::delaunay_ring(r), E = cg::triangulate_ring(r);
      double sum = 0, lo = r[0][0], hi = r[0][0];
      bool ccw = true;
      for (const auto& p : r) lo = std::min({lo, p[0], p[1]}), hi = std::max({hi, p[0], p[1]});
      for (const auto& t : T) {
        const double a = cg::ring_area({r[t[0]], r[t[1]], r[t[2]]});
        ccw = ccw && a > 0;
        sum += a;
      }
      std::map<std::pair<std::size_t, std::size_t>, std::size_t> far;  // a directed edge to the third vertex of its triangle
      for (const auto& t : T)
        for (int k = 0; k < 3; k++) far[{t[k], t[(k + 1) % 3]}] = t[(k + 2) % 3];
      double worst = -1e300;
      for (const auto& [e, c] : far) {
        const auto it = far.find({e.second, e.first});
        if (it != far.end()) worst = std::max(worst, cg::incircle(r[e.first], r[e.second], r[c], r[it->second]));
      }
      const double span = hi - lo, area = std::fabs(cg::ring_area(r));
      s.require("delaunay_ring (" + name + "): n − 2 triangles, none degenerate, their areas summing to the ring's",
                T.size() == r.size() - 2 && ccw && std::fabs(sum - area) < 1e-9 * (1 + area));
      s.require("delaunay_ring (" + name + "): every diagonal locally Delaunay", worst <= 1e-11 * span * span * span * span, std::to_string(worst));
      s.require("delaunay_ring (" + name + "): its smallest angle no smaller than the ears'", min_angle(r, T) >= min_angle(r, E) - 1e-9,
                std::to_string(min_angle(r, T)) + "° against " + std::to_string(min_angle(r, E)) + "°");
    };
    check_delaunay({{0, 0}, {4, 0}, {4, 1}, {1, 1}, {1, 4}, {0, 4}}, "an L");
    check_delaunay(comb, "a comb of ten teeth");
    check_delaunay({{0, 0}, {1, 0}, {2, 0}, {3, 0}, {3, 2}, {0, 2}}, "collinear vertices on an edge");
    check_delaunay(star, "a star of twelve points");
    // A convex octagon on an ellipse at irregular angles: the best smallest angle of all its 132 triangulations, by dynamic
    // programming over the triangle on the edge (i, j) (every triangulation has exactly one), is delaunay_ring's.
    std::vector<cg::Point2> oct;
    for (double t : {0.0, 0.5, 1.4, 2.0, 2.9, 3.6, 4.4, 5.5}) oct.push_back({3 * std::cos(t), std::sin(t)});
    double f[8][8] = {};
    long count[8][8] = {};
    for (std::size_t len = 1; len < 8; len++)
      for (std::size_t i = 0; i + len < 8; i++) {
        const std::size_t j = i + len;
        if (len == 1) { f[i][j] = 180, count[i][j] = 1; continue; }
        for (std::size_t k = i + 1; k < j; k++) {
          f[i][j] = std::max(f[i][j], std::min({f[i][k], f[k][j], min_angle(oct, {{i, k, j}})}));
          count[i][j] += count[i][k] * count[k][j];
        }
      }
    s.require("delaunay_ring: a convex octagon has 132 triangulations (Catalan)", count[0][7] == 132, std::to_string(count[0][7]));
    s.check("delaunay_ring: and its smallest angle is the largest any of them has", min_angle(oct, cg::delaunay_ring(oct)) - f[0][7], 1e-9);
  }
  {
    // Clipping, insets and rays (decision 0025).
    namespace cg = physis::computational_geometry;
    const std::vector<cg::Point2> sq{{0, 0}, {10, 0}, {10, 10}, {0, 10}};
    const auto half = cg::clip_left(sq, {0, 4}, {10, 4});  // keep y ≥ 4 (left of the line going east)
    s.check("clip_left: a square cut at y = 4 keeps 60 of its 100", cg::ring_area(half) - 60, 1e-12);
    const auto in = cg::inset(sq, {1, 2, 3, 4});
    s.check("inset: a square moved in by 1, 2, 3 and 4 on its four sides is 4 × 6", cg::ring_area(in) - 24, 1e-12);
    std::vector<cg::Point2> cw(sq.rbegin(), sq.rend());  // the same square clockwise: edge k of sq is edge 2 − k mod 4 of cw
    const auto in2 = cg::inset(cw, {3, 2, 1, 4});
    s.check("... the same from the square given clockwise, its distances in its own edge order", cg::ring_area(in2) - 24, 1e-12);
    s.require("... and distances that swallow it leave nothing", cg::inset(sq, {6, 6, 6, 6}).empty());
    const std::vector<cg::Point2> tri{{0, 0}, {12, 0}, {0, 9}};
    const auto t1 = cg::inset(tri, {1, 1, 1});
    // A triangle moved in by its inradius r' = r − 1 is similar, scaled by (r − 1)/r; r = 2A/P = 108/36 = 3.
    s.check("... a 9–12–15 triangle moved in by 1 is similar, its area (2/3)² of 54", cg::ring_area(t1) - 54.0 * 4 / 9, 1e-9);
    // An L with a reflex vertex: the mitred offset keeps both arms, x ∈ [1, 9] × y ∈ [1, 3] and x ∈ [1, 3] × y ∈ [3, 9], 16 + 12;
    // the half-planes alone would leave the corner square [1, 3]², 4.
    const std::vector<cg::Point2> ell{{0, 0}, {10, 0}, {10, 4}, {4, 4}, {4, 10}, {0, 10}};
    s.check("... an L moved in by 1 keeps both arms, 28 (the half-planes alone would leave 4)", cg::ring_area(cg::inset(ell, std::vector<double>(6, 1.0))) - 28, 1e-12);
    // Moved in by 1 on its outer edges only, 0 on the two inner ones: [1, 9] × [1, 4] ∪ [1, 4] × [4, 9] = 24 + 15.
    s.check("... and by 1 on its outer edges only, 0 on its inner ones, 39", cg::ring_area(cg::inset(ell, {1, 1, 0, 0, 1, 1})) - 39, 1e-12);
    // A U whose gap is narrower than twice the distance: the mitred offset would cross itself, so the half-planes are kept.
    const std::vector<cg::Point2> u{{0, 0}, {10, 0}, {10, 10}, {6, 10}, {6, 4}, {4, 4}, {4, 10}, {0, 10}};
    const auto uin = cg::inset(u, std::vector<double>(8, 1.5));
    bool far = !uin.empty();
    for (const auto& p : uin)
      for (std::size_t k = 0; k < u.size(); k++) far = far && cg::segment_distance(p, u[k], u[(k + 1) % u.size()]) >= 1.5 - 1e-9;
    s.require("... a U moved in by more than its arms allow keeps only points at least the distance from every edge", far);
    s.check("ray_entry: from (−5, 3) east into the square at t = 5", cg::ray_entry(sq, {-5, 3}, {1, 0}) - 5, 1e-12);
    s.require("... and a ray that misses it never enters", std::isinf(cg::ray_entry(sq, {-5, 13}, {1, 0})));
  }
  return s.done();
}
