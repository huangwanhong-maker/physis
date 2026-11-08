// The faces of a plane graph whose edges are polylines: the rotation system read from the directions in
// which edges leave each vertex, the faces as the orbits of the face permutation, their signed areas, and
// which of them are bounded by a simple circuit — the 2-cells of a regular cell structure (decision 0018).
//
// The construction (Edmonds 1960, Notices AMS 7, 646; Mohar and Thomassen 2001, Graphs on Surfaces, §3.2). Each
// edge e = (u, v) gives two darts, u → v and v → u. At each vertex the darts leaving it are ordered
// counter-clockwise by the direction of their first segment (the rotation σ). The face on the left of a dart
// u → v continues with the dart leaving v that comes just before v → u in that order (the next one clockwise
// from it): φ(d) = σ⁻¹(α(d)), α reversing a dart. The faces are the orbits of φ. For a plane embedding — edges
// meeting only at their ends, which is assumed, not checked — each component is a map on the sphere, so
// V − E + F = 2c with F the orbits, one of them each component's outer boundary walk (Euler's formula
// V − E + F = 1 + c counts a single unbounded face instead); each bounded face is traversed
// counter-clockwise, with positive shoelace area over its polylines, each outer walk clockwise, negative.
//
// A face is simple when its boundary walk visits no vertex twice. A simple bounded face is a disc whose
// boundary is a circuit, so it can be a 2-cell of a regular complex (morphe regular_complex.hpp); a face with
// a dangling edge or a bridge inside it is not, and stays a hole. With them, the polylines' plane geometry: length,
// the point at an arc length, a cut, the nearest point, a ring's area, crossings and containment. Cost O(E log E). Checks:
// tests/check_planar.cpp.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::computational_geometry {

using Point2 = std::array<double, 2>;

struct PlaneEdge {
  std::size_t u = 0, v = 0;
  std::vector<Point2> line;  // from u's point to v's point, both included; empty for a straight segment
};

struct PlaneFace {
  std::vector<std::size_t> vertices;               // in order round the face
  std::vector<std::pair<std::size_t, int>> edges;  // (edge, +1 when walked from u to v, −1 otherwise)
  double area = 0;                                 // signed: > 0 for bounded faces
  bool simple = false;                             // no vertex visited twice
};

// ---- polylines -------------------------------------------------------------------------------------------------

inline double polyline_length(const std::vector<Point2>& l) {
  double s = 0;
  for (std::size_t k = 0; k + 1 < l.size(); k++) s += std::hypot(l[k + 1][0] - l[k][0], l[k + 1][1] - l[k][1]);
  return s;
}
// The point at arc length s from the first point (clamped to the ends).
inline Point2 point_at(const std::vector<Point2>& l, double s) {
  if (l.empty()) throw std::invalid_argument("physis::computational_geometry::point_at: an empty polyline");
  for (std::size_t k = 0; k + 1 < l.size(); k++) {
    const double d = std::hypot(l[k + 1][0] - l[k][0], l[k + 1][1] - l[k][1]);
    if (s <= d && d > 0) return {l[k][0] + (l[k + 1][0] - l[k][0]) * s / d, l[k][1] + (l[k + 1][1] - l[k][1]) * s / d};
    s -= d;
  }
  return l.back();
}
// The two pieces of a polyline cut at arc length s, the cut point ending the first and starting the second.
inline std::pair<std::vector<Point2>, std::vector<Point2>> split_polyline(const std::vector<Point2>& l, double s) {
  const double total = polyline_length(l);
  if (!(s > 0 && s < total)) throw std::invalid_argument("physis::computational_geometry::split_polyline: a cut strictly inside the polyline");
  std::vector<Point2> a{l[0]}, b;
  double run = 0;
  std::size_t k = 0;
  for (; k + 1 < l.size(); k++) {
    const double d = std::hypot(l[k + 1][0] - l[k][0], l[k + 1][1] - l[k][1]);
    if (run + d >= s && d > 0) break;
    run += d;
    a.push_back(l[k + 1]);
  }
  const Point2 p = point_at(l, s);
  a.push_back(p);
  b.push_back(p);
  for (std::size_t q = k + 1; q < l.size(); q++) b.push_back(l[q]);
  return {a, b};
}
// The arc length of the point of the polyline nearest to p, and the distance to it.
inline std::pair<double, double> nearest_on_polyline(const std::vector<Point2>& l, Point2 p) {
  double best = std::numeric_limits<double>::infinity(), at = 0, run = 0;
  for (std::size_t k = 0; k + 1 < l.size(); k++) {
    const double dx = l[k + 1][0] - l[k][0], dy = l[k + 1][1] - l[k][1], d2 = dx * dx + dy * dy;
    double u = d2 > 0 ? ((p[0] - l[k][0]) * dx + (p[1] - l[k][1]) * dy) / d2 : 0;
    u = std::clamp(u, 0.0, 1.0);
    const double dist = std::hypot(l[k][0] + u * dx - p[0], l[k][1] + u * dy - p[1]);
    if (dist < best) best = dist, at = run + u * std::sqrt(d2);
    run += std::sqrt(d2);
  }
  return {at, best};
}
// The signed area of a closed ring (counter-clockwise positive), by the shoelace formula.
inline double ring_area(const std::vector<Point2>& r) {
  double twice = 0;
  for (std::size_t k = 0; k < r.size(); k++) {
    const auto& a = r[k];
    const auto& b = r[(k + 1) % r.size()];
    twice += a[0] * b[1] - b[0] * a[1];
  }
  return twice / 2;
}
// Whether the open segments ab and cd cross at a point interior to both (touching at ends does not count).
inline bool segments_cross(Point2 a, Point2 b, Point2 c, Point2 d) {
  const auto orient = [](Point2 p, Point2 q, Point2 r) { return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]); };
  const double o1 = orient(a, b, c), o2 = orient(a, b, d), o3 = orient(c, d, a), o4 = orient(c, d, b);
  return ((o1 > 0 && o2 < 0) || (o1 < 0 && o2 > 0)) && ((o3 > 0 && o4 < 0) || (o3 < 0 && o4 > 0));
}
// Whether a point lies strictly inside a ring (even–odd rule).
inline bool inside_ring(const std::vector<Point2>& r, Point2 p) {
  bool in = false;
  for (std::size_t i = 0, j = r.size() - 1; i < r.size(); j = i++)
    if ((r[i][1] > p[1]) != (r[j][1] > p[1]) && p[0] < (r[j][0] - r[i][0]) * (p[1] - r[i][1]) / (r[j][1] - r[i][1]) + r[i][0]) in = !in;
  return in;
}

// The triangles of a simple polygon by ear clipping (Meisters 1975, "Polygons have ears", Amer. Math. Monthly 82(6), 648–651:
// every simple polygon of n ≥ 4 vertices has two non-overlapping ears, so clipping one at a time ends in n − 2 triangles). An ear is
// a convex vertex whose triangle with its two neighbours holds no other vertex of the ring. Triangles are index triples into the
// ring, counter-clockwise whatever the ring's orientation; their areas sum to |ring_area|. Collinear vertices are clipped as
// degenerate ears last. Cost O(n²); the ring is assumed simple (no self-crossings), not checked (decision 0024).
inline std::vector<std::array<std::size_t, 3>> triangulate_ring(const std::vector<Point2>& ring) {
  const std::size_t n = ring.size();
  if (n < 3) throw std::invalid_argument("physis::computational_geometry::triangulate_ring: a ring of at least three vertices");
  std::vector<std::size_t> v(n);
  for (std::size_t i = 0; i < n; i++) v[i] = i;
  if (ring_area(ring) < 0) std::reverse(v.begin(), v.end());  // counter-clockwise from here on
  const auto cross = [&](std::size_t a, std::size_t b, std::size_t c) {
    return (ring[b][0] - ring[a][0]) * (ring[c][1] - ring[a][1]) - (ring[b][1] - ring[a][1]) * (ring[c][0] - ring[a][0]);
  };
  const auto inside = [&](std::size_t p, std::size_t a, std::size_t b, std::size_t c) {
    // p strictly inside, or on an edge of, the counter-clockwise triangle abc (but not one of its corners).
    if (ring[p] == ring[a] || ring[p] == ring[b] || ring[p] == ring[c]) return false;
    return cross(a, b, p) >= 0 && cross(b, c, p) >= 0 && cross(c, a, p) >= 0;
  };
  std::vector<std::array<std::size_t, 3>> out;
  out.reserve(n - 2);
  double scale = 0;
  for (const auto& p : ring) scale = std::max({scale, std::fabs(p[0]), std::fabs(p[1])});
  const double eps = 1e-12 * (scale * scale + 1);
  while (v.size() > 3) {
    const std::size_t m = v.size();
    bool clipped = false;
    for (int pass = 0; pass < 2 && !clipped; pass++)  // first proper ears, then degenerate (collinear) ones
      for (std::size_t k = 0; k < m; k++) {
        const std::size_t a = v[(k + m - 1) % m], b = v[k], c = v[(k + 1) % m];
        const double t = cross(a, b, c);
        if (pass == 0 ? !(t > eps) : !(t > -eps)) continue;
        bool ear = true;
        if (pass == 0)
          for (std::size_t q : v)
            if (q != a && q != b && q != c && inside(q, a, b, c)) { ear = false; break; }
        if (!ear) continue;
        out.push_back({a, b, c});
        v.erase(v.begin() + static_cast<std::ptrdiff_t>(k));
        clipped = true;
        break;
      }
    if (!clipped) throw std::invalid_argument("physis::computational_geometry::triangulate_ring: no ear found (the ring is not simple)");
  }
  out.push_back({v[0], v[1], v[2]});
  return out;
}

// Whether d lies inside the circle through the counter-clockwise triangle abc: the sign of Guibas and Stolfi's (1985) in-circle
// determinant, positive inside.
inline double incircle(Point2 a, Point2 b, Point2 c, Point2 d) {
  const double ax = a[0] - d[0], ay = a[1] - d[1], bx = b[0] - d[0], by = b[1] - d[1], cx = c[0] - d[0], cy = c[1] - d[1];
  return (ax * ax + ay * ay) * (bx * cy - cx * by) - (bx * bx + by * by) * (ax * cy - cx * ay) + (cx * cx + cy * cy) * (ax * by - bx * ay);
}

// The constrained Delaunay triangulation of a simple polygon: the ears' triangles, a diagonal flipped while it is not locally
// Delaunay (the far vertex of its other triangle inside the circle of the first), the ring's own edges never (Lawson 1977,
// "Software for C¹ surface interpolation", in Rice (ed.), Mathematical Software III, 161–194: each flip raises the triangulation's
// sorted angles lexicographically, so flipping ends). A triangulation of a polygon whose every diagonal is locally Delaunay is its
// constrained Delaunay triangulation, and it maximises the smallest angle among all triangulations of the polygon (Lee and Lin 1986,
// "Generalized Delaunay triangulation for planar graphs", Discrete Comput. Geom. 1, 201–217). It is unique where no four vertices
// are cocircular (ties keep the ears' diagonal), so its triangles are a function of the polygon, not of where clipping began.
// Triangles as triangulate_ring's; cost O(n³) at worst, for the rings of blocks and buildings small (decision 0024).
inline std::vector<std::array<std::size_t, 3>> delaunay_ring(const std::vector<Point2>& ring) {
  auto T = triangulate_ring(ring);
  const std::size_t n = ring.size();
  double lo_x = ring[0][0], hi_x = lo_x, lo_y = ring[0][1], hi_y = lo_y;
  for (const auto& p : ring) lo_x = std::min(lo_x, p[0]), hi_x = std::max(hi_x, p[0]), lo_y = std::min(lo_y, p[1]), hi_y = std::max(hi_y, p[1]);
  const double span = std::max(hi_x - lo_x, hi_y - lo_y), eps = 1e-12 * span * span * span * span;
  const auto boundary = [&](std::size_t a, std::size_t b) { return (a + 1) % n == b || (b + 1) % n == a; };
  const std::size_t limit = 4 * n * n + 16;
  for (std::size_t round = 0; round < limit; round++) {
    // Each directed edge to its triangle and the corner it leaves from.
    std::map<std::pair<std::size_t, std::size_t>, std::pair<std::size_t, int>> edge;
    for (std::size_t t = 0; t < T.size(); t++)
      for (int k = 0; k < 3; k++) edge[{T[t][k], T[t][(k + 1) % 3]}] = {t, k};
    bool flipped = false;
    for (std::size_t t = 0; t < T.size() && !flipped; t++)
      for (int k = 0; k < 3 && !flipped; k++) {
        const std::size_t a = T[t][k], b = T[t][(k + 1) % 3], c = T[t][(k + 2) % 3];
        if (boundary(a, b)) continue;
        const auto it = edge.find({b, a});
        if (it == edge.end()) continue;
        const auto [u, j] = it->second;  // T[u] = (b, a, d) from corner j
        const std::size_t d = T[u][(j + 2) % 3];
        if (!(incircle(ring[a], ring[b], ring[c], ring[d]) > eps)) continue;
        // Strictly inside implies the quadrilateral a d b c is strictly convex: the flip keeps both triangles counter-clockwise.
        T[t] = {a, d, c};
        T[u] = {d, b, c};
        flipped = true;
      }
    if (!flipped) break;
  }
  return T;
}

namespace detail {

inline std::vector<Point2> polyline(const std::vector<Point2>& points, const PlaneEdge& e) {
  if (!e.line.empty()) return e.line;
  return {points.at(e.u), points.at(e.v)};
}

}  // namespace detail

// The faces of the plane graph; isolated vertices make no face.
inline std::vector<PlaneFace> plane_faces(const std::vector<Point2>& points, const std::vector<PlaneEdge>& edges) {
  const std::size_t E = edges.size();
  // Dart 2e is u → v, dart 2e + 1 is v → u.
  std::vector<std::vector<Point2>> geom(2 * E);
  std::vector<std::size_t> tail(2 * E), head(2 * E);
  for (std::size_t e = 0; e < E; e++) {
    const auto& ed = edges[e];
    if (ed.u >= points.size() || ed.v >= points.size()) throw std::invalid_argument("physis::computational_geometry::plane_faces: an edge leaves the points");
    if (ed.u == ed.v) throw std::invalid_argument("physis::computational_geometry::plane_faces: a loop");
    auto line = detail::polyline(points, ed);
    if (line.size() < 2) throw std::invalid_argument("physis::computational_geometry::plane_faces: a polyline of two points at least");
    geom[2 * e] = line;
    std::reverse(line.begin(), line.end());
    geom[2 * e + 1] = std::move(line);
    tail[2 * e] = ed.u, head[2 * e] = ed.v;
    tail[2 * e + 1] = ed.v, head[2 * e + 1] = ed.u;
  }
  // The rotation at each vertex: darts leaving it by the angle of their first segment.
  const auto angle = [&](std::size_t d) {
    const auto& g = geom[d];
    std::size_t k = 1;
    while (k + 1 < g.size() && g[k][0] == g[0][0] && g[k][1] == g[0][1]) k++;
    return std::atan2(g[k][1] - g[0][1], g[k][0] - g[0][0]);
  };
  std::vector<std::vector<std::size_t>> around(points.size());
  for (std::size_t d = 0; d < 2 * E; d++) around[tail[d]].push_back(d);
  std::vector<std::size_t> position(2 * E);
  for (auto& list : around) {
    std::sort(list.begin(), list.end(), [&](std::size_t a, std::size_t b) { return angle(a) < angle(b); });
    for (std::size_t k = 0; k < list.size(); k++) position[list[k]] = k;
  }
  // φ(d): at v = head(d), the dart before the reverse of d in counter-clockwise order.
  const auto next = [&](std::size_t d) {
    const std::size_t r = d ^ 1, v = tail[r];
    const auto& list = around[v];
    const std::size_t k = position[r];
    return list[(k + list.size() - 1) % list.size()];
  };
  std::vector<char> seen(2 * E, 0);
  std::vector<PlaneFace> faces;
  for (std::size_t d0 = 0; d0 < 2 * E; d0++) {
    if (seen[d0]) continue;
    PlaneFace f;
    double twice = 0;
    std::size_t d = d0;
    do {
      seen[d] = 1;
      f.vertices.push_back(tail[d]);
      f.edges.push_back({d / 2, d % 2 == 0 ? 1 : -1});
      const auto& g = geom[d];
      for (std::size_t k = 0; k + 1 < g.size(); k++) twice += g[k][0] * g[k + 1][1] - g[k + 1][0] * g[k][1];
      d = next(d);
    } while (d != d0);
    f.area = twice / 2;
    std::vector<std::size_t> v = f.vertices;
    std::sort(v.begin(), v.end());
    f.simple = std::adjacent_find(v.begin(), v.end()) == v.end();
    faces.push_back(std::move(f));
  }
  return faces;
}

}  // namespace physis::computational_geometry
