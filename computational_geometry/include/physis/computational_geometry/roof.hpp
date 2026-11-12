// The roof of equal slope over a polygon: its straight skeleton read as a height (decision 0026).
//
// The polygon's edges move inward at unit speed, each staying parallel to itself, consecutive ones meeting at the
// mitred corners (the wavefront; Aichholzer, Alberts, Aurenhammer and Gärtner 1995, "A novel type of skeleton for
// polygons", J. Univers. Comput. Sci. 1(12), 752–761). The roof is z(p), the time at which the wavefront reaches p:
// a surface of planes of slope 1, one face over each edge, whose creases project onto the straight skeleton. A caller
// with a pitch θ multiplies the heights by tan θ.
//
// The method is the lower envelope of slabs over the motorcycle graph, not a simulation of the wavefront's events
// (Eppstein and Erickson 1999, "Raising roofs, crashing cycles, and playing pool", Discrete Comput. Geom. 22, 569–592,
// for the roof as a lower envelope of slabs bounded by its valleys; Cheng and Vigneron 2007, "Motorcycle graphs and
// straight skeletons", Algorithmica 47, 159–182, for the motorcycle graph in place of the valleys, in general position;
// Huber and Held 2011, "Theoretical and practical results on straight skeletons of planar straight-line graphs", Proc.
// 27th Symp. Comput. Geom., 171–178, and 2012, "A fast straight-skeleton algorithm based on generalized motorcycle
// graphs", Int. J. Comput. Geom. Appl. 22(5), 471–498, for any position; the numbers below are the 2012 paper's).
//
// - The plane of an edge e, from a to b with the interior on its left: h_e(p), the signed distance of p from e's line,
//   positive inside.
// - The motorcycle graph. Each reflex vertex launches a motorcycle at time 0 with the velocity u of its wavefront vertex,
//   u · n = 1 for the inward normals n of its two edges: u = (n₁ + n₂)/(1 + n₁ · n₂), along the bisector at speed
//   1/cos(φ/2), φ the angle between the normals. A motorcycle stops where it reaches the trace another has already left,
//   or the boundary. Two that reach one point at one instant both stop; where their traces leave a slice wider than a
//   half-turn about that point, a motorcycle is launched into it at that instant: between the two outer edges where those
//   make a reflex wavefront vertex, and otherwise as the continuation of one of the two (§3.2, item 2, cases a and b).
//   The valleys of the roof lie on the traces (Theorem 3).
// - The slabs. Over each edge e, the half-strip on its inner side between the perpendiculars at its ends, carrying h_e.
//   Over each trace from v to w and each of its two edges e, the region between the perpendiculars to e through v and
//   through w, on the far side of the trace from e's line, carrying h_e: together, the one slab of §3.3 over e, bounded
//   below by e and the chains of traces that have e for an arm. The roof is, at each point of the polygon, the least h
//   over the slabs that hold it (Theorem 4).
// - Gables. An edge marked a gable does not rise: it has no slab, and the slabs of its two neighbours are not bounded at
//   the corner they share with it. A gable is accepted only between two convex corners (collinear edges all marked are
//   one wall) and on the convex hull (no vertex strictly beyond its line); otherwise the mark is ignored and the edge
//   listed in `refused`. With gables the roof is this envelope by definition, no theorem behind it: a rectangle with its
//   short sides gabled is a ridge from wall to wall, with three sides gabled a single plane.
// - The faces. The polygon is cut into trapezia between the verticals through its vertices (holes need no bridges), and in
//   each the envelope is found by convex clipping: a slab's part of the trapezium, less every other slab's region where
//   that slab is lower (of two slabs on one plane, the earlier keeps what both cover). What is left is convex pieces, each
//   on one edge's plane. Pieces of one edge that share a whole side and make a convex ring are joined.
// - The lines: where pieces of different planes share a boundary. A ridge is level, a hip a convex crease that descends,
//   a valley a concave crease.
//
// Rings: the outer one counter-clockwise, holes clockwise, the interior on the left of every edge; edges are numbered ring
// by ring, edge k of a ring from its vertex k to k + 1, no vertex repeated. The rings are assumed simple and disjoint,
// not checked. Lengths are compared at 10⁻⁹ of the polygon's extent, so coordinates are best given near their own origin.
//
// What is exact, and what is said. With no gable the envelope is the roof, by Theorem 4. `exact` is false, with
// the reason in `note`, when the result is known not to be a roof: the pieces do not cover the polygon, two faces meet at
// different heights (by more than 10⁻⁶ of the extent), or a motorcycle could not be given a velocity or a wall. A mark
// that is refused does not make the roof inexact: `refused` lists it, and `note` says when a whole ring's marks were.
// For a rectilinear polygon the roof is the distance to the boundary in the maximum norm, to which the checks hold it.
// Cost: the motorcycles' crossings, O(m² log m) for m of them; for the pieces, the square of the slabs that reach each
// trapezium; 404 edges with 200 reflex vertices take about 60 ms. Checks: tests/check_roof.cpp.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <queue>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <physis/computational_geometry/planar.hpp>

namespace physis::computational_geometry {

inline constexpr int roof_ridge = 0, roof_hip = 1, roof_valley = 2;

struct RoofEdge {
  Point2 a{}, b{};       // from a to b, the interior on the left
  std::size_t ring = 0;  // the ring it belongs to
  bool gable = false;    // accepted as a gable: it has no face
};
struct RoofPiece {
  std::size_t edge = 0;      // the edge whose plane it lies on
  std::vector<Point2> ring;  // convex, counter-clockwise, in plan
};
struct RoofLine {
  Point2 a{}, b{};              // in plan, from the lower end to the higher (a ridge: either way)
  double za = 0, zb = 0;        // the heights at a and b, at unit slope
  std::size_t left = 0, right = 0;  // the edges whose faces lie on the left and on the right of a → b
  int kind = roof_ridge;        // roof_ridge (level), roof_hip (convex, descending), roof_valley (concave)
};
// A trace of the motorcycle graph. The valleys lie on traces; a trace is not a valley (it runs on past the valley's end, and
// one launched as a continuation carries none).
struct RoofTrace {
  Point2 from{}, to{};                // where a motorcycle started and where it stopped
  double start = 0, speed = 0;        // the instant (and height) at `from`; its speed in plan
  std::size_t before = 0, after = 0;  // its two edges, the one arriving at its wavefront vertex and the one leaving
};
struct RoofSlab {
  std::size_t edge = 0;                        // the edge whose plane it carries
  std::vector<std::array<Point2, 2>> sides;    // its region: on the left of each directed line, the two points a unit apart
};

namespace roof_detail {

inline double cross(Point2 a, Point2 b) { return a[0] * b[1] - a[1] * b[0]; }
inline double dot(Point2 a, Point2 b) { return a[0] * b[0] + a[1] * b[1]; }
inline Point2 sub(Point2 a, Point2 b) { return {a[0] - b[0], a[1] - b[1]}; }
inline Point2 at(Point2 a, Point2 u, double s) { return {a[0] + s * u[0], a[1] + s * u[1]}; }
inline double gap(Point2 a, Point2 b) { return std::hypot(a[0] - b[0], a[1] - b[1]); }

// A ring without repeated points and without vertices on the line of their neighbours.
inline std::vector<Point2> tidy(const std::vector<Point2>& r, double tol) {
  std::vector<Point2> out;
  for (const auto& p : r)
    if (out.empty() || gap(p, out.back()) > tol) out.push_back(p);
  while (out.size() > 1 && gap(out.front(), out.back()) <= tol) out.pop_back();
  for (bool again = true; again && out.size() > 3;) {
    again = false;
    for (std::size_t k = 0; k < out.size(); k++) {
      const Point2 a = out[(k + out.size() - 1) % out.size()], b = out[k], c = out[(k + 1) % out.size()];
      const double base = gap(a, c);
      if (base > tol && std::fabs(cross(sub(b, a), sub(c, a))) <= tol * base && dot(sub(b, a), sub(c, b)) >= 0) {
        out.erase(out.begin() + static_cast<std::ptrdiff_t>(k));
        again = true;
        break;
      }
    }
  }
  return out;
}

// A ring clipped to the left of every directed line.
inline std::vector<Point2> clip(std::vector<Point2> r, const std::vector<std::array<Point2, 2>>& sides) {
  for (const auto& s : sides) {
    if (r.size() < 3) break;
    r = clip_left(r, s[0], s[1]);
  }
  return r;
}

}  // namespace roof_detail

struct Roof {
  static constexpr std::size_t none = static_cast<std::size_t>(-1);

  std::vector<std::vector<Point2>> rings;  // as given
  std::vector<RoofEdge> edges;             // ring by ring; `gable` set where the mark was accepted
  std::vector<std::size_t> refused;        // the edges marked gables and not accepted, in order
  std::vector<RoofTrace> traces;           // the motorcycle graph
  std::vector<RoofSlab> slabs;             // the edges' slabs, in the edges' order, then the traces'
  std::vector<RoofPiece> pieces;           // the faces as convex pieces: they partition the polygon
  std::vector<RoofLine> lines;             // ridges, hips and valleys
  bool exact = true;                       // false when the result is known not to be a roof; `note` says why
  std::string note;                        // that, and marks refused for a whole ring
  double tolerance = 0;                    // the length below which two points are one: 10⁻⁹ of the extent

  // h_e(p): the signed distance of p from the line of edge e, positive inside.
  double plane(std::size_t edge, Point2 p) const {
    const RoofEdge& e = edges.at(edge);
    const double dx = e.b[0] - e.a[0], dy = e.b[1] - e.a[1];
    return (dx * (p[1] - e.a[1]) - dy * (p[0] - e.a[0])) / std::hypot(dx, dy);
  }
  // Whether p lies in the polygon, its boundary included.
  bool inside(Point2 p) const {
    bool in = false;
    for (const auto& r : rings)
      if (inside_ring(r, p)) in = !in;
    if (in) return true;
    for (const auto& e : edges)
      if (segment_distance(p, e.a, e.b) <= tolerance) return true;
    return false;
  }
  // The edge whose face holds p (the lowest slab over p; of equal ones the first), or `none` outside the polygon or
  // where no slab reaches.
  std::size_t face(Point2 p) const {
    std::size_t best = none;
    if (!inside(p)) return best;
    double h = std::numeric_limits<double>::infinity();
    for (const auto& s : slabs) {
      bool in = true;
      for (const auto& l : s.sides)
        if (roof_detail::cross(roof_detail::sub(l[1], l[0]), roof_detail::sub(p, l[0])) < -tolerance) { in = false; break; }
      if (!in) continue;
      const double v = plane(s.edge, p);
      if (v < h - tolerance) h = v, best = s.edge;
    }
    return best;
  }
  // The roof at p, at unit slope: the least plane over the slabs that hold p. NaN outside the polygon, and where no
  // slab reaches (only with gables, and then `exact` is false).
  double height(Point2 p) const {
    const std::size_t e = face(p);
    if (e == none) return std::numeric_limits<double>::quiet_NaN();
    return std::max(plane(e, p), 0.0);
  }
  // The greatest height, over the pieces' corners.
  double top() const {
    double z = 0;
    for (const auto& piece : pieces)
      for (const auto& p : piece.ring) z = std::max(z, plane(piece.edge, p));
    return z;
  }
  // The area in plan of an edge's face (on the slope it is √2 times this at unit slope, 1/cos θ at a pitch θ).
  double area(std::size_t edge) const {
    double a = 0;
    for (const auto& piece : pieces)
      if (piece.edge == edge) a += ring_area(piece.ring);
    return a;
  }
};

inline Roof roof(const std::vector<std::vector<Point2>>& rings, const std::vector<char>& gable = {}) {
  namespace rd = roof_detail;
  const double inf = std::numeric_limits<double>::infinity(), pi = std::numbers::pi;
  const std::string who = "physis::computational_geometry::roof: ";
  if (rings.empty()) throw std::invalid_argument(who + "no ring");

  Roof R;
  R.rings = rings;
  std::vector<std::size_t> first(rings.size());
  double lx = inf, hx = -inf, ly = inf, hy = -inf;
  for (std::size_t r = 0; r < rings.size(); r++) {
    const auto& ring = rings[r];
    if (ring.size() < 3) throw std::invalid_argument(who + "a ring of at least three vertices");
    first[r] = R.edges.size();
    for (std::size_t k = 0; k < ring.size(); k++) {
      R.edges.push_back({ring[k], ring[(k + 1) % ring.size()], r, false});
      lx = std::min(lx, ring[k][0]), hx = std::max(hx, ring[k][0]), ly = std::min(ly, ring[k][1]), hy = std::max(hy, ring[k][1]);
    }
  }
  const std::size_t E = R.edges.size();
  const double span = std::max(hx - lx, hy - ly);
  if (!(span > 0) || !std::isfinite(span)) throw std::invalid_argument(who + "a polygon of some extent");
  if (!gable.empty() && gable.size() != E) throw std::invalid_argument(who + "a gable mark for every edge, or none");
  if (!(ring_area(rings[0]) > 0)) throw std::invalid_argument(who + "the outer ring counter-clockwise");
  for (std::size_t r = 1; r < rings.size(); r++)
    if (!(ring_area(rings[r]) < 0)) throw std::invalid_argument(who + "holes clockwise");
  // Lengths below tol are nothing; areas below small are slivers of rounding. A true piece that small is thinner than
  // 1.4 × 10⁻⁷ of the extent one way or the other, and the step left where it is dropped is below the 10⁻⁶ at which two
  // faces are said to meet at different heights.
  const double tol = 1e-9 * span, turn_tol = 1e-9, small = 1e-14 * span * span;
  R.tolerance = tol;
  const auto say = [&](const std::string& text) {
    if (R.note.find(text) != std::string::npos) return;
    if (!R.note.empty()) R.note += "; ";
    R.note += text;
  };
  const auto remark = [&](const std::string& text) {  // what makes the result not a roof
    R.exact = false;
    say(text);
  };

  // The edges' directions and inward normals, and the turn at each one's first vertex.
  std::vector<Point2> dir(E), nor(E);
  std::vector<double> len(E);
  for (std::size_t e = 0; e < E; e++) {
    len[e] = rd::gap(R.edges[e].a, R.edges[e].b);
    if (!(len[e] > tol)) throw std::invalid_argument(who + "an edge of no length");
    dir[e] = {(R.edges[e].b[0] - R.edges[e].a[0]) / len[e], (R.edges[e].b[1] - R.edges[e].a[1]) / len[e]};
    nor[e] = {-dir[e][1], dir[e][0]};
  }
  const auto prev = [&](std::size_t e) {
    const std::size_t r = R.edges[e].ring, n = rings[r].size();
    return first[r] + (e - first[r] + n - 1) % n;
  };
  const auto next = [&](std::size_t e) {
    const std::size_t r = R.edges[e].ring, n = rings[r].size();
    return first[r] + (e - first[r] + 1) % n;
  };
  std::vector<int> turn(E);  // at the vertex where edge e begins: +1 convex, 0 straight, −1 reflex
  for (std::size_t e = 0; e < E; e++) {
    const double c = rd::cross(dir[prev(e)], dir[e]);
    if (std::fabs(c) <= turn_tol && rd::dot(dir[prev(e)], dir[e]) < 0) throw std::invalid_argument(who + "an edge folded back on the one before it");
    turn[e] = c > turn_tol ? 1 : c < -turn_tol ? -1 : 0;
  }

  // Gables: between two convex corners, and on the convex hull.
  if (!gable.empty()) {
    for (std::size_t e = 0; e < E; e++) {
      if (!gable[e]) continue;
      // The run of collinear marked edges that e lies in is one wall: it must stand between two convex corners.
      std::size_t a = e, b = e;
      for (std::size_t k = 0; k < E && turn[a] == 0 && gable[prev(a)]; k++) a = prev(a);
      for (std::size_t k = 0; k < E && turn[next(b)] == 0 && gable[next(b)]; k++) b = next(b);
      bool ok = turn[a] == 1 && turn[next(b)] == 1;
      for (std::size_t f = 0; ok && f < E; f++) ok = R.plane(e, R.edges[f].a) >= -tol;
      if (ok) R.edges[e].gable = true;
      else R.refused.push_back(e);
    }
    for (std::size_t r = 0; r < rings.size(); r++) {
      bool all = true;
      for (std::size_t k = 0; k < rings[r].size(); k++) all = all && R.edges[first[r] + k].gable;
      if (!all) continue;
      for (std::size_t k = 0; k < rings[r].size(); k++) R.edges[first[r] + k].gable = false, R.refused.push_back(first[r] + k);
      say("every edge of a ring marked a gable: none accepted");
    }
    std::sort(R.refused.begin(), R.refused.end());
  }

  // ---- The motorcycle graph ------------------------------------------------------------------------------------
  struct Moto {
    Point2 p, u;  // where and with what velocity it starts
    double t0, stop, speed;
    std::size_t before, after;
  };
  std::vector<Moto> M;
  // The boundary reached, in time from the start.
  const auto wall = [&](Point2 p, Point2 u, double speed) {
    double best = inf;
    for (std::size_t e = 0; e < E; e++) {
      const Point2 ab = rd::sub(R.edges[e].b, R.edges[e].a), ap = rd::sub(R.edges[e].a, p);
      const double den = rd::cross(u, ab);
      if (std::fabs(den) <= 1e-12 * speed * len[e]) continue;
      const double s = rd::cross(ap, ab) / den, w = rd::cross(ap, u) / den;
      if (s * speed > 10 * tol && w * len[e] >= -tol && w * len[e] <= len[e] + tol && s < best) best = s;
    }
    return best;
  };
  const auto launch = [&](Point2 p, double t0, std::size_t before, std::size_t after) {
    const double den = 1 + rd::dot(nor[before], nor[after]);
    if (den < 1e-9) { remark("a wavefront vertex between two edges facing each other has no velocity"); return false; }
    Moto m{p, {(nor[before][0] + nor[after][0]) / den, (nor[before][1] + nor[after][1]) / den}, t0, 0, 0, before, after};
    m.speed = std::hypot(m.u[0], m.u[1]);
    const double w = wall(p, m.u, m.speed);
    if (std::isfinite(w)) m.stop = t0 + w;
    else m.stop = t0 + 4 * span / m.speed, remark("a motorcycle that does not reach the boundary");
    M.push_back(m);
    return true;
  };
  for (std::size_t e = 0; e < E; e++)
    if (turn[e] < 0) launch(R.edges[e].a, 0, prev(e), e);

  struct Event {
    double t;          // when motorcycle i reaches the point
    std::size_t i, j;  // i reaches the trace of j
    Point2 x;
    double tj;         // when j was there
    bool mutual;       // both arrive together, neither at its start
  };
  const auto later = [](const Event& a, const Event& b) { return a.t > b.t; };
  std::priority_queue<Event, std::vector<Event>, decltype(later)> queue(later);
  const auto meet = [&](std::size_t i, std::size_t j) {
    const Moto &A = M[i], &B = M[j];
    const Point2 w = rd::sub(B.p, A.p);
    const double den = rd::cross(A.u, B.u);
    const auto push = [&](double si, double sj, Point2 x) {
      const double ti = A.t0 + si, tj = B.t0 + sj;
      const bool ai = si * A.speed > 10 * tol, bj = sj * B.speed > 10 * tol;  // not at their starts
      const bool mutual = ai && bj && std::fabs(ti - tj) <= tol;
      if (ai && ti >= tj - tol) queue.push({ti, i, j, x, tj, mutual});
      if (bj && tj >= ti - tol) queue.push({tj, j, i, x, ti, mutual});
    };
    if (std::fabs(den) > 1e-12 * A.speed * B.speed) {
      const double si = rd::cross(w, B.u) / den, sj = rd::cross(w, A.u) / den;  // A.p + A.u si = B.p + B.u sj
      if (si * A.speed < -tol || sj * B.speed < -tol) return;
      push(std::max(si, 0.0), std::max(sj, 0.0), rd::at(A.p, A.u, std::max(si, 0.0)));
    } else if (std::fabs(rd::cross(w, A.u)) <= tol * A.speed) {  // on one line
      const double ahead = rd::dot(w, A.u) / A.speed;  // how far B starts ahead of A, along A's way
      if (rd::dot(A.u, B.u) < 0) {
        if (ahead <= 10 * tol) return;  // back to back
        const double t = (ahead + A.speed * A.t0 + B.speed * B.t0) / (A.speed + B.speed);  // head on
        if (t < std::max(A.t0, B.t0) - tol) return;
        push(std::max(t - A.t0, 0.0), std::max(t - B.t0, 0.0), rd::at(A.p, A.u, std::max(t - A.t0, 0.0)));
      } else if (ahead > 10 * tol) {  // A follows B, and reaches where B started
        const double ti = A.t0 + ahead / A.speed;
        if (ti >= B.t0 - tol) queue.push({ti, i, j, B.p, B.t0, false});
      } else if (ahead < -10 * tol) {
        const double tj = B.t0 - ahead / B.speed;
        if (tj >= A.t0 - tol) queue.push({tj, j, i, A.p, A.t0, false});
      }
    }
  };
  for (std::size_t i = 0; i < M.size(); i++)
    for (std::size_t j = i + 1; j < M.size(); j++) meet(i, j);

  struct Meeting {
    Point2 x;
    double t;
    std::vector<std::size_t> who;
  };
  std::vector<Meeting> pending;
  // The meetings earlier than `before`, settled by Huber and Held's rule (2012, §3.2, item 2): the traces that end at
  // the point cut a disc about it into slices, and where one slice is wider than a half-turn a motorcycle is launched
  // into it. Of the two traces that bound the slice, the one before it counter-clockwise is the right ancestor m_k, the
  // one after it the left ancestor m_1. (a) Where the left arm of m_1 and the right arm of m_k span a reflex angle (the
  // wavefront vertex that the meeting leaves there is reflex), the new motorcycle has those two arms. (b) Otherwise it
  // continues m_k, with m_k's arms: no valley follows it, but the theorems are proved of the graph that holds it.
  // A trace of a motorcycle not in the meeting that passes through the point leaves no such slice, nor does a meeting on
  // the boundary. Whether any meeting
  // was settled.
  const auto settle = [&](double before) {
    bool any = false;
    for (std::size_t k = 0; k < pending.size();) {
      if (!(pending[k].t < before)) { k++; continue; }
      Meeting m = std::move(pending[k]);
      pending.erase(pending.begin() + static_cast<std::ptrdiff_t>(k));
      any = true;
      bool crossed = false;
      for (std::size_t j = 0; j < M.size() && !crossed; j++) {
        if (std::find(m.who.begin(), m.who.end(), j) != m.who.end()) continue;
        const Point2 w = rd::sub(m.x, M[j].p);
        const double s = rd::dot(w, M[j].u) / M[j].speed;  // how far along j's way the point lies
        crossed = std::fabs(rd::cross(w, M[j].u)) <= 10 * tol * M[j].speed && s >= -10 * tol && s <= (std::min(M[j].stop, m.t) - M[j].t0) * M[j].speed + 10 * tol;
      }
      for (std::size_t e = 0; e < E && !crossed; e++) crossed = segment_distance(m.x, R.edges[e].a, R.edges[e].b) <= 10 * tol;  // they met on the boundary
      if (crossed) continue;
      // The wedge a motorcycle has swept runs counter-clockwise from −dir[before] to dir[after]; its trace bisects it.
      const auto opens = [&](std::size_t i) { return std::atan2(-dir[M[i].before][1], -dir[M[i].before][0]); };
      std::sort(m.who.begin(), m.who.end(), [&](std::size_t a, std::size_t b) { return opens(a) < opens(b); });
      const std::size_t n = m.who.size();
      std::vector<double> wedge(n), sector(n);  // sector c: between the wedges of who[c] and who[c + 1], not yet swept
      double total = 0;
      for (std::size_t c = 0; c < n; c++) {
        const std::size_t i = m.who[c], i2 = m.who[(c + 1) % n];
        const Point2 w0{-dir[M[i].before][0], -dir[M[i].before][1]}, w1 = dir[M[i].after];
        const Point2 r2{-dir[M[i2].before][0], -dir[M[i2].before][1]};
        wedge[c] = std::atan2(rd::cross(w0, w1), rd::dot(w0, w1)), sector[c] = std::atan2(rd::cross(w1, r2), rd::dot(w1, r2));
        if (wedge[c] < 0) wedge[c] += 2 * pi;
        if (sector[c] < 0) sector[c] += 2 * pi;
        total += wedge[c] + sector[c];
      }
      // The wedges and sectors make one turn: a sector read as nearly a whole turn is one that has closed.
      while (total > 2 * pi + 1e-6) {
        *std::max_element(sector.begin(), sector.end()) -= 2 * pi;
        total -= 2 * pi;
      }
      for (std::size_t c = 0; c < n; c++) {
        const std::size_t i = m.who[c], i2 = m.who[(c + 1) % n];
        const double slice = wedge[c] / 2 + sector[c] + wedge[(c + 1) % n] / 2;  // between the two traces
        if (!(slice > pi + turn_tol)) continue;
        const bool reflex = sector[c] > pi + turn_tol;
        if (!(reflex ? launch(m.x, m.t, M[i2].before, M[i].after) : launch(m.x, m.t, M[i].before, M[i].after))) continue;
        for (std::size_t j = 0; j + 1 < M.size(); j++) meet(j, M.size() - 1);
      }
    }
    return any;
  };
  for (;;) {
    if (queue.empty()) {
      if (!settle(inf)) break;
      continue;
    }
    if (settle(queue.top().t - tol)) continue;
    const Event ev = queue.top();
    queue.pop();
    if (M[ev.i].stop < ev.t - tol) continue;   // it stopped before
    if (M[ev.j].stop < ev.tj - tol) continue;  // the other never came this far
    M[ev.i].stop = std::min(M[ev.i].stop, ev.t);
    if (!ev.mutual) continue;
    M[ev.j].stop = std::min(M[ev.j].stop, ev.tj);
    Meeting* at = nullptr;
    for (auto& m : pending)
      if (std::fabs(m.t - ev.t) <= tol && rd::gap(m.x, ev.x) <= 10 * tol) at = &m;
    if (!at) pending.push_back({ev.x, ev.t, {}}), at = &pending.back();
    for (std::size_t i : {ev.i, ev.j})
      if (std::find(at->who.begin(), at->who.end(), i) == at->who.end()) at->who.push_back(i);
  }
  for (const auto& m : M)
    if ((m.stop - m.t0) * m.speed > tol) R.traces.push_back({m.p, rd::at(m.p, m.u, m.stop - m.t0), m.t0, m.speed, m.before, m.after});

  // ---- The slabs -------------------------------------------------------------------------------------------------
  for (std::size_t e = 0; e < E; e++) {
    if (R.edges[e].gable) continue;
    const Point2 a = R.edges[e].a, b = R.edges[e].b;
    RoofSlab s{e, {}};
    s.sides.push_back({a, rd::at(a, dir[e], 1)});                                    // inside e's line
    if (!R.edges[prev(e)].gable) s.sides.push_back({a, rd::at(a, nor[e], -1)});      // beyond the perpendicular at a
    if (!R.edges[next(e)].gable) s.sides.push_back({b, rd::at(b, nor[e], 1)});       // before the perpendicular at b
    R.slabs.push_back(std::move(s));
  }
  for (const auto& t : R.traces)
    for (std::size_t e : {t.before, t.after}) {
      const double sv = rd::dot(rd::sub(t.from, R.edges[e].a), dir[e]), sw = rd::dot(rd::sub(t.to, R.edges[e].a), dir[e]);
      if (std::fabs(sw - sv) <= tol) continue;
      const Point2 lo = sv < sw ? t.from : t.to, hi = sv < sw ? t.to : t.from;
      const double l = rd::gap(lo, hi);
      RoofSlab s{e, {}};
      s.sides.push_back({lo, rd::at(lo, nor[e], -1)});
      s.sides.push_back({hi, rd::at(hi, nor[e], 1)});
      s.sides.push_back({lo, rd::at(lo, rd::sub(hi, lo), 1 / l)});  // the trace, e's line on its right
      R.slabs.push_back(std::move(s));
    }
  const std::size_t S = R.slabs.size();

  // ---- The polygon as trapezia between the verticals through its vertices ---------------------------------------
  std::vector<std::vector<Point2>> cells;
  {
    std::vector<double> xs;
    for (const auto& e : R.edges) xs.push_back(e.a[0]);
    std::sort(xs.begin(), xs.end());
    std::vector<double> ux;
    for (double x : xs)
      if (ux.empty() || x - ux.back() > tol) ux.push_back(x);
    for (std::size_t k = 0; k + 1 < ux.size(); k++) {
      const double x0 = ux[k], x1 = ux[k + 1];
      std::vector<std::array<double, 2>> cuts;  // each edge across the strip: its y at x0 and at x1
      for (const auto& e : R.edges) {
        const Point2 a = e.a[0] <= e.b[0] ? e.a : e.b, b = e.a[0] <= e.b[0] ? e.b : e.a;
        if (b[0] - a[0] <= tol || a[0] > x0 + tol || b[0] < x1 - tol) continue;
        const auto y = [&](double x) { return a[1] + std::clamp((x - a[0]) / (b[0] - a[0]), 0.0, 1.0) * (b[1] - a[1]); };
        cuts.push_back({y(x0), y(x1)});
      }
      std::sort(cuts.begin(), cuts.end(), [](const auto& p, const auto& q) { return p[0] + p[1] < q[0] + q[1]; });
      if (cuts.size() % 2) remark("the rings are not those of a polygon: a vertical crosses the boundary an odd number of times");
      for (std::size_t c = 0; c + 1 < cuts.size(); c += 2) {
        auto cell = rd::tidy({{x0, cuts[c][0]}, {x1, cuts[c][1]}, {x1, cuts[c + 1][1]}, {x0, cuts[c + 1][0]}}, tol);
        if (cell.size() >= 3 && ring_area(cell) > small) cells.push_back(std::move(cell));
      }
    }
  }

  // ---- The envelope, trapezium by trapezium -------------------------------------------------------------------------
  const auto low_high = [&](std::size_t e, const std::vector<Point2>& ring) {
    double lo = inf, hi = -inf;
    for (const auto& p : ring) {
      const double h = R.plane(e, p);
      lo = std::min(lo, h), hi = std::max(hi, h);
    }
    return std::array<double, 2>{lo, hi};
  };
  for (const auto& cell : cells) {
    const double cell_area = ring_area(cell);
    Point2 c0{0, 0};
    for (const auto& p : cell) c0[0] += p[0] / static_cast<double>(cell.size()), c0[1] += p[1] / static_cast<double>(cell.size());
    struct Part {
      std::size_t s;
      std::vector<Point2> ring;
      double lo, hi;
    };
    std::vector<Part> parts;
    double ceiling = inf;  // the roof over the trapezium is nowhere above this
    for (std::size_t s = 0; s < S; s++) {
      auto ring = rd::clip(cell, R.slabs[s].sides);
      if (ring.size() < 3) continue;
      const double a = ring_area(ring);
      if (!(a > small)) continue;
      const auto [lo, hi] = low_high(R.slabs[s].edge, ring);
      if (a >= cell_area - small) ceiling = std::min(ceiling, hi);
      parts.push_back({s, std::move(ring), lo, hi});
    }
    for (const auto& part : parts) {
      if (part.lo > ceiling + tol) continue;
      const std::size_t e = R.slabs[part.s].edge;
      std::vector<std::vector<Point2>> left{part.ring};
      for (const auto& other : parts) {
        if (left.empty()) break;
        if (other.s == part.s || other.lo > part.hi + tol) continue;
        const std::size_t f = R.slabs[other.s].edge;
        // Where the other slab is lower: its region, within h_f < h_e.
        auto lower = R.slabs[other.s].sides;
        const Point2 m = rd::sub(nor[f], nor[e]);
        const double mm = std::hypot(m[0], m[1]), g0 = R.plane(f, c0) - R.plane(e, c0);
        if (f == e || mm < 1e-9) {
          if (f != e && std::fabs(g0) > tol ? g0 > 0 : other.s > part.s) continue;  // one plane: the earlier slab keeps it
        } else {
          const Point2 a{c0[0] - g0 * m[0] / (mm * mm), c0[1] - g0 * m[1] / (mm * mm)};
          lower.push_back(std::array<Point2, 2>{a, Point2{a[0] - m[1] / mm, a[1] + m[0] / mm}});
        }
        std::vector<std::vector<Point2>> kept;
        for (auto& q : left) {
          const auto in = rd::clip(q, lower);
          if (in.size() < 3 || !(ring_area(in) > small)) { kept.push_back(std::move(q)); continue; }
          // q less a convex set: q outside its first line, q inside the first and outside the second, and so on.
          std::vector<Point2> rest = std::move(q);
          for (const auto& l : lower) {
            auto out = clip_left(rest, l[1], l[0]);
            if (out.size() >= 3 && ring_area(out) > small) kept.push_back(std::move(out));
            rest = clip_left(rest, l[0], l[1]);
            if (rest.size() < 3) break;
          }
        }
        left = std::move(kept);
      }
      for (auto& q : left) {
        auto ring = rd::tidy(q, tol);
        if (ring.size() >= 3 && ring_area(ring) > small) R.pieces.push_back({e, std::move(ring)});
      }
    }
  }

  // Pieces of one edge that share a whole side and together are convex, joined.
  const auto join = [&](std::vector<Point2>& P, const std::vector<Point2>& Q) {
    for (std::size_t a = 0; a < P.size(); a++)
      for (std::size_t b = 0; b < Q.size(); b++) {
        // P's side a → a + 1 against Q's side b → b + 1, reversed.
        if (rd::gap(P[a], Q[(b + 1) % Q.size()]) > 10 * tol || rd::gap(P[(a + 1) % P.size()], Q[b]) > 10 * tol) continue;
        std::vector<Point2> u;
        for (std::size_t k = 1; k <= P.size(); k++) u.push_back(P[(a + k) % P.size()]);  // from a + 1 round to a
        for (std::size_t k = 2; k < Q.size(); k++) u.push_back(Q[(b + k) % Q.size()]);   // Q without the shared side
        bool convex = true;
        for (std::size_t k = 0; convex && k < u.size(); k++) {
          const Point2 p = u[k], q = u[(k + 1) % u.size()], r = u[(k + 2) % u.size()];
          convex = rd::cross(rd::sub(q, p), rd::sub(r, q)) >= -tol * (rd::gap(p, q) + rd::gap(q, r));
        }
        if (!convex) continue;
        u = rd::tidy(u, tol);
        if (u.size() < 3) continue;
        P = std::move(u);
        return true;
      }
    return false;
  };
  for (bool again = true; again;) {
    again = false;
    for (std::size_t i = 0; i < R.pieces.size(); i++)
      for (std::size_t j = i + 1; j < R.pieces.size();) {
        if (R.pieces[i].edge != R.pieces[j].edge || !join(R.pieces[i].ring, R.pieces[j].ring)) { j++; continue; }
        R.pieces.erase(R.pieces.begin() + static_cast<std::ptrdiff_t>(j));
        again = true;
        j = i + 1;  // the grown piece may now meet others
      }
  }

  double covered = 0, whole = 0;
  for (const auto& p : R.pieces) covered += ring_area(p.ring);
  for (const auto& r : rings) whole += ring_area(r);
  if (covered < whole * (1 - 1e-7)) remark("part of the polygon lies under no slab");
  if (covered > whole * (1 + 1e-7)) remark("the pieces overlap");

  // ---- The lines: where pieces of different planes share a boundary ---------------------------------------------------
  std::vector<std::size_t> plane_of(E);  // the first edge with the same plane
  for (std::size_t e = 0; e < E; e++) {
    plane_of[e] = e;
    for (std::size_t f = 0; f < e; f++)
      if (std::hypot(nor[e][0] - nor[f][0], nor[e][1] - nor[f][1]) < 1e-9 && std::fabs(R.plane(f, R.edges[e].a)) <= tol) { plane_of[e] = plane_of[f]; break; }
  }
  struct Crease {
    std::size_t e, f;  // e < f
    bool concave;
    Point2 a, b;
  };
  std::vector<Crease> found;
  {
    const std::size_t P = R.pieces.size();
    std::vector<std::array<double, 4>> box(P);
    for (std::size_t i = 0; i < P; i++) {
      box[i] = {inf, -inf, inf, -inf};
      for (const auto& p : R.pieces[i].ring) box[i] = {std::min(box[i][0], p[0]), std::max(box[i][1], p[0]), std::min(box[i][2], p[1]), std::max(box[i][3], p[1])};
    }
    const double near = 100 * tol;
    for (std::size_t i = 0; i < P; i++)
      for (std::size_t j = i + 1; j < P; j++) {
        const std::size_t e = R.pieces[i].edge, f = R.pieces[j].edge;
        if (plane_of[e] == plane_of[f]) continue;
        if (box[i][0] > box[j][1] + near || box[j][0] > box[i][1] + near || box[i][2] > box[j][3] + near || box[j][2] > box[i][3] + near) continue;
        const auto &A = R.pieces[i].ring, &B = R.pieces[j].ring;
        for (std::size_t a = 0; a < A.size(); a++) {
          const Point2 p = A[a], q = A[(a + 1) % A.size()];
          const double l = rd::gap(p, q);
          if (!(l > near)) continue;
          const Point2 d{(q[0] - p[0]) / l, (q[1] - p[1]) / l};
          for (std::size_t b = 0; b < B.size(); b++) {
            const Point2 r = B[b], s = B[(b + 1) % B.size()];
            if (std::fabs(rd::cross(d, rd::sub(r, p))) > near || std::fabs(rd::cross(d, rd::sub(s, p))) > near) continue;
            const double tr = rd::dot(rd::sub(r, p), d), ts = rd::dot(rd::sub(s, p), d);
            const double t0 = std::max(0.0, std::min(tr, ts)), t1 = std::min(l, std::max(tr, ts));
            if (!(t1 - t0 > near)) continue;
            const Point2 x0 = rd::at(p, d, t0), x1 = rd::at(p, d, t1);
            if (std::max(std::fabs(R.plane(e, x0) - R.plane(f, x0)), std::fabs(R.plane(e, x1) - R.plane(f, x1))) > 1e3 * tol) {
              remark("two faces meet at different heights");
              continue;
            }
            // Inside piece i, just left of p → q, the roof is e's plane: a convex crease where that is the lower of the two.
            const bool concave = rd::dot(rd::sub(nor[e], nor[f]), {-d[1], d[0]}) > 0;
            found.push_back({std::min(e, f), std::max(e, f), concave, x0, x1});
          }
        }
      }
  }
  std::sort(found.begin(), found.end(), [](const Crease& p, const Crease& q) {
    return p.e != q.e ? p.e < q.e : p.f != q.f ? p.f < q.f : p.concave < q.concave;
  });
  for (std::size_t k = 0; k < found.size();) {
    std::size_t end = k;
    while (end < found.size() && found[end].e == found[k].e && found[end].f == found[k].f && found[end].concave == found[k].concave) end++;
    const std::size_t e = found[k].e, f = found[k].f;
    // The line h_e = h_f, directed upward (a level one: toward +x, or +y).
    const Point2 m = rd::sub(nor[e], nor[f]);
    const double mm = std::hypot(m[0], m[1]);
    Point2 t{-m[1] / mm, m[0] / mm};
    const double rise = rd::dot(nor[e], t);
    const bool level = std::fabs(rise) <= 1e-9;
    if (level ? (t[0] < -1e-12 || (std::fabs(t[0]) <= 1e-12 && t[1] < 0)) : rise < 0) t = {-t[0], -t[1]};
    const Point2 origin = found[k].a;
    std::vector<std::array<double, 2>> spans;
    for (std::size_t c = k; c < end; c++) {
      const double u = rd::dot(rd::sub(found[c].a, origin), t), v = rd::dot(rd::sub(found[c].b, origin), t);
      spans.push_back({std::min(u, v), std::max(u, v)});
    }
    std::sort(spans.begin(), spans.end());
    // On the left of t, the face of e if the crease is convex and e's plane the lower there, or concave and the higher.
    const bool e_left = (rd::dot(m, {-t[1], t[0]}) < 0) != found[k].concave;
    for (std::size_t c = 0; c < spans.size();) {
      double u = spans[c][0], v = spans[c][1];
      std::size_t n = c + 1;
      while (n < spans.size() && spans[n][0] <= v + 100 * tol) v = std::max(v, spans[n][1]), n++;
      const Point2 a = rd::at(origin, t, u), b = rd::at(origin, t, v);
      R.lines.push_back({a, b, R.plane(e, a), R.plane(e, b), e_left ? e : f, e_left ? f : e, found[k].concave ? roof_valley : level ? roof_ridge : roof_hip});
      c = n;
    }
    k = end;
  }
  return R;
}

}  // namespace physis::computational_geometry
