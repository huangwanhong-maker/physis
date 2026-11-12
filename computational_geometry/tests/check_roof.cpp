// Checks of the roof of equal slope over a polygon (roof.hpp): closed forms worked by hand, and properties that hold
// of any roof.
//
// The reference for rectilinear polygons. The wavefront of a rectilinear polygon at time t is the boundary of its
// erosion by the square of half-side t: every edge moves inward at unit speed, a convex corner stays one and a reflex
// corner stays sharp, and an erosion of an erosion is an erosion. So the roof at p is the distance from p to the boundary
// in the maximum norm, max(|Δx|, |Δy|). It is computed here from the edges alone, independently of roof.hpp. The same
// holds of any gauge K whose facets' normals are the edges' and at whose reflex corners the two normals are neighbours on
// K (there the erosion by tK keeps the corner sharp, as the mitre does): for the regular octagon, octilinear polygons
// whose reflex corners turn by 45°.
//
// 1. A rectangle a × b, a > b: one ridge of length a − b at height b/2; two trapezia of area (a + (a − b))/2 · b/2 and
//    two triangles of b²/4; the height is the least distance to the four sides.
// 2. The same with gables: on the short sides, one ridge of length a at b/2 and two faces of ab/2; on one short side,
//    a ridge of length a − b/2; on three sides, one plane.
// 3. A convex hexagon: the height is the least distance to the edges' lines.
// 4. An L, [0, 6] × [0, 4] ∪ [0, 3] × [0, 7]: the valley runs from the reflex corner (3, 4) along the bisector to
//    (1.5, 2.5), where it meets the narrow wing's ridge (x = 1.5, height 1.5); the wide wing's ridge is y = 2 from (2, 2)
//    to (4, 2); the six faces have areas 8, 4, 5.75, 4.5, 2.25 and 8.5; near the corner the height is the greater of the
//    two distances.
// 5. A T whose stem (width 3) is narrower than its bar is deep (4): the two valleys meet at (0, 1.5) at one instant; the
//    bar's two lower edges are collinear, so no valley goes on (one motorcycle is continued, Huber and Held's case b);
//    the stem's ridge runs into the bar to (0, 1.5). A plus of arms 2 wide: four valleys meet at the centre at height 1.
// 6. A rectangle 10 × 6 with a V cut into its lower side to (5, 2): the notch's edges have normals (∓2, 1)/√5, so its
//    wavefront vertex rises at √5 and meets the upper side's wavefront when 2 + √5 t = 6 − t, t = √5 − 1, at
//    (5, 7 − √5); beyond it the upper side's face is parted from the notch's by two hips.
// 7. Two slits leaning toward each other: their valleys meet at one instant at X, and the two outer edges make a reflex
//    wavefront vertex there, from which a motorcycle must be launched (Huber and Held); with it the valley goes on
//    upward at √13/2 to the upper side's wavefront.
// 8. On all of these, on fixed rectilinear shapes (a U, an H, a Z, a staircase, a spiral, a comb, a frame with two
//    courtyards), on 80 pseudo-random rectilinear polygons made of columns, each also turned and scaled, and on 150
//    polyominoes with holes: the pieces partition the polygon; the height is 1-Lipschitz along segments inside it; it is
//    no more than the distance to the boundary; on each piece it is the piece's plane; no piece lies on a gable; and on
//    the rectilinear ones it is the L∞ distance. On 40 octilinear polygons and 75 polyominoes with their corners cut, the
//    same with the octagon's distance. On 40 stars in general position and 60 with a mirror (where motorcycles are
//    launched), the properties, the mirror's symmetry, and near the boundary the mitred offset of planar.hpp's inset.
// 9. Gables refused at a reflex corner, off the convex hull, and for a wall marked in part; every edge of a ring marked:
//    none accepted; a right triangle gabled on its hypotenuse is z = min(x, y).
// 10. A square with a square courtyard: four ridges of length 7 at half the gap.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>
#include <physis/computational_geometry/roof.hpp>

using calx::verification::Suite;
namespace cg = physis::computational_geometry;
using Ring = std::vector<cg::Point2>;
using Rings = std::vector<Ring>;

namespace {

bool strictly_inside(const Rings& rings, cg::Point2 p) {
  bool in = false;
  for (const auto& r : rings)
    if (cg::inside_ring(r, p)) in = !in;
  return in;
}
double boundary_distance(const Rings& rings, cg::Point2 p) {
  double d = std::numeric_limits<double>::infinity();
  for (const auto& r : rings)
    for (std::size_t k = 0; k < r.size(); k++) d = std::min(d, cg::segment_distance(p, r[k], r[(k + 1) % r.size()]));
  return d;
}
// The distance to the boundary of a rectilinear polygon in the maximum norm.
double chebyshev(const Rings& rings, cg::Point2 p) {
  double d = std::numeric_limits<double>::infinity();
  for (const auto& r : rings)
    for (std::size_t k = 0; k < r.size(); k++) {
      const cg::Point2 a = r[k], b = r[(k + 1) % r.size()];
      const int along = a[1] == b[1] ? 0 : 1;  // the axis the edge runs along
      const double lo = std::min(a[along], b[along]), hi = std::max(a[along], b[along]);
      d = std::min(d, std::max(std::fabs(p[1 - along] - a[1 - along]), std::max({lo - p[along], p[along] - hi, 0.0})));
    }
  return d;
}
// Points of the polygon at least `margin` from its boundary.
std::vector<cg::Point2> samples(const Rings& rings, calx::random::Stream& g, std::size_t n, double margin) {
  double lx = 1e300, hx = -1e300, ly = 1e300, hy = -1e300;
  for (const auto& p : rings[0]) lx = std::min(lx, p[0]), hx = std::max(hx, p[0]), ly = std::min(ly, p[1]), hy = std::max(hy, p[1]);
  std::vector<cg::Point2> out;
  for (std::size_t tries = 0; out.size() < n && tries < 200 * n; tries++) {
    const cg::Point2 p{g.uniform(lx, hx), g.uniform(ly, hy)};
    if (strictly_inside(rings, p) && boundary_distance(rings, p) > margin) out.push_back(p);
  }
  return out;
}
// The least signed distance of p from the sides of a convex counter-clockwise ring: positive inside.
double depth(const Ring& r, cg::Point2 p) {
  double d = std::numeric_limits<double>::infinity();
  for (std::size_t k = 0; k < r.size(); k++) {
    const cg::Point2 a = r[k], b = r[(k + 1) % r.size()];
    const double l = std::hypot(b[0] - a[0], b[1] - a[1]);
    d = std::min(d, ((b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])) / l);
  }
  return d;
}

struct Held {
  double area = 0;       // |Σ pieces − polygon| / polygon
  int unowned = 0;       // sampled points in no piece, or strictly inside two
  double convexity = 0;  // the worst turn of a piece's ring the wrong way
  double lipschitz = 0;  // the worst |z(p) − z(q)| − |p − q| over segments inside
  double above = 0;      // the worst z(p) − distance to the boundary
  double off_plane = 0;  // the worst |z − the piece's plane| at pieces' centroids and at sampled points
  bool gable_piece = false;
  double metric = 0;     // the worst |z − the distance to the boundary in a polygon's own gauge|, where one is known
  void take(const Held& o) {
    area = std::max(area, o.area), unowned += o.unowned, convexity = std::max(convexity, o.convexity);
    lipschitz = std::max(lipschitz, o.lipschitz), above = std::max(above, o.above), off_plane = std::max(off_plane, o.off_plane);
    gable_piece = gable_piece || o.gable_piece, metric = std::max(metric, o.metric);
  }
};

// What holds of any roof, measured on sampled points. `scale` is the polygon's size (lengths are divided by it);
// `truth`, when given, the polygon the rings are a turned and scaled copy of, with the map back to it, and the gauge in
// which its roof is the distance to its boundary.
Held hold(const Rings& rings, const cg::Roof& R, calx::random::Stream& g, double scale, const Rings* truth = nullptr, double turn = 0,
          double factor = 1, cg::Point2 shift = {0, 0}, double (*gauge)(const Rings&, cg::Point2) = chebyshev) {
  Held h;
  double whole = 0, covered = 0;
  for (const auto& r : rings) whole += cg::ring_area(r);
  for (const auto& piece : R.pieces) {
    covered += cg::ring_area(piece.ring);
    h.gable_piece = h.gable_piece || R.edges[piece.edge].gable;
    cg::Point2 c{0, 0};
    const std::size_t n = piece.ring.size();
    for (std::size_t k = 0; k < n; k++) {
      c[0] += piece.ring[k][0] / double(n), c[1] += piece.ring[k][1] / double(n);
      const cg::Point2 p = piece.ring[k], q = piece.ring[(k + 1) % n], r = piece.ring[(k + 2) % n];
      h.convexity = std::max(h.convexity, -((q[0] - p[0]) * (r[1] - q[1]) - (q[1] - p[1]) * (r[0] - q[0])) / (scale * scale));
    }
    h.off_plane = std::max(h.off_plane, std::fabs(R.height(c) - R.plane(piece.edge, c)) / scale);
  }
  h.area = std::fabs(covered - whole) / whole;
  const auto pts = samples(rings, g, 300, 1e-3 * scale);
  std::vector<double> z(pts.size());
  for (std::size_t k = 0; k < pts.size(); k++) {
    const cg::Point2 p = pts[k];
    z[k] = R.height(p);
    int strict = 0, loose = 0;
    for (const auto& piece : R.pieces) {
      const double d = depth(piece.ring, p);
      if (d > 1e-7 * scale) {
        strict++;
        h.off_plane = std::max(h.off_plane, std::fabs(z[k] - R.plane(piece.edge, p)) / scale);
      }
      if (d >= -1e-7 * scale) loose++;
    }
    if (strict > 1 || loose < 1 || !std::isfinite(z[k])) h.unowned++;
    h.above = std::max(h.above, (z[k] - boundary_distance(rings, p)) / scale);
    if (truth) {
      // Back to the polygon as it was made: p = shift + factor · rot(turn) q.
      const double x = (p[0] - shift[0]) / factor, y = (p[1] - shift[1]) / factor;
      const cg::Point2 q{std::cos(turn) * x + std::sin(turn) * y, -std::sin(turn) * x + std::cos(turn) * y};
      h.metric = std::max(h.metric, std::fabs(z[k] - factor * gauge(*truth, q)) / scale);
    }
  }
  for (std::size_t k = 0; k + 1 < pts.size(); k++) {
    const std::size_t j = k + 1 + g.below(pts.size() - k - 1);
    const cg::Point2 p = pts[k], q = pts[j];
    bool within = true;
    for (const auto& r : rings)
      for (std::size_t e = 0; within && e < r.size(); e++) within = !cg::segments_cross(p, q, r[e], r[(e + 1) % r.size()]);
    for (int i = 1; within && i < 16; i++) within = strictly_inside(rings, {p[0] + (q[0] - p[0]) * i / 16, p[1] + (q[1] - p[1]) * i / 16});
    if (within) h.lipschitz = std::max(h.lipschitz, (std::fabs(z[k] - z[j]) - std::hypot(p[0] - q[0], p[1] - q[1])) / scale);
  }
  return h;
}

// The four checks every roof passes.
void report(Suite& s, const std::string& name, const Held& h, bool gables = false) {
  s.require(name + ": the pieces are convex and partition the polygon",
            h.area < 1e-9 && h.unowned == 0 && h.convexity < 1e-9, "area off by " + std::to_string(h.area) + ", " + std::to_string(h.unowned) + " points unowned");
  s.check(name + ": the height is 1-Lipschitz along segments inside", std::max(h.lipschitz, 0.0), 1e-9);
  if (!gables) s.check(name + ": the height is no more than the distance to the boundary", std::max(h.above, 0.0), 1e-9);
  s.require(name + ": on each piece the height is its edge's plane, and no piece lies on a gable", h.off_plane < 1e-9 && !h.gable_piece,
            std::to_string(h.off_plane));
}

Rings moved(const Rings& rings, double turn, double factor, cg::Point2 shift) {
  Rings out = rings;
  for (auto& r : out)
    for (auto& p : r) p = {shift[0] + factor * (std::cos(turn) * p[0] - std::sin(turn) * p[1]), shift[1] + factor * (std::sin(turn) * p[0] + std::cos(turn) * p[1])};
  return out;
}

double extent(const Rings& rings) {
  double lx = 1e300, hx = -1e300, ly = 1e300, hy = -1e300;
  for (const auto& p : rings[0]) lx = std::min(lx, p[0]), hx = std::max(hx, p[0]), ly = std::min(ly, p[1]), hy = std::max(hy, p[1]);
  return std::max(hx - lx, hy - ly);
}

// The lines of a kind; and the one between two edges, if any.
std::vector<cg::RoofLine> of_kind(const cg::Roof& R, int kind) {
  std::vector<cg::RoofLine> out;
  for (const auto& l : R.lines)
    if (l.kind == kind) out.push_back(l);
  return out;
}
const cg::RoofLine* between(const cg::Roof& R, std::size_t e, std::size_t f) {
  for (const auto& l : R.lines)
    if ((l.left == e && l.right == f) || (l.left == f && l.right == e)) return &l;
  return nullptr;
}
double length(const cg::RoofLine& l) { return std::hypot(l.b[0] - l.a[0], l.b[1] - l.a[1]); }
double apart(cg::Point2 a, cg::Point2 b) { return std::hypot(a[0] - b[0], a[1] - b[1]); }

// A rectilinear polygon monotone in x: columns [x_i, x_{i+1}] × [lo_i, hi_i], neighbours overlapping. With whole numbers
// many events are simultaneous and some vertices are straight.
Ring columns(calx::random::Stream& g, bool whole) {
  const std::size_t n = 2 + g.below(5);
  std::vector<double> x{0}, lo, hi;
  for (std::size_t i = 0; i < n; i++) {
    x.push_back(x.back() + (whole ? 1.0 + double(g.below(3)) : g.uniform(0.5, 3)));
    for (;;) {
      const double l = whole ? double(g.below(5)) : g.uniform(0, 5), h = l + (whole ? 1.0 + double(g.below(5)) : g.uniform(0.8, 5));
      if (i > 0 && std::min(hi.back(), h) - std::max(lo.back(), l) < (whole ? 1.0 : 0.3)) continue;
      lo.push_back(l), hi.push_back(h);
      break;
    }
  }
  Ring raw;
  for (std::size_t i = 0; i < n; i++) raw.push_back({x[i], lo[i]}), raw.push_back({x[i + 1], lo[i]});
  for (std::size_t i = n; i-- > 0;) raw.push_back({x[i + 1], hi[i]}), raw.push_back({x[i], hi[i]});
  Ring ring;
  for (const auto& p : raw)
    if (ring.empty() || p != ring.back()) ring.push_back(p);
  while (ring.size() > 1 && ring.front() == ring.back()) ring.pop_back();
  return ring;
}

// The distance to the boundary in the gauge of the regular octagon of inradius 1, ‖v‖ = max_k v · n_k over the eight
// normals at multiples of 45°: over each edge the least of a maximum of eight linear functions, taken at the edge's ends
// and wherever two of them cross.
double octagonal(const Rings& rings, cg::Point2 p) {
  const double q = std::sqrt(0.5);
  const double n[8][2] = {{1, 0}, {q, q}, {0, 1}, {-q, q}, {-1, 0}, {-q, -q}, {0, -1}, {q, -q}};
  double d = std::numeric_limits<double>::infinity();
  for (const auto& r : rings)
    for (std::size_t e = 0; e < r.size(); e++) {
      const cg::Point2 a = r[e], b = r[(e + 1) % r.size()];
      double c[8], m[8];
      for (int k = 0; k < 8; k++) c[k] = (a[0] - p[0]) * n[k][0] + (a[1] - p[1]) * n[k][1], m[k] = (b[0] - a[0]) * n[k][0] + (b[1] - a[1]) * n[k][1];
      const auto f = [&](double t) {
        double v = -1e300;
        for (int k = 0; k < 8; k++) v = std::max(v, c[k] + t * m[k]);
        return v;
      };
      d = std::min({d, f(0), f(1)});
      for (int k = 0; k < 8; k++)
        for (int l = k + 1; l < 8; l++) {
          if (m[k] == m[l]) continue;
          const double t = (c[l] - c[k]) / (m[k] - m[l]);
          if (t > 0 && t < 1) d = std::min(d, f(t));
        }
    }
  return d;
}

// A rectilinear ring with each reflex corner cut at 45°, the cut filling the corner: its edges lie in the octagon's
// eight directions and every reflex corner turns by 45°, between normals that are neighbours on the octagon. The cut is
// the given share of the shorter edge at the corner, or the given length.
Ring chamfered(const Ring& r, double share = 0.3, double fixed = 0) {
  const std::size_t n = r.size();
  Ring out;
  for (std::size_t k = 0; k < n; k++) {
    const cg::Point2 a = r[(k + n - 1) % n], b = r[k], c = r[(k + 1) % n];
    const double lp = std::hypot(b[0] - a[0], b[1] - a[1]), ln = std::hypot(c[0] - b[0], c[1] - b[1]);
    if ((b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0]) >= 0) { out.push_back(b); continue; }
    const double cut = fixed > 0 ? fixed : share * std::min(lp, ln);
    out.push_back({b[0] - cut * (b[0] - a[0]) / lp, b[1] - cut * (b[1] - a[1]) / lp});
    out.push_back({b[0] + cut * (c[0] - b[0]) / ln, b[1] + cut * (c[1] - b[1]) / ln});
  }
  return out;
}

// A polyomino: the largest connected part of a random set of the cells of an N × N grid, as its boundary rings, the outer
// one first and counter-clockwise, the holes clockwise. None when two cells touch only at a corner (the rings would not be
// simple). The grid's lines are a unit apart, or unevenly spaced; the vertices where the boundary runs straight on are
// kept or dropped.
Rings polyomino(calx::random::Stream& g, int N, bool uneven, bool straight) {
  std::vector<std::vector<int>> c(std::size_t(N) + 2, std::vector<int>(std::size_t(N) + 2, 0)), id = c;
  const auto C = [&](int i, int j) -> int& { return c[std::size_t(i)][std::size_t(j)]; };
  const auto I = [&](int i, int j) -> int& { return id[std::size_t(i)][std::size_t(j)]; };
  for (int i = 1; i <= N; i++)
    for (int j = 1; j <= N; j++) C(i, j) = g.uniform() < 0.62;
  int best = 0, best_size = 0, next = 0;
  for (int i = 1; i <= N; i++)
    for (int j = 1; j <= N; j++) {
      if (!C(i, j) || I(i, j)) continue;
      next++;
      int size = 0;
      std::vector<std::array<int, 2>> stack{{i, j}};
      I(i, j) = next;
      while (!stack.empty()) {
        const auto at = stack.back();
        stack.pop_back();
        size++;
        const int da[4] = {1, -1, 0, 0}, db[4] = {0, 0, 1, -1};
        for (int k = 0; k < 4; k++)
          if (C(at[0] + da[k], at[1] + db[k]) && !I(at[0] + da[k], at[1] + db[k])) I(at[0] + da[k], at[1] + db[k]) = next, stack.push_back({at[0] + da[k], at[1] + db[k]});
      }
      if (size > best_size) best = next, best_size = size;
    }
  if (best_size < 3) return {};
  for (int i = 0; i < N + 2; i++)
    for (int j = 0; j < N + 2; j++) C(i, j) = I(i, j) == best;
  for (int i = 0; i <= N; i++)
    for (int j = 0; j <= N; j++)
      if ((C(i, j) && C(i + 1, j + 1) && !C(i + 1, j) && !C(i, j + 1)) || (!C(i, j) && !C(i + 1, j + 1) && C(i + 1, j) && C(i, j + 1))) return {};
  std::vector<double> x(std::size_t(N) + 3, 0), y = x;
  for (std::size_t i = 1; i < x.size(); i++) x[i] = x[i - 1] + (uneven ? g.uniform(0.4, 2.5) : 1.0), y[i] = y[i - 1] + (uneven ? g.uniform(0.4, 2.5) : 1.0);
  // The directed sides of the cells on the boundary, the cell on the left: from each grid corner at most one leaves.
  std::map<std::array<int, 2>, std::array<int, 2>> out;
  for (int i = 1; i <= N; i++)
    for (int j = 1; j <= N; j++) {
      if (!C(i, j)) continue;
      if (!C(i, j - 1)) out[{i, j}] = {i + 1, j};
      if (!C(i + 1, j)) out[{i + 1, j}] = {i + 1, j + 1};
      if (!C(i, j + 1)) out[{i + 1, j + 1}] = {i, j + 1};
      if (!C(i - 1, j)) out[{i, j + 1}] = {i, j};
    }
  Rings rings;
  while (!out.empty()) {
    Ring ring;
    std::array<int, 2> at = out.begin()->first;
    while (out.count(at)) {
      ring.push_back({x[std::size_t(at[0])], y[std::size_t(at[1])]});
      const auto to = out[at];
      out.erase(at);
      at = to;
    }
    if (!straight) {
      Ring bent;
      const std::size_t n = ring.size();
      for (std::size_t k = 0; k < n; k++) {
        const cg::Point2 a = ring[(k + n - 1) % n], b = ring[k], d = ring[(k + 1) % n];
        if ((b[0] - a[0]) * (d[1] - b[1]) - (b[1] - a[1]) * (d[0] - b[0]) != 0) bent.push_back(b);
      }
      ring = bent;
    }
    rings.push_back(ring);
  }
  std::sort(rings.begin(), rings.end(), [](const Ring& a, const Ring& b) { return cg::ring_area(a) > cg::ring_area(b); });
  return rings;
}

// A polygon star-shaped about the origin, its vertices at uneven angles and radii: in general position, many of them reflex.
Ring star(calx::random::Stream& g) {
  const std::size_t n = 7 + g.below(14);
  Ring ring;
  for (std::size_t k = 0; k < n; k++) {
    const double a = 2 * 3.141592653589793 * (double(k) + g.uniform(-0.3, 0.3)) / double(n), rad = g.uniform(1, 3);
    ring.push_back({rad * std::cos(a), rad * std::sin(a)});
  }
  return ring;
}

}  // namespace

int main() {
  Suite s;
  calx::random::Stream g(20261112, 26, 0, 0);
  const double r5 = std::sqrt(5.0), r13 = std::sqrt(13.0);

  // ---- 1. A rectangle 10 × 6, hipped ----
  const Rings rectangle{{{0, 0}, {10, 0}, {10, 6}, {0, 6}}};
  {
    const auto R = cg::roof(rectangle);
    const auto ridges = of_kind(R, cg::roof_ridge), hips = of_kind(R, cg::roof_hip);
    s.require("a rectangle 10 × 6: exact, no motorcycle, one ridge, four hips, no valley",
              R.exact && R.traces.empty() && ridges.size() == 1 && hips.size() == 4 && of_kind(R, cg::roof_valley).empty(),
              std::to_string(ridges.size()) + " ridges, " + std::to_string(hips.size()) + " hips; " + R.note);
    if (ridges.size() == 1) {
      const auto& l = ridges[0];
      s.check("... the ridge runs from (3, 3) to (7, 3): its length a − b", length(l) - 4, 1e-12);
      s.check("... at height b/2", std::fabs(l.za - 3) + std::fabs(l.zb - 3) + std::fabs(l.a[1] - 3) + std::fabs(l.b[1] - 3) + std::fabs(l.a[0] - 3) + std::fabs(l.b[0] - 7), 1e-12);
      s.require("... the lower side's face on its right, the upper side's on its left", l.left == 2 && l.right == 0);
    }
    s.check("... the long sides' faces are trapezia of (10 + 4)/2 · 3 = 21", std::fabs(R.area(0) - 21) + std::fabs(R.area(2) - 21), 1e-12);
    s.check("... the short sides' faces are triangles of 6²/4 = 9", std::fabs(R.area(1) - 9) + std::fabs(R.area(3) - 9), 1e-12);
    s.check("... the roof's top is 3", R.top() - 3, 1e-12);
    double worst = 0;
    for (const auto& p : samples(rectangle, g, 500, 0)) worst = std::max(worst, std::fabs(R.height(p) - std::min({p[0], p[1], 10 - p[0], 6 - p[1]})));
    s.check("... the height is the least distance to the four sides, at 500 points", worst, 1e-12);
    s.require("... and outside the polygon there is no height", std::isnan(R.height({11, 3})) && R.face({11, 3}) == cg::Roof::none && R.face({5, 1}) == 0);
    report(s, "a rectangle", hold(rectangle, R, g, 10));
  }

  // ---- 2. The rectangle with gables ----
  {
    const auto R = cg::roof(rectangle, {0, 1, 0, 1});
    const auto ridges = of_kind(R, cg::roof_ridge);
    s.require("gables on the short sides: both accepted, one ridge and no other line", R.exact && R.refused.empty() && R.edges[1].gable && R.edges[3].gable && R.lines.size() == 1 && ridges.size() == 1,
              std::to_string(R.lines.size()) + " lines; " + R.note);
    if (ridges.size() == 1) s.check("... the ridge from wall to wall: length 10 at height 3", std::fabs(length(ridges[0]) - 10) + std::fabs(ridges[0].za - 3) + std::fabs(ridges[0].zb - 3), 1e-12);
    s.check("... two faces of ab/2 = 30, none on the gables", std::fabs(R.area(0) - 30) + std::fabs(R.area(2) - 30) + R.area(1) + R.area(3), 1e-12);
    double worst = 0;
    for (const auto& p : samples(rectangle, g, 300, 0)) worst = std::max(worst, std::fabs(R.height(p) - std::min(p[1], 6 - p[1])));
    s.check("... the height is the distance to the nearer long side", worst, 1e-12);
    report(s, "gables on the short sides", hold(rectangle, R, g, 10), true);

    const auto one = cg::roof(rectangle, {0, 1, 0, 0});
    const auto r1 = of_kind(one, cg::roof_ridge);
    s.require("a gable on one short side: one ridge, two hips", one.exact && r1.size() == 1 && of_kind(one, cg::roof_hip).size() == 2);
    if (r1.size() == 1) s.check("... the ridge from (3, 3) to the gable: length 7", std::fabs(length(r1[0]) - 7) + std::fabs(std::max(r1[0].a[0], r1[0].b[0]) - 10), 1e-12);
    s.check("... the faces: 21 + 4.5 on each long side, 9 at the hipped end", std::fabs(one.area(0) - 25.5) + std::fabs(one.area(2) - 25.5) + std::fabs(one.area(3) - 9) + one.area(1), 1e-12);

    const auto shed = cg::roof(rectangle, {0, 1, 1, 1});
    s.require("gables on three sides: one plane, no line", shed.exact && shed.lines.empty() && shed.refused.empty());
    s.check("... rising from the fourth side to 6 at the opposite wall", std::fabs(shed.area(0) - 60) + std::fabs(shed.top() - 6) + std::fabs(shed.height({4, 2.5}) - 2.5), 1e-12);
  }

  // ---- 3. A convex hexagon ----
  {
    const Rings hexagon{{{0, 0}, {5, -1}, {9, 2}, {8, 6}, {3, 7}, {-1, 4}}};
    const auto R = cg::roof(hexagon);
    double worst = 0;
    for (const auto& p : samples(hexagon, g, 2000, 0)) {
      double least = 1e300;
      for (std::size_t e = 0; e < 6; e++) least = std::min(least, R.plane(e, p));
      worst = std::max(worst, std::fabs(R.height(p) - least));
    }
    s.require("a convex hexagon: exact, no motorcycle, no valley", R.exact && R.traces.empty() && of_kind(R, cg::roof_valley).empty());
    s.check("... the height is the least distance to the edges' lines, at 2000 points", worst, 1e-12);
    report(s, "a convex hexagon", hold(hexagon, R, g, 10));
  }

  // ---- 4. An L ----
  const Rings ell{{{0, 0}, {6, 0}, {6, 4}, {3, 4}, {3, 7}, {0, 7}}};
  {
    const auto R = cg::roof(ell);
    s.require("an L: exact, one motorcycle from (3, 4) to the wall at (0, 1)",
              R.exact && R.traces.size() == 1 && apart(R.traces[0].from, {3, 4}) < 1e-12 && apart(R.traces[0].to, {0, 1}) < 1e-12 && R.traces[0].before == 2 && R.traces[0].after == 3,
              R.note);
    s.check("... its speed √2", R.traces.empty() ? 1 : R.traces[0].speed - std::sqrt(2.0), 1e-12);
    const auto valleys = of_kind(R, cg::roof_valley), ridges = of_kind(R, cg::roof_ridge);
    s.require("... one valley, two ridges, six hips", valleys.size() == 1 && ridges.size() == 2 && of_kind(R, cg::roof_hip).size() == 6,
              std::to_string(valleys.size()) + ", " + std::to_string(ridges.size()) + ", " + std::to_string(of_kind(R, cg::roof_hip).size()));
    if (valleys.size() == 1) {
      const auto& v = valleys[0];
      s.check("... the valley from (3, 4) at 0 along the bisector to (1.5, 2.5) at 1.5", apart(v.a, {3, 4}) + apart(v.b, {1.5, 2.5}) + std::fabs(v.za) + std::fabs(v.zb - 1.5), 1e-12);
      s.require("... the wide wing's face on its left, the narrow wing's on its right", v.left == 2 && v.right == 3);
    }
    const auto* wide = between(R, 0, 2);
    const auto* narrow = between(R, 3, 5);
    s.require("... a ridge in each wing", wide && narrow && wide->kind == cg::roof_ridge && narrow->kind == cg::roof_ridge);
    if (wide && narrow) {
      s.check("... the wide wing's from (2, 2) to (4, 2) at half its width, 2", apart(wide->a, {2, 2}) + apart(wide->b, {4, 2}) + std::fabs(wide->za - 2) + std::fabs(wide->zb - 2), 1e-12);
      s.check("... the narrow wing's from (1.5, 2.5) to (1.5, 5.5) at half its width, 1.5", apart(narrow->a, {1.5, 2.5}) + apart(narrow->b, {1.5, 5.5}) + std::fabs(narrow->za - 1.5) + std::fabs(narrow->zb - 1.5), 1e-12);
    }
    const double areas[6] = {8, 4, 5.75, 4.5, 2.25, 8.5};
    double off = 0;
    for (std::size_t e = 0; e < 6; e++) off += std::fabs(R.area(e) - areas[e]);
    s.check("... the faces' areas 8, 4, 5.75, 4.5, 2.25 and 8.5, by hand", off, 1e-12);
    double worst = 0;
    for (int i = 1; i <= 5; i++)
      for (int j = 1; j <= 5; j++) worst = std::max(worst, std::fabs(R.height({3 - 0.25 * i, 4 - 0.25 * j}) - 0.25 * std::max(i, j)));
    s.check("... diagonally from the corner the height is the greater of the two distances", worst, 1e-12);
    report(s, "an L", hold(ell, R, g, 7, &ell));
  }

  // ---- 5. A T and a plus ----
  const Rings tee{{{-1.5, -6}, {1.5, -6}, {1.5, 0}, {5, 0}, {5, 4}, {-5, 4}, {-5, 0}, {-1.5, 0}}};
  {
    const auto R = cg::roof(tee);
    s.require("a T: exact, two motorcycles meeting at (0, 1.5) at the instant 1.5",
              R.exact && R.traces.size() == 3 && apart(R.traces[0].to, {0, 1.5}) < 1e-12 && apart(R.traces[1].to, {0, 1.5}) < 1e-12, R.note + " " + std::to_string(R.traces.size()));
    // Their traces leave a slice of 270° above; the two outer edges are collinear, so no wavefront vertex is reflex there, and
    // by Huber and Held's case (b) one of the two is continued across the bar, to (±2.5, 4). No valley follows it.
    if (R.traces.size() == 3) {
      const auto& t = R.traces[2];
      const bool first = t.before == R.traces[0].before && t.after == R.traces[0].after, second = t.before == R.traces[1].before && t.after == R.traces[1].after;
      s.require("... one of them is continued from there with its own two edges, to the bar's upper side",
                (first || second) && apart(t.from, {0, 1.5}) < 1e-12 && std::fabs(t.start - 1.5) < 1e-12 && std::fabs(std::fabs(t.to[0]) - 2.5) < 1e-12 && std::fabs(t.to[1] - 4) < 1e-12);
    }
    const auto* stem = between(R, 1, 7);
    s.require("... the stem's ridge", stem && stem->kind == cg::roof_ridge);
    if (stem) s.check("... runs from (0, −4.5) into the bar to (0, 1.5), at half the stem's width", apart(stem->a, {0, -4.5}) + apart(stem->b, {0, 1.5}) + std::fabs(stem->za - 1.5) + std::fabs(stem->zb - 1.5), 1e-12);
    s.require("... no line between the bar's two collinear lower edges; two valleys", !between(R, 2, 6) && of_kind(R, cg::roof_valley).size() == 2);
    const auto *right = between(R, 1, 2), *left = between(R, 6, 7);
    s.require("... the valleys", right && left && right->kind == cg::roof_valley && left->kind == cg::roof_valley);
    if (right && left) s.check("... from the two corners to (0, 1.5)", apart(right->a, {1.5, 0}) + apart(right->b, {0, 1.5}) + apart(left->a, {-1.5, 0}) + apart(left->b, {0, 1.5}), 1e-12);
    double ridge = 0;
    for (const auto& l : of_kind(R, cg::roof_ridge))
      if (std::fabs(l.za - 2) < 1e-12) ridge += length(l);
    s.check("... the bar's ridge at 2, from (−3, 2) to (3, 2)", ridge - 6, 1e-12);
    const std::array<std::array<double, 3>, 9> by_hand{{{0, 1, 1.5}, {0, 1.5, 1.5}, {0, 1.9, 1.9}, {0, 2, 2}, {3, 1, 1}, {0, -3, 1.5}, {1, -2, 0.5}, {1, 0.5, 0.5}, {-0.5, 1.2, 1.2}}};
    double worst = 0;
    for (const auto& q : by_hand) worst = std::max(worst, std::fabs(R.height({q[0], q[1]}) - q[2]));
    s.check("... the heights at nine points worked by hand", worst, 1e-12);
    report(s, "a T", hold(tee, R, g, 10, &tee));
  }
  const Rings plus{{{-1, -4}, {1, -4}, {1, -1}, {4, -1}, {4, 1}, {1, 1}, {1, 4}, {-1, 4}, {-1, 1}, {-4, 1}, {-4, -1}, {-1, -1}}};
  {
    const auto R = cg::roof(plus);
    bool centre = R.traces.size() == 4;
    for (const auto& t : R.traces) centre = centre && apart(t.to, {0, 0}) < 1e-12;
    s.require("a plus: exact, four motorcycles meeting at the centre, their traces leaving four quarter-turns, none launched; four valleys", R.exact && centre && of_kind(R, cg::roof_valley).size() == 4, R.note);
    s.check("... the top is 1, at the centre and along the arms' ridges; at (0.5, 0.25) the height is 0.75",
            std::fabs(R.top() - 1) + std::fabs(R.height({0, 0}) - 1) + std::fabs(R.height({0, 2.5}) - 1) + std::fabs(R.height({0.5, 0.25}) - 0.75), 1e-12);
    report(s, "a plus", hold(plus, R, g, 8, &plus));
  }

  // ---- 6. A V cut into a rectangle ----
  {
    const Rings notch{{{0, 0}, {4, 0}, {5, 2}, {6, 0}, {10, 0}, {10, 6}, {0, 6}}};
    const auto R = cg::roof(notch);
    s.require("a V cut to (5, 2): exact, one motorcycle straight up to the upper side at (5, 6)",
              R.exact && R.traces.size() == 1 && apart(R.traces[0].from, {5, 2}) < 1e-12 && apart(R.traces[0].to, {5, 6}) < 1e-12, R.note);
    s.check("... at speed √5", R.traces.empty() ? 1 : R.traces[0].speed - r5, 1e-12);
    const auto* v = between(R, 1, 2);
    s.require("... a valley between the notch's two edges", v && v->kind == cg::roof_valley && of_kind(R, cg::roof_valley).size() == 1);
    if (v) s.check("... ending where it meets the upper side's wavefront, (5, 7 − √5) at √5 − 1", apart(v->a, {5, 2}) + apart(v->b, {5, 7 - r5}) + std::fabs(v->za) + std::fabs(v->zb - (r5 - 1)), 1e-12);
    const auto *hl = between(R, 1, 5), *hr = between(R, 2, 5);
    s.require("... beyond it a hip on each side parts the upper side's face from the notch's", hl && hr && hl->kind == cg::roof_hip && hr->kind == cg::roof_hip);
    // By hand: (4.5, 4.5) is above the hip (at x = 4.5 it passes y = (6√5 + 1)/(1 + √5) = 4.455), on the upper side's face, 1.5;
    // (4.5, 4.4) is below it, on the notch's left edge's plane, (−2(x − 4) + y)/√5 = 3.4/√5; (5, 4) is on the valley, 2/√5.
    const std::array<std::array<double, 3>, 9> by_hand{{{4.5, 4.5, 1.5}, {4.5, 4.4, 3.4 / r5}, {5.5, 4.5, 1.5}, {5.5, 4.4, 3.4 / r5}, {5, 4, 2 / r5}, {5, 5.5, 0.5}, {2, 1, 1}, {4.2, 1.5, 1.1 / r5}, {5.8, 1.5, 1.1 / r5}}};
    double worst = 0;
    for (const auto& q : by_hand) worst = std::max(worst, std::fabs(R.height({q[0], q[1]}) - q[2]));
    s.check("... the heights at nine points worked by hand, on both sides", worst, 1e-12);
    report(s, "a V cut", hold(notch, R, g, 10));
  }

  // ---- 7. Two slits leaning together: a motorcycle launched where two meet ----
  {
    const Rings slits{{{-10, 0}, {-5, 0}, {-1, 6}, {-4, 0}, {4, 0}, {1, 6}, {5, 0}, {10, 0}, {10, 20}, {-10, 20}}};
    const auto R = cg::roof(slits);
    // X = (0, y): at one distance t0 from the left slit's two edges, (2y − 15)/√13 = (8 − y)/√5.
    const double y = (8 / r5 + 15 / r13) / (2 / r13 + 1 / r5), t0 = (8 - y) / r5;
    // From X the vertex between the two outer edges, normals (∓3, 2)/√13, rises at √13/2 until y + (√13/2)(t − t0) = 20 − t.
    const double t1 = (20 - y + r13 / 2 * t0) / (1 + r13 / 2);
    s.require("two slits: exact, their two motorcycles and a third launched", R.exact && R.traces.size() == 3, R.note + " " + std::to_string(R.traces.size()));
    if (R.traces.size() == 3) {
      const auto& t = R.traces[2];
      s.check("... the two meet at X on the axis, at one instant", apart(R.traces[0].to, {0, y}) + apart(R.traces[1].to, {0, y}), 1e-11);
      s.require("... the third between the two outer edges", t.before == 1 && t.after == 5);
      s.check("... from X at that instant, at speed √13/2, to the upper side", apart(t.from, {0, y}) + std::fabs(t.start - t0) + std::fabs(t.speed - r13 / 2) + apart(t.to, {0, 20}), 1e-11);
    }
    const auto* v = between(R, 1, 5);
    s.require("... a valley between the two outer edges", v && v->kind == cg::roof_valley);
    if (v) s.check("... from X to where it meets the upper side's wavefront", apart(v->a, {0, y}) + apart(v->b, {0, 20 - t1}) + std::fabs(v->za - t0) + std::fabs(v->zb - t1), 1e-11);
    // By hand: above X the roof is the greater of the two outer planes, (2y ∓ 3x − 15)/√13; between the slits, below X, the lower
    // of the two inner planes, (8 − y ∓ 2x)/√5, and the lower side's.
    const std::array<std::array<double, 3>, 6> by_hand{{{0, 12, 9 / r13}, {-0.5, 12, 10.5 / r13}, {0.5, 12, 10.5 / r13}, {0, 3, r5}, {0.5, 3, 4 / r5}, {0, 1, 1}}};
    double worst = 0;
    for (const auto& q : by_hand) worst = std::max(worst, std::fabs(R.height({q[0], q[1]}) - q[2]));
    s.check("... the heights at six points worked by hand, above and below X", worst, 1e-11);
    report(s, "two slits", hold(slits, R, g, 20));
  }

  // ---- 8. Rectilinear polygons against the L∞ distance, as given and turned ----
  {
    const std::vector<std::pair<std::string, Rings>> shapes{
        {"a U", {{{0, 0}, {7, 0}, {7, 6}, {5, 6}, {5, 2}, {2, 2}, {2, 6}, {0, 6}}}},
        {"an H", {{{0, 0}, {2, 0}, {2, 3}, {5, 3}, {5, 0}, {7, 0}, {7, 8}, {5, 8}, {5, 5}, {2, 5}, {2, 8}, {0, 8}}}},
        {"a Z of two squares", {{{0, 0}, {2, 0}, {2, 1}, {3, 1}, {3, 3}, {1, 3}, {1, 2}, {0, 2}}}},
        {"a staircase", {{{0, 0}, {8, 0}, {8, 2}, {6, 2}, {6, 4}, {4, 4}, {4, 6}, {2, 6}, {2, 8}, {0, 8}}}},
        {"a spiral", {{{0, 0}, {10, 0}, {10, 10}, {2, 10}, {2, 4}, {6, 4}, {6, 6}, {4, 6}, {4, 8}, {8, 8}, {8, 2}, {0, 2}}}},
        {"a comb", {{{0, 0}, {6, 0}, {6, 2}, {2, 2}, {2, 4}, {4, 4}, {4, 6}, {2, 6}, {2, 8}, {6, 8}, {6, 10}, {0, 10}}}},
        {"a frame with two courtyards", {{{0, 0}, {12, 0}, {12, 8}, {0, 8}}, {{2, 2}, {2, 6}, {5, 6}, {5, 2}}, {{7, 3}, {7, 5}, {10, 5}, {10, 3}}}},
        {"a rectangle with straight vertices", {{{0, 0}, {3, 0}, {7, 0}, {10, 0}, {10, 6}, {4, 6}, {0, 6}, {0, 2}}}},
    };
    for (const auto& [name, rings] : shapes) {
      const double size = extent(rings);
      const auto R = cg::roof(rings);
      auto h = hold(rings, R, g, size, &rings);
      const double turn = g.uniform(0.1, 1.4), factor = g.uniform(0.3, 30);
      const cg::Point2 shift{g.uniform(-50, 50), g.uniform(-50, 50)};
      const auto turned = moved(rings, turn, factor, shift);
      const auto T = cg::roof(turned);
      h.take(hold(turned, T, g, size * factor, &rings, turn, factor, shift));
      s.require(name + ": exact, as given and turned", R.exact && T.exact, R.note + T.note);
      s.check(name + ": the height is the L∞ distance to the boundary", h.metric, 1e-9);
      report(s, name, h);
    }
    Held all;
    bool exact = true;
    std::size_t edges = 0, motorcycles = 0, pieces = 0;
    std::string notes;
    for (int k = 0; k < 80; k++) {
      const Rings rings{columns(g, k % 2 == 0)};
      const double size = extent(rings);
      const auto R = cg::roof(rings);
      all.take(hold(rings, R, g, size, &rings));
      const double turn = g.uniform(0, 6.28), factor = g.uniform(0.3, 30);
      const cg::Point2 shift{g.uniform(-50, 50), g.uniform(-50, 50)};
      const auto turned = moved(rings, turn, factor, shift);
      const auto T = cg::roof(turned);
      all.take(hold(turned, T, g, size * factor, &rings, turn, factor, shift));
      exact = exact && R.exact && T.exact;
      if (!R.exact || !T.exact) notes += R.note + T.note + " ";
      edges += R.edges.size(), motorcycles += R.traces.size(), pieces += R.pieces.size();
    }
    s.require("80 random rectilinear polygons, half on whole numbers, each also turned and scaled: all exact", exact,
              std::to_string(edges) + " edges, " + std::to_string(motorcycles) + " motorcycles, " + std::to_string(pieces) + " pieces " + notes);
    s.check("... the height is the L∞ distance to the boundary, at 300 points of each", all.metric, 1e-9);
    report(s, "... on all of them", all);

    // The same polygons with gables asked for on random edges: those accepted are between convex corners and on the hull.
    Held gabled;
    bool lawful = true, said = true;
    std::size_t accepted = 0, refused = 0, flagged = 0;
    for (int k = 0; k < 40; k++) {
      const Rings rings{columns(g, k % 2 == 0)};
      const std::size_t n = rings[0].size();
      std::vector<char> mark(n, 0);
      for (auto& m : mark) m = g.below(3) == 0;
      const auto R = cg::roof(rings, mark);
      for (std::size_t e = 0; e < n; e++) {
        const bool was_refused = std::find(R.refused.begin(), R.refused.end(), e) != R.refused.end();
        said = said && (mark[e] ? R.edges[e].gable != was_refused : !R.edges[e].gable && !was_refused);
        if (!R.edges[e].gable) { refused += was_refused; continue; }
        accepted++;
        // Each of its corners is convex, or straight with the collinear edge beyond it a gable too (one wall).
        const cg::Point2 a = rings[0][(e + n - 1) % n], b = rings[0][e], c = rings[0][(e + 1) % n], d = rings[0][(e + 2) % n];
        const double first = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0]), last = (c[0] - b[0]) * (d[1] - c[1]) - (c[1] - b[1]) * (d[0] - c[0]);
        lawful = lawful && (first > 0 || (first == 0 && R.edges[(e + n - 1) % n].gable)) && (last > 0 || (last == 0 && R.edges[(e + 1) % n].gable));
        for (const auto& p : rings[0]) lawful = lawful && R.plane(e, p) >= -1e-9;
      }
      if (!R.exact) { flagged++; continue; }
      gabled.take(hold(rings, R, g, extent(rings)));
    }
    s.require("gables asked for on random edges of 40 such polygons: each is accepted or listed as refused", said);
    s.require("... those accepted stand between convex corners and on the hull", lawful && accepted > 0 && refused > 0,
              std::to_string(accepted) + " accepted, " + std::to_string(refused) + " refused, " + std::to_string(flagged) + " roofs flagged");
    report(s, "... the roofs not flagged", gabled, true);
  }

  // ---- 8a. Polyominoes, with holes ----
  {
    Held all, cut;
    bool exact = true;
    std::size_t made = 0, holes = 0, motorcycles = 0, octilinear = 0;
    double corners = 0;
    for (int k = 0; made < 150 && k < 5000; k++) {
      const Rings rings = polyomino(g, 3 + int(g.below(5)), k % 2 == 1, k % 4 < 2);
      if (rings.empty()) continue;
      made++, holes += rings.size() - 1;
      const double size = extent(rings);
      const auto R = cg::roof(rings);
      exact = exact && R.exact;
      motorcycles += R.traces.size();
      all.take(hold(rings, R, g, size, &rings));
      // At the pieces' corners, where the creases meet, too.
      for (const auto& piece : R.pieces)
        for (const auto& p : piece.ring) corners = std::max(corners, std::fabs(R.plane(piece.edge, p) - chebyshev(rings, p)) / size);
      // The same on a unit grid with its reflex corners cut at 45°, by 0.1 to 0.45 of a cell: against the octagon's gauge.
      if (k % 2 == 1) continue;
      Rings octo = rings;
      for (auto& r : octo) r = chamfered(r, 0, k % 4 == 0 ? 0.25 : g.uniform(0.1, 0.45));
      const auto O = cg::roof(octo);
      exact = exact && O.exact;
      motorcycles += O.traces.size();
      octilinear++, cut.take(hold(octo, O, g, size, &octo, 0, 1, {0, 0}, octagonal));
      for (const auto& piece : O.pieces)
        for (const auto& p : piece.ring) cut.metric = std::max(cut.metric, std::fabs(O.plane(piece.edge, p) - octagonal(octo, p)) / size);
    }
    s.require("150 random polyominoes on grids of up to 7 × 7 cells, even and uneven, half of them with their reflex corners cut at 45°: all exact",
              exact && made == 150 && holes > 5 && octilinear > 50, std::to_string(holes) + " holes, " + std::to_string(octilinear) + " with corners cut, " + std::to_string(motorcycles) + " motorcycles");
    s.check("... the height is the L∞ distance to the boundary, at 300 points of each and at every piece's corners", std::max(all.metric, corners), 1e-9);
    report(s, "... on all of them", all);
    s.check("... with the corners cut, it is the distance in the octagon's gauge, at 300 points and at every piece's corners", cut.metric, 1e-9);
    report(s, "... on those", cut);
  }

  // ---- 8b. Octilinear polygons against the octagonal distance; polygons in general position ----
  {
    // The argument for L∞ holds for any gauge K whose facets' normals are the edges' and at whose reflex corners the two
    // normals are neighbours on K: there the erosion by tK keeps the corner sharp, as the mitre does. Rectilinear polygons
    // with their reflex corners cut at 45° are such polygons for the regular octagon: motorcycles at 1/cos 22.5° in sixteen
    // directions, crossing one another's traces in general position.
    Held all;
    bool exact = true;
    std::size_t motorcycles = 0;
    std::string notes;
    for (int k = 0; k < 40; k++) {
      const Rings rings{chamfered(columns(g, false))};
      const double size = extent(rings);
      const auto R = cg::roof(rings);
      all.take(hold(rings, R, g, size, &rings, 0, 1, {0, 0}, octagonal));
      const double turn = g.uniform(0, 6.28), factor = g.uniform(0.3, 30);
      const cg::Point2 shift{g.uniform(-50, 50), g.uniform(-50, 50)};
      const auto turned = moved(rings, turn, factor, shift);
      const auto T = cg::roof(turned);
      all.take(hold(turned, T, g, size * factor, &rings, turn, factor, shift, octagonal));
      exact = exact && R.exact && T.exact;
      if (!R.exact || !T.exact) notes += R.note + T.note + " ";
      motorcycles += R.traces.size();
    }
    s.require("40 random octilinear polygons, their reflex corners turning 45°, each also turned and scaled: all exact", exact, std::to_string(motorcycles) + " motorcycles " + notes);
    s.check("... the height is the distance to the boundary in the octagon's gauge, at 300 points of each", all.metric, 1e-9);
    report(s, "... on all of them", all);

    Held stars;
    bool sound = true;
    double level = 0;
    std::size_t reflex = 0, offsets = 0;
    std::string said;
    for (int k = 0; k < 40; k++) {
      const Rings rings{star(g)};
      const auto R = cg::roof(rings);
      sound = sound && R.exact;
      if (!R.exact) said += R.note + " ";
      reflex += R.traces.size();
      stars.take(hold(rings, R, g, extent(rings)));
      // Near the boundary, before any event, the level curve at t is the mitred offset (planar.hpp's inset, kept only where exact).
      const double t = 0.02;
      const auto in = cg::inset(rings[0], std::vector<double>(rings[0].size(), t));
      if (in.size() != rings[0].size()) continue;
      offsets++;
      for (std::size_t i = 0; i < in.size(); i++) {
        const cg::Point2 a = in[i], b = in[(i + 1) % in.size()];
        level = std::max({level, std::fabs(R.height(a) - t), std::fabs(R.height({(a[0] + b[0]) / 2, (a[1] + b[1]) / 2}) - t)});
      }
    }
    s.require("40 random star-shaped polygons in general position: no roof flagged", sound && reflex > 100, std::to_string(reflex) + " motorcycles " + said);
    s.check("... on the mitred offset at 0.02, where inset keeps it, the height is 0.02", offsets > 5 ? level : 1, 1e-9);
    report(s, "... on all of them", stars);

    // Stars with a mirror: a motorcycle that reaches the axis meets its image there at one instant, and where the two outer
    // edges make a reflex vertex one is launched between them. No truth is known for these; the roof must be the mirror's own
    // and nowhere broken.
    Held mirrored;
    bool whole = true;
    double lopsided = 0;
    std::size_t launched = 0;
    for (int k = 0; k < 60; k++) {
      const std::size_t n = 3 + g.below(7);
      Ring right;
      for (std::size_t i = 0; i < n; i++) {
        const double a = -1.5707963267948966 + 3.141592653589793 * (double(i) + 0.5 + g.uniform(-0.3, 0.3)) / double(n), rad = g.uniform(1, 3);
        right.push_back({rad * std::cos(a), rad * std::sin(a)});
      }
      Ring ring;
      if (k % 2) ring.push_back({0, -g.uniform(1, 3)});
      for (const auto& p : right) ring.push_back(p);
      if (k % 2) ring.push_back({0, g.uniform(1, 3)});
      for (std::size_t i = n; i-- > 0;) ring.push_back({-right[i][0], right[i][1]});
      const Rings rings{ring};
      const auto R = cg::roof(rings);
      whole = whole && R.exact;
      for (const auto& t : R.traces) {  // those launched between two outer edges (case a), not the continuations (case b)
        bool continued = false;
        for (const auto& o : R.traces) continued = continued || (&o != &t && o.before == t.before && o.after == t.after);
        launched += t.start > 1e-9 && !continued;
      }
      mirrored.take(hold(rings, R, g, extent(rings)));
      for (const auto& p : samples(rings, g, 100, 1e-3)) lopsided = std::max(lopsided, std::fabs(R.height(p) - R.height({-p[0], p[1]})));
    }
    s.require("60 random stars with a mirror: motorcycles launched between the outer edges where two meet on the axis, no roof flagged", whole && launched >= 5, std::to_string(launched) + " launched");
    s.check("... the height is the mirror's own", lopsided, 1e-9);
    report(s, "... on all of them", mirrored);
  }

  // ---- 9. Gables refused ----
  {
    const auto R = cg::roof(ell, {0, 1, 1, 0, 1, 0});
    s.require("an L: a gable at a reflex corner is refused, those at the wings' ends accepted", R.refused == std::vector<std::size_t>{2} && R.edges[1].gable && R.edges[4].gable && !R.edges[2].gable && R.exact, R.note);
    const auto* narrow = between(R, 3, 5);
    const auto* wide = between(R, 0, 2);
    s.require("... both ridges run to their gables", narrow && wide && narrow->kind == cg::roof_ridge && wide->kind == cg::roof_ridge);
    if (narrow && wide) s.check("... to (1.5, 7) and to (6, 2)", apart(narrow->b, {1.5, 7}) + apart(wide->b, {6, 2}), 1e-12);
    s.check("... the gabled edges have no face", R.area(1) + R.area(4), 1e-12);
    report(s, "an L with gabled ends", hold(ell, R, g, 7), true);

    const Rings comb{{{0, 0}, {6, 0}, {6, 2}, {2, 2}, {2, 4}, {4, 4}, {4, 6}, {2, 6}, {2, 8}, {6, 8}, {6, 10}, {0, 10}}};
    const auto C = cg::roof(comb, {0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0});
    s.require("a comb: a gable on the short tooth's end, between convex corners but off the hull, is refused; one on a long tooth's accepted",
              C.refused == std::vector<std::size_t>{5} && C.edges[1].gable && !C.edges[5].gable);
    // A gable wall drawn in two collinear parts is one wall when both are marked, and refused when only one is.
    const Rings parted{{{0, 0}, {10, 0}, {10, 2}, {10, 6}, {0, 6}}};
    const auto W = cg::roof(parted, {0, 1, 1, 0, 0});
    const auto H = cg::roof(parted, {0, 1, 0, 0, 0});
    s.require("a gable wall in two collinear parts: accepted when both are marked, refused when one is", W.exact && W.refused.empty() && W.edges[1].gable && W.edges[2].gable && H.refused == std::vector<std::size_t>{1} && H.exact);
    s.check("... its ridge runs to the wall, as an undivided wall's: length 7; the half-marked one is hipped, 4",
            std::fabs((of_kind(W, cg::roof_ridge).size() == 1 ? length(of_kind(W, cg::roof_ridge)[0]) : 0) - 7) + std::fabs((of_kind(H, cg::roof_ridge).size() == 1 ? length(of_kind(H, cg::roof_ridge)[0]) : 0) - 4), 1e-12);
    const Rings triangle{{{0, 0}, {4, 0}, {0, 3}}};
    const auto T = cg::roof(triangle, {1, 1, 1});
    s.require("every edge of a ring marked: none accepted, and the roof says so", T.refused.size() == 3 && T.exact && !T.note.empty() && !T.edges[0].gable && T.pieces.size() == 3, T.note);
    s.check("... the roof is then the hipped one: its top the inradius, 1", T.top() - 1, 1e-12);
    // A gable on the hypotenuse of the 3–4–5 triangle: the two legs' planes run to it, z = min(x, y), meeting along x = y
    // from the right angle to the hypotenuse at (12/7, 12/7).
    const auto G = cg::roof(triangle, {0, 1, 0});
    const auto hips = of_kind(G, cg::roof_hip);
    s.require("a gable on the hypotenuse of a right triangle: accepted, one hip and no other line", G.exact && G.refused.empty() && G.edges[1].gable && G.lines.size() == 1 && hips.size() == 1);
    if (hips.size() == 1) s.check("... the hip from the right angle to (12/7, 12/7) on the gable", apart(hips[0].a, {0, 0}) + apart(hips[0].b, {12.0 / 7, 12.0 / 7}) + std::fabs(hips[0].zb - 12.0 / 7), 1e-12);
    s.check("... two faces of 24/7 and 18/7; the top 12/7", std::fabs(G.area(0) - 24.0 / 7) + std::fabs(G.area(2) - 18.0 / 7) + G.area(1) + std::fabs(G.top() - 12.0 / 7) + std::fabs(G.height({1, 0.5}) - 0.5), 1e-12);
    bool threw = false, threw_marks = false;
    try { cg::roof({{{0, 0}, {0, 3}, {4, 0}}}); } catch (const std::invalid_argument&) { threw = true; }
    try { cg::roof(triangle, {1, 0}); } catch (const std::invalid_argument&) { threw_marks = true; }
    s.require("a clockwise outer ring, and marks that are not one for each edge, are refused", threw && threw_marks);
  }

  // ---- 10. A courtyard ----
  {
    const Rings court{{{0, 0}, {10, 0}, {10, 10}, {0, 10}}, {{3, 3}, {3, 7}, {7, 7}, {7, 3}}};
    const auto R = cg::roof(court);
    const auto ridges = of_kind(R, cg::roof_ridge);
    bool corners = R.traces.size() == 4;
    for (const auto& t : R.traces) corners = corners && std::fabs(std::fabs(t.from[0] - 5) - 2) < 1e-12 && std::fabs(std::fabs(t.to[0] - 5) - 5) < 1e-12 && std::fabs(std::fabs(t.to[1] - 5) - 5) < 1e-12;
    s.require("a square with a square courtyard: exact; four motorcycles from the courtyard's corners to the square's", R.exact && corners, R.note);
    double worst = ridges.size() == 4 ? 0 : 1;
    for (const auto& l : ridges) worst = std::max({worst, std::fabs(length(l) - 7), std::fabs(l.za - 1.5), std::fabs(l.zb - 1.5)});
    s.check("... four ridges of length 7 at half the gap, 1.5", worst, 1e-12);
    s.require("... four valleys from the courtyard's corners and four hips from the square's", of_kind(R, cg::roof_valley).size() == 4 && of_kind(R, cg::roof_hip).size() == 4);
    double off = std::fabs(R.top() - 1.5);
    for (std::size_t e = 0; e < 8; e++) off += std::fabs(R.area(e) - (e < 4 ? 12.75 : 8.25));
    s.check("... the outer faces (10 + 7)/2 · 1.5 = 12.75 and the inner (4 + 7)/2 · 1.5 = 8.25; the top 1.5", off, 1e-12);
    report(s, "a courtyard", hold(court, R, g, 10, &court));
  }
  return s.done();
}
