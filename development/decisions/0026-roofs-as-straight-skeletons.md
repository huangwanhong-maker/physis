# 0026. Roofs as Straight Skeletons: the Lower Envelope of Slabs over the Motorcycle Graph

- **Status:** Accepted, provisionally (2026-11-12).
- **Decided by:** Claude, for the infrastructure's ADR 0097 (the shell of a drawn building), whose architecture domain needs hip and gable roofs over a plan drawn by hand.

## 1. Context

A roof of equal slope over a polygon is its straight skeleton read as a height. The polygon's edges move inward at unit speed, each parallel to itself, consecutive ones meeting at mitred corners; the roof is $z(p)$, the time at which this wavefront reaches $p$ (Aichholzer, Alberts, Aurenhammer and Gärtner 1995). Its faces are planes of slope 1, one over each edge, and its creases project onto the skeleton: ridges, hips and valleys. This is plane geometry that names no object in nature, so it belongs here and not in the architecture domain. Decision 0025 had left it unwritten: `inset` falls back to a conservative clipping where an edge vanishes.

The usual construction simulates the wavefront, event by event: an edge shrinks to nothing, a reflex vertex splits an opposite edge. The plans of houses are the worst case for it. They are rectilinear and symmetric, so most of their events are simultaneous: a T's two valleys meet at one point at one instant, a plus's four. An event simulation must then decide the order of events that have none, and its errors are topological, not small.

## 2. Decision

`computational_geometry` gains `roof.hpp`: `roof(rings, gable)` returns a `Roof`, computed as **the lower envelope of slabs over the motorcycle graph**. Eppstein and Erickson (1999) showed the roof to be a lower envelope of slabs bounded by its valleys; Cheng and Vigneron (2007) put the motorcycle graph in the valleys' place, for polygons in general position; Huber and Held (2011, 2012) extended both to any position. No event of the wavefront is simulated. The numbers below are those of Huber and Held (2012).

### 2.1 The Construction

Rings are given with the interior on the left of every edge: the outer one counter-clockwise, holes clockwise. Edges are numbered ring by ring. The plane of an edge $e$ is $h_e(p)$, the signed distance of $p$ from $e$'s line, positive inside.

- **The motorcycle graph** (§3.2). Each reflex vertex launches a motorcycle at time 0 with the velocity $u$ of its wavefront vertex, the solution of $u \cdot n_1 = u \cdot n_2 = 1$ for the inward normals of its two edges: $u = (n_1 + n_2)/(1 + n_1 \cdot n_2)$. A motorcycle stops where it reaches the trace another has already left, or the boundary. The events are the crossings of pairs of rays, taken in order of time.
- **Simultaneous meetings** (§3.2, item 2). Motorcycles that reach one point at one instant all stop. Their traces cut a disc about the point into slices, and where one slice is wider than a half-turn a motorcycle is launched into it at that instant:
  - **(a)** where the two outer edges make a reflex wavefront vertex there, between those two edges: a valley goes on from the point;
  - **(b)** otherwise, as the continuation of one of the two motorcycles that bound the slice. No valley follows it; the theorems are proved of the graph that holds it.

  A T's two lower edges are collinear, so its meeting is of kind (b). A meeting on the boundary, or on the trace of a third motorcycle, launches nothing. A sector read as nearly a whole turn is one that has closed, and is told apart by the sum of the angles about the point.
- **The slabs** (§3.3). Over each edge $e$: the half-strip on its inner side between the perpendiculars at its ends, carrying $h_e$. Over each trace from $v$ to $w$ and each of its two edges $e$: the region between the perpendiculars to $e$ through $v$ and through $w$, on the far side of the trace from $e$'s line, carrying $h_e$. Together these are the paper's one slab over $e$, bounded below by $e$ and the chains of traces that have $e$ for an arm.
- **The roof** is, at each point of the polygon, the least $h$ over the slabs that hold the point (Theorem 4; the valleys lie on the traces by Theorem 3). `height(p)` and `face(p)` evaluate this directly.
- **The faces as convex pieces.** The polygon is cut into trapezia between the verticals through its vertices. In each trapezium, a slab's part is taken less every other slab's region where that slab is lower; a convex set removed from a convex piece leaves convex pieces. Of two slabs on one plane, the earlier keeps what both cover. Pieces of one edge that share a whole side and make a convex ring are joined.
- **The lines.** Where pieces of different planes share a boundary there is a line, with the heights at its ends and the two edges whose faces meet along it: a ridge (level), a hip (a convex crease that descends) or a valley (a concave crease). Collinear parts between the same two faces are merged.

*Remark.* Any convex decomposition of the polygon serves. Trapezia between verticals were chosen over `triangulate_ring`'s triangles because they take holes without bridges and cannot fail on a simple polygon.

### 2.2 Gables

An edge marked a gable does not rise. It has no slab, and the slabs of its two neighbours are not bounded at the corner they share with it. A gable is accepted only between two convex corners and on the convex hull (no vertex of the polygon strictly beyond its line). Collinear edges all marked are one wall. A mark not accepted is ignored and listed in `refused`; when every edge of a ring is marked, none is accepted and `note` says so.

With gables the roof is this envelope *by definition*. A rectangle with its short sides gabled is a ridge from wall to wall; with three sides gabled, a single plane; a right triangle gabled on its hypotenuse is $z = \min(x, y)$. No theorem stands behind it.

### 2.3 What Is Exact, and What Is Flagged

- **Exact:** with no gable, the envelope is the roof, by Theorem 4.
- **Flagged:** `exact` is false, with the reason in `note`, when the result is known not to be a roof: the pieces do not cover the polygon; two faces meet along a boundary at different heights (by more than $10^{-6}$ of the extent); a motorcycle could not be given a velocity (its two edges face each other) or a wall. A refused mark does not make a roof inexact.
- **Assumed:** the rings are simple and disjoint. A vertical that crosses the boundary an odd number of times is reported; nothing else is checked.
- **Tolerances:** lengths are compared at $10^{-9}$ of the polygon's extent, areas at $10^{-14}$ of its square. Coordinates are best given near their own origin.

## 3. Verification

`tests/check_roof.cpp`, 197 checks.

- **By hand.** A rectangle hipped and gabled (on two sides, one and three); an L, with its valley, ridges, hips and six areas; a T whose valleys meet at one instant and a plus whose four do; a V cut into a rectangle, its valley ending at $(5, 7 - \sqrt5)$; a courtyard; gables refused at a reflex corner, off the hull, and for a wall marked in part.
- **A launch by hand.** Two slits leaning toward each other: their valleys meet at one instant, the outer edges make a reflex vertex, and the motorcycle launched there rises at $\sqrt{13}/2$ to the upper side's wavefront.
- **Against an independent reference.** The wavefront of a rectilinear polygon is the boundary of its erosion by a square, so its roof is the distance to the boundary in the maximum norm. The same holds of any gauge $K$ whose facets' normals are the edges' and at whose reflex corners the two normals are neighbours on $K$, where the erosion keeps the corner sharp as the mitre does: for the regular octagon, octilinear polygons whose reflex corners turn by 45°. The heights are held to these distances, computed from the edges alone, to $10^{-9}$ of the extent (they agree to $10^{-14}$): on eight fixed shapes, 80 polygons made of columns, each also turned and scaled, 150 polyominoes with holes, and over a hundred octilinear polygons.
- **Properties,** on all of the above, on 40 stars in general position and on 60 with a mirror (where motorcycles are launched): the pieces are convex and partition the polygon; the height is 1-Lipschitz along segments inside; it is no more than the distance to the boundary; on each piece it is the piece's plane; no piece lies on a gable; a mirror's roof is symmetric; near the boundary the level curve is `inset`'s mitred offset.

Beyond the suite, run while the header was written and not kept:

- 4,000 polyominoes with holes (20,321 motorcycles) against the maximum norm, and 4,000 with their corners cut (39,388) against the octagon's gauge, at sampled points and at every piece's corners: none wrong.
- 20,000 stars in general position: none flagged.
- 5,000 stars with a mirror, 4,685 motorcycles launched at their meetings (977 between two outer edges): none flagged, all symmetric. With launching switched off, 815 of them had faces meeting at different heights: the launch is needed, and the flag sees its absence. With case (a) alone, none was flagged, and every check of the suite passed alike: case (b) changed no result that was checked.

## 4. Alternatives Considered

- **A simulation of the wavefront's events** (Aichholzer and Aurenhammer's triangulation, or Felkel and Obdržálek's queue). Rejected for the reason of §1: the plans it is wanted for are made of simultaneous events.
- **A borrowed implementation.** CGAL's straight skeleton is the mature one; its package is under the GPL, which the libraries' licence does not admit.
- **`inset` at many levels.** The level curves alone give no faces, and `inset` is exact only until the first edge vanishes.

## 5. Limits

- **No independent reference where a motorcycle is launched between two edges.** None was found: the gauges above never launch one. That case rests on Huber and Held's theorem, one case by hand, and the symmetry and continuity of the mirrored stars.
- **Pieces, not whole faces.** A face is the union of its edge's pieces; `area(edge)` sums them. The pieces follow the trapezia where joining them would not be convex.
- **Cost.** The crossings of $m$ motorcycles, $O(m^2 \log m)$; for the pieces, the square of the slabs that reach each trapezium. 404 edges with 200 reflex vertices take about 60 ms. This suits buildings, not maps.
- **One slope.** Edges of different pitches (the weighted straight skeleton) are not written; nor are exact predicates.

## 6. Consequences

The architecture domain can raise a hip or gable roof over any drawn plan, courtyards included, and scale it by the tangent of its pitch. `inset` could be made exact where edges vanish by reading the level curve of this roof; that is not done here.

## 7. References

- Aichholzer, O., Alberts, D., Aurenhammer, F. and Gärtner, B. (1995), A novel type of skeleton for polygons, *J. Univers. Comput. Sci.* 1(12), 752–761.
- Cheng, S.-W. and Vigneron, A. (2007), Motorcycle graphs and straight skeletons, *Algorithmica* 47, 159–182.
- Eppstein, D. and Erickson, J. (1999), Raising roofs, crashing cycles, and playing pool: applications of a data structure for finding pairwise interactions, *Discrete Comput. Geom.* 22, 569–592.
- Huber, S. and Held, M. (2011), Theoretical and practical results on straight skeletons of planar straight-line graphs, *Proc. 27th ACM Symp. Comput. Geom.*, 171–178 (there Theorems 2 and 5).
- Huber, S. and Held, M. (2012), A fast straight-skeleton algorithm based on generalized motorcycle graphs, *Int. J. Comput. Geom. Appl.* 22(5), 471–498.
