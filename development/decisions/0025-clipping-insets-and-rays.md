# 0025. Clipping, Insets and Rays: a Lot's Envelope and a Ray Toward the Sun

- **Status:** Accepted, provisionally (2026-11-09).
- **Decided by:** Claude, for the infrastructure's ADR 0089 (what could be built), whose architecture domain needs the envelope a lot's setbacks allow and where a ray toward the Sun first meets a building.

## 1. Context

A planning scheme sets a building back from each edge of its lot by its own distance: so far from the street, so far from the neighbours, further from the street above a street wall. The envelope that remains is the lot moved inward edge by edge. A building's shadow on a point is decided by where the ray from that point toward the Sun first enters the building's footprint. Both are plane geometry that names no object in nature, and the architecture domain is not the place for them. The district study of heuresis (the infrastructure's `research/experiments/2026-11-05-designing-a-district`) had written the ray's entry for itself.

## 2. Decision

`computational_geometry`'s `planar.hpp` gains four functions:
- **`clip_left(ring, a, b)`:** the ring clipped to the half-plane left of the line a → b (Sutherland and Hodgman 1974). A ring with reflex vertices may come apart into pieces joined along the line, which stay one ring: its area is right, and the joins are degenerate edges on the line.
- **`segment_distance(p, a, b)`:** the distance from a point to a segment.
- **`inset(ring, d)`:** the ring moved inward, its edge k by d[k] ≥ 0, the ring taken counter-clockwise whatever its orientation (the distances follow their edges when it is reversed). It is built in two ways, the first kept where it is exact:
  - **The mitred offset.** Each edge's line is moved inward by its distance, and consecutive lines meet at the new vertices. It is kept when it is a simple counter-clockwise ring, no edge reversed, and every vertex and edge midpoint of it lies at least d[k] from every edge k of the ring, a segment and not its line. It is then the set of the ring's points at least d[k] from each edge, so long as no edge vanishes: for rings with reflex vertices too.
  - **The half-planes' intersection with the ring.** Otherwise it is the ring clipped by every edge's line moved inward. This is exact for a convex ring. For one with reflex vertices it lies within the inset and may be much smaller (an L loses an arm); it is conservative, never larger.

  It is empty when the distances swallow the ring. A straight skeleton, which would handle vanishing edges exactly (Aichholzer et al. 1995), is not written.
- **`ray_entry(ring, p, u)`:** the least t ≥ 0 at which the ray p + t u crosses the ring's boundary, or +∞.

## 3. Verification

`tests/check_planar.cpp`, ten checks:
- A square cut at a line keeps the part known by hand.
- A square moved in by 1, 2, 3 and 4 on its sides is 4 × 6, given counter-clockwise or clockwise with its distances in its own order. Distances that swallow it leave nothing.
- A 9–12–15 triangle moved in by 1 is similar to it, by (r − 1)/r with r its inradius.
- An L moved in by 1 keeps both arms (28, where the half-planes alone leave 4), and by 1 on its outer edges only, 39.
- A U whose gap is narrower than twice the distance falls back to the half-planes, and every point kept lies at least the distance from every edge.
- A ray enters a square where it must, and one that misses never enters.

## 4. Consequences

The architecture domain's `rules` builds a lot's envelopes on `inset` and cuts lots by passages with `clip_left`. Its `environment` decides shade by `ray_entry`, and `form` moves an upper part in evenly by `inset` until it covers the share asked.
