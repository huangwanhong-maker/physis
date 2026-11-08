# 0024. Polygons Triangulated: by Ears, and Their Constrained Delaunay Triangulation

- **Status:** Accepted, provisionally (2026-11-08).
- **Decided by:** Claude, for syntaxis (the infrastructure's ADR 0083), whose grammars read a polygon's triangles as letters.

## 1. Context

syntaxis reads blocks and building footprints as words of triangles, each triangle a letter by its angles. Such a reading needs the polygons cut into triangles, and the cut must not depend on how the algorithm happened to proceed. Ear clipping alone produces slivers wherever a vertex is nearly straight, and which triangles it gives depends on where clipping began.

## 2. Decision

`computational_geometry`'s `planar.hpp` gains three functions:
- **`triangulate_ring(ring)`:** a simple polygon's n − 2 triangles by ear clipping (Meisters 1975), counter-clockwise whatever the ring's orientation, collinear vertices taken as degenerate ears only when no proper ear remains.
- **`incircle(a, b, c, d)`:** Guibas and Stolfi's in-circle determinant (1985).
- **`delaunay_ring(ring)`:** the polygon's constrained Delaunay triangulation, made by clipping ears and then flipping each diagonal that is not locally Delaunay, never the ring's own edges, until none remains (Lawson 1977).

Every diagonal locally Delaunay characterises the constrained Delaunay triangulation of a polygon. That triangulation maximises the smallest angle among all triangulations of the polygon, and it is unique where no four vertices are cocircular (Lee and Lin 1986). A polygon's triangles, and so syntaxis's letters, are therefore a function of its shape. Ties keep the ears' diagonal.

## 3. Verification

`tests/check_planar.cpp`:
- Ears on a rectangle, an L, a comb of ten teeth, collinear vertices and a star of twelve points: n − 2 counter-clockwise triangles whose areas sum to the ring's.
- The constrained Delaunay triangulation on the same rings: no degenerate triangle, every diagonal locally Delaunay, and the smallest angle no smaller than the ears'. On the star it is 15° against the ears' 4.3°; on the comb, 1.15° against 0.32°.
- On a convex octagon at irregular angles, the smallest angle is the largest any of its 132 triangulations has. The optimum is found by dynamic programming over the triangle on each edge.

## 4. Limits

The ring is assumed simple; callers that read real footprints check for self-crossing first (syntaxis does). Rings with holes are not triangulated yet. The flips cost O(n³) at worst, which suits the rings of blocks and buildings but not large polygons, for which a sweep would be written.
