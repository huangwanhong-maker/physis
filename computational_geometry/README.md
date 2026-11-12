# computational_geometry: Computational Geometry

*Status: draft (2026-10-24): points on the sphere, with their spherical Delaunay triangulation, great-circle angles and spherical areas ([decision 0008](../development/decisions/0008-cochains-hodge-and-the-sphere.md)); and, since, plane graphs, triangle surfaces, H3, polygons triangulated, clipped and moved inward, and the roof of equal slope over a polygon ([decision 0026](../development/decisions/0026-roofs-as-straight-skeletons.md)).* Convex hulls and triangulations in the plane and in space, Voronoi diagrams, meshes, spatial indices and robust predicates are planned.

## 1. Purpose

Geometric constructions that the sciences share. The first is a triangulation of places on the sphere, which gives a network of places its faces: the economics domain's map, and later any field on scattered points of the Earth or the sky.

## 2. Concepts

- **The spherical Delaunay triangulation** of points on S² is the boundary of their convex hull in ℝ³ (Brown 1979). When the points surround the centre, its triangles tile the sphere (F = 2V − 4, E = 3V − 6) and each circumcircle is empty.
- **The incremental hull.** A first, well-conditioned tetrahedron, then each point removes the triangles it sees and joins itself to their horizon (Clarkson and Shor 1989; de Berg et al. 2008, ch. 11). A deterministic perturbation of 10⁻⁹ resolves degenerate configurations in one valid way.
- **Spherical measures.** The great-circle angle by atan2 of |a × b| and a·b, accurate near 0 and π. The signed area of a triangle by Van Oosterom and Strackee's formula.
- **The roof of equal slope over a polygon** is its straight skeleton read as a height: z(p), the time at which the wavefront of its edges, moving inward at unit speed with mitred corners, reaches p (Aichholzer et al. 1995). It is computed without simulating the wavefront, as the lower envelope of slabs over the motorcycle graph (Eppstein and Erickson 1999; Cheng and Vigneron 2007; Huber and Held 2012, Theorem 4): each reflex vertex launches a motorcycle with its wavefront vertex's velocity, which stops at the trace of another or at the boundary; each edge carries its plane over the strip on its inner side and beside the traces that have it for an arm; the roof is the least plane over a point. Simultaneous meetings, of which rectilinear and symmetric plans are full, follow Huber and Held's rule. A gable is an edge that does not rise, its neighbours' planes running on to it; with gables the roof is the envelope by definition.

## 3. Content

| Header | Content |
|---|---|
| `sphere.hpp` | `Vec3`, `unit_vector(latitude, longitude)`, `dot`, `cross`, `angle`, `spherical_area`; `spherical_delaunay(points)` → `SphericalTriangulation{points, point_of, triangles, edges, covers_sphere}` |
| `planar.hpp` | The faces of a plane graph and polylines (decision 0018); `segments_cross`, `inside_ring`; a simple polygon's triangles by ear clipping (`triangulate_ring`, Meisters 1975) and its constrained Delaunay triangulation (`delaunay_ring`: ears, then Lawson's flips; it maximises the smallest angle, Lee and Lin 1986), with Guibas and Stolfi's `incircle` (decision 0024); a ring clipped by a half-plane (`clip_left`, Sutherland and Hodgman), moved inward by a distance for each edge (`inset`: the mitred offset where it is exact, checked against every edge, else the half-planes' intersection, conservative), the entry of a ray (`ray_entry`) and `segment_distance` (decision 0025) |
| `roof.hpp` | `roof(rings, gable)` → `Roof{edges, refused, traces, slabs, pieces, lines, exact, note}` with `height(p)`, `face(p)`, `plane(edge, p)`, `top()`, `area(edge)`, `inside(p)`: the roof of equal slope over a polygon with holes (the outer ring counter-clockwise, holes clockwise), at unit slope; the motorcycle graph (`RoofTrace`); the faces as convex pieces, each on one edge's plane (`RoofPiece`); ridges, hips and valleys with the heights at their ends and the two edges whose faces they part (`RoofLine`); gables accepted between convex corners on the convex hull, else listed as refused; `exact` false, with a note, where the pieces do not cover the polygon or two faces meet at different heights (decision 0026) |

## 4. Checks

`tests/check_sphere.cpp` (11 checks):

- a quarter of the equator is π/2, and the octant has area π/2;
- the octahedron's 8 faces;
- the cube's 12 triangles, a closed sphere despite four points on each face's circle;
- on 500 random points: F = 2V − 4, E = 3V − 6, every edge on two triangles, every triangle anticlockwise and Delaunay, the areas adding up to 4π;
- a hemisphere does not cover the sphere;
- a duplicate point is merged.

`tests/check_roof.cpp` (197 checks):

- by hand: a rectangle hipped, and gabled on two sides, one and three; a convex hexagon; an L with its valley, ridges, hips and six areas; a T whose two valleys meet at one instant and a plus whose four do; a V cut into a rectangle, its valley ending at (5, 7 − √5); two slits leaning together, where a motorcycle is launched at the meeting of two; a courtyard; a right triangle gabled on its hypotenuse;
- against an independent reference: the roof of a rectilinear polygon is the distance to its boundary in the maximum norm (its wavefront is the boundary of its erosion by a square), and that of an octilinear polygon whose reflex corners turn by 45° the distance in the regular octagon's gauge; on eight fixed shapes, 80 polygons of columns, each also turned and scaled, 150 polyominoes with holes and 115 octilinear polygons, the heights agree with these to 10⁻¹⁴ of the extent;
- on all of these, on 40 stars in general position and 60 with a mirror: the pieces are convex and partition the polygon, the height is 1-Lipschitz along segments inside and no more than the distance to the boundary, on each piece it is the piece's plane, a mirror's roof is symmetric, and near the boundary the level curve is `inset`'s mitred offset;
- gables: accepted or listed as refused on random edges; refused at a reflex corner, off the hull, and for a wall marked in part; none accepted when every edge is marked.

## 5. Dependencies

None in its headers. In the checks, calx `random` and `verification`.

## 6. References

- Brown, K. Q. (1979), Voronoi diagrams from convex hulls, *Inf. Process. Lett.* 9, 223–228.
- Clarkson, K. L. and Shor, P. W. (1989), Applications of random sampling in computational geometry, II, *Discrete Comput. Geom.* 4, 387–421.
- de Berg, M., Cheong, O., van Kreveld, M. and Overmars, M. (2008), *Computational Geometry*, 3rd ed., Springer, ch. 11.
- Renka, R. J. (1997), Algorithm 772: STRIPACK, *ACM TOMS* 23, 416–434.
- Van Oosterom, A. and Strackee, J. (1983), The solid angle of a plane triangle, *IEEE Trans. Biomed. Eng.* 30, 125–126.
- Edelsbrunner, H. and Mücke, E. P. (1990), Simulation of simplicity, *ACM Trans. Graph.* 9, 66–104.
- Aichholzer, O., Alberts, D., Aurenhammer, F. and Gärtner, B. (1995), A novel type of skeleton for polygons, *J. Univers. Comput. Sci.* 1(12), 752–761.
- Eppstein, D. and Erickson, J. (1999), Raising roofs, crashing cycles, and playing pool, *Discrete Comput. Geom.* 22, 569–592.
- Cheng, S.-W. and Vigneron, A. (2007), Motorcycle graphs and straight skeletons, *Algorithmica* 47, 159–182.
- Huber, S. and Held, M. (2012), A fast straight-skeleton algorithm based on generalized motorcycle graphs, *Int. J. Comput. Geom. Appl.* 22(5), 471–498.

## 7. Open Questions

1. **Exact predicates** (Shewchuk's adaptive arithmetic) in place of the perturbation, when inputs come from exact data.
2. **Planar and three-dimensional Delaunay**, and Voronoi cells as dual complexes (morphe).
3. **Roofs of several slopes** (the weighted straight skeleton), and `inset` made exact where edges vanish by the level curves of the roof.
