# Planar charts for triangulated surfaces

[`parameterization.hpp`](include/physis/geometry/parameterization.hpp)
maps an oriented triangulated disk into the plane. `DiskChart` accepts an
existing [SurfaceGeometry](surface_geometry.md). Its methods solve fixed
boundary harmonic or free boundary least-squares conformal maps. `DiskMap`
retains the surface, target coordinates and distortion diagnostics for
texture lookup, interpolation of a measured scalar field or comparison of
different embeddings. Link `physis::geometry` with C++20.

## Example

A sheet bends through a right angle along the edge joining vertices 1 and
4. Pin vertices 0 and 2 to their unfolded positions, then sample the
surface at a location in the second panel.

```cpp
#include <physis/geometry/parameterization.hpp>
#include <iostream>

int main() {
  using namespace physis::geometry;
  SurfaceGeometry::Mesh mesh{
    {{0,0,0},{1,0,0},{1,0,1},{0,1,0},{1,1,0},{1,1,1}},
    {{0,1,4},{0,4,3},{1,2,5},{1,5,4}}
  };
  DiskChart disk{SurfaceGeometry(std::move(mesh))};
  auto map = disk.lscm(0,2,{0.,0.},{2.,0.});
  if (!map.diagnostics().embedding()) map = disk.harmonic();
  if (!map.diagnostics().embedding()) return 1;
  const std::array<double,6> values{0,1,2,0,1,2};
  if (auto hit = map.locate({1.5,.25})) {
    std::cout << hit->position[2] << " " << *map.sample({1.5,.25},values) << "\n";
  }
}
```

For this sheet the least-squares solution prints `0.5 1.5`. Switching to
the circular harmonic map changes the UV domain. Always sample with
coordinates appropriate for the returned chart.

## Scope and boundary

The input must be connected with Euler characteristic one and a single
oriented boundary cycle. The mesh constructor already checks the manifold
links, winding, indices and face geometry. Cut closed surfaces, holes and
handles into disks first. The chart uses the original vertex labels.
`boundary()` follows the oriented boundary from its smallest label.
`circular_boundary()` places those vertices at angles proportional to
cumulative edge length on the unit circle.

### Convex target

`harmonic()` defaults to the circular boundary and uniform weights.
`harmonic(ring,weights)` accepts one UV position per boundary vertex in
that order. The polygon must be strictly convex and counterclockwise.
On every interior vertex $i$, the solver enforces

$$
\sum_{j\sim i} w_{ij}(p_i-p_j)=0.
$$

| `HarmonicWeights` | Use |
| --- | --- |
| `uniform` | Tutte barycentric placement with equal weights |
| `inverse_length` | Positive weights favoring short incident edges |
| `cotangent` | Finite element Dirichlet energy for the supplied intrinsic metric |

Positive weights yield a convex-combination map. The classical disk
embedding guarantee assumes exact arithmetic and a strictly convex
boundary. Cotangents may be negative on poorly shaped meshes. Even a
convex target can then yield a flipped face. See the
[parameterization survey by Floater and Hormann](https://www.inf.usi.ch/hormann/papers/Floater.2002.POT.pdf)
for the distinction.

### Free boundary

`lscm(a,b,p,q)` requires distinct boundary vertices and distinct target
positions, defaulting to $(0,0)$ and $(1,0)$. Separated pins usually give
better numerical conditioning. Following
[Lévy et al.](https://www.cs.jhu.edu/~misha/Fall09/Levy02.pdf), minimize
the integrated Cauchy–Riemann residual with oriented face normal $n_t$,

$$
E = \sum_t A_t \left\|\nabla u+n_t\times\nabla v\right\|^2
  = u^\top K u + v^\top K v -
    \sum_{(i,j)\in\partial M} (u_i v_j-u_j v_i).
$$

Here $K$ is the cotangent stiffness matrix. Twice the signed UV area
reduces to boundary terms because contributions along every interior edge
cancel. The two pins prevent a constant minimizer and fix a similarity.
All other boundary vertices can move. The objective controls angular
distortion and permits changes of area. A minimizer can still fold.

## Diagnostics and numerical limits

* `coordinates()` uses the existing vertex order. `diagnostics().faces`
  gives the signed area ratio and largest and smallest singular values of
  the differential from each surface triangle into the plane.
  `dilation` is their ratio. A similarity gives one. `conformal_energy`
  sums the face residuals directly to avoid loss of precision near zero.
* If the magnitude of the determinant is at most 64 machine epsilons
  times the squared largest singular value, the face counts as
  `collapsed` with infinite dilation. The remaining negative determinants
  count as `flipped`. `simple_boundary` checks the polygon for crossings,
  nonadjacent contacts and backtracking. A multiple cover can pass a
  local orientation check alone. `analyze(uv)` applies these diagnostics
  to an externally generated map.
* `embedding()` requires a simple boundary and no flipped or collapsed
  faces. These are floating-point tests. Near a contact or in badly scaled
  coordinates they cannot give an exact topological certificate.
  `locate(uv)` and `sample(uv,values)` refuse maps that fail these checks.
  They return an empty optional outside the chart. Locations include the
  face, barycentric weights and 3D point. On a shared edge the first
  incident face wins. Weights down to minus 64 machine epsilons are
  accepted to tolerate roundoff. A query scans all faces.
* The solver removes fixed coordinates, rescales the targets, equilibrates
  the sparse system by its diagonal and calls
  [Calx conjugate gradients](../../calx/numerics/linalg/include/calx/linalg/conjugate_gradient.hpp)
  at tolerance $10^{-12}$. Failure of the recomputed relative residual
  test raises an exception. `iterations()` and `relative_residual()` report
  the equilibrated solve. External maps use zero for both fields.
  The LSCM normal equations can amplify conditioning problems. A small
  residual alone cannot establish a geometrically sound chart.
* With $F$ faces and $B$ boundary vertices each iteration takes $O(F)$
  work. Storage is linear in the number of vertices and edges.
  The explicit convexity and boundary intersection checks take $O(B^2)$
  work. This module omits automatic seams, atlas packing and nonlinear
  injectivity repair.

## Validation and recent alternatives

[32 checks](tests/check_parameterization.cpp) include an intrinsically flat
16-by-16 folded grid. LSCM recovered its planar coordinates within
$3\times10^{-12}$ on the tested build. A separate six-face example compares
both free and prescribed boundaries against [libigl](https://libigl.github.io/libigl/tutorial/).
Run `python3 -B tests/parameterization_reference.py` with libigl 2.6.3,
NumPy and SciPy for the [independent calculation](tests/parameterization_reference.py).
The largest coordinate difference was below $5\times10^{-16}$. Singular
values from independent pseudoinverses give maximum dilation 1.04641997
and energy 0.0009282933. Other tests deliberately trigger cotangent
inversion, an LSCM fold, collapse and a double cover.

Recent alternatives pursue fast injective maps by
[learning metric fields (Fargion and Weber, 2025)](https://doi.org/10.1111/cgf.70061)
and by [prolonging Beltrami coefficients (2026)](https://doi.org/10.1111/cgf.70341)
from a coarse parameterization. The current interface can evaluate maps
from these methods using the same per-face and global boundary diagnostics.
