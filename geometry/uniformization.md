# Prescribing curvature on a triangulated surface

[`uniformization.hpp`](include/physis/geometry/uniformization.hpp)
fits a Euclidean intrinsic metric to prescribed integrated curvature.
Choose vertex scaling of measured edge lengths or mutually tangent
circles on the same triangulation. The input is a connected, oriented
[SurfaceGeometry](surface_geometry.md). After prescribing zero curvature
in the interior of a disk, `develop` lays out the new triangles in the
plane for the existing [DiskMap](parameterization.md) tools.
Link `physis::geometry` with C++20.

## Example

The four edges of a square boundary stay fixed while the apex of a
pyramid is flattened. A second solve uses four unit circles around the
central circle. Both problems use the same vertex labels.

```cpp
#include <physis/geometry/uniformization.hpp>
#include <iostream>

int main() {
  using namespace physis::geometry;
  SurfaceGeometry mesh({
    {{0,0,1},{1,0,0},{0,1,0},{-1,0,0},{0,-1,0}},
    {{0,1,2},{0,2,3},{0,3,4},{0,4,1}}
  });
  ConformalSurface terrain(mesh);
  auto fit = terrain.flatten();
  if (!fit.converged()) return 1;
  auto disk = terrain.develop(fit.metric.log_scale);
  if (!disk.map.diagnostics().embedding()) return 1;
  std::cout << fit.metric.log_scale[0] << "\n";

  auto circles = ConformalSurface::tangent_circles(mesh,{1,1,1,1,1});
  auto packing = circles.flatten();
  if (!packing.converged()) return 1;
  auto centers = circles.develop(packing.metric.log_scale);
  if (!centers.map.diagnostics().embedding() ||
      centers.maximum_relative_circle_overlap.value() > 1e-8) return 1;
  std::cout << packing.metric.radii[0] << "\n";
}
```

The center log scale is $-\log 2$. The central radius in the second
problem is $\sqrt{2}-1$. Edge lengths in the circle problem are
distances between centers. The supplied 3D coordinates only define the
reference mesh for subsequent interpolation and distortion diagnostics.

## Intrinsic metric families

Let $u$ be one real value per vertex. `metric(u)` returns intrinsic edge
lengths and curvature derivative weights in `surface().edges()` order,
the three angles of each face in triangle order, the minimum angle,
vertex defects, log scales and circle radii where applicable.
All angles are in radians.

| Construction | Edge length $\ell_{ij}$ | Contribution to edge weight from triangle $ijk$ |
| --- | --- | --- |
| `ConformalSurface(surface)` | $\ell^0_{ij}\exp((u_i+u_j)/2)$ | $\tfrac12\cot\theta_k$ |
| `ConformalSurface::tangent_circles(surface,radii)` | $r_i+r_j$, with $r_i=r_i^0\exp u_i$ | $\rho_{ijk}/(r_i+r_j)$ |

Here $\rho_{ijk}$ is the inradius of the triangle of centers.
Vertex scaling preserves length cross ratios across interior edges,
as in [Bobenko, Pinkall and Springborn](https://arxiv.org/abs/1005.2698).
Tangency uses a separate circle-packing conformal structure, related
to [Chow and Luo's combinatorial Ricci flow](https://arxiv.org/abs/math/0211256).
The optimizer solves the equilibrium equations directly.

For each vertex the integrated defect $K_i$ equals $2\pi$ minus its
angle sum, or $\pi$ minus its angle sum on a boundary. The boundary
quantity is signed turning. `curvature_variation(u,du)` evaluates

$$
(dK)_i=\sum_{j\sim i} w_{ij}(du_i-du_j).
$$

For tangency, the semiperimeter is $s=r_i+r_j+r_k$ and Heron's formula
gives $\rho^2=r_i r_j r_k/s$. Differentiating
$\tan(\theta_i/2)=\rho/r_i$ gives
$\partial\theta_i/\partial u_j=\rho/(r_i+r_j)$. These weights are
positive. The cotangent variant can have negative individual weights.
Its quadratic form is the sum of triangle Dirichlet energies and is
positive semidefinite on a valid triangulation. Both families have a
constant scale null direction.

## Boundary conditions and numerical behavior

* `prescribe(target,pins,initial,options)` accepts one finite target
  per vertex. Pins are vertex indices. At a pin, $u_i$ stays at its
  initial value and the curvature target is ignored. Empty `initial`
  defaults to zero. `flatten(initial,options)` pins every boundary
  scale and targets zero interior curvature.
* With no pins, every curvature is prescribed. The solver checks the
  Gauss–Bonnet sum $\sum_i K_i=2\pi(V-E+F)$ to rounding accuracy.
  It fixes the scale by retaining the initial $u_0$, while still
  checking $K_0$ for convergence. At all prescribed vertices, the
  required angle sum must be strictly between zero and $\pi$ times
  the number of incident triangles. These are necessary conditions.
  Additional restrictions can prevent a solution.
* A Newton step uses the current sparse curvature derivative with the
  fixed rows and columns removed by identity constraints. Calx
  diagonally preconditioned conjugate gradients solve at relative
  tolerance $10^{-12}$ with a recomputed residual check. Backtracking
  halves updates that would invalidate a triangle or give insufficient
  reduction of the Euclidean norm of the prescribed residuals.
  Each accepted metric satisfies strict triangle inequalities and
  $4A/\ell_{\max}^2>2\times10^{-12}$ on every face.
* The default `UniformizationOptions` allow 40 accepted updates and 24
  halvings per update. `cg_iterations` sets a per-step budget, with
  zero using Calx's default. `residual` is the largest absolute error
  at a prescribed vertex. `converged()` requires this error at or below
  `tolerance`, default $10^{-10}$. `iteration_limit`, `linear_failure`
  and `no_descent` retain the last accepted metric for diagnosis.
  Invalid input and unresolved initial geometry raise exceptions.

## Development and geometric validity

`develop(u,tolerance)` requires a topological disk with negligible
interior curvature. It places the first oriented edge on the positive
horizontal axis and unfolds across a spanning tree of adjacent faces.
It checks all relative edge errors against the final layout, including
edges closing cycles outside the tree. The default tolerance is
$10^{-8}$ for both interior angle defects and relative edge errors.
Exceeding either bound raises an exception. A cone with appreciable
interior curvature requires a cut or a different target.

Check `map.diagnostics().embedding()` for orientation, collapse and
boundary simplicity. A locally consistent development can overlap
itself. The reported map distortion compares to the input 3D surface.
For circles also inspect `maximum_relative_circle_overlap`. This
optional value is the maximum positive part of
$1-\|p_i-p_j\|/(r_i+r_j)$ over every distinct pair. Even an embedded
mesh of centers can have overlapping circles at nonadjacent vertices.

Each metric evaluation and sparse matrix product takes linear work in
mesh size. The disk boundary check is quadratic in boundary size, and
checking all circles for overlap is quadratic in vertex count.

## Validation and further methods

[58 checks](tests/check_uniformization.cpp) include five-point differences
of both derivatives, a distorted tetrahedron recovering equal angle
defects, a tall cone requiring damping, three symmetric circle patterns,
and a 169-vertex disk. For the disk, the reciprocal map $w=1/z$ gives
the independent exact vertex scaling $u_i=-2\log|z_i|$. Fixing the
boundary scales recovered the interior values to within
$3\times10^{-12}$ on the tested build. A separate case has an embedded
layout and overlapping nonadjacent circles.

Run `python3 -B tests/uniformization_reference.py` with NumPy and SciPy
to regenerate the [independent rectangle fits](tests/uniformization_reference.py).
The reference solves angle equations with numerical derivatives and the
ordinary cosine law. On the nine-vertex patch the largest difference
in log scale was below $8\times10^{-11}$ for vertex scaling and
$6\times10^{-14}$ for tangency.

The triangulation stays fixed here. Algorithms with intrinsic Delaunay
flips can work across a larger range of prescribed curvatures, including
[meshes with boundary](https://arxiv.org/abs/2104.04614).
[Lin and Liu's 2026 preprint](https://arxiv.org/abs/2610.26798) studies
uniform convergence on equilateral approximations for a construction
using such flips. Its convergence statement does not extend automatically
to this solver. For a different geometry and boundary problem,
[Hu et al. (2026)](https://arxiv.org/abs/2607.04427) study generalized
hyperbolic circle packings on polygonal decompositions. This module
operates on Euclidean triangles and ordinary tangent circles.
