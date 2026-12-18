# Differential geometry of triangular surfaces

[SurfaceGeometry](include/physis/geometry/surface_geometry.hpp) computes
intrinsic angle defects, vertex areas, mean curvature normals and piecewise
linear differential operators. [HeatMethod](include/physis/geometry/heat_method.hpp)
reuses them to estimate geodesic distances and integrate face vector fields.
Use C++20 and `physis::geometry`.

## Example

`SurfaceGeometry` owns a copy of the existing
[TriangleSurface](../computational_geometry/include/physis/computational_geometry/surfaces.hpp).
Pass a moved mesh to avoid a copy. Indices in all results match the supplied
vertex or triangle order. Every coordinate uses the same unit of length.

```cpp
#include <physis/geometry/heat_method.hpp>
#include <iostream>

int main() {
  using namespace physis::geometry;
  SurfaceGeometry::Mesh mesh{
    {{0,0,0},{1,0,0},{1,1,0},{0,1,0}},
    {{0,1,2},{0,2,3}}
  };
  HeatMethod solver{SurfaceGeometry(std::move(mesh))};
  auto d = solver.distances(0);
  auto both = solver.distances(std::array<std::size_t,2>{0,3});
  const auto& g = solver.surface();
  const auto grad = g.gradient(d.distance);
  const auto fit = solver.project_gradient(grad);
  std::cout << d.distance[2] << " " << both.distance[1]
            << " " << norm(fit.residual[0]) << "\n";
}
```

The two triangles illustrate the API. For distances, refine the mesh and
vary the diffusion time to check discretization error.

## Geometry and signs

Input must be a finite, consistently oriented simplicial surface with no
unused vertices. Each vertex link must be one path or cycle. Disconnected
components and boundaries are allowed. Repeated triangles, branching
edges, disconnected fans, unrepresentable areas and triangles with twice
the area divided by the squared longest edge at or below $10^{-12}$ raise
exceptions. Self-intersections between otherwise valid faces are invisible
to this intrinsic connectivity model.

* `mass()` is the lumped area $M_i=\sum_{t\ni i} A_t/3$. Interior
  `angle_defect()` gives $2\pi-\sum\theta_i$, integrated Gaussian curvature
  in radians. Boundary vertices use $\pi-\sum\theta_i$, the integrated
  boundary turn. Their combined sum is $2\pi\chi$.
* For oriented face $(i,j,k)$ with unit normal $n$, the basis gradient
  is $G_i=n\times(p_k-p_j)/(2A_t)$. `gradient` returns one tangent
  vector per face. `gradient_adjoint` computes $G^\top A X$ with face
  areas $A$. `divergence` computes $-M^{-1}G^\top A X$ including the
  weak boundary term.
* $K=G^\top A G$ has edge weights equal to half the sum of opposite
  cotangents. A boundary edge has one contribution. `laplacian` gives
  $-M^{-1}K f$. `mean_curvature_normal` gives $M^{-1}Kp/2$, outward
  for the unit sphere. Boundary values also carry conormal forces.
  These definitions use barycentric areas uniformly. For mixed Voronoi
  areas see [Meyer et al.](https://multires.caltech.edu/pubs/DiffGeoOperators.pdf).
* `project_gradient(X)` minimizes $\sum_t A_t\lVert(Gu)_t-X_t\rVert^2$,
  pins one potential per component and returns $u$, $Gu$ and $X-Gu$.
  This gives the gradient part of a Hodge decomposition. The residual
  includes both harmonic and rotational parts for tangent input. Any
  supplied normal component stays in the residual. For cochain Hodge
  operators see [discretisation](../discretisation/README.md).

## Heat method

Following [Crane, Weischedel and Wardetzky](https://multires.caltech.edu/pubs/GeodesicsInHeat.pdf)
we use backward Euler and a Poisson solve.

1. In each connected component let $h$ be the arithmetic mean of unique edge
   lengths. `HeatMethod(surface,time_scale)` uses $t=\mathrm{time\_scale}\,h^2$
   with default scale 1. Solve $(M+tK)u=\delta$ with natural zero-flux
   boundary conditions and a unit impulse at each distinct source.
2. Compute $X=-Gu/\lVert Gu\rVert$ per face. A seeded component must have
   positive heat at every vertex. Exact zero gradients and differences
   smaller than 32 machine epsilons relative to the largest face value
   give zero direction and count toward `unresolved_faces`. A completely
   unresolved seeded component containing nonsources raises an exception.
3. Minimize $\lVert Gd-X\rVert_A^2$ with distance zero at every source.
   For one source per seeded component this amounts to shifting the solution
   by a constant. Multiple sources in a component impose simultaneous
   Dirichlet constraints. Unseeded components have distance $+\infty$.

The solution is an approximate scalar field. It does not trace shortest
paths or enforce monotonicity, positivity of distance or triangle inequalities.
Small or negative values near sources can signal discretization error.
Obtuse angles can generate negative cotangent weights, and heat can become
nonpositive or underflow in a distant region. Use a better triangulation
or check different time scales. Intrinsic Delaunay flips and intrinsic
Laplacians can improve behavior on poor meshes, as discussed in
[Crane's implementation notes](https://www.cs.cmu.edu/~kmcrane/Projects/HeatMethod/).

The solver orders vertices by reverse Cuthill–McKee and uses
[Calx banded Cholesky](../../calx/numerics/linalg/include/calx/linalg/cholesky.hpp).
With $N$ vertices, $F$ faces and half-bandwidth $b$, setup after ordering
costs $O(N(b+1)^2)$ and a single-source query $O(N(b+1)+F)$.
Multiple sources on one component require a new constrained factorization.
Each band matrix holds $N(b+1)$ doubles, limited by default to 8,000,000
entries per matrix. Several matrices coexist during construction or
refactorization. Broad bandwidth calls for a sparse general solver.

## Checks and recent directions

[35 regression checks](tests/check_surface_geometry.cpp) cover planar fields,
a folded sheet, area conservation, curvature, projection orthogonality,
disconnected gauges, invalid topology and nonpositive heat. The optional
[Python reference](tests/surface_reference.py) uses SciPy pseudoinverses
of face edge matrices and independent dense solves. On a bent six-face fan
the largest absolute error across the tested heat and distance values was
below $10^{-14}$. A direct unit sphere comparison against colatitude gives
RMS errors of about 0.100 and 0.0265 radians at 66 and 1,026 vertices
respectively. These are mesh-specific checks.

[The affine heat method (2025)](https://diglib.eg.org/items/258d2e27-cc29-4a3a-9faa-9b5e1e6f7049)
uses affine connections to estimate logarithmic maps. The
[surface finite element p-Laplacian approach (2025 preprint)](https://arxiv.org/abs/2505.14732)
uses nonlinear equations for distances. The
[iLogMap proposal (2026 preprint)](https://arxiv.org/abs/2609.10503)
addresses geodesic polar coordinates with a magnetic Laplacian. Those
variants and global parameterization are outside this scalar solver.
