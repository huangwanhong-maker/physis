# Vector heat and parallel transport

[`VectorHeat`](include/physis/geometry/vector_heat.hpp) works with tangent vectors, line fields and rotationally symmetric frames on oriented triangle meshes. `along` transports data through a prescribed edge sequence. `transport` estimates transport from a point to all vertices by short-time diffusion, following the [vector heat method of Sharp, Soliman and Crane](https://www.cs.cmu.edu/~kmcrane/Projects/VectorHeatMethod/index.html). `extend` interpolates multiple weighted point sources and reports cancellation.

Use [scalar heat](surface_geometry.md) for distances or [Whitney forms](whitney.md) for circulation and the Hodge decomposition. Here the connection Laplacian penalizes failure to agree under local parallel transport. The Whitney Hodge Laplacian penalizes exterior derivative and codifferential. These energies can differ on a curved surface.

## Example

Link `physis::geometry` and compile as C++20.

```cpp
#include <physis/geometry/vector_heat.hpp>
#include <array>
#include <iostream>

int main() {
  using namespace physis::geometry;
  SurfaceGeometry::Mesh square{
    {{0,0,0}, {1,0,0}, {1,1,0}, {0,1,0}},
    {{0,1,2}, {0,2,3}}
  };
  VectorHeat heat{SurfaceGeometry(square)};
  auto field = heat.transport(0, heat.direction(0,1));
  if (field[2].defined()) {
    auto east = -heat.direction(2,3);
    std::cout << "direction error " << std::abs(field[2].value - east)
              << ", coherence " << field[2].coherence << '\n';
  }
  std::array<std::size_t,5> loop{0,1,2,3,0};
  std::cout << "loop rotation " << heat.along(loop, 1.) << '\n';

  VectorHeat lines{SurfaceGeometry(square), 1., 2};
  std::array<VectorHeat::Source,2> seeds{{
    {0, lines.direction(0,1)}, {2, lines.direction(2,3)}
  }};
  auto axial = lines.extend(seeds);
  if (axial[1].defined())
    std::cout << "local line representative "
              << lines.representative(axial[1].value) << '\n';
}
```

In a flat square, parallel transport preserves the eastward vector. Expect error near roundoff, coherence one and loop rotation one. The two line sources point east and west. They describe the same unoriented line. The representative at vertex 1 is expressed in its own basis.

## Local coordinates and holonomy

`VectorHeat(surface, time_scale = 1, symmetry = 1, gauge = {}, max_band_entries = 8000000)` takes a [`SurfaceGeometry`](surface_geometry.md) by value. A tangent coordinate is a `std::complex<double>` with real and imaginary parts along two oriented local axes. `direction(i,j)` gives the unit vector from vertex $i$ towards an adjacent vertex $j$ in the chart at $i$. Each oriented triangle $(i,j,k)$ places the ray $ik$ after $ij$ in the fan around $i$.

- At an interior vertex the reference neighbor is the smallest label in the fan. Rescale corner angles by $2\pi/\Theta_i$ where $\Theta_i$ is their sum.
- At a boundary vertex use the first ray in the oriented open fan. Leave actual angles unchanged. This boundary convention preserves constant directions on flat polygons, including at corners.
- `reference_neighbor(i)` returns that initial neighbor. A supplied `gauge` contains one counterclockwise rotation $\gamma_i$ of each basis in radians. Coordinates transform by $e^{-\mathrm i\gamma_i}$, so the reference ray has angle $-\gamma_i$.

For symmetry order $p\ge1$, `encode(z)` maps $z$ to $E_p(z)=|z|e^{\mathrm i p\arg z}$, with zero mapping to zero. This gives ordinary vectors for order one, lines for two and crosses for four. `representative` divides the principal argument by $p$, preserving magnitude. Its branch can jump between equivalent representatives.

With $u_{ij}$ the outgoing unit ray, `rotation(i,j)` transports encoded values **from $i$ to $j$** by multiplication with

$$
r_{ij}=\left(-u_{ji}\overline{u_{ij}}\right)^p.
$$

For ordinary vectors this sends the forward edge tangent to the negative reverse tangent in the new chart. Reverse transport is the inverse. `along(path, encoded)` composes the multipliers in order. Repeat the first label at the end to close a loop. A closed product is independent of gauge. On a cone formed by triangles meeting at an apex, a positively oriented trip around the rim gives a rotation by the apex angle defect for ordinary vectors. In general the result depends on the path.

## Operators and point data

The positive integrated connection stiffness $K^\nabla$ is defined by

$$
z^*K^\nabla z=\sum_{\{i,j\}} w_{ij}|z_j-r_{ij}z_i|^2.
$$

Here $w_{ij}$ is half the sum of cotangents of opposite angles. Each undirected edge occurs once. `stiffness(encoded)` applies this matrix and `diffuse(encoded)` takes one backward Euler step $(M+t K^\nabla)z'=Mz$ on **nodal values**. $M$ is the diagonal matrix of barycentric vertex areas. Each connected component uses $t=\text{time_scale}\,h^2$ for its own mean edge length $h$. `times()` reports those values.

In `extend(sources, cancellation_tolerance = 1e-10)` each `Source{vertex, vector, weight}` supplies an **ordinary** coordinate $v_i$ before encoding, with an optional positive integrated weight $b_i$ defaulting to one. Source vertices must be distinct. Elsewhere set both quantities to zero. `transport(i,v)` is the one-source case. Using scalar cotangent stiffness $K$, solve

$$
(M+t K^\nabla)U=b E_p(v),\qquad
(M+t K)R=b |v|,\qquad (M+t K)D=b
$$

with pointwise products on the right. Integrated impulses carry no extra area factor. Where resolved, `Sample::value` is the **encoded** field $(R/D)U/|U|$. Its independent magnitude $R/D$ and direction $U/|U|$ keep cancellation from spuriously shortening a vector. With multiple sources, diffusion smooths even at the source vertices.

`support` gives $D$ and depends on area units and weights. `coherence` gives $|U|/R$, a dimensionless measure of directional agreement. For nonnegative weights the triangle inequality bounds it by one in exact arithmetic. A low value can arise near a cut locus or where sources conflict. This diagnostic alone cannot establish uniqueness of the shortest path.

| `Sample::status` | Meaning |
|---|---|
| `resolved` | Usable direction and magnitude |
| `zero` | All source vectors on this component vanish, giving the exact zero field |
| `unseeded` | No source on this component |
| `underflow` | Scalar support or amplitude could not be resolved as a positive normal number |
| `cancellation` | Coherence at or below the chosen threshold, with magnitude still reported |

Use `defined()` before reading `value`. Only the first two statuses yield finite values. The tolerance must lie in $[0,1)$.

## Limitations and verification

The valid meshes of `SurfaceGeometry` must additionally have nonnegative edge weights. Values below $-10^{-12}$ are rejected and smaller roundoff violations are set to zero. Intrinsic Delaunay interior edges meet this requirement. Check boundary edges separately because each has only one opposite angle. Perform any remeshing upstream. The class caches [reordered band Cholesky factors](include/physis/geometry/surface_factor.hpp) of scalar size $N$ and coupled real size $2N$, each with the specified band-entry budget. For large bandwidths consider a sparse direct solver.

The [original paper](https://arxiv.org/abs/1805.09170) gives the motivation from short-time heat kernels. One resolvent step and a particular tangent discretization yield an approximation with errors from both space and time. Further applications include [logarithmic maps in Geometry Central](https://geometry-central.net/surface/algorithms/vector_heat_method/) and the [2025 affine heat method](https://www.yousufsoliman.com/projects/the-affine-heat-method.html) for tangent coordinates. These additional constructions are outside this API.

[Independent SciPy calculations](tests/reference_vector_heat.py) use the analytic corner angles of a regular hexagonal cone and a complex incidence matrix. The [C++ checks](tests/check_vector_heat.cpp) compare the transported values, coherence, scalar support and holonomy against this reference. They also test gauge covariance in orders 1, 2 and 4, the energy identity, dissipation, cancellation and multiple components.

For a curved refinement test subdivide every octahedron edge into $n$ intervals, fill each face with the triangular lattice and project the vertices radially to the unit sphere. Parallel transport of a vector $v$ at the north pole $x$ to $y$ along the shorter great-circle arc gives

$$
v_{\mathrm{exact}}=v-\frac{v\cdot y}{1+x\cdot y}(x+y).
$$

Project the reference neighbor into the smooth tangent plane and normalize it to compare coordinates. Use a unit input along the source reference axis. Measure the mass-weighted RMS vector error over $x\cdot y\ge -0.25$. The exact antipode has multiple shortest paths and triggers `cancellation` separately.

| n | Vertices | RMS with `time_scale = n` | RMS with `time_scale = 1` |
|---:|---:|---:|---:|
| 2 | 18 | 0.012477 | 0.012477 |
| 4 | 66 | 0.006076 | 0.004571 |
| 8 | 258 | 0.001106 | 0.002022 |
| 16 | 1026 | 0.000145 | 0.002762 |

With $h=O(1/n)$, choosing $t=nh^2$ makes both $t$ and $h^2/t$ tend to zero. This schedule improved the error at every refinement in this experiment. The fixed default showed nonmonotone error. Check the sensitivity to time scale on each mesh family.

From the repository root, run the offline checks and optionally reproduce the independent dense solution.

```sh
out=build/earth-next/geometry
cmake -S foundations/physis -B "$out/gcc" -DPHYSIS_CHECKS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build "$out/gcc" --target check_physis_vector_heat
ctest --test-dir "$out/gcc" --output-on-failure -R '^check_physis_vector_heat$'
python3 foundations/physis/geometry/tests/reference_vector_heat.py
```
