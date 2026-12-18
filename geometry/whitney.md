# Whitney forms on oriented triangle surfaces

[`whitney.hpp`](include/physis/geometry/whitney.hpp) constructs the lowest-order Whitney complex of a [`SurfaceGeometry`](surface_geometry.md). It combines signed incidence with **consistent finite-element mass matrices**, including the off-diagonal terms of the edge metric. The class supports oriented meshes with boundary, closed components, mixtures of both and obtuse triangles. Use C++20 with `physis::geometry`.

The existing [cell-complex Hodge operators](../discretisation/include/physis/discretisation/hodge_laplacian.hpp) support diagonal metrics in arbitrary degree. This module specializes to a surface with a piecewise Euclidean metric and reconstructs fields inside each triangle. [Surface periods](periods.md) furnish integral cycles and harmonic representatives on closed surfaces. [Vector heat](vector_heat.md) addresses parallel transport of tangent directions, using a different Laplacian.

## Example

```cpp
#include <physis/geometry/whitney.hpp>
#include <iostream>

int main() {
  using namespace physis::geometry;
  SurfaceGeometry::Mesh square{
    {{0,0,0}, {1,0,0}, {1,1,0}, {0,1,0}},
    {{0,1,2}, {0,2,3}}
  };
  WhitneySurface w{SurfaceGeometry(square)};
  WhitneySurface::Form x{0,1,1,0}, y{0,0,1,1};
  auto dx = w.d(0,x), dy = w.d(0,y);
  auto area = w.wedge(1,dx,1,dy);
  auto tangent = w.evaluate(w.star(dx),0,{.2,.3,.5});
  std::cout << area[0] + area[1] << " area, star dx = "
            << tangent[0] << ' ' << tangent[1] << ' ' << tangent[2] << '\n';

  auto parts = w.decompose(dx);
  auto modes = w.spectrum(1);
  std::cout << w.inner(1,parts.exact,parts.exact) << " exact energy, "
            << modes.betti << " independent harmonic 1-forms\n";

  WhitneySurface relative{SurfaceGeometry(square), WhitneySurface::Boundary::relative};
  auto interior = relative.restrict_form(1,dx);
  std::cout << interior.size() << " active relative edge\n";
}
```

The unit square has integrated area one. Its normal is +z, so the Hodge star rotates `dx` to `dy` and the reconstructed tangent vector is (0,1,0) up to roundoff. The exact energy is one and the disk has no harmonic 1-forms. The relative edge space retains only the diagonal.

## Coordinates, trace and topology

A degree-0 coefficient is a point value, a degree-1 coefficient a line integral along the edge from smaller to larger vertex label, and a degree-2 coefficient an oriented triangle integral. The triangle order fixes the sign. To turn a 2-cochain into a piecewise constant density, divide by each face area. Mesh labels refer to `surface().mesh().points`, `surface().edges()` and `surface().mesh().triangles`, respectively.

| Boundary choice | Active degrees of freedom | Kernel dimensions in degrees 0 and 2 |
|---|---|---|
| `Boundary::absolute` (default) | All vertices, edges and faces. Natural boundary conditions enter through the variational adjoint. | Number of components, number of closed components |
| `Boundary::relative` | All faces, interior vertices and interior edges. Tangential trace vanishes on the boundary subcomplex. | Number of closed components, number of components |

`size(k)` and `indices(k)` give active count and active-to-full ordering. `restrict_form(k,full)` discards excluded trace values. `extend(k,active)` inserts zeros. In particular, restricting the differential of a full potential with a varying boundary trace generally differs from first imposing a zero trace. Cochain operations take **active coordinates**. Disconnected components share one indexing scheme and receive independent gauges.

For oriented surfaces the table follows from ordinary and relative cohomology and Poincaré–Lefschetz duality. `betti()` obtains $b_1=b_0+b_2-(N_0-N_1+N_2)$ from the active counts. These predictions are separate from any numerical nullspace tolerance. All mesh validity requirements of `SurfaceGeometry` apply. Embedded self-intersections do not change the intrinsic complex.

## Local forms and compatible operators

For barycentric coordinates $\lambda_i$ on a triangle of area $A$, the Whitney basis functions are

$$
W_i^0=\lambda_i,\qquad W_{ij}^1=\lambda_i\,d\lambda_j-\lambda_j\,d\lambda_i,\qquad W_f^2=dA/A.
$$

The 1-form uses its metric-dual tangent vector in the face. Each basis form integrates to one over its oriented simplex and to zero over the others of that degree. These spaces commute with exterior differentiation under interpolation by simplex integrals. The standard mathematical background includes [Dodziuk's finite difference approach to Hodge theory](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/dodziuk.pdf) and [Arnold, Falk and Winther on finite element exterior calculus](https://ow3.math.rutgers.edu/~falk/papers/acta.pdf).

- `d(k,a)` is the coboundary from degree $k$ to $k+1$, with $k=0,1$. Vertex differences and signed sums around face boundaries give $D_1D_0=0$. `transpose_d(k,b)` is the ordinary transpose.
- `mass(k,a)` applies $M_k$ and `inverse_mass(k,b)` solves with it. On a triangle, $(M_0)_{ij}=A(1+\delta_{ij})/12$ and $M_2=1/A$. For $M_1$, three equally weighted edge-midpoint samples integrate every product of affine shape functions exactly. A negative cotangent weight in the scalar stiffness is compatible with a positive Whitney mass.
- `inner(k,a,b)` computes $a^\top M_k b$. `delta(k,b)` applies the adjoint $\delta_k=M_{k-1}^{-1}D_{k-1}^\top M_k$ for $k=1,2$.
- `laplacian(k,a)` implements the **nonnegative** operator $\Delta_k=D_{k-1}\delta_k+\delta_{k+1}D_k$, omitting terms outside the complex. It commutes with $D$ and satisfies $\langle a,\Delta_k a\rangle=\|Da\|^2+\|\delta a\|^2$. On unrestricted vertex cochains, $M_0\Delta_0$ equals the cotangent stiffness. `SurfaceGeometry::laplacian` has the opposite sign and uses lumped vertex areas.

`integrate_edges(vertex_field)` integrates a piecewise linear vector field along active edges. `project_faces(face_field)` projects triangle-wise constant vectors into Whitney 1-forms in the $L^2$ metric, discarding normal components. `evaluate(edges,face,barycentric)` reconstructs the tangent vector in one face. The along-edge trace agrees between adjacent faces. Other components may jump.

## Products and Hodge star

`wedge(k,a,l,b)` integrates the wedge product of the reconstructed forms over each simplex of degree $k+l\leq2$. Multiplying by a zero-form uses its average over the output simplex. For local cochains $a,b$ on the three cyclic edges of a face, the product of 1-forms is

$$
(a\wedge_h b)_f=\tfrac16\sum_{i=0}^2(a_i b_{i+1}-a_{i+1} b_i)
$$

with indices modulo three and signs converted to the face orientation. This product is graded-commutative and satisfies the discrete Leibniz rule. Projection back to the lowest-order space generally loses associativity. See [Wilson on cochain algebra under refinement](https://www.sciencedirect.com/science/article/pii/S0166864107000314).

`star(a)` solves $\langle b,*_h a\rangle_1=\sum_f(a\wedge_h b)_f$ for all active $b$. This is an $L^2$ projection of the signed quarter-turn into the chosen edge space, including the same trace restrictions in the relative case. It is skew-adjoint. In general $*_h^2\ne-I$, because a rotated field can have a discontinuous tangential trace.

## Hodge decomposition and spectra

`decompose(a)` returns the orthogonal splitting $a=D_0 u+\delta_2 v+h$. The exact part has zero circulation around closed loops. The coexact part carries the entire discrete curl. The harmonic part is both closed and co-closed. The two solves use

$$
D_0^\top M_1 D_0 u=D_0^\top M_1 a,\qquad
M_2 D_1 M_1^{-1}D_1^\top M_2 v=M_2 D_1 a.
$$

On components with a degree-0 or degree-2 kernel, pin one coefficient to remove the corresponding constant or oriented area mode. Other components require no pin. The potential's gauge does not affect its differential.

`spectrum(k)` solves $K u=\mu M_k u$ with $K=M_k\Delta_k$. For $M_k=LL^\top$, diagonalize $L^{-1}K L^{-\top}$ and map back by $L^{-\top}$. The returned modes are mass-orthonormal, eigenvalues ascending, with floating-point zeros left unchanged. A repeated eigenvalue determines an invariant space whose orthonormal basis is nonunique.

Mass actions use local entries. Solves in degrees zero and one use [band Cholesky after graph reordering](include/physis/geometry/surface_factor.hpp). Each factor defaults to at most 8,000,000 band entries. Increase the constructor budget after checking memory. Dense eigensystems and the two potential solves default to order at most 1,024 per matrix, adjustable through the last argument. Dense cost is cubic and the condition number can grow on poor meshes. Report residuals alongside spectra.

## Verification and convergence

[The C++ checks](tests/check_whitney.cpp) cover incidence, adjointness, Leibniz, eigen residuals and normalization, both kinds of boundary, an empty relative edge space, disconnected components, geometric scaling, orientation reversal, torus periods and exact planar reconstruction. They also compare positive 1-form eigenvalues with the combined positive spectra in degrees zero and two. [The Python reference](tests/reference_whitney.py) independently builds local metrics from barycentric moments, uses weighted least squares for the splitting and calls SciPy's generalized symmetric eigensolver.

On a unit square with $n$ subdivisions per side and one fixed diagonal in each cell, the first positive eigenvalue gives the following observed refinement.

| Degree and condition | n = 2 | n = 4 | n = 8 | Continuum target |
|---|---:|---:|---:|---:|
| 0 absolute | 11.7154 | 10.3570 | 9.9946 | $\pi^2$ |
| 0 relative | 32.0000 | 22.8658 | 20.5055 | $2\pi^2$ |
| 2 absolute | 20.8229 | 20.0585 | 19.8226 | $2\pi^2$ |
| 2 relative | 8.8082 | 9.5751 | 9.7938 | $\pi^2$ |

Each refinement reduced the absolute error by a factor greater than three in these four cases. These are empirical checks on a controlled family. General convergence depends on geometric approximation, approximation spaces and mesh regularity. Recent work includes a [2025 framework for generalized Whitney forms](https://arxiv.org/abs/2505.08934) and distinct 2026 preprints on [surface DEC](https://arxiv.org/abs/2611.21960) and [finite element exterior calculus on closed manifolds](https://arxiv.org/abs/2611.12171).

From the repository root, run the offline C++ checks and optionally regenerate the independent values with NumPy and SciPy.

```sh
out=build/earth-next/geometry
cmake -S foundations/physis -B "$out/gcc" -DPHYSIS_CHECKS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build "$out/gcc" --target check_physis_whitney
ctest --test-dir "$out/gcc" --output-on-failure -R '^check_physis_whitney$'
python3 foundations/physis/geometry/tests/reference_whitney.py
```
