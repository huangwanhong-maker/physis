# Periods on closed triangulated surfaces

A scalar potential on a mesh can change by a whole turn after a walk around a handle. Its differential still has a unique value on every oriented edge. [SurfacePeriods](include/physis/geometry/periods.hpp) separates these global periods from the local energy problem. It accepts a connected, consistently oriented [triangle surface](surface_geometry.md) without boundary. For an open disk see [planar charts](parameterization.md).

## An example

On a torus use two loops that generate integral homology. They need not be the internally selected cycles or start at the same vertex. Each path is a sequence of vertex labels following mesh edges. Repeat the initial vertex at the end to close it.

```cpp
#include <physis/geometry/periods.hpp>

auto chart(physis::geometry::SurfaceGeometry mesh,
           const std::vector<std::size_t>& a,
           const std::vector<std::size_t>& b) {
  physis::geometry::SurfacePeriods periods(std::move(mesh));
  auto map = periods.torus(a,b);
  // The first differential has period one on a and zero on b.
  double check = periods.integrate(map.du,a);
  if (std::abs(check-1) > 1e-9) throw std::runtime_error("period error");
  return map;
}
```

`map.uv[i]` gives the coordinates of vertex $i$ modulo one. In the complex plane the lattice has generators $1,\tau$ and the lifted map is $u+\tau v$. Across a seam, interpolate from a vertex using `du` and `dv` on its two incident triangle edges. Subtracting the wrapped endpoint coordinates directly can introduce a spurious jump.

## Integral cycles and harmonic representatives

1. Use the [tree–cotree decomposition](https://ics.uci.edu/~eppstein/pubs/p-dyngen.html). Choose a spanning tree of the vertices, then a spanning tree of the faces crossing only edges outside the first tree. Euler's formula gives $2g$ unused edges on a surface of genus $g$. Each closes a walk through the vertex tree.
2. Set a unit coefficient on one unused edge and zero on every other unused edge and the vertex tree. Close the form around every triangle by solving from the leaves of the dual tree. All coefficients are integral. Integrating `integral_basis()[i]` around `cycles()[j]` gives the Kronecker delta.
3. Each form $a$ changes by an exact difference $du$ without changing any period. Minimize the piecewise linear Dirichlet energy by solving $d^T W d u=-d^T W a$ with vertex zero fixed. $W$ contains half sums of opposite cotangents. Individual weights may be negative. The stiffness on gradients comes from the sum of nonnegative triangle energies. The sparse conjugate gradient solve uses relative tolerance $10^{-12}$.
4. `harmonic_basis` gives the resulting closed forms. `harmonic(targets)` combines them to match arbitrary real periods. `closure` returns the maximum absolute face circulation. `divergence` returns the largest absolute integrated weak divergence at a vertex. Inspect both residuals on a poorly shaped mesh.

All forms have one value per edge in `surface().edges()` order, from lower to higher label. `inner` integrates the dot product of the locally reconstructed gradients and `wedge` integrates their signed determinant. These operations assume closed inputs, so check `closure` before applying them to external data. They avoid a choice of angular branch at each vertex.

## Genus one

The supplied marking must have determinant $+1$ or $-1$ in the integral basis. Winding twice around a handle can give an independent pair over the reals that fails this test. Let $G,F,H$ be the two diagonal entries and the cross term in the order $\langle du,du\rangle,\langle du,dv\rangle,\langle dv,dv\rangle$. For $\tau=x+iy$ the Dirichlet energy divided by target area is proportional to

$$
\frac{G+2xF+(x^2+y^2)H}{|y|}.
$$

The minimizer is $\tau=(-F+i\,s\sqrt{GH-F^2})/H$, where $s$ is the sign of the wedge integral. Reversing surface orientation conjugates the result. Replacing the second loop by the sum of both loops adds one. Swapping the loops and reversing the old first gives $-1/\tau$.

`area_excess` is $\sqrt{GH-F^2}-1$. Zero corresponds to equality in the conformal energy bound up to solver error. The two area ratios compare the oriented image fraction to the input area fraction on each face. A nonpositive minimum signals a local fold or collapse. The computation estimates a conformal modulus for this discretization. It does not solve a general higher-genus uniformization problem.

## Validation and further work

[Tests](tests/check_periods.cpp) cover sphere, torus and genus two, a unimodular skew pairing, real prescribed periods, modular changes, an orientation reversal at scale $10^{-60}$ and mesh refinement toward $i r/\sqrt{R^2-r^2}$ for a smooth ring torus. A [separate SciPy calculation](tests/periods_reference.py) starts with angular labels and explicit jumps. It obtains the stiffness and right hand side from triangle pseudoinverses and solves the normal equations directly. The resulting modulus for the distorted 13 by 9 example is approximately $-0.0000214445+0.352505i$.

[Gu and Yau](https://www3.cs.stonybrook.edu/~gu/publications/pdf/2002/ComputeConformalStructure.pdf) connect harmonic forms and conformal structure. [Period matrices and homological quasi-trees](https://arxiv.org/abs/2506.02317) studies discrete Riemann surfaces using another construction. The general genus output here is a real harmonic basis, its periods and pairings. [SurfaceJacobian](jacobian.md) takes these as inputs, chooses or verifies a symplectic marking and computes a compatible complex structure and period matrix.
