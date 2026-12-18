# Bending of closed triangulated surfaces

Given measured vertex coordinates and oriented triangles, how much of a bending signal comes from shape, how much from triangulation, and how much could be caused by measurement error? These tools use the [existing surface operators](surface_geometry.md) to compute two discrete energies and their derivatives. They can also relax a shape subject to global constraints, measure second variations on small meshes and propagate a supplied model of correlated coordinate errors.

All names are in `physis::geometry`. Link `physis::geometry` and use C++20. Length units must be consistent throughout.

| Header | Main entry points |
|---|---|
| `bending.hpp` | `BendingSurface`, `Helfrich`, `energy`, `variation`, `measures`, area, signed volume and curvature gradients |
| `circle_bending.hpp` | `circle_bending` and `circle_variation` for a Möbius-invariant energy |
| `shape_relaxation.hpp` | `ShapeMetric`, `projected_descent` and `relax_bending` |
| `bending_modes.hpp` | `bending_modes` for a mass-normalized constrained Hessian |
| `shape_uncertainty.hpp` | `shape_uncertainty`, `circle_uncertainty` and `shape_covariance` for a local Gaussian model |

## A six-vertex experiment

This synthetic example deforms a regular octahedron, fixes its new area and volume and tries to lower its energy. The last measurement models a 3% common uncertainty in coordinate scale.

```cpp
#include <physis/geometry/bending_modes.hpp>
#include <physis/geometry/shape_uncertainty.hpp>
#include <iostream>

int main() {
  using namespace physis::geometry;
  SurfaceGeometry::Mesh mesh{
    {{0,0,1}, {0,0,-1}, {1,0,0}, {0,1,0}, {-1,0,0}, {0,-1,0}},
    {{0,2,3}, {0,3,4}, {0,4,5}, {0,5,2}, {1,3,2}, {1,4,3}, {1,5,4}, {1,2,5}}};
  Helfrich law{1.3, .45, -.12, .18, .07, .03, 18.1};
  auto modes = bending_modes(BendingSurface(mesh), law); // fixed area only

  mesh.points = {{.12,-.08,1.45}, {-.11,.05,-.84}, {1.24,.08,.04},
                 {-.14,.83,-.08}, {-.96,-.07,-.1}, {.04,-1.03,.12}};
  BendingSurface s(mesh);
  ShapeField dx = mesh.points;
  for (auto& x : dx) x = .03*x;
  auto variation = s.variation(law, dx);
  auto circles = circle_bending(s);

  RelaxationOptions o;
  o.max_steps = 15;
  o.smoothing_length = .42;
  o.initial_step = 2;
  auto run = relax_bending(s, law, o);
  std::array<ShapeField,1> factors{dx};
  auto area = shape_uncertainty(s, factors, Helfrich{0,0,0,1});

  std::cout.precision(12);
  std::cout << modes.eigenvalues.size() << ' ' << modes.eigenvalues.front() << '\n'
            << variation.energy << ' ' << circles.energy << '\n'
            << run.final.energy(law) << ' ' << run.final.measures().area << ' '
            << run.final.measures().volume << '\n'
            << area.quadratic_mean << ' ' << std::sqrt(area.quadratic_variance) << '\n';
}
```

Expected output, rounded to 12 significant figures, is

```text
11 1.82984053721
30.3845626818 0.1045363104
29.2392487229 7.86231495592 1.55196566667
7.86939103938 0.471845026669
```

The optimization accepts 15 steps and stops at `RelaxationStatus::step_limit`. The area and volume constraints hold throughout the recorded history. The final two figures are the predicted area mean and standard deviation under the scale error. For area the quadratic error model is exact in this experiment.

## Two discrete energies

### Signed edge curvature

`BendingSurface` owns a [`SurfaceGeometry`](surface_geometry.md) or takes its `Mesh`. The mesh must be one closed, connected, consistently oriented triangular manifold. For incident faces $(i,j,k)$ and $(j,i,l)$, let $t$ be the unit tangent from $i$ to $j$ and $n_1,n_2$ their unit normals. Each hinge stores length $l_e$ and signed exterior angle

$$
\theta_e=\operatorname{atan2}\!\left(t\cdot(n_1\times n_2),n_1\cdot n_2\right).
$$

The sign is positive at a convex edge of an outward oriented surface. Split each integrated curvature equally between the endpoints and divide by the dual area $A_i$.

$$
C_i=\tfrac12\sum_{e\ni i} l_e\theta_e,\qquad
h_i=C_i/A_i,\qquad
C=\sum_i C_i,\qquad
W=\tfrac14\sum_i A_i h_i^2 .
$$

Thus `measures().twice_mean` estimates $2H$, `moment` estimates $\int 2H\,dA$ and `willmore` estimates $\int H^2\,dA$. See the [discrete differential geometry course notes](https://www.geometry.caltech.edu/pubs/GSD06.pdf) for edge curvature measures and [Jülicher's triangulated model](https://www.pks.mpg.de/fileadmin/user_upload/MPIPKS/group_pages/BiologicalPhysics/juelicher/publications/1999-1990/mvhtg.pdf) for bending by vertex stars. Two dual area rules are available.

* `DualArea::barycentric` assigns a third of each face to each corner. This positive rule is the default.
* `DualArea::circumcentric` uses $A_i=\tfrac14\sum_j w_{ij}l_{ij}^2$ with $w_{ij}$ the half-sum of opposite cotangents. Local pieces are signed and smooth through a right angle. See [Hirani, Kalyanaraman and VanderZee](https://arxiv.org/abs/1204.0747) on positivity under Delaunay conditions. The implementation checks the actual assembled cells, rejecting any at or below $10^{-10}$ of its barycentric area. It does not clip negative pieces or change connectivity.

The [Helfrich curvature model](https://doi.org/10.1515/znc-1973-11-1209) is augmented with a constant Gaussian term, tension, pressure and a penalty on integrated curvature. `energy(law)` evaluates

$$
E=\frac{\kappa}{2}\sum_i A_i(h_i-c_0)^2
 +\bar\kappa\,2\pi\chi+\tau A-pV+\frac{\lambda}{2}(C-C_*)^2.
$$

The fields of `Helfrich` in declaration order are `rigidity` $\kappa$, `spontaneous` $c_0$, `gaussian` $\bar\kappa$, `tension` $\tau$, `pressure` $p$, `moment_stiffness` $\lambda$ and `target_moment` $C_*$. Rigidity and moment stiffness must be nonnegative. Default energy is $2W$. The Gaussian integral is $2\pi\chi$ by Gauss–Bonnet and constant for fixed topology. Signed volume $V$ comes from oriented tetrahedra relative to a common vertex. Reversing all faces changes the signs of $V$, $C$ and $h_i$ and leaves $W$ unchanged. With energy dimension $U$ and length $L$, the seven coefficients have units $U,L^{-1},U,U/L^2,U/L^3,U/L^2,L$.

### Intersecting circumcircles

`circle_bending` evaluates [Bobenko's conformal energy](https://page.math.tu-berlin.de/~bobenko/papers/2005_Bob.pdf) and reports all exterior angles $\beta_e$ and vertex excesses.

$$
W_B=\frac12\sum_i\left(\sum_{e\ni i}\beta_e-2\pi\right).
$$

Inversion about vertex $i$ sends the two circumcircles to lines through $j'$. The turning angle from $j'-k'$ to $l'-j'$ equals $\beta_e$. This expression avoids constructing large circumcenters. Its continuous counterpart uses $\int (H^2-K)\,dA$. For example, a convex inscribed octahedron has $W_B=0$ and hinge $W\approx15.7471$. The invariance of $W_B$ extends to inversion wherever the transformed mesh is admissible. The hinge model depends on the choice of dual areas.

`circle_variation` differentiates $W_B$. It throws if `min_sine`, the smallest sine of an intersection angle, is at most $10^{-9}$. A cocircular pair can have finite energy and a nondifferentiable unsigned angle. This matters even on smooth-looking grids. [Bobenko and Schröder](https://multires.caltech.edu/pubs/Willmore.pdf) study discrete flow for the conformal energy.

## Derivatives, optimization and the constrained spectrum

`s.variation(law)` and `circle_variation(s)` return the value and Euclidean gradient with three entries per vertex. A nonempty direction also returns `hessian_action`, the change of the gradient in that direction. The negative gradient gives the force associated with a potential. `area_gradient` uses the cotangent formula, `volume_gradient` sums a third of the oriented face area vectors at each vertex and `moment_gradient` uses the Euclidean Schläfli identity $\sum_e l_e\,d\theta_e=0$.

For the hinge energy, the coefficients of $dA_i$ and $dC_i$ are

$$
a_i=\tau+\tfrac12\kappa(c_0^2-h_i^2),\qquad
b_i=\kappa(h_i-c_0)+\lambda(C-C_*).
$$

A directional pass supplies $dh_i=(dC_i-h_i\,dA_i)/A_i$, $da_i=-\kappa h_i\,dh_i$ and $db_i=\kappa\,dh_i+\lambda\,dC$. First- or second-order jets from `calx::differentiation` operate on nine face or twelve hinge coordinates. Scattering the local derivatives with these coefficients includes the global coupling in the moment penalty. The pressure contribution uses the derivative of the oriented face area vectors. After mesh construction, either derivative pass costs linear work and storage in the mesh size.

### Projected steps

`ShapeMetric` uses barycentric lumped mass $M$, positive semidefinite cotangent stiffness $K$ and smoothing length $\ell$ to define

$$
G=(M+\ell^2K)M^{-1}(M+\ell^2K).
$$

The inverse uses two solves with the same band Cholesky factor. Its memory budget defaults to eight million band entries. The mass always comes from `SurfaceGeometry`, including when curvature uses circumcentric areas. At $\ell=0$, $G=M$.

`projected_descent` solves $Gd+\nabla E+B\mu=0$, $B^Td=0$ with columns of $B$ the active area and volume gradients. This routine accepts other gradients such as `circle_variation(s).gradient`. The normalized constraint Gram determinant must exceed `rank_tolerance`, by default $10^{-10}$. Otherwise `dependent` is true and velocity is empty. Both constraints are dependent at a regular octahedron. Projection is repeated to remove residual normal error. The slope is $\nabla E\cdot d=-\|d\|_G^2$ up to rounding.

`relax_bending` minimizes the hinge energy. Each trial starts with a displacement capped by `max_edge_fraction` of the local shortest incident edge. Newton corrections along the initial metric normals of the step restore the original targets. The two residual scales are initial area $A_0$ and the equal-area sphere volume $A_0^{3/2}/(6\sqrt\pi)$. A trial must satisfy the relative tolerances, retain a fraction `min_area_ratio` of each original face area, keep each normal within a right angle of its previous direction and avoid a hinge angle jump of $\pi$ or more. Corrections may exceed the initial displacement cap.

Accepted steps lower energy strictly and pass an Armijo test with coefficient $10^{-4}$. The history starts with the supplied state. Each later row gives the new energy, area and volume together with the incoming step's slope, projected norm, step length, backtrack count and correction count. `stationary` means the projected norm fell below `gradient_tolerance` times the larger of one and the full norm. Inspect `line_search_failed`, `dependent_constraints` and `step_limit` separately. No failed trial replaces the last accepted state.

This is a local geometric optimization. Its step parameter has no calibrated physical time scale. Recent preprints by [Liu and Zhao](https://arxiv.org/abs/2606.16697) and [Zhao](https://arxiv.org/abs/2608.07244) develop parametric finite element schemes with explicit choices of velocity and dissipation. Their numerical guarantees concern those schemes.

### Constrained modes on a small mesh

`bending_modes` recomputes multipliers in the mass metric. The default fixes area, leaves volume free and removes translations and infinitesimal rotations. The Lagrangian is $L=E+\mu_A A+\mu_V V$. The Hessian uses the effective tension $\tau+\mu_A$ and pressure $p-\mu_V$. The terms involving constraint Hessians survive even on tangent directions.

In coordinates $y=M^{1/2}dx$, exclude $M^{-1/2}\nabla A$, $M^{-1/2}\nabla V$ when active and optionally the six rigid fields multiplied by $M^{1/2}$. Pivoted QR gives a complementary basis. Hessian actions form a reduced dense matrix that is checked for asymmetry, symmetrized and diagonalized. Returned modes satisfy $v_i^T M v_j=\delta_{ij}$. The order budget `max_dofs` defaults to 180 Cartesian coordinates before reduction. The construction costs cubic work and quadratic memory. Dependent constraints raise an exception.

At a stationary constrained solution, a negative eigenvalue exhibits a direction of negative second variation. Away from stationarity even rigid rotations need not be Hessian null vectors. Check `projected_norm` and `asymmetry` before interpreting the spectrum. For the regular octahedron in the experiment the residual is below $10^{-14}$, the area multiplier is $0.4643444223$ and the four eigenvalue groups are approximately 1.82984, 4.66920, 9.34745 and 21.72538 with multiplicities 3, 3, 3 and 2. These values characterize the chosen discrete model, mesh and constraints.

## Correlated measurement uncertainty

Supply a list of `ShapeField` columns $F$ in vertex order. The local model is $x_{\rm observed}=x+Fz$ with independent standard normal $z$. For example, a single calibration error has a column proportional to the full coordinate field. A common offset along a fixed axis has the same vector at every vertex. The user supplies the error scale and correlations. These functions do not estimate them from one mesh.

For a scalar measurement $f$ the quadratic Taylor model is

$$
q(z)=f(x)+b^Tz+\tfrac12 z^TDz,\qquad b=F^T\nabla f,\qquad D=F^T\nabla^2 f\,F.
$$

`shape_uncertainty` uses the supplied `Helfrich` coefficients. `Helfrich{0,0,0,1}` selects area and `Helfrich{0,0,0,0,-1}` selects signed volume. `circle_uncertainty` requires differentiable circumcircle angles. `linear` and `curvature` return $b$ and the symmetrized $D$. A rank $r$ model uses $r$ Hessian actions and $O(r^2)$ pairings. The default limit is 64 columns.

The linear variance is $b^Tb$. Standard Gaussian second and fourth moments give

$$
\mathbb E q=f(x)+\tfrac12\operatorname{tr}D,\qquad
\operatorname{Cov}(q_1,q_2)=b_1^Tb_2+\tfrac12\sum_{ij}D_{1,ij}D_{2,ij}.
$$

`shape_covariance` requires both measurements to use the same underlying random coordinates in the same order. The code checks dimensions. A change of orthonormal coordinates applied to both factor matrices preserves the answer. `max_rms_edge_fraction` is the largest root mean squared edge-vector error divided by that edge's length.

These moments are exact for the quadratic polynomial. Cubic terms of the original functional can interact with its linear part at the same order in variance as the quadratic correction. For example, under a common scale $1+\sigma z$, true signed volume varies as $V(1+\sigma z)^3$. The quadratic surrogate variance is $V^2(9\sigma^2+18\sigma^4)$ while the full variance is $V^2(9\sigma^2+36\sigma^4+15\sigma^6)$. A large edge error, very thin triangles, uncertain orientation or a nearby angle singularity calls for testing the complete measurement model over plausible perturbations. The [JCGM guides on measurement uncertainty](https://www.bipm.org/en/web/guest/publications/guides) discuss linearized propagation and distribution propagation by Monte Carlo.

## Mesh refinement and limits

The [test meshes](tests/bending_common.hpp) include a torus with major radius $\sqrt2$ and minor radius 1. Sample both angles uniformly on a $2n$ by $n$ grid. Each parameter cell becomes a cyclic planar trapezoid. Compare using the same diagonal in every cell with alternating diagonals in a checkerboard. The smooth torus has $\int K\,dA=0$ and $W=2\pi^2\approx19.73921$ by integrating the principal curvatures $1$ and $\cos v/(\sqrt2+\cos v)$.

| $n$ | Vertices | Barycentric $W$, uniform | Barycentric $W$, alternating | Circumcentric $W$, either | $W_B$, either |
|---:|---:|---:|---:|---:|---:|
| 8 | 128 | 19.69043 | 21.94379 | 19.81814 | 18.78736 |
| 16 | 512 | 19.70005 | 22.11177 | 19.73261 | 19.42927 |
| 32 | 2048 | 19.72754 | 22.18112 | 19.73593 | 19.65473 |
| 64 | 8192 | 19.73617 | 22.20012 | 19.73828 | 19.71758 |

The two triangulations have identical sample positions. Each diagonal has zero hinge angle and zero cotangent weight in exact arithmetic. The integrated mean and circumcentric cells agree. Switching diagonals redistributes barycentric area between vertices, changing the squared curvature even in this refinement series. On a locally uniform grid, write $a$ for a cell's area to leading order. In the alternating pattern one color of vertices belongs to eight triangles and the other to four. Their barycentric areas approach $4a/3$ and $2a/3$, respectively, while the uniform pattern gives $a$. For slowly varying curvature the factor in the sum of $C_i^2/A_i$ is therefore approximately $(3/4+3/2)/2=9/8$. The measured ratio at $n=64$ is 1.12484.

The near-zero circle angles prevent differentiating $W_B$ on these meshes. For a separate check, projecting subdivided octahedron edge midpoints to the unit sphere gives barycentric $W$ of 12.65701 at 258 vertices and 12.58935 at 1026 vertices, approaching $4\pi$.

These experiments give no general convergence guarantee. [Degrooff, Gladbach and Olbermann (2026)](https://doi.org/10.1515/cmam-2025-0192) obtain convergence results for a construction with independent edge directors. Those results do not establish consistency of these hinge formulas on arbitrary triangulations. For a measured surface, report the area rule and resolution, compare triangulations if possible and assess sensitivity to coordinate noise. Refining a noisy surface can amplify curvature error. Fixing its area during optimization also preserves any bias in that initial area.

`SurfaceGeometry` rejects faces whose double area divided by longest edge squared is at most $10^{-12}$. `BendingSurface` also rejects hinges near the $\pm\pi$ branch cut when the cosine is negative and the absolute sine is below $10^{-10}$. Finite derivatives can still be ill-conditioned above these thresholds. Center and rescale extreme coordinates before use. These routines leave topology fixed. They do not detect global self-intersections or guarantee that a continuous path between accepted states stays embedded. An intersecting mesh can have an algebraically valid signed volume with no enclosed-volume interpretation.

## Independent checks

[`tests/bending_reference.py`](tests/bending_reference.py) uses 50-decimal-digit `mpmath` arithmetic for numerical differentiation. It constructs directed normals with signed arccosines, computes circumcenters from perpendicular bisectors and sums tetrahedral determinants. NumPy builds a dense stiffness matrix from face coordinate pseudoinverses and solves the full coupled descent system. A separate constrained spectrum uses a full numerically differentiated Lagrangian Hessian and an SVD basis. Run `python3 tests/bending_reference.py` in this directory to reproduce the reference values in [`bending_values.hpp`](tests/bending_values.hpp). Python is optional for normal C++ builds.

The five registered targets exercise analytic invariants, high-precision derivatives, finite differences through flat hinges, conformal transformations, constraint restoration, rigid modes, spectral residuals and failure paths. [`check_shape_uncertainty.cpp`](tests/check_shape_uncertainty.cpp) also compares nonlinear energies and their joint covariance against independent tensor-product three-point Gaussian quadrature. Halving the synthetic error scale from 0.01 to 0.005 reduces the discrepancy in mean hinge energy from $2.07\times 10^{-7}$ to $1.29\times 10^{-8}$. This local test uses the exact nonlinear energies at each quadrature node.
