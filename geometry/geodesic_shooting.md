# Local two-point geodesics and endpoint sensitivities

[`geodesic_shooting.hpp`](include/physis/geometry/geodesic_shooting.hpp)
solves $\exp_x(v)=y$ for a Riemannian metric in one regular coordinate
chart. It uses the [Jacobi differential](jacobi.md) to correct the initial
velocity $v$. The affine interval is always $[0,1]$. The resulting
length is $\|v\|_{g_x}$. For a chosen branch inside a normal neighborhood
the velocity represents the local Riemannian logarithm.

```cpp
#include <physis/geometry/geodesic_shooting.hpp>
#include <iostream>

int main() {
  using namespace physis::geometry;
  RoundSphere sphere{2.3};
  Point<2> x{1.2,.1}, y{.87,1.4};
  auto shot = shoot_geodesic(sphere,x,y,{});
  if (!shot.converged()) return 1;
  auto change = shot.variation({0.,0.},{0.,1.});
  std::cout << shot.length << " " << shot.residual << " "
            << change.length.value() << "\n";
}
```

The last value is the change of length per radian of target longitude.
The initial velocity is `shot.flow.initial_velocity`. For a point partway
along this solution, call `jacobi_flow` with that velocity and an interval
in $[0,1]$. Link `physis::geometry` with C++20.

## Choosing a branch

Supply a finite guess as the fourth argument. Zero starts at the constant
curve. A velocity from a nearby solved problem is useful for continuation.
Angles are unwrapped by the caller. The input longitudes $0$ and $4$
radians on a unit sphere can lead to an equatorial arc of length 4, even
though a shorter arc joins the same physical endpoints. A nonsingular
endpoint differential establishes local invertibility for the exact map.
It cannot rule out earlier conjugate points, a cut locus, or competing
geodesics. Treat the returned length as a branch length.

For other approaches, [Sutti](https://arxiv.org/abs/2309.03585)
studies single and multiple shooting with specialized Jacobians on
Stiefel manifolds. [Mataigne, Zimmermann and Miolane](https://arxiv.org/abs/2403.11730)
exploit matrix structure for a family of metrics.
[Stoye et al. (2026)](https://link.springer.com/article/10.1007/s10543-026-01141-9)
investigate injectivity radii using geodesic loops and curvature.
The general local solver here requires coordinate metric jets and makes
no assumption that a global injectivity radius is known.

## Newton updates

Let $z$ be the computed endpoint, $B$ the differential of $z$ with respect
to initial velocity and $U_x,U_y$ upper triangular Cholesky factors
satisfying $U^\top U=g$. The Newton update solves

$$
M (U_x\delta v)=U_y(y-z),\qquad M=U_y B U_x^{-1}.
$$

Using fixed endpoint frames gives all rows and columns common length
units. A pivoted QR solve computes the correction. The merit function is
$\|U_y(y-z)\|_2$, a local measure of a coordinate difference. Each
accepted step of size $\alpha$ decreases this residual by more than
$10^{-4}\alpha$ times its previous value. The solver starts with a full
step and halves it on insufficient decrease or a domain or overflow
error during trial integration.

The reported `minimum_stretch` and `maximum_stretch` are the extreme
singular values $s,S$ of $M$, computed from the symmetric block matrix
with $M$ and $M^\top$ off the diagonal. This avoids squaring the
condition number. The values approach intrinsic stretches at closure.
The solver estimates resolution from integrations with $N$ and $2N$
RK4 steps at the **same** velocity. `flow` and `steps` describe the
finer integration.

## Resolution and failures

The optional fifth argument is `ShootingOptions`. By default $N=16$,
with six possible doublings, 20 accepted Newton steps and 12 halvings
per update. Both solvers must sample positive definite metrics. Invalid
options, an invalid initial or refined ray, or an unrepresentable
factorization may throw. No sampler can detect every chart singularity
between stages.

* The conditioning floor is `minimum_rcond` times $\max(1,S)$, with
  default factor $10^{-8}$. A small $s$ can be a genuine conjugate
  point or a numerical error. The solver compares $s$ with this floor
  and the difference between the two estimates of $M$, refining if
  ambiguous.
* `residual` and `endpoint_gap` must each be at most
  `tolerance` times $\min(1,s)$. `velocity_gap` must be at most
  `tolerance`. All three norms use the target coframe. The default
  tolerance is $10^{-9}$ in the metric's length unit.
* `differential_gap` is the maximum Frobenius norm of changes in the
  four Jacobi blocks in the fixed orthonormal frames. It must be at most
  `differential_tolerance` times $\min(1,s)$ with default factor $10^{-7}$.
  This guards the sensitivity calculation even when the position is
  already exact. The comparisons are numerical diagnostics and provide
  no certified bound.

| `ShootingStatus` | Interpretation |
| --- | --- |
| `converged` | The fine-grid path passed closure, conditioning and refinement tests |
| `ill_conditioned` | The estimated smallest stretch is at or below the floor with sufficiently small change in $M$ |
| `underresolved` | Refinement limit reached with unreliable differential or phase |
| `iteration_limit` | The allowed corrections did not achieve closure |
| `no_descent` | No acceptable damped step found |

Call `variation(dx,dy)` only on a converged result. Solving
$B W_0=dy-A\,dx$ fixes both endpoints of the Jacobi field. The function
uses the chart connection to convert its covariant rates to variations
of initial and final **coordinate** velocity. The length derivative
comes from the boundary term
$(g_1(u_1,dy)-g_0(u_0,dx))/\ell$. It is an empty optional at zero
length, where the norm has no linear differential.

## Validation

[41 checks](tests/check_geodesic_shooting.cpp) include an oblique
flat metric with a $10^{24}$ ratio of diagonal entries, polar coordinates,
a hyperbolic arc requiring damping, a spherical antipode with excellent
closure and a nearly singular differential, independent Dormand–Prince
replay, and simultaneous motion of both endpoints checked against
great-circle formulas. A deliberately underresolved case has zero
endpoint error and still fails the differential test.

For an independent oblate-ellipsoid comparison use the
[GeographicLib inverse solution](https://geographiclib.sourceforge.io/html/C/intro.html)
with the Python package version 2.1.

```python
from geographiclib.geodesic import Geodesic

g = Geodesic(1.0, 1.0 / 298.257223563)
print(g.Inverse(35., 139., 37., 238., Geodesic.ALL))
```

This geodesic crosses the antimeridian. The reference length is
1.3269693561844649 equatorial radii. On the tested build the absolute
differences in length and both bearings in radians were below
$3\times10^{-10}$. The reduced length, recovered from the transverse
stretch multiplied by length, agreed within $5\times10^{-12}$.
