# Geodesic variations, parallel transport and optical distances

[`jacobi.hpp`](include/physis/geometry/jacobi.hpp) integrates a geodesic,
a parallel frame and all first variations of its initial data together.
An additional function transports vectors on a prescribed curve.
The metric can have either Riemannian or indefinite signature. The optical
projection uses four spacetime dimensions and signature $(-,+,+,+)$.
Link `physis::geometry` with C++20.

## A family of great circles

On the unit sphere launch an eastbound ray from the equator. Perturb
its initial velocity slightly north. At the quarter circle this causes a
unit displacement per radian, and at the antipode the displacement vanishes.

```cpp
#include <physis/geometry/jacobi.hpp>
#include <iostream>
#include <numbers>

int main() {
  using namespace physis::geometry;
  constexpr double pi = std::numbers::pi;
  RoundSphere sphere;
  for (double t : {pi/2, pi, 1.5*pi}) {
    auto ray = jacobi_flow(sphere,{pi/2,0.},{0.,1.},t,512);
    auto field = ray.propagate({0.,0.},{-1.,0.});
    std::cout << field.separation[0] << " " << ray.signed_volume() << "\n";
  }

  // Follow a parallel of latitude, which is generally not a geodesic.
  auto latitude = [](auto phi) {
    return std::array<decltype(phi),2>{.94,phi};
  };
  auto P = transport_along(sphere,latitude,0.,2*pi,512);
  auto carried = P({1.,0.});
  std::cout << carried[0] << " " << carried[1] << "\n";
}
```

The first two columns approach $-\sin t$ and $\sin(t)/t$. The final
line uses coordinate components, so multiplying the second component
by $\sin(0.94)$ expresses the rotation in the orthonormal tangent
frame. The angle is $-2\pi\cos(0.94)$ modulo $2\pi$. The curve is
differentiated with a Calx dual number. For curves with corners, call
`transport_along` once per smooth segment and compose the results.

## The differential of geodesic flow

Write $u=\dot x$, $\Lambda^i{}_j=\Gamma^i{}_{aj}u^a$ and
$D_t V=\dot V+\Lambda V$. With the sign convention in
[the curvature header](include/physis/geometry/curvature.hpp),
`tidal_operator(levi_civita(metric,x),u)` computes

$$
F^i{}_b=R^i{}_{jab}u^ju^a,\qquad
D_t^2 J=FJ.
$$

For constant sectional curvature $K$ this gives
$FJ=K(g(u,J)u-g(u,u)J)$. Positive curvature focuses initially diverging
rays. Negative curvature stretches their transverse separation. The
implementation contracts connection derivatives from
[second-order jets](covariant.md) directly, so no finite difference step
enters the tidal operator.

`jacobi_flow(metric,x,u,t,steps)` advances to affine parameter $t$.
`position` and `velocity` give the endpoint. `parallel(v)` applies the
parallel propagator $P$ with $D_tP=0$, $P(0)=I$. The blocks `A,B,C,D`
express the [bilocal geodesic operators](https://arxiv.org/abs/1811.10284)
as a map from initial to final coordinate bases,

$$
\begin{pmatrix}J\\ D_tJ\end{pmatrix}_t =
\begin{pmatrix}A&B\\ C&D\end{pmatrix}
\begin{pmatrix}J\\ D_tJ\end{pmatrix}_0.
$$

* `propagate(separation,rate)` expects the covariant rate $D_tJ$.
  For a parallel initial shift, set `rate` to zero.
* `coordinate_variation(dx,du)` differentiates the chart phase
  $(x,u)$ at fixed $t$. It sets $D_tJ(0)=\delta u+\Lambda(0)\delta x$
  and returns the final `Phase` with $\delta u=D_tJ-\Lambda(t)J$.
  These corrections matter whenever the coordinate basis varies.
* `exp_differential()` gives $d\exp_x$ at $tu$ as $B/t$, with the
  identity limit at zero. `signed_volume()` evaluates
  $\det(P^{-1}d\exp_x)$ in parallel-related bases, removing the chart
  volume change. This quantity vanishes at conjugate points. An
  even-dimensional kernel can give a zero with no sign change.
* `defect()` reports absolute maximum component errors in
  $Pu_0=u_t$, $P^\top g_tP=g_0$ and preservation of the Wronskian
  $g(J_1,D_tJ_2)-g(D_tJ_1,J_2)$ for all input basis pairs. The last
  identity uses the endpoint metric in each tangent space.

## Null rays and an observed image

For `null_screen(ray,observer,e1,e2)` the observer is at the initial event.
Use a unit timelike four-velocity and two orthonormal spacelike vectors
orthogonal to both observer and null tangent $k_0$. Set $c=1$ and use a
consistent length unit. A convenient convention is a past-directed ray,
positive interval and future-directed observer. The angular separation
map and angular diameter distance are

$$
{\cal D}_{AB}=\omega_o\,g_t(Pe_A,B e_B),\qquad
\omega_o=|g_0(k_0,u_o)|,\qquad
D_A=\sqrt{|\det{\cal D}|}.
$$

`matrix` maps infinitesimal angular offsets in radians to proper
separations in the parallel screen. `major` and `minor` are its singular
values. `signed_area` retains parity across a simple caustic, and
`angular_diameter_distance` gives $D_A$. The frequency factor makes the
distances invariant under positive rescaling of $k_0$ with reciprocal
rescaling of the interval. For a unit emitter velocity at the endpoint,
`redshift_factor(ray,observer,emitter)` gives
$1+z=g_t(k_t,u_e)/g_0(k_0,u_o)$, with consistent observer and emitter
time orientations.

The two observables require an imposed null tangent. The code checks
initial nullity after normalizing by observed frequency and checks the
supplied unit and orthogonality conditions to $10^{-10}$. Strong boosts
or poorly scaled coordinates can prevent meeting this absolute tolerance.
Zero observed frequency, unresolved screen scaling and unrepresentable
nonzero areas raise exceptions. Monitor the final null norm and repeat
with more steps. A finite beam, diffraction at a focus, multiple-image
searches and summation over distinct rays require additional modelling.

## Numerical checks and limits

Both solvers use fixed-step classical RK4. Each smooth segment requires a
positive step count, even for zero interval. Negative intervals are allowed.
Supply a regular chart and a finite, symmetric, nondegenerate metric
compatible with second-order jets. A solver can miss a singularity between
sampled stages. Split at transitions and explicitly transform the frame
and tangent data. The intended dimensions are small. Connection derivatives
take $O(n^4)$ storage and arithmetic per stage in addition to the metric
evaluation. A small defect alone does not bound endpoint error. Halve
steps until the observables stabilize, especially before interpreting the
sign of a small determinant.

[The 63 checks](tests/check_jacobi.cpp) include the following cases.

| Reference | Quantity checked |
| --- | --- |
| Cartesian and polar planes | Chart Jacobian and intrinsic volume differ on a radial path |
| Round sphere | Fourth-order convergence, first conjugate point and nonuniform-speed latitude holonomy |
| [Hyperbolic three-space](hyperbolic.md) | Exact transported vector, endpoint and $(\sinh r/r)^2$ volume for distance in curvature radii |
| Surface $z=xy$ | Full phase Jacobian against finite differences of a separate Dormand–Prince geodesic integration |
| Ellipsoid of revolution | Reduced length and forward and reverse scales from GeographicLib |
| [Harte and Drivas, equations 3.85–3.93](https://arxiv.org/pdf/1202.0540#page=16) | Vacuum plane-wave screen $\mathrm{diag}(\sinh t,\sin t)$ and simultaneous focusing of two axes in an isotropic wave |
| [Spatially flat dust FLRW](https://arxiv.org/pdf/astro-ph/9905116#page=5) | For $a(\eta)=\eta^2$, $\eta_o=1$ and $\eta_e=0.75$, recover $1+z=16/9$ and $D_A=a_e(1-\eta_e)=0.140625$ |

For the ellipsoid use unit equatorial radius and WGS84 flattening.
The following reference call works with GeographicLib Python 2.1.

```python
from geographiclib.geodesic import Geodesic

g = Geodesic(1.0, 1.0 / 298.257223563)
print(g.Direct(33.0, -15.0, 61.0, 1.2345, Geodesic.ALL))
```

For unit transverse vectors $v,w$ at the two ends, the
[GeographicLib conventions](https://geographiclib.sourceforge.io/html/C/intro.html)
give $m_{12}=g(w,Bv)$, $M_{12}=g(w,Av)$ and $M_{21}=g(w,Dv)$.
The largest absolute difference in these three quantities on the tested
256-step run was below $6\times10^{-11}$. The same constants were checked
with `geod_gendirect` from PROJ 9.5.1. These packages are optional.

## Related methods

For a surface of revolution, [Karney's geodesic algorithms](https://arxiv.org/abs/1109.4448)
exploit its symmetry. His [2026 triaxial solver](https://arxiv.org/abs/2511.01621)
uses coupled integrals to attack the more general ellipsoid problem.
Here the metric is supplied locally and the caller chooses the initial
direction. The integrator makes no global shortest-path claim.

In relativity, [BiGONLight](https://arxiv.org/abs/2107.06306) applies
the bilocal approach to simulation spacetimes and drift observables.
[Magi, Lepori and Adamek (2026)](https://arxiv.org/abs/2603.24179)
investigate the effect of transporting the screen basis on weak-lensing
rotation and shear. This implementation keeps that basis along one ray.
It leaves metric reconstruction from simulation grids, perturbation
expansions and sky spectra to separate calculations.
