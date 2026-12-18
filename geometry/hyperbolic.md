# Real hyperbolic geometry

[`PoincareBall<n>`](include/physis/geometry/hyperbolic.hpp) models the
simply connected space of constant sectional curvature $-1/a^2$ in dimension
$n\ge2$. The radius $a$ sets the distance unit. The chart is always the
**open unit ball** in $\mathbb R^n$. Points and tangent vectors use
`Point<n>` arrays. Tangents are coordinate velocities. Use C++20 and
`physis::geometry`.

```cpp
#include <physis/geometry/hyperbolic.hpp>
#include <iostream>

int main() {
  using namespace physis::geometry;
  const PoincareBall<2> plane(2.);
  const Point<2> p{.2, -.15}, q{-.3, .45};
  const auto v = plane.log_map(p, q);
  const auto w = plane.parallel_transport(p, q, v);
  const auto mean = plane.frechet_mean(std::array{p, q}, std::array{1., 3.});
  if (!mean.converged) return 1;
  std::cout << plane.tangent_norm(q, w) << " " << plane.distance(p, q) << "\n";
  std::cout << plane.distance(p, mean.point)/plane.distance(p, q) << "\n";
  std::cout << curvature(plane, p).scalar << "\n";
}
```

The two lengths agree. The mean lies three quarters of the way from $p$
to $q$. The real scalar curvature of this radius-two plane is $-1/2$.

## Coordinates and geodesics

Write $s_x=1-\|x\|^2$. The metric is $g_x=(2a/s_x)^2 I$.
The class satisfies [MetricField](include/physis/geometry/metric.hpp) and
works with [curvature](include/physis/geometry/curvature.hpp),
[covariant derivatives](covariant.md) and [geodesics](include/physis/geometry/geodesic.hpp).
The explicit geodesic operations avoid time stepping.

| Operation | Convention |
| --- | --- |
| `distance(x,y)` | $2a\,\mathrm{asinh}(\|x-y\|/\sqrt{s_xs_y})$ |
| `tangent_norm(x,v)` | $2a\|v\|/s_x$ |
| `exp_map(x,v)` | Endpoint at time 1 for initial velocity $v$ |
| `log_map(x,y)` | Initial velocity to reach $y$ at time 1 |
| `interpolate(x,y,t)` | Constant-speed fraction $0\le t\le1$ by hyperbolic sine interpolation of Lorentz lifts |
| `hyperboloid(x)` | Future sheet with time first, $(a(2/s_x-1),2ax/s_x)$ |
| `half_space(x)` | Positive last coordinate, metric $a^2 I/y_n^2$ |
| `from_hyperboloid(y)`, `from_half_space(y)` | Inverse chart maps |

For distinct endpoints let $D=\|y-x\|$, $e=(y-x)/D$ and
$u=(s_x e-Dx)/\sqrt{D^2+s_xs_y}$. This $u$ is the Euclidean unit
initial tangent. The log is $s_x\,d(x,y)\,u/(2a)$.
For `parallel_transport(x,y,v)` the chord direction bisects the two
directed tangents to the circular geodesic. Two reflections $R_eR_u$,
where $R_u v=2u(u\cdot v)-v$, rotate the initial tangent into the final
one. Their composition leaves the orthogonal complement fixed. Multiply
by $s_y/s_x$ to preserve metric norms. The limiting straight diameter
uses the same formula.

`triangle_area(x,y,z)` gives the unsigned area of the geodesic triangle
in the totally geodesic plane it spans. Move $x$ to the origin. With
$\theta$ the included angle there and
$r=\tanh(d(x,y)/(2a))\tanh(d(x,z)/(2a))$, the area is
$2a^2\operatorname{atan2}(r\sin\theta,1-r\cos\theta)$. A loop around a
counterclockwise triangle in the disk rotates a vector clockwise by the
area divided by $a^2$.

For numerical stability the calculation uses the vertex $x$ opposite a
longest Euclidean chord. Let $u,v$ be the images of $y,z$ upon moving $x$
to the origin and put $D_y=\|y-x\|^2+s_xs_y$, with $D_z$ defined similarly.
Direct subtraction of nearly equal unit tangents can give a spurious area
even on a diameter. Instead compute

$$
d=\frac{v-u}{s_x}
  =\frac{z-x+s_zx}{D_z}-\frac{y-x+s_yx}{D_y}.
$$

Since $1-\|u\|^2=s_xs_y/D_y$, the two arguments of the area formula,
divided by their common factor $s_x$, are $\|u\wedge d\|$ and
$(s_y/D_y+s_z/D_z+s_x\|d\|^2)/2$. The wedge norm uses all coordinate
minors and costs $O(n^2)$. The ball margin $s_x$ uses compensated products
and subtractions throughout the class.

## Weighted Fréchet means

`frechet_mean(points,weights,tolerance,max_iterations)` minimizes half the
weighted mean squared distance. An empty weight array gives equal weights.
Otherwise weights must be finite and nonnegative with positive sum. The
mean is unique in this complete simply connected space of negative curvature.
The returned `variance` is the full weighted mean squared distance.

Starting at the weighted Euclidean average, the solver takes Riemannian
Newton steps. For a point at dimensionless distance $r=d/a$ in direction $u$,
the dimensionless descent vector is $ru$. The Hessian of half the squared
distance in an orthonormal frame is

$$
uu^\top + r\coth(r)(I-uu^\top),
$$

with limit $I$ at coincidence. The solver averages these quantities,
solves the small dense system and backtracks along the exponential.
A step must satisfy sufficient decrease or, at the objective rounding
floor, reduce the gradient norm. Check `converged` before using the result.
It requires `gradient_norm` at most $a$ times the supplied tolerance,
default $10^{-11}$. Exhausting the iteration budget (default 64) or
failing the line search returns the current point with `converged=false`.
For $N$ samples, one Hessian evaluation costs $O(Nn^2)$ and the dense
solve $O(n^3)$. This implementation targets modest dimensions.

## Limits and tests

The formulas use extended precision intermediates where supported and
`asinh` for nearby points. No coordinate clipping is performed. A result
outside the open ball or a hyperboloid lift numerically reaching the light
cone raises an exception. The exponential also rejects steps whose achieved
half-length in radius units misses the requested value by more than
$10^{-7}$ times the larger of 1 and that value. Such checks cannot restore
lost coordinate accuracy near the ideal boundary. Distances can remain
resolvable even when conversions or tangent directions are ill-conditioned.
There is no quotient-space identification, tessellation or cut locus in
this model.

[45 checks](tests/check_hyperbolic.cpp) compare curvature against metric jets,
transport and geodesics against a separate RK4 integration of the Christoffel
equations, lengths across three models, and triangle area against both angular
defect and holonomy. A 512-step transport integration agrees to $2\times10^{-12}$
in coordinate norm. The independent
[mpmath reference](tests/hyperbolic_reference.py) differentiates a Lorentz
distance objective with 65 decimal digits and solves for a stationary point.
On four weighted points the unit-radius mean is approximately
$(-0.08403438852627,-0.20342982473377)$ with variance $1.70270149338747$.
The C++ tests also cover a zero iteration budget, invalid weights, nearby
points and the last binary64 coordinate below 1 on a diameter.
They also check a near-boundary diameter and all six permutations of two
triangles with very small ball margins. For the latter, the independent
unit-radius references use a complex coordinate at the origin. Pass
binary64 values into mpmath to preserve the actual input points.

```python
import mpmath as mp
mp.mp.dps = 90
u = mp.mpc(.59999999999999987, .79999999999999993)
for v in [mp.mpc(1./3, -.2), mp.mpc(.5999999999999998, .8)]:
    print(2*abs(mp.arg(1 - mp.conj(u)*v)))
```

## Methods in context

[Cannon et al.](https://lelievre.perso.math.cnrs.fr/gg/hyperbolic_2up.pdf)
describe classical models and hyperbolic geodesics.
[Pennec](https://www-sop.inria.fr/members/Xavier.Pennec/AOS-DiffRiemannianLog.pdf#page=7)
derives the distance Hessian and [Lou et al.](https://proceedings.mlr.press/v119/lou20a.html)
study differentiation through Fréchet means.
[Mishne et al.](https://proceedings.mlr.press/v202/mishne23a.html) analyze
finite-precision limitations of ball and Lorentz coordinates.
[Wang and Flouris (2025 preprint)](https://arxiv.org/abs/2509.25206)
investigate adaptive stochastic optimization on the ball.
[Van der Klis et al. (2026 preprint)](https://arxiv.org/abs/2601.21529)
investigate efficient Lorentz-model network operations. The present library
provides deterministic geometry and barycenters. Stochastic training and
network architectures remain separate directions.
