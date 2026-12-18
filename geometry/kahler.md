# Local Kähler geometry and projective charts

[`kahler.hpp`](include/physis/geometry/kahler.hpp) turns a real potential in
one holomorphic chart into its metric, Kähler form, Chern connection,
curvature, Ricci form and real scalar curvature.
[`projective.hpp`](include/physis/geometry/projective.hpp) adds complex
projective transitions with first and second derivatives and the
Fubini–Study geodesic distance. Both use `physis::geometry` in C++20.

## A projective example

`ComplexPoint<n>` is an array of `std::complex<double>`. A projective
point of complex dimension $n$ has $n+1$ homogeneous components. The default
chart divides by a largest component. An explicit zero-based pivot selects a
specified chart and must have a nonzero component.

```cpp
#include <physis/geometry/projective.hpp>
#include <iostream>

int main() {
  using namespace physis::geometry;
  const ComplexPoint<3> p{{{1., 0.}, {.25, -.2}, {.4, .1}}};
  const auto chart = projective_chart(p);
  const auto transition = change_chart(chart, 2);
  const FubiniStudy potential{1.};
  const auto k = kahler_geometry(potential, chart.z);
  const ComplexPoint<2> v{{{1., .25}, {.35, -.2}}};
  const auto real = curvature(kahler_metric<2>(potential), real_coordinates(chart.z));
  std::cout << k.scalar << " " << real.scalar << " "
            << holomorphic_sectional_curvature(k, v) << " "
            << transition.target.pivot << "\n";
}
```

The example prints `24 24 4 2`. The returned chart lists all coordinates
except the pivot, in homogeneous order. `homogeneous(chart)` restores the
pivot as 1. A transition $w=w(z)$ gives `jacobian[a][i]` and
`hessian[a][i][j]` of the target coordinate $w^a$. For the connection the
inhomogeneous term matters. The tests verify

$$
J^a_p\Gamma^p_{ij}=\widehat\Gamma^a_{bc}J^b_i J^c_j+\partial_i\partial_jw^a.
$$

`fubini_study_distance(p,q,scale)` uses homogeneous inputs and computes
$\sqrt{\mathrm{scale}}\,\operatorname{atan2}(\|p\wedge q\|,|p^*q|)$
after rescaling each vector. The wedge retains angular resolution for nearly
parallel representatives.

## Potentials and normalization

Provide a pure callable of the **real split coordinates**
$(x_0,\ldots,x_{n-1},y_0,\ldots,y_{n-1})$ with $z_i=x_i+\mathrm i y_i$.
The function must accept an array of generic numbers and be smooth through
fourth order for curvature. It can use arithmetic, `exp`, `log`, `sqrt`,
`sin` and `cos`. Use unqualified function calls after bringing the
standard overload into scope. For example, the complex hyperbolic ball
uses the following potential inside the unit ball.

```cpp
#include <physis/geometry/kahler.hpp>
#include <iostream>

int main() {
  const auto ball = [](const auto& x) {
    using std::log;
    auto d = 1. - x[0]*x[0];
    for (std::size_t i = 1; i < x.size(); ++i) d -= x[i]*x[i];
    return -log(d);
  };
  const physis::geometry::ComplexPoint<2> p{{{.24,.13}, {.37,-.18}}};
  std::cout << physis::geometry::kahler_geometry(ball, p).scalar << "\n";
}
```

For each pair of real directions the coefficient of $\epsilon\delta$ in
$K(x+e_i\epsilon+e_j\delta)$ with $\epsilon^2=\delta^2=0$ supplies the
second partial derivative, including repeated directions. When $x$ contains
[second-order Calx jets](../../calx/numerics/differentiation/include/calx/differentiation/jet.hpp),
these coefficients also carry third and fourth derivatives. There is no
differencing step. `kahler_metric<n>(K)` exposes a real `MetricField` of
dimension $2n$ compatible with [covariant derivatives](covariant.md) and
[real curvature](include/physis/geometry/curvature.hpp).

With $\partial_i=(\partial_{x_i}-\mathrm i\partial_{y_i})/2$ the convention is

$$
h_{i\bar j}=\partial_i\partial_{\bar j}K,\qquad
g=\mathrm{Re}(h_{i\bar j}\,dz^i\otimes d\bar z^j),\qquad
\omega=\tfrac{\mathrm i}2 h_{i\bar j}\,dz^i\wedge d\bar z^j.
$$

Thus $K=|z|^2$ gives the Euclidean metric. `h[i][j]` is $h_{i\bar j}$
and `hinv[j][i]` is the corresponding entry of the ordinary inverse matrix.
Hermitian Cholesky tests positive definiteness and supplies `log_determinant`
of $h$. `metric`, `omega` and `ricci_form` use real split coordinates.

$$
\begin{aligned}
\Gamma^p_{ia} &= (h^{-1})_{bp}\partial_i h_{a\bar b},\\
R_{i\bar j a\bar b}
 &= -\partial_i\partial_{\bar j} h_{a\bar b}
      + \Gamma^p_{ia}\partial_{\bar j}h_{p\bar b},\\
\mathrm{Ric}_{i\bar j} &= (h^{-1})_{ba}R_{i\bar j a\bar b}
  =-\partial_i\partial_{\bar j}\log\det h,\\
\rho &= \mathrm i\,\mathrm{Ric}_{i\bar j}\,dz^i\wedge d\bar z^j,\qquad
S = 4 \operatorname{tr}(h^{-1}\mathrm{Ric}).
\end{aligned}
$$

Store the displayed indices of `Gamma`, `Riemann` and `Ricci` in order.
Here `scalar` is $S$ and the real sectional curvature of the complex line
through $v$ is $2R(v,\bar v,v,\bar v)/h(v,\bar v)^2$. For
`FubiniStudy{s}` with $K=s\log(1+|z|^2)$ these are $4n(n+1)/s$ and $4/s$.
The unit ball example has scalar $-24$.

## Validation and limitations

[The 40 checks](tests/check_kahler.cpp) passed with GCC and Clang
address and undefined behavior sanitizers. Independent tests include

* Exact $\mathbb{CP}^3$ metric, inverse, volume, Christoffel and curvature
  formulas. All nine $\mathbb{CP}^2$ chart pairs preserve the metric and
  obey the connection transformation law. Integrating over two unit discs
  on $\mathbb{CP}^1$ gives $\int\omega=\pi$ and $\int\rho/(2\pi)=2$
  within $2\times10^{-11}$ by composite Simpson quadrature.
* A perturbed potential compared against real Levi-Civita connection,
  sectional, Ricci and scalar calculations. Adding
  $\mathrm{Re}(z_0^2z_1)$ leaves the geometry unchanged. The complex
  structure is parallel through its second covariant derivative.
* The nonflat Ricci-flat [Eguchi–Hanson example](https://www.claymath.org/library/monographs/cmim04c.pdf#page=522)
  with $t=|z|^2>0$, $w=\sqrt{1+t^2}$ and $K=w+\log(t/(w+1))$.
  Its tangential and radial Hermitian eigenvalues $K'=w/t$ and
  $(tK')'=t/w$ give unit determinant. The radial holomorphic sectional
  curvature is $4/w^3$, from $-2(t/w)^{-1}\partial_z\partial_{\bar z}\log(t/w)$
  on the radial complex line. These checks distinguish zero Ricci curvature
  from zero full curvature.

Computation costs $n(2n+1)$ evaluations of the potential on nested jets,
$O(n^5)$ curvature contraction work and $O(n^4)$ dense storage, on the
stack. This targets low complex dimensions. Choose a well-conditioned chart.
Near a zero chart denominator or loss of definiteness finite results may
still be unreliable. Invalid pivots, nonfinite inputs, nonpositive Hessian
pivots and zero directions raise exceptions. All tests are local except
the stated projective distance and the model quadrature. A positive sample
cannot certify global smoothness, positivity or a Ricci-flat solution.

## Method survey

[Bielawski's notes](https://www.differentialgeometrie.uni-hannover.de/fileadmin/differentialgeometrie/download/Studium/CDG.pdf)
develop Chern connections and the Ricci form.
[Terek's projective geometry notes](https://web.williams.edu/Mathematics/it3/texts/projective_space.pdf#page=27)
derive the projective curvature normalization from the Hopf submersion.
For exact projective-line cross ratios, winding and Möbius maps, see
[Morphe's rational complex arithmetic](../../morphe/algebra/include/morphe/algebra/complex_geometry.hpp).

Beyond a prescribed potential, [Donaldson](https://arxiv.org/abs/math/0512625)
used projective approximations to compute distinguished Kähler metrics
on a K3 surface. [A 2025 study](https://doi.org/10.1088/2632-2153/adf68c)
investigates symbolic approximations using extrinsic symmetries.
[Constantin et al. (2026 preprint)](https://arxiv.org/abs/2606.28487)
combine numerical learning and symbolic regression to include moduli
dependence. [Wang (2026 preprint)](https://arxiv.org/abs/2608.16083)
studies a positive tensor-network parameterization for higher-degree
algebraic metrics. The local evaluator can check proposed smooth potentials
pointwise. Balanced iteration, sampling on varieties, moduli fitting and
global Monge–Ampère solvers remain separate tasks.
