# Tensor derivatives and conformal geometry in a chart

The existing [metric](include/physis/geometry/metric.hpp) and
[curvature](include/physis/geometry/curvature.hpp) headers assign a metric and
its Levi-Civita curvature to a point. The two extensions below use the same
chart and sign conventions. They work for either definite or indefinite
metrics. Link `physis::geometry` and compile as C++20.

* [covariant.hpp](include/physis/geometry/covariant.hpp) differentiates scalar,
  vector and mixed tensor fields twice. It also evaluates Lie derivatives,
  divergence and the metric trace of the second derivative.
* [conformal.hpp](include/physis/geometry/conformal.hpp) constructs a rescaled
  metric field or transforms an already computed curvature record at a point.
  It supplies the conformal Laplacian and the conformal Killing residual.

## Example

On a round sphere the axial vector has vanishing Lie derivative of the metric
and the height harmonic has Laplacian $-2\cos\theta/a^2$. Stereographic
projection of the unit sphere gives a second example on the flat plane.

```cpp
#include <physis/geometry/conformal.hpp>
#include <cmath>
#include <iostream>

int main() {
  using namespace physis::geometry;
  const RoundSphere g{1.7};
  const auto c = levi_civita(g, {.53, .42});
  const auto axial = covariant_differential<Index::upper>(c,
      []<class T>(const std::array<T, 2>&) {
        return std::array<T, 2>{0., 1.};
      });
  const auto metric = covariant_differential<Index::lower, Index::lower>(c, g);
  const auto change = lie_derivative(axial, metric);
  const auto height = scalar_differential(c, [](const auto& x) {
    using std::cos;
    return cos(x[0]);
  });
  const Point<2> p{.2, .35};
  const auto flat = curvature(Euclidean<2>{}, p);
  const auto round = conformal_curvature(flat, p, [](const auto& x) {
    using std::log;
    return std::log(2.) - log(1. + x[0]*x[0] + x[1]*x[1]);
  });
  std::cout << change[1][1] << " " << height.laplacian << " " << round.scalar << "\n";
}
```

## Contract and signs

`levi_civita(g,x)` evaluates the metric on second-order
[Calx jets](../../calx/numerics/differentiation/include/calx/differentiation/jet.hpp)
once. It caches `x`, `g`, `ginv`, `Gamma` and `dGamma` for reuse across fields.
In `dGamma[a][i][b][j]` the partial derivative is outermost. To differentiate
the first-kind symbols the implementation solves

$$
g_{ki}\partial_a\Gamma^i_{bj} =
\tfrac12(\partial_a\partial_b g_{kj}+\partial_a\partial_j g_{kb}
-\partial_a\partial_k g_{bj})-(\partial_a g_{ki})\Gamma^i_{bj}.
$$

`covariant_differential<slots...>(c,field)` accepts any fixed sequence of
`Index::upper` and `Index::lower` in array order. The field must be callable
on `std::array<T,n>` for a second-order jet `T` and return
`Components<T,n,r>`, a nested array with one length-`n` axis per slot.
A scalar has no slots. Use unqualified elementary functions with the
corresponding `using std::...` declaration to support both jets and doubles.

For one upper and one lower index, `d.first[b][i][j]` is

$$
\nabla_b T^i{}_j = \partial_b T^i{}_j
 + \Gamma^i_{bk}T^k{}_j - \Gamma^k_{bj}T^i{}_k.
$$

`d.second[a][b][i][j]` is $\nabla_a\nabla_b T^i{}_j$. It includes the
additional lower slot term $-\Gamma^k_{ab}\nabla_k T^i{}_j$.
Antisymmetrizing the first two axes on vectors gives
$[\nabla_a,\nabla_b]V^i=R^i{}_{jab}V^j$ with the curvature header's sign.
`laplacian(c,d)` takes the trace with $g^{ab}$, the rough Laplacian for tensors.
`scalar_differential(c,f)` returns `value`, `differential`, raised `gradient`,
`hessian` and `laplacian`. An overload accepts `(curvature_record,x,f)`.
For signature $(-,+,+,+)$ the scalar trace gives the wave operator with
negative second time derivative in Minkowski space.

`divergence(v)` and `lie_derivative(v,t)` take previously computed
differentials, with `v` an upper vector. The latter evaluates
$V^a\nabla_a T$ plus the infinitesimal index action of $-\nabla V$.
`conformal_killing_residual(c,v)` gives
$\mathcal L_Vg-(2/n)\operatorname{div}(V)g$. Zero at one point is a necessary
local test for a conformal Killing field. All arguments to a contraction must
refer to the same point, metric and chart. The library cannot detect a
mismatched chart in arrays of equal dimension.

## Positive conformal rescaling

Both `conformal_metric(g,u)` and `conformal_curvature(k,x,u)` take the
**logarithm** $u$ of the length scale, with $\widehat g=e^{2u}g$.
The first returns a field suitable for new curvature or geodesic calculations.
The second uses `k = curvature(g,x)` and just the two-jet of $u$ at `x`.
The map is regular in dimension two. With all quantities on the right
evaluated in $g$, put

$$
B = \operatorname{Hess}_g u - du\otimes du + \tfrac12 g^{-1}(du,du)\,g.
$$

The changes include

$$
\begin{aligned}
\widehat\Gamma^a_{bc}-\Gamma^a_{bc}
 &= \delta^a_b u_c + \delta^a_c u_b-g_{bc}u^a,\\
\widehat R^a{}_{bcd}-R^a{}_{bcd}
 &= -\delta^a_c B_{bd}+\delta^a_d B_{bc}+g_{bc}B^a{}_d-g_{bd}B^a{}_c,\\
\widehat{\mathrm{Ric}} &= \mathrm{Ric}-(n-2)B-(\operatorname{tr}_g B)g,\\
\widehat R &= e^{-2u}\left[R-2(n-1)\operatorname{tr}_g B\right].
\end{aligned}
$$

The full returned record also includes the metric, inverse, partials and
Einstein tensor. `conformal_laplacian(k,x,f)` uses
$L_g=-\Delta_g+\frac{n-2}{4(n-1)}R_g$ for $n\ge2$. Consequently
$L_{\widehat g}(e^{-(n-2)u/2}f)=e^{-(n+2)u/2}L_gf$.

## Numerical limits and validation

This is a dense small-chart calculation. Connection construction uses
$O(n^5)$ arithmetic and $O(n^4)$ storage. Rank $r$ differentiation after the
field evaluation takes $O((r+1)n^{r+3})$ arithmetic and $O(n^{r+2})$
storage. Arrays live on the stack. Use low ranks and dimensions. Smooth,
twice differentiable fields and a nonsingular chart are prerequisites.
`levi_civita` rejects nonfinite coordinates, nonfinite metric jets, asymmetric
metric components or derivatives beyond 64 machine epsilons relative tolerance,
and zero pivots. Positive scales and their inverses must be representable.
Near singularities, extreme scaling or a branch in field code, jets can still
produce inaccurate values. There is no condition number estimate, symbolic
simplification, global chart transition or test of differentiability.

[check_covariant.cpp](tests/check_covariant.cpp) includes flat polar
translations, sphere eigenfunctions, opposite vector and covector curvature
actions, metric compatibility, a rank-three product and rejection cases.
It also compares every transformed component with differentiation of the
rescaled metric on a curved Lorentzian product in null coordinates, checks
the nonzero Weyl tensor's weight, and tests conformal covariance, round
$S^4$ and de Sitter curvature. The 41 checks passed with GCC and with
Clang address and undefined behavior sanitizers.

The optional [symbolic check](tests/covariant_reference.py) uses
[SymPy differential geometry](https://docs.sympy.org/latest/modules/diffgeom.html)
for the graph $z=xy$. Run `python3 -B tests/covariant_reference.py` from
this directory with SymPy installed. Version 1.13.3 yielded the 16 rational
components used in the mixed Hessian check and $e^{-4/3}/54$ for the scalar
curvature of $e^{2xy/3}g$ at $(1,2)$. The C++ checks have no Python dependency.

## Methods and further reading

* [Carroll's lectures](https://arxiv.org/abs/gr-qc/9712019) develop tensor
  calculus, curvature commutators and Lie derivatives. Differential geometry
  in a chart permits evaluation on individual metric fields with
  straightforward component checks.
* [Terek's conformal formulas](https://web.williams.edu/Mathematics/it3/texts/conformal.pdf)
  derive the connection and curvature changes for pseudo-Riemannian metrics.
  [Curry and Gover](https://math.okstate.edu/people/scurry/cg_conformal_geometry_and_gr.pdf)
  develop the weighted bundle and tractor perspective. The conformal
  Laplacian here uses the scalar representation in a chosen metric.
* [Sangha's 2025 preprint](https://arxiv.org/abs/2510.14342) compares jet
  functors and Weil algebras for automatic differentiation. Here Calx
  supplies the partial derivatives and the metric supplies the connection.
  [Guerra et al. (2026 preprint)](https://arxiv.org/abs/2610.12776) explore
  coordinate-free differentiation with geometric algebra. Extensions to
  other bundles, coordinate-free operations and higher-order jets remain
  separate research directions.
