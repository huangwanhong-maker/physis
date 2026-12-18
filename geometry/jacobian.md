# From a triangulated surface to its period matrix and theta functions

*Draft. C++20 in `physis::geometry`. Link the existing interface target `physis::geometry`.*

A closed genus-$g$ surface has $2g$ independent real periods. Pairing them consistently lets us ask how the handles interact, integrate complex differentials along open paths and evaluate functions on the resulting torus. For a genus-two example, the coupling between the two handles appears in the off-diagonal entry of a symmetric two-by-two complex matrix.

| Input | Method | Result |
|---|---|---|
| Connected oriented closed mesh, optionally marked by loops | [`SurfaceJacobian`](include/physis/geometry/jacobian.hpp) | Integral symplectic basis, harmonic forms, normalized periods, Abel integrals |
| Integral alternating pairing in an arbitrary basis | `symplectic_marking` | Mutually dual rows for forms and cycles |
| Positive energy matrix in a symplectic marking | `project_periods` | Compatible metric, normalized star, raw singular values and periods |
| A symmetric complex matrix with positive definite imaginary part | [`PeriodMatrix`](include/physis/geometry/period_matrix.hpp) | Factorization and lattice reduction of points |
| A period matrix, a complex point and optional half-characteristic | [`riemann_theta`](include/physis/geometry/riemann_theta.hpp) | Scaled theta value, gradient, Hessian, period derivatives and truncation bounds |

Mesh vertices use one Cartesian frame and a common length unit, metres for physical data. The energy of a one-form in dimension two is invariant under uniform length rescaling. Coordinates on the marked torus, periods, energies, derivatives in these coordinates and arguments of exponentials are dimensionless. Phases use radians.

## Start with a given matrix

```cpp
#include <physis/geometry/riemann_theta.hpp>
#include <iostream>

int main() {
  using namespace physis::geometry;
  const PeriodMatrix tau({{{.17, 1.30}, {.28, .91}},
                          {{.28, .91}, {-.37, 1.12}}});
  const PeriodMatrix::Point z{{.15, -.23}, {-.47, .36}};
  const auto jet = riemann_theta(tau, z, {{1, 1}, {0, 1}});
  std::cout << jet.scaled_value << ' ' << jet.log_scale << '\n'
            << jet.scaled_gradient[0] << ' ' << jet.scaled_hessian[0][1] << '\n'
            << jet.terms << ' ' << jet.tail_bound[2] << '\n';
}
```

The scaled value is approximately $0.3019630461+0.4210838073i$ and the common logarithmic scale is $1.8933812046$. Recover the ordinary value by multiplying by `std::exp(jet.log_scale)` when representable. Ratios such as $\partial_j\theta/\theta$ cancel the common scale. Near a theta zero, cancellation can make these ratios unreliable. Inspect `mass`, the sum of absolute values of included terms, alongside `std::abs(jet.scaled_value)` and the tail.

## A genus-two benchmark with known periods

Glue three unit squares to make the L-shaped translation surface. Crossing the right edge exchanges tiles 0 and 1. Crossing the top exchanges tiles 0 and 2. Unmentioned tiles continue to themselves. All square corners give a single cone point of angle $6\pi$. The example subdivides each side into four steps. The coordinates fold the triangles onto the same small square in space. The metric comes from their lengths and the orientation from the index winding. Distinct vertex labels remain distinct even at coincident coordinates. This is an intrinsic test surface with overlapping faces.

```cpp
#include <physis/geometry/jacobian.hpp>
#include <physis/geometry/riemann_theta.hpp>
#include <iostream>

int main() {
  using namespace physis::geometry;
  using Path = SurfacePeriods::Path;
  constexpr std::size_t m = 4;
  SurfaceGeometry::Mesh mesh;
  const auto id = [](std::size_t tile, std::size_t i, std::size_t j) {
    if (i == m) { i = 0; if (tile != 2) tile = 1 - tile; }
    if (j == m) { j = 0; if (tile != 1) tile = 2 - tile; }
    return i || j ? tile*(m*m-1) + i*m + j : 0;
  };
  mesh.points.resize(3*m*m-2);
  for (std::size_t t = 0; t < 3; ++t)
    for (std::size_t i = 0; i < m; ++i)
      for (std::size_t j = 0; j < m; ++j) {
        const auto a = id(t,i,j), b = id(t,i+1,j);
        const auto c = id(t,i+1,j+1), d = id(t,i,j+1);
        mesh.points[a] = {double(i%2)/m, double(j%2)/m, 0};
        mesh.triangles.push_back({a,b,c});
        mesh.triangles.push_back({a,c,d});
      }
  std::vector<Path> paths(4, Path{0});
  for (auto t : {0,1})
    for (std::size_t k = 1; k <= m; ++k) paths[0].push_back(id(t,k,0));
  for (std::size_t k = 1; k <= m; ++k) {
    paths[1].push_back(id(2,k,0));
    paths[2].push_back(id(1,0,k));
  }
  for (auto t : {0,2})
    for (std::size_t k = 1; k <= m; ++k) paths[3].push_back(id(t,0,k));
  for (std::size_t k = m; k > 0; --k) paths[3].push_back(id(1,0,k-1));

  const SurfaceJacobian jac(SurfacePeriods{SurfaceGeometry(std::move(mesh))}, paths);
  for (const auto& row : jac.periods().rows())
    std::cout << row[0] << ' ' << row[1] << '\n';
  const auto z = jac.integrate(Path{0, 1, 2});
  const auto representative = jac.periods().reduce(z);
  const auto jet = riemann_theta(jac.periods(), representative.point);
  std::cout << jet.scaled_value << ' ' << jet.log_scale << '\n';
}
```

The two $A$ cycles are the long and short horizontal cylinder cores. The first $B$ cycle is the short vertical core. The second is the long vertical core minus the short one. The horizontal versus vertical intersection matrix in long-first order is $\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)$, so these combinations give the identity pairing. In this marking the result is

$$
\tau=\frac{i}{3}\begin{pmatrix}2&-1\\-1&5\end{pmatrix}.
$$

To compare with [Rodriguez, Remark 9](https://arxiv.org/pdf/1207.3521#page=21), take $U=\left(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\right)$. Then $U\tau U^T+\mathrm{diag}(1,0)$ has diagonal entries $1+5i/3,5i/3$ and off-diagonal entry $4i/3$, the published matrix in another marking. The congruence and symmetric integral addition are [Siegel modular changes](https://dlmf.nist.gov/21.5). Pulling back the square torus differential gives a second check, $\tau(2,1)^T=i(1,1)^T$.

The tests check this matrix on four subdivisions, with 4, 8, 16 and 32 steps per side, giving maximum entry error below $10^{-12}$ on the tested builds. The smallest singular value of the *unnormalized* harmonic star still changes from about 0.732 to 0.925. Symmetry can make the period matrix accurate while the discrete energy geometry is still far from its continuum limit. Stretching the vertical side to 1.4 breaks this symmetry. The pullback constraint changes to $1.4i(1,1)^T$ and the remaining modulus now changes under refinement.

## How the marking and metric are computed

[`SurfacePeriods`](periods.md) builds integral tree-cotree cocycles $e_i$ dual to closed edge paths and minimizes energy within each class. It also supplies their wedge integrals and energy products. A marking is a choice of ordered integral cycles $A_1,\ldots,A_g,B_1,\ldots,B_g$. Pass all of them as closed edge paths with repeated initial vertex, or omit the second constructor argument for an automatic choice. Reuse the same marking when comparing matrix entries across resolutions. A different marking changes coordinates even on the same mesh.

### Integral symplectic reduction

With cup matrix $\Omega_{ij}=\int e_i\wedge e_j$, rows $P$ of cohomology coefficients and rows $D$ of cycle coefficients, the convention is
$$
P\Omega P^T=J,\qquad DP^T=I,\qquad
J=\begin{pmatrix}0&I\\-I&0\end{pmatrix}. \tag{1}
$$

This is the oriented pairing in [Wilson, section 7](https://arxiv.org/pdf/math/0505227#page=21). Here is the elimination used to realize it over the integers.

1. Within the remaining block choose a pair with smallest nonzero absolute pairing. Reduce the first row to a unit pivot by the Euclidean algorithm, simultaneously changing the corresponding columns. The first-row gcd of a unimodular alternating block is one since it divides the determinant. Swap the pair if necessary to make its pairing positive.
2. For that pair $u,v$, replace each remaining $w$ by $w+\Omega(v,w)u-\Omega(u,w)v$. Both pairings with the new $w$ vanish. The remaining block is unimodular because the removed block has determinant one.
3. Carry the same operations on $P$ and inverse transpose operations on $D$. Reorder the resulting pairs into the two blocks. If the caller supplied cycles, their matrix relative to this basis is $M=D_{\rm given}P^T$. For a symplectic change $M^{-T}=-JMJ$. Apply this to $P$ and verify both parts of (1) exactly.

`marking().cycles` gives integer combinations of the original `surface().cycles()`. These combinations need not be simple paths. The coefficient matrices, intermediate products and running integral sums use a checked magnitude bound $2^{52}$ for exact conversion to double. Exceeding the bound throws, even if later cancellation would have produced small coefficients.

### A compatible complex structure

Let $G$ be the energy Gram matrix of the marked real harmonic forms $\alpha,\beta$. The raw cohomology star $A$ satisfies $(Ax)^T Gy=x^T Jy$, hence $A=-G^{-1}J$. In general $A^2\ne-I$. Its imaginary eigenvalues occur in opposite pairs. The span of eigenvectors with negative imaginary eigenvalues gives the holomorphic subspace in [Wilson, definitions 7.1 and 7.7, theorem 7.9](https://arxiv.org/abs/math/0505227).

Use the [polar construction of a compatible complex structure](https://people.math.ethz.ch/~acannas/Papers/handbook.pdf#page=31) to normalize the magnitudes without changing the two spectral subspaces. In the orthonormal coordinates $L^T x$ put
$$
G=LL^T,\qquad B=L^{-1}JL^{-T},\qquad S=(B^TB)^{1/2}. \tag{2}
$$
The orthogonal polar factor of $-B$ is $-BS^{-1}$ and squares to $-I$ because $B$ is skew and commutes with $S$. Undoing the change of coordinates gives
$$
G_c=LSL^T,\qquad *= -JG_c,\qquad *^2=-I,\qquad J*=G_c. \tag{3}
$$
The code diagonalizes a rescaled $B^TB$ with [calx symmetric eigen](../../calx/numerics/linalg/include/calx/linalg/eigen.hpp). `projection().singular_values` are the raw star magnitudes, with both partners retained. `residual` is the matrix one-norm of $*^2+I$. `energy()` retains the measured $G$ and `projection().metric` the compatible $G_c$.

In the normalization $\omega_i=\alpha_i+\sum_j\tau_{ij}\beta_j$, the condition $*\omega_i=-i\omega_i$ and symmetry give
$$
G_c=\begin{pmatrix}H&C\\C^T&D\end{pmatrix},\qquad
\tau=X+iY,\qquad Y=D^{-1},\quad X=-CD^{-1}. \tag{4}
$$
In particular $Y$ is positive definite and $X$ is symmetric. A Cholesky solve recovers $Y$. The two computed triangles of $X,Y$ are averaged to remove roundoff skew. In genus one this gives $(-G_{12}+i\sqrt{\det G})/G_{22}$, the existing [torus energy minimizer](periods.md) for positively oriented cycles.

### Abel integrals and changes of lift

`integrate(path)` gives a lift $z_i=\int_{\rm path}\omega_i$ for any oriented path along mesh edges. Changing the path with endpoints fixed adds a lattice period. For $z=x+iy$ and $v=Y^{-1}y$, write
$$
 z=z_0+a+\tau b,\qquad a=\lfloor x-Xv+1/2\rfloor,\qquad b=\lfloor v+1/2\rfloor. \tag{5}
$$
`PeriodMatrix::reduce` returns `point` $z_0$ and integer vectors `a` and `b`. Its real lattice coefficients lie in the half-open cube $[-1/2,1/2)^{2g}$ up to roundoff. This is a parallelepiped convention. It does not minimize Euclidean distance to a lattice point. Near the cut two close points can acquire distant representatives. For the phase of a theta value, retain the lift or account for its multiplier below.

## The scaled theta sum

For bit vectors $\epsilon,\delta$ of length $g$ and $u=n+\epsilon/2$, [DLMF 21.2](https://dlmf.nist.gov/21.2) gives the convention
$$
\theta(z\mid\tau)=\sum_{n\in\mathbb Z^g}
 \exp\left(\pi i u^T\tau u+2\pi i u^T(z+\delta/2)\right). \tag{6}
$$
`ThetaCharacteristic` stores the two **doubled** characteristics. Omitting them means both are zero. `odd()` computes the parity of $\epsilon^T\delta$. Odd theta values vanish at the origin, while even theta gradients vanish there. Translation by $a+\tau b$ multiplies the ordinary value by
$$
\exp\left(\pi i(\epsilon^Ta-b^T\tau b-2b^Tz-b^T\delta)\right). \tag{7}
$$
See [DLMF 21.3.5](https://dlmf.nist.gov/21.3.E5). Reducing an argument silently would lose this multiplier and the derivative terms it generates. The implementation keeps the supplied lift and centers the Gaussian search there.

Set $s=\pi y^TY^{-1}y$, with $v$ from (5), and use a new Cholesky factor $Y=TT^T$. Completing the square gives
$$
 e^{-s}\theta=\sum_n e^{-\pi r_n^2}
 \exp\left(\pi i[u^TXu+2u^T(x+\delta/2)]\right),\qquad
 r_n=\|T^T(u+v)\|_2 . \tag{8}
$$
All results use the common scale $e^{-s}$. `log_scale` is $s$. Differentiate the holomorphic series (6) first, multiplying terms by $2\pi i u_j$ for each partial. Apply the common scale afterwards. Thus `scaled_gradient` and `scaled_hessian` are scaled holomorphic derivatives. Differentiating the nonholomorphic normalization in (8) would introduce extra terms. For independent symmetric entries, differentiation of (6) also gives the heat equation implemented by `scaled_period_partial`,
$$
 e^{-s}\frac{\partial\theta}{\partial\tau_{ij}} =
 \frac{2-\mathbf 1_{i=j}}{4\pi i}\,
 e^{-s}\frac{\partial^2\theta}{\partial z_i\partial z_j}. \tag{9}
$$
An off-diagonal perturbation changes both symmetric entries. The tests compare every independent period partial of a coupled genus-two example to five-point differences.

### Ellipsoid search and tail bounds

[Deconinck et al., theorems 2, 4 and 6](https://arxiv.org/abs/nlin/0206009) develop ellipsoid truncation for theta and its directional derivatives. This implementation uses a conservative shell count derived directly below. It enumerates the points $r_n\le R$ in reverse coordinate order. In each row of $T^T$, the higher coordinates are known, leaving an interval of integers from the remaining squared radius. A stack of these intervals avoids allocating an enclosing rectangular grid. Each complete point contributes to all derivatives. The phase in units of $\pi$ is reduced modulo two using half-integer $u$ and fused multiply-add residuals. Accumulation uses compensated complex sums.

For $d_i=\sqrt{(Y^{-1})_{ii}}$ we have $|u_i+v_i|\le d_i r_n$ by Cauchy–Schwarz. Write $d=\max_i d_i$ and $V=\max_i|v_i|$. Each interval of width $w$ contains at most $1+w$ integers. In the shell $r\le r_n<r+1$, a bound on the **absolute sum** for any scaled partial of order $k=0,1,2$ is therefore
$$
 F_k(r)=e^{-\pi r^2}
 \left[2\pi\left(V+d(r+1)\right)\right]^k
 \prod_i(1+2d_i(r+1)). \tag{10}
$$
The ratio $\rho_k(r)=F_k(r+1)/F_k(r)$ decreases with $r$, since the Gaussian ratio and the positive affine factor ratios each decrease. For $\rho_k(R)<1$, the omitted mass is at most
$$
 \sum_{j\ge0}F_k(R+j)\ \le\ \frac{F_k(R)}{1-\rho_k(R)}. \tag{11}
$$
The search uses logarithms and increases $R$ by $1/8$ from one until (11) meets `ThetaOptions::absolute_tail` for all three orders. The default is $10^{-13}$. `tail_bound[k]` records (11) for each order. These are **analytic truncation estimates in exact arithmetic**. They exclude factorization, phase, finite precision boundary tests and summation error. A narrow enough shifted ellipsoid can contain no points. A computed zero then has the stated absolute tail estimate and conveys no relative accuracy.

For a deliberately loose target of 0.05 on the first example the observed scaled value change was about $4.42\,10^{-8}$ versus a bound of $1.24\,10^{-5}$. The mixed second partial changed by about $1.10\,10^{-5}$ versus $1.62\,10^{-2}$. [The test](tests/check_jacobian.cpp) also counts ellipsoid points from the original quadratic form and compares the sums of omitted absolute terms in a larger box, avoiding any reliance on cancellation.

## Cost and numerical limits

* With $E$ edges and $g$ handles, harmonic construction uses [the existing sparse solves](periods.md). Marked basis combinations, pairings and Gram assembly need $O(g^2 E)$ additional work, storing $O(g E+g^2)$ coefficients. Explicit paths add integration work. The existing integration routine validates every form and looks up each directed step in an ordered edge map, so a new lifted path of length $m$ costs $O(g(E+m\log E)+g^2)$.
* Integral reduction has cubic cost in the rank for bounded integers, with a Euclidean factor logarithmic in the coefficient bound. The eigensystem, Cholesky factors and solves cost $O(g^3)$ and use $O(g^2)$ storage. `project_periods` rejects nonsymmetric or nonpositive energies, a factor condition estimate of at least $10^6$, squared singular ratios at or below $10^{-12}$ and star residual above $10^{-7}$. A supplied `PeriodMatrix` must be exactly symmetric, have positive definite imaginary part and satisfy $\|Y\|_1\|Y^{-1}\|_1<10^{11}$.
* After period factorization the theta cost is $O(g^2+Rg+Ng+Kg^2)$ for $N$ explored integer assignments and $K$ complete terms. Storage is $O(g^2)$. The number of lattice points can grow rapidly with genus or small eigenvalues of $Y$. The default `max_nodes` is one million, including partial assignments. Exhaustion throws `std::length_error` without returning a partial sum. Radius search stops at 2048. A positive normal target no larger than one is required.
* The point reduction requires integer shifts of magnitude below $2^{48}$. Theta enumeration separately requires a Gaussian center and search intervals within $2^{24}$ in each component, so the products of half-integers used in phases are representable. Nonfinite input, failed conditioning, excessive coefficients and unresolved phases raise exceptions. For large shifts, tiny residual coordinates, nearly singular matrices or near-cancelling terms, roundoff can dominate. The log scale may be well defined when its exponential would overflow.

## Comparison with related methods

* This construction starts with the finite element energy on a triangle mesh. [Wilson's convergence theorem 7.12](https://arxiv.org/abs/math/0505227) has mesh and metric hypotheses. The code checks finite algebraic and numerical conditions. A highly distorted mesh or a nonconvergent mesh sequence carries no automatic approximation guarantee. [Bobenko, Mercat and Schmies](https://arxiv.org/abs/0909.1305) compare polyhedral examples using a different discrete complex structure. [Bobenko and Skopenkov](https://arxiv.org/abs/1210.0561) analyze a linear discrete Riemann surface method.
* [Lam, Lo and Yuen](https://arxiv.org/abs/2506.02317) connect period matrices of embedded graphs to homological quasi-trees. [Düntsch and Günther](https://arxiv.org/abs/2512.25022) develop real structures on quadrilateral cell decompositions. These approaches use additional graph or involution data. Our choice records the metric, pairing and symplectic marking of a single triangulation.
* A symmetric period matrix with positive imaginary part defines a principally polarized complex torus. For $g\ge4$ the Schottky problem concerns which such matrices arise from smooth Riemann surfaces. See [Wilson, section 7](https://arxiv.org/pdf/math/0505227#page=20). Calling the output a discrete Jacobian does not assert that the matrix lies on the smooth Jacobian locus, that a specific algebraic curve has been reconstructed or that each mesh face maps conformally.
* [Elkies and Kieffer](https://arxiv.org/abs/2505.22382) pursue fast arbitrary-precision evaluation through theta identities. [FLINT's theta module](https://flintlib.org/doc/acb_theta/index.html) supplies rigorous error bounds. Prefer those tools for certification or high precision. Here the explicit shifted sum gives values and derivatives in one small-genus traversal without changing the marking.

## Reproducible checks

From the Physis root with the sibling foundation libraries available, run

```sh
cmake -S . -B build/jacobian -DPHYSIS_CHECKS=ON
cmake --build build/jacobian --target check_physis_jacobian
ctest --test-dir build/jacobian -R '^check_physis_jacobian$' --output-on-failure
python3 geometry/tests/jacobian_reference.py
```

The optional [independent calculation](tests/jacobian_reference.py) requires NumPy, SciPy and mpmath. It joins two punctured tori away from their parameter seams, forms tangential gradients using pseudoinverses, and solves a dense least-squares problem for four marked seam jumps. A complex generalized eigensolve of $-Jw=\lambda Gw$ with normalization on the $A$ cycles then yields
$$
 \tau_{11}\simeq-0.01248334020+0.4373867617i,\quad
 \tau_{12}\simeq0.001305789876-0.001864110414i,\quad
 \tau_{22}\simeq-0.02044402068+0.3544248407i.
$$
This route bypasses the tree-cotree construction, the polar projection and the C++ sparse solver. The script sums (6) in fixed boxes at 70 decimal digits for this matrix and the first example. It checks agreement after expanding the box from $[-11,11]^2$ to $[-14,14]^2$.

The [C++ checks](tests/check_jacobian.cpp) also exercise random unimodular basis changes, a skew form without any unit entries, genus-one [flat torus](flat_torus.md) identities, orientation reversal, homogeneous rescaling, all 16 genus-two half-characteristics, an even theta null on a product, modular inversion, quasiperiodic Hessians, a genus-three [addition identity](https://dlmf.nist.gov/21.6) and ill-conditioned or incomplete inputs.
