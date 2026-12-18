# Cartan geometry, spin transport and tidal fields

Consider a gyroscope moving around a circle. Its components can change because the axes turn, the ambient geometry is curved or the observer accelerates. To compare predictions, choose an orthonormal coframe, specify a path, choose a rule for moving the axes and state how the starting and ending frames are identified.

This C++20 module works in smooth charts. It uses the same [metric and curvature conventions](include/physis/geometry/curvature.hpp) as the rest of Physis. Link `physis::geometry`. The API is in `physis::geometry::cartan`.

| Goal | Entry points |
|---|---|
| Build a moving frame from a smooth field and choose a metric connection | [cartan.hpp](include/physis/geometry/cartan.hpp) has `chart`, `frame`, `structure`, `derivative` and `push` |
| Turn a positive metric into a coframe or compare four-dimensional characteristic forms | [cartan_forms.hpp](include/physis/geometry/cartan_forms.hpp) has `positive_chart`, `euler`, `pontryagin` and `nieh_yan` |
| Evaluate a spin connection, current or Dirac operator | [spin_connection.hpp](include/physis/geometry/spin_connection.hpp) has `lift`, `spin_action`, `spin_derivation`, `clifford`, `current` and `dirac` |
| Develop a path or move tensors, spinors and gyroscope axes along it | [development.hpp](include/physis/geometry/development.hpp) has `motion`, `transport` and `refine` |
| Compare the tidal measurements of moving observers | [observer_tides.hpp](include/physis/geometry/observer_tides.hpp) has `comoving`, `tides`, `reconstruct` and `diagnose` |

Use [vector heat](vector_heat.md) to propagate directions on triangulated surfaces. [Whitney forms](whitney.md) provide surface cochain operations. [Jacobi fields](jacobi.md) describe families of geodesics in smooth charts. Here the path can be accelerated and the connection can have torsion.

## Try a latitude circle and the complex projective plane

```cpp
#include <physis/geometry/cartan_forms.hpp>
#include <physis/geometry/development.hpp>
#include <physis/geometry/kahler.hpp>
#include <iostream>
#include <numbers>

int main() {
  namespace g = physis::geometry;
  namespace c = g::cartan;
  const double pi = std::numbers::pi;
  const auto sphere = c::positive_chart(g::RoundSphere{2.});
  const auto circle = []<class T>(T t) {
    return std::array<T,2>{.9,t};
  };
  const auto p = c::transport(sphere,circle,0.,2*pi,8);
  auto v = p.carry<g::Index::upper>({1.,0.});
  const auto z = p.developed();
  std::cout << v[0] << ' ' << v[1] << ' ' << z[0] << ' ' << z[1] << '\n';

  const auto cp = c::positive_chart(g::kahler_metric<2>(g::FubiniStudy{1.}));
  const auto f = c::structure(cp,{});
  std::cout << f.scalar() << ' ' << pi*pi*c::euler(f)
            << ' ' << pi*pi*c::pontryagin(f) << '\n';
}
```

The first line is `-0.722007 0.691886 -4.34 -1.74377`. The first two values give a unit vector after parallel transport once around a sphere at colatitude 0.9 radians. Its rotation modulo a full turn is the cap area divided by radius squared, $2\pi(1-\cos 0.9)$. The developed path ends about 4.68 length units away from its start even though the circle closes. Translational closure failure on a **finite** loop can occur at zero torsion.

The second line is `24 6 -6`. These are scalar curvature and the two indicated four-form coefficients times $\pi^2$ at one point. Below we integrate them and check the results using characteristic classes.

## Coframes, connections and tensor fields

A caller-supplied `chart<n,q>(coframe)` has $n$ coordinates and $q$ negative frame directions first. By default $q=0$. Spacetime uses `chart<4,1>` with time coordinate $ct$ in metres. A coframe maps coordinate displacements to lengths, taking account of units such as angular coordinates in radians. The columns of the inverse matrix are the dual basis vectors. Write $a,b,c$ for frame indices and $i,j,k$ for coordinate indices.

$$
\theta^a=H^a_i\,dx^i,\quad e_a=E^i_a\partial_i,\quad
E=H^{-1},\qquad g=H^\top\eta H,\quad \eta=\operatorname{diag}(-1,\ldots,-1,1,\ldots,1).
\tag{1}
$$

A chart itself supplies the induced `MetricField`. For positive definite metrics, `positive_chart(metric)` computes the upper triangular factor $H$ of $g$ by Cholesky factorization on Calx jets. This gives a differentiable gauge wherever the metric is smooth and positive definite. It depends on coordinate ordering. For indefinite metrics supply a coframe explicitly. The [example models](examples/cartan_models.hpp) include a static exterior tetrad and a time-dependent anisotropic geometry.

`frame(c,x)` takes first jets of the coframe field. It gives `theta`, `dual`, `partial[i][a][j]` and `omega[i][a][b]`. The sign convention for the connection one-form is $\nabla_i e_b=e_a\omega_i{}^a{}_b$. Lowering the first frame index makes each connection matrix skew. The following derivation fixes the order of all three frame indices. Put $D_{abc}=\eta_{aa}\,d\theta^a(e_b,e_c)$ without summing on $a$.

$$
\omega_{ab}(e_c)=\tfrac12(D_{abc}+D_{bca}-D_{cab}).
\tag{2}
$$

Indeed, the zero-torsion equation gives $\omega_{ab}(e_c)+\omega_{ca}(e_b)=D_{abc}$. Add two cyclic versions and subtract the third. Evaluating (2) on coordinate directions uses $\partial_i=e_c H^c_i$. This constructs the Levi-Civita connection from the coframe independently of metric differentiation. The coordinate connection returned by `connection()` uses the tetrad postulate

$$
\Gamma^k{}_{ij}=E^k_a(\partial_i H^a_j+\omega_i{}^a{}_b H^b_j).
\tag{3}
$$

The two lower coordinate indices here are the derivative direction and the differentiated basis vector, respectively. Their order matters with torsion. The [structure equations in Tong's general relativity notes](https://davidtong.org/teaching/general-relativity/grhtml/S3) and [ETH lecture notes on connections](https://edu.itp.phys.ethz.ch/hs14/GR/gr.pdf#page=25) give the geometric background.

Choose a second argument to `chart` for a different metric connection.

* `ParallelFrame{}` sets $\omega=0$ in this chosen frame. The curvature vanishes and the torsion is $d\theta$. Changing the coframe and setting $\omega=0$ again generally changes the connection.
* A callable correction supplies contorsion $K_i{}^a{}_b$ in a `Components<T,n,3>` with order `[i][a][b]`. The result is (2) plus $K$. The code checks metric skew-symmetry of the values and, for `structure`, the first derivatives. Use a templated callable supporting doubles and Calx dual numbers. The coframe itself must support doubles and first and second jets.

For $H'=L(x)H$ with $L^\top\eta L=\eta$, the same connection transforms as

$$
\omega'_i=L\omega_iL^{-1}-(\partial_i L)L^{-1},\qquad K'_i=LK_iL^{-1}.
\tag{4}
$$

`structure(c,x)` uses second jets of $H$ and $\partial_i E=-E(\partial_i H)E$. A first jet evaluation of (2) provides `derivative[i][j][a][b]`, the partial derivative $\partial_i\omega_j{}^a{}_b$. Evaluating the two Cartan equations gives

$$
T=d\theta+\omega\wedge\theta,\qquad
\Omega=d\omega+\omega\wedge\omega.
\tag{5}
$$

For example `curvature[i][j][a][b]` is $\Omega^a{}_b(\partial_i,\partial_j)$. The last term is $[\omega_i,\omega_j]$. `torsion[i][j][a]` uses the same coordinate directions. `d_torsion[k][i][j][a]` contains their partial derivatives. `first_bianchi` stores the residual of

$$
dT+\omega\wedge T-\Omega\wedge\theta=0.
\tag{6}
$$

The indices of this residual are three coordinate directions followed by a frame index. `riemann()` gives $R^a{}_{bcd}=\Omega^a{}_b(e_c,e_d)$, and `scalar()` contracts it in the frame signature. These concern the **chosen connection**. Applying the original `geometry::curvature` to the induced metric always gives its Levi-Civita curvature.

`push<slots...>(map,t)` applies the vector map on each `Index::upper` slot and its inverse transpose on each `Index::lower` slot. For instance use the matrix `theta` to express a coordinate tensor in the frame. `derivative<slots...>(f,field)` differentiates a field supplied in **frame components** as a function of chart coordinates, using first jets. It prepends a frame covector slot. For a mixed tensor the rule is

$$
(\nabla_c A)^a{}_b=E^i_c(\partial_i A^a{}_b+\omega_i{}^a{}_d A^d{}_b-\omega_i{}^d{}_b A^a{}_d).
\tag{7}
$$

For coordinate fields and higher derivatives see [covariant differentiation](covariant.md).

## Characteristic forms

The four-dimensional functions return coefficients of $dx^0\wedge dx^1\wedge dx^2\wedge dx^3$. Each two-form is represented by its evaluations, so expansion over all ordered indices introduces a factor $1/2$. In a Euclidean frame the Euler and first Pontryagin forms are normalized as

$$
e=\frac{\epsilon_{abcd}}{32\pi^2}\Omega^{ab}\wedge\Omega^{cd},
\qquad
p_1=-\frac1{8\pi^2}\operatorname{tr}(\Omega\wedge\Omega).
\tag{8}
$$

See [Chern–Weil theory](https://www3.nd.edu/~pmnev/f19/Chern-Weil.pdf) and [Gauss–Bonnet–Chern](https://www.hiroleetanaka.com/pdfs/2014-fall-230a-lecture-26-gauss-bonnet-chern.pdf). The Euler calculation assumes the supplied coframe orientation. Reflecting a single frame axis changes its sign. The trace expression also works with an indefinite metric.

`nieh_yan` reports the two separate terms of the Nieh–Yan form and independently differentiates the three-form on the right using the coframe and torsion jets.

$$
T^a\wedge T_a-\theta^a\wedge\theta^b\wedge\Omega_{ab}=d(\theta^a\wedge T_a).
\tag{9}
$$

The two sides should agree including in the presence of contorsion. The integral depends on boundary and regularity assumptions. [Chandía and Zanelli](https://arxiv.org/abs/hep-th/9702025) discuss torsional invariants. [Erdmenger et al.](https://arxiv.org/abs/2409.06766) examine index and regularization issues. This API evaluates local forms and makes no anomaly prediction.

### A topological check on two compact spaces

The [example](examples/cartan_geometry.cpp) uses the [Fubini–Study potential](kahler.md) $\log(1+|z|^2)$ and the stereographic round metric on $S^4$. In each case a full affine chart misses a measure-zero set. Rotational symmetry reduces integration of a coefficient $f(r)$ to a radial integral. With $s=r^2/(1+r^2)$,

$$
2\pi^2\int_0^\infty r^3 f(r)\,dr
=\pi^2\int_0^1 \frac{s}{(1-s)^3}f\bigl(\sqrt{s/(1-s)}\bigr)\,ds.
\tag{10}
$$

For $\mathbb{CP}^2$ the Euler integrand becomes $6s$, and for $S^4$ it becomes $12s(1-s)$. A two-point Gauss rule integrates both polynomials exactly in real arithmetic.

| Space and coordinate orientation | Integral of $e$ | Integral of $p_1$ |
|---|---:|---:|
| $\mathbb{CP}^2$ in split order $x_0,x_1,y_0,y_1$ | 3 | −3 |
| Unit $S^4$ | 2 | 0 |

The [characteristic-class check](https://homepages.math.uic.edu/~kauffman/Signature.pdf#page=9) uses $c(T\mathbb{CP}^2)=(1+h)^3$, giving $c_2=3h^2$ and $p_1=c_1^2-2c_2=3h^2$ in complex orientation. Split order reverses the complex orientation $x_0,y_0,x_1,y_1$. For the Euler number both the fibre and base orientations reverse. For the Pontryagin number only the base contributes a sign. The sphere has two cells and stably trivial tangent bundle. No single chart covers either whole manifold.

## Spin connection and Dirac square

Use the signature $(-,+,+,+)$ throughout this section. In the [Physis Lorentz convention](../symmetry/include/physis/symmetry/lorentz.hpp) a four-vector $v$ corresponds to the Hermitian matrix $X=v^0 I+\mathbf v\cdot\boldsymbol\sigma$ of Pauli matrices. An $A\in SL(2,\mathbb C)$ acts by $X\mapsto AXA^\dagger$. For a Lorentz generator $W$, identify the boost components $b_i=W^i{}_0$ and infinitesimal spatial rotation $\mathbf r$ defined by $W_{\rm spatial}\mathbf v=\mathbf r\times\mathbf v$. Differentiating the action at the identity gives the following two chiral blocks.

$$
B=\operatorname{lift}(W)=\tfrac12(\mathbf b-i\mathbf r)\cdot\boldsymbol\sigma,\qquad
S(W)=\operatorname{diag}(B,-B^\dagger).
\tag{11}
$$

`spin_derivation(B,psi)` applies this block matrix. `spin_action(A,psi)` applies $\operatorname{diag}(A,(A^{-1})^\dagger)$ for a finite transformation. The spinor is an array of four complex numbers grouped as two consecutive pairs $u,w$. Its frame current is

$$
j^0=u^\dagger u+w^\dagger w,\qquad
j^i=u^\dagger\sigma_i u-w^\dagger\sigma_i w.
\tag{12}
$$

`clifford(v,psi)` uses $C(v)^2=\eta(v,v)I$ with

$$
C(v)=\begin{pmatrix}0&X\\-v^0I+\mathbf v\cdot\boldsymbol\sigma&0\end{pmatrix},
\quad [S(W),C(v)]=C(Wv),\quad \gamma^i=E^i_a\,\eta^{ab}C(e_b).
\tag{13}
$$

Here $C(e_b)$ takes a **unit frame component array**. In particular a raised time slot has the opposite sign to Clifford multiplication by the positive time axis. `dirac(f,field)` takes a `Structure<4,1>` and a field returning four pairs of real and imaginary parts, `std::array<std::array<T,2>,4>`. See [the polynomial and trigonometric fixture](examples/cartan_models.hpp). Real jets differentiate both parts. The output gives the value, first and second derivatives with **coordinate derivative indices**, the slash, square, metric trace and spin curvature action.

$$
\begin{aligned}
D_i\psi&=\partial_i\psi+S(\omega_i)\psi,\quad
H_{ij}= (\partial_i+S(\omega_i))D_j\psi-\Gamma^k{}_{ij}D_k\psi,\\
\mathcal D\psi&=\gamma^i D_i\psi,\qquad
\mathcal D^2\psi=\gamma^i\gamma^j H_{ij},\qquad
\operatorname{tr}H=g^{ij}H_{ij}.
\end{aligned}\tag{14}
$$

There is no factor of $i$, mass or electromagnetic coupling. The commutator on this tensor Hessian gives

$$
H_{ij}-H_{ji}=S(\Omega_{ij})\psi-T^k{}_{ij}D_k\psi,\qquad
\tfrac12\gamma^i\gamma^j S(\Omega_{ij})\psi=-\tfrac14 R\psi\quad\text{for Levi-Civita}.
\tag{15}
$$

The coordinate torsion here is $E^k_a T^a{}_{ij}$. Thus `squared - trace` equals `curvature_term` in the torsion-free case, and $-R/4$ is the sign appropriate to (13) and the library's curvature convention. [Alcubierre's 2025 review](https://link.springer.com/article/10.1007/s10714-025-03460-8) discusses tetrads and the relativistic Dirac equation. [Schrödinger's curvature term](https://arxiv.org/abs/1906.10765) is an important check when comparing Clifford and Laplacian signs across treatments.

## Path development, parallel transport and accelerating observers

A path is a function of a scalar, evaluated on a one-variable second jet. Its return type is `std::array<T,n>`. The parameter can have any consistent units. With $v=H\dot x$, `motion(c,path,t,law)` computes the velocity and acceleration in the chosen frame.

$$
a=\dot v+\omega(\dot x)v,\qquad A_{\parallel}=-\omega(\dot x),\qquad
A_{\rm FW}=A_{\parallel}+\frac{v a^\flat-a v^\flat}{-\eta(v,v)}.
\tag{16}
$$

A flat superscript makes a covector using $\eta$. A column of the transported frame satisfies $\dot V=A V$. The additional generator in `Law::fermi_walker` sends the unit time axis along the normalized velocity, while the rest-space axes have no spatial rotation in their instantaneous rest frame. Multiples of $v$ in the acceleration cancel, so reparameterizing the same oriented curve gives the same continuum map. `acceleration` is per parameter squared. Only a proper-length parameter gives the usual four-acceleration divided by $c^2$.

Fermi–Walker transport requires one negative direction and a resolved timelike path. Gyroscope interpretation assumes a Levi-Civita connection. With contorsion (16) defines a mathematical extension for the chosen derivative. In flat spacetime a circular trajectory at $v/c=0.6$ has $\gamma=1.25$. Over a full orbit the axes turn by $-2\pi(\gamma-1)=-\pi/2$ in the common rest frame. This Thomas rotation and a uniformly accelerated hyperbola are checked against (16). See [van Hees on Fermi–Walker transport](https://itp.uni-frankfurt.de/~hees/publ/srt.pdf#page=21).

### Why an affine matrix?

If $P$ carries vectors from the beginning to parameter $t$, integrate the velocity pulled back to the initial frame. This is Cartan development for parallel transport. In the accelerated case the same integral follows the gyroscope frame.

$$
z(t)=\int_{t_0}^t P(s)^{-1}v(s)\,ds,\qquad
U=\begin{pmatrix}P&-Pz\\0&1\end{pmatrix},\qquad
\dot U=\begin{pmatrix} A&-v\\0&0\end{pmatrix}U.
\tag{17}
$$

The integrated map stores `linear` and `offset`. `developed()` returns $z$. The negative translation in (17) expresses a fixed developed point in the moving axes. Other choices of translation sign occur in [Vines and Nichols on affine holonomy](https://arxiv.org/abs/1412.4077). For a parallel frame the developed displacement around a contractible loop is $\oint\theta=\int d\theta=\int T$. For curved connections the linear and translational parts interact.

* `transport(c,path,from,to,steps,law)` defaults to `Law::parallel`. For reverse traversal exchange the limits. Split piecewise smooth paths at corners.
* `a.then(b)` composes $U_bU_a$. Both segments must share the same intermediate axes and spin trivialization. At an actual jump in velocity the rule for identifying rest frames is extra input.
* `carry<slots...>(tensor)` uses only the linear block. `coordinates(start,end)` returns $E_{\rm end}PH_{\rm start}$ from two `Frame` records. A gauge change conjugates a closed-loop map when the same change applies at both ends. An open path uses two endpoint transformations.
* For `Transport<4,1>`, `spin` is the continuous two-component lift starting at $+I$. Use `spin_action` to transport a four-component spinor. The lift depends on the chosen local trivialization, including its winding. No global spin structure or patch transition is inferred.

### Fourth-order Lie group integration

Let $G(t)$ be the augmented generator in (17), $h$ the signed step and $G_\pm=hG(t+h(1/2\pm\sqrt3/6))$. The two-point Gauss approximation to the first Magnus term and the commutator integral for the linear interpolant give

$$
Z=\frac{G_-+G_+}{2}+\frac{\sqrt3}{12}[G_+,G_-],\qquad U_{k+1}=\exp(Z)U_k.
\tag{18}
$$

The late generator appears first in the commutator for left action on columns. Compare [Blanes et al. on Magnus methods](https://arxiv.org/abs/0810.5488) and [commutator-free products of exponentials](https://personales.upv.es/~serblaza/2006APNUM.pdf). Using the Lie algebra keeps the linear block an isometry in exact arithmetic. Before exponentiation we remove roundoff in the symmetric part after metric lowering.

For the real affine matrix we use diagonal Padé approximation with scaling and squaring. With $X=2^{-s} Z$ and $s$ chosen to make the infinity norm of its **linear** block at most $1/4$,

$$
p(X)=\sum_{k=0}^{6}c_kX^k,\qquad c_0=1,\qquad
c_k=c_{k-1}\frac{7-k}{k(13-k)},\qquad
\exp Z\approx\bigl[p(-X)^{-1}p(X)\bigr]^{2^s}.
\tag{19}
$$

Only the linear block controls scaling because the last column in the $k$-th power is linear in the translation and contains $k-1$ linear factors. Changing metre to kilometre should leave step selection unchanged. This is a fixed small-matrix variant of [scaling and squaring](https://epubs.siam.org/doi/abs/10.1137/04061101X).

Independently, for the Lorentz block $W$ of $Z$ let $B=\operatorname{lift}(W)$. Cayley–Hamilton gives $B^2=-\det(B)I$. The spin increment is

$$
\exp B=\cosh z\, I+\frac{\sinh z}{z}B,\qquad z^2=-\det(B).
\tag{20}
$$

A series handles $z$ near zero, including null rotations. `metric_defect()` and `spin_defect()` report maximum absolute component errors in $P^\top\eta P-\eta$ and $P-\operatorname{cover}(A)$ respectively. A small defect alone cannot detect a wrong trajectory or coarse time grid.

`refine` doubles a uniform grid. It returns the finest accepted group element, the step count and two absolute Richardson estimates under the assumption of fourth-order convergence.

$$
e_{\rm linear}=\max\{\|P_{2N}-P_N\|_{\max},\|A_{2N}-A_N\|_{\max}\}/15,\quad
e_{\rm offset}=\|b_{2N}-b_N\|_{\max}/15.
\tag{21}
$$

Here $A$ denotes the finite spin matrix when present and $b$ the translation block. `Refinement{initial,maximum,linear_tolerance,offset_tolerance}` defaults to 4, 4096, $10^{-9}$ and $10^{-9}$ in the chosen length unit. Check `converged` before using `value`. Aliasing, insufficient smoothness, large boosts and roundoff can invalidate the estimates. An offset error is distinct from an error in $z$ when $P^{-1}$ has large norm.

### A current research example

[The circular tests](tests/check_circular_holonomy.cpp) implement a check of [Furtado et al., 2026 preprint](https://arxiv.org/pdf/2611.00568#page=3), equations (12), (19), (26)–(28) and (32). In the Som–Raychaudhuri model use the coframe $(dt+r^2d\phi,dr,r\,d\phi,dz)$ with inverse vorticity as the unit. Holding $t,r,z$ fixed gives a constant generator along the circle. Its cubic polynomial is $W^3=-\Delta W$ with $\Delta=(r^2-r-1)(r^2+r-1)$.

The vector trace is $4\cos^2(\pi\sqrt\Delta)$ and the two-component spin trace is $2\cos(\pi\sqrt\Delta)$ with analytic continuation for negative $\Delta$. Both parabolic radii yield a nontrivial null rotation even though the vector trace is four. At $r=\sqrt3$ the vector returns and the local spinor changes sign. For a timelike circle $r>1$ the gyroscope rotation number is $r^3/\sqrt{r^2-1}$. These are mathematical tests of a rotating spacetime model. The two-component trace is half the Dirac trace for these real characters.

## Observer frames and tidal measurements

`tides(k,axes)` accepts a Levi-Civita `Curvature<4>` and a matrix whose **columns** are the observer's orthonormal axes in coordinates. Alternatively pass `tides(k,f,L)` for a `Frame<4,1>` and a Lorentz transformation giving those columns relative to the frame. The default $L$ is the identity. `comoving(v)` gives the rotation-free boost taking the time axis to the four-velocity of a spatial velocity $v$ in units of $c$. All arrays must refer to the same chart and event. The first axis must be future directed in the desired time orientation.

The component `radial` contains the entire $R_{i0j0}$ spatial matrix. In freely falling axes, instantaneous separation acceleration per squared proper length for comoving neighbors is $-R_{i0j0}\xi^j$. For proper seconds multiply by $c^2$. The `free` member instead contains the electric and magnetic parts of the Weyl tensor $C$. With $\epsilon_{0123}=1$ in the supplied tetrad,

$$
E_{ij}=C_{i0j0},\qquad H_{ij}=({}^*C)_{i0j0}=-C_{klj0},\qquad Q=E-iH,
\tag{22}
$$

where $(i,k,l)$ cycles through the three spatial axes. `reconstruct` reverses (22) for symmetric trace-free inputs using $C_{klmn}=-E_{ij}$ for complementary oriented pairs $(k,l),(m,n)$. All curvature components here have units of inverse length squared.

`diagnose` follows [Wylleman, Costa and Natário](https://arxiv.org/pdf/2007.15384#page=14), equations (61)–(75) and (88). Observe the trace normalization when comparing implementations.

$$
I=\operatorname{tr}Q^2,\quad J=\operatorname{tr}Q^3,\quad
\rho=\tfrac14\sum_{ij}|Q_{ij}|^2,\qquad
P_i=-\tfrac12\sum_j(E_{kj}H_{lj}-E_{lj}H_{kj}).
\tag{23}
$$

The first two are independent of proper Lorentz frame. The Bel–Robinson density and super-Poynting vector are observer dependent. The latter quantities have units of inverse length to the fourth power. They do not measure ordinary material energy and momentum flux.

The report exposes **residuals** for exploring algebraic type. Interpret them together and relative to input error.

| Exact situation | Test |
|---|---|
| General type I | $I^3\ne6J^2$ |
| Type II or D | $I^3=6J^2\ne0$. For D also $Q^2+\lambda Q-2\lambda^2 I_3=0$ with $\lambda=-J/I$ |
| Type III | $Q^3=0$, $Q^2\ne0$ |
| Type N | $Q^2=0$, $Q\ne0$ |
| Type O | $Q=0$ |

The code divides $Q$ by its largest absolute coefficient before taking powers. The reported quadratic and cubic invariants are then restored to physical units. `square` and `cube` report the largest entries in absolute value of those normalized powers. `stf_defect` measures loss of symmetry or trace. `discriminant` divides $|I^3-6J^2|$ by $|I|^3+6|J|^2$ when nonzero. `double_root_residual` reports the maximum component of the normalized quadratic identity when both normalized invariants are resolved.

For type D, the projected principal observer has velocity

$$
v=\frac{2P}{3\xi\zeta(\zeta+1)},\qquad
\xi=\tfrac32|\lambda|^2,\qquad
\zeta=\sqrt{1+2(\rho-\xi)/(3\xi)}.
\tag{24}
$$

`projected_velocity` is offered when the shape, discriminant and quadratic residuals pass the tolerance, default $10^{-9}$, and the result is subluminal. It selects one observer from a family. Remeasure in `comoving(v)` relative to the original observer and check that the new flux vanishes. The [observer tests](tests/check_observer_tides.cpp) recover this frame for transverse boosts in a static exterior and for an oblique boost of the Carter frame in Kerr. They also include a vacuum plane wave of type N, a nondiagonalizable type II block and a type I anisotropic expansion. Close to type changes, high boosts or an almost vanishing field, the numerical residuals cannot certify a Petrov type. In particular use an absolute noise floor for `scale` before interpreting any normalized diagnostic.

## Orbital comparison with Gravity Probe B

A useful measure of resolution is the tiny turn of a gyroscope carried by a nearly circular Earth satellite. [Everitt et al.](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.106.221101) report a geodetic drift of $-6601.8\pm18.3$ milliarcseconds per year, alongside the mission prediction of $-6606.1$. Their [experiment review](https://iopscience.iop.org/article/10.1088/0264-9381/32/22/224001) gives a 642 km polar orbit. This example compares **magnitudes**, since the sign of the reported drift depends on the mission's guide-star axes.

For a controlled approximation use a spherical nonrotating source and a circular orbit. Adopt the [IAU 2015 B3 nominal conversion constants](https://arxiv.org/pdf/1510.07674#page=3) $\mu=3.986004\times10^{14}\ {\rm m^3\,s^{-2}}$ and equatorial radius $6\,378\,100$ m. Adding the tabulated altitude gives $r=7\,020\,100$ m. These numbers are supplied to the executable as arguments. The equatorial coordinate plane is available by spherical symmetry even for a polar orbit.

Write $M=\mu/c^2$ in metres, $u=M/r$, $F=1-2u$. The coframe is $(\sqrt F\,d(ct),dr/\sqrt F,r\,d\theta,r\sin\theta\,d\phi)$ and the path is parameterized by $\phi$. A timelike circular geodesic requires $r>3M$. The code advances from zero to $2\pi$ with $ct=r\phi/\sqrt u$ and $\theta=\pi/2$. Compare rest frames by the static time-translation symmetry and periodic azimuth, after a local boost at speed $\sqrt{u/F}$ along the orbit. The two events have different times, so this identification matters.

In the rest plane the generator turns by $-\sqrt{1-3u}$ per radian. Removing the full reverse turn, the predicted small positive angle and period are

$$
\delta=2\pi(1-\sqrt{1-3u})=\frac{6\pi u}{1+\sqrt{1-3u}},\qquad
T=2\pi\sqrt{r^3/\mu}.
\tag{25}
$$

The rationalized expression avoids cancellation. See [Rothman, Ellis and Murugan](https://arxiv.org/abs/gr-qc/0008070) on circular transport. The measured rotation in the numerical example comes from `atan2` of the tangential and radial components of the transported radial axis.

| Quantity | Result |
|---|---:|
| Circular period | 5,853.639211 s |
| Formula (25) | $5.9542100761\times10^{-9}$ radians per orbit |
| Formula converted to a 365.25-day year | 6,621.05663 mas/year |
| Eight numerical steps per orbit | 6,621.05742 mas/year |

The integration differs from the idealized formula by about 0.0008 mas/year. The idealized rate exceeds the mission prediction by about 15 mas/year and the measured central magnitude by about 19 mas/year. Numerical refinement cannot resolve those modelling differences. The comparison omits the time-dependent orbit, Earth multipoles and spin, guide-star projection, instrument model and data reduction. It does not estimate frame dragging or reanalyze raw telemetry. See the [mission analysis models](https://iopscience.iop.org/article/10.1088/0264-9381/32/22/224018) and a [2026 preprint on rotating Earth-attached frames](https://arxiv.org/abs/2612.08534) for additional physical terms.

## Independent validation and limits

The [reference script](tests/reference_cartan.py) invokes the compiled example. Its calculations are independent of the C++ Cartan solver.

* On a unit $S^3$, inverse stereographic projection embeds the prescribed curve in $\mathbb R^4$. For position $n$ on the unit sphere, a parallel tangent vector satisfies $\dot V=-n(\dot n^\top V)$. The script integrates this extrinsic equation and accumulates displacement components in the moving frame with SciPy DOP853.
* On $g=-dt^2+\sum e^{2k_it}(dx^i)^2$ with $k=(0.21,-0.17,0.13)$ in inverse length units, it solves in coordinates using explicit Christoffel symbols. The Dirac spin representation uses $\omega_{ab}\gamma^a\gamma^b/4$ summed over both ordered indices. At 512 Magnus steps the maximum component errors across vector transport, development and spin were $1.1\times10^{-13}$ for parallel transport and $6.9\times10^{-12}$ for the accelerated observer.
* SymPy applies $\gamma^0(\partial_t+\sum_i k_i/2)+\sum_i e^{-k_it}\gamma^i\partial_i$ twice to the analytic field. The largest difference across the Dirac results was below $10^{-15}$. The script also checks (10) against characteristic classes and (25) in 55-digit decimal arithmetic.

For the embedded sphere experiment use stereographic coordinates $(0.3\cos 2t,0.4\sin t,0.2t+0.15\sin 3t)$ on $[0,2.7]$. The largest absolute errors were as follows.

| Steps | Linear block | Developed endpoint |
|---:|---:|---:|
| 8 | $1.05\,10^{-5}$ | $7.99\,10^{-6}$ |
| 16 | $6.08\,10^{-7}$ | $5.92\,10^{-7}$ |
| 32 | $3.73\,10^{-8}$ | $3.79\,10^{-8}$ |
| 64 | $2.32\,10^{-9}$ | $2.39\,10^{-9}$ |
| 128 | $1.45\,10^{-10}$ | $1.49\,10^{-10}$ |
| 256 | $9.05\,10^{-12}$ | $9.34\,10^{-12}$ |

The asymptotic reduction by about 16 per doubling is consistent with fourth order for this smooth path. The implementation checks endpoints and sampled points for singular coframes, invalid metric derivatives and nonfinite arithmetic. It cannot detect chart failures or changes in causal character between samples. The coframe inversion first equilibrates columns and rejects very large inverse entries of the equilibrated matrix. Exclude known coordinate singularities explicitly. For instance a floating-point evaluation of $\sin\pi$ at a pole can be nonzero. This heuristic gives no condition guarantee. Matrix exponentiation rejects more than 32 scaling steps. Very fast rotations, near-null paths, coordinate singularities and large rapidities require independent resolution checks. Absolute errors in powers and metric defects can suffer from cancellation. Local arrays use stack storage with up to $O(n^4)$ entries for Cartan geometry and $O(n^r)$ for rank-$r$ tensors. Use small dimensions and low rank.

### Reproduction

From the infrastructure root, use CMake and a C++20 compiler. The six offline CTests make 320 checks. The additional reference calculation was verified with NumPy 2.1.3, SciPy 1.15.3 and SymPy 1.13.3. No data download is needed.

```sh
out=build/earth-next/geometry-next/release
cmake -S foundations/physis -B "$out" -DPHYSIS_CHECKS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build "$out" --target example_physis_cartan \
  check_physis_cartan check_physis_cartan_forms check_physis_spin_connection \
  check_physis_development check_physis_observer_tides check_physis_circular_holonomy
ctest --test-dir "$out/geometry" --output-on-failure \
  -R '^check_physis_(cartan|cartan_forms|spin_connection|development|observer_tides|circular_holonomy)$'
"$out/geometry/example_physis_cartan" 3.986004e14 7020100
python3 foundations/physis/geometry/tests/reference_cartan.py "$out/geometry/example_physis_cartan"
```
