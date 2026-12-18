# Wilson fermions on a fixed gauge background

`<physis/gauge/wilson_fermion.hpp>` adds a matrix-free Euclidean Wilson–Dirac operator, propagator solves and a connected pseudoscalar correlator on a four-dimensional periodic gauge lattice. It accepts the existing `U1Group`, `SU2Group` and `SUNGroup` in their fundamental representations. The fermions are valence probes. This code does not include the fermion determinant in generation of the gauge field.

## A point source on a cold SU(3) field

```cpp
#include <physis/gauge/wilson_fermion.hpp>
#include <morphe/topology/constructions.hpp>

using namespace physis::gauge;
auto grid = morphe::topology::torus_lattice({2,2,2,8});
GaugeField<SUNGroup> links(SUNGroup{3},grid);
WilsonDirac d(links,{2,2,2,8},WilsonParameters{.2});
auto b = d.point_source(0,1,2);    // site, spin, colour
FermionSolver settings{1e-11,1000,true};
auto result = d.solve(b,settings);
if (!result.converged) throw std::runtime_error("unresolved propagator");
auto column = result.field;
auto pion = d.pseudoscalar(0,settings);
```

The class copies links on construction. Build a new operator after changing the gauge field. The gauge field's own topology must remain alive while using the field. Site order is row-major x,y,z,t with t fastest and every extent at least two. Each spinor has four spin components per site and the colour index varies fastest. `index` checks all three indices. `apply(v)`, `apply(v,true)` and `gamma5(v)` return Dv, D†v and γ₅v respectively.

## Conventions

The [Wilson gauge formulation](https://doi.org/10.1103/PhysRevD.10.2445) uses compact link variables. Here Uμ(x) transforms as g(x) Uμ(x) g†(x+μ), so it takes a spinor at x+μ into the frame at x. In lattice units with bare mass m = a m₀, Wilson parameter r ≥ 0 and positive shifts Tμψ(x) = Uμ(x) ψ(x+μ), the stencil is

```text
D = (m + 4r) I − ½ Σμ [(r I − γμ) Tμ + (r I + γμ) Tμ†] .
```

An edge crossing the positive seam receives exp(iθμ), with the conjugate factor in reverse. Default twists are (0,0,0,π), antiperiodic fermions in Euclidean time. Use `WilsonParameters{m,1.,{}}` to set all twists to zero. The gauge links themselves stay periodic. Side length two still gives two distinct directed links in a coordinate direction.

The Hermitian Euclidean matrices are γₖ = σ₂ ⊗ σₖ for k = 1,2,3 and γ₄ = σ₁ ⊗ I. Their ordered product is γ₅ = diag(1,1,−1,−1), giving D† = γ₅Dγ₅. In a cold field, momenta are pμ = (2πnμ + θμ)/Lμ and the propagator is

```text
M(p) = m + r Σμ (1 − cos pμ)
S(p) = [M(p) I − i Σμ γμ sin pμ] / [M(p)² + Σμ sin² pμ] .
```

At r = 0, the massless naive stencil has its extra zeros at Brillouin-zone corners. The Wilson term adds 2r per π direction to the mass there. It also breaks chiral symmetry at finite spacing and shifts the interacting critical mass. See [Gupta, sections 10 and 17](https://arxiv.org/abs/hep-lat/9807028) for the free operator, γ₅ Hermiticity and spectroscopy. This implementation uses the mass-normalised stencil above, with hopping parameter κ = 1/[2(m+4r)] when the denominator is nonzero.

## Inversion and observables

`solve` applies conjugate gradients for least squares (CGLS), alternating the stencil and its adjoint. It scales the right side to unit norm and verifies the **full**, unscaled relative residual ‖Dx−b‖₂/‖b‖₂ on return. A zero right side returns the zero field. Singular or unresolved systems can return `converged=false`. Check this before using the answer. The normal equations square the condition number. A small residual may coexist with a large solution error near the critical mass.

For even extents and A = m+4r ≠ 0, optional [even–odd reduction](https://arxiv.org/abs/hep-lat/0310048) writes D = A I + H with H connecting opposite parities. The reduced operator on even sites is A I − Hₑₒ Hₒₑ / A, the reduced source bₑ − Hₑₒ bₒ / A and the odd solution (bₒ − Hₒₑ xₑ)/A. A full-size field stores each parity in this reference implementation. Odd extents prevent the parity split at a periodic seam.

`pseudoscalar(y)` solves all 4N colour-spin point columns at y. At relative time t it returns the spatial sum of tr[S(x,y) S(x,y)†] over sink sites with (x₄−y₄) mod L₄ = t. This uses γ₅ Hermiticity for two degenerate valence flavours and the positive sign convention for the connected flavour-nonsinglet channel. The source-colour sum matters for gauge invariance. There is no source averaging, volume factor, smearing or disconnected term. A single configuration need not be time-reflection symmetric about one source. Extracting a physical mass would require ensemble averaging, fit-range and excited-state checks, uncertainty estimates, scale setting and control of finite-volume and discretisation effects.

The operator stores O(VN²) complex link entries and each stencil costs O(VN²) for volume V and N colours. Spinor work vectors cost O(VN). No dense Dirac matrix is formed. For large lattices common directions include [adaptive multigrid](https://arxiv.org/abs/0707.4018) and [domain decomposition](https://arxiv.org/abs/hep-lat/0310048). Recent preprints explore [structured multiscale algebraic multigrid](https://arxiv.org/abs/2608.03515) and [transferable neural preconditioners for Wilson–clover solves](https://arxiv.org/abs/2611.20990). Clover improvement of the fermion action, overlap and domain-wall fermions, multigrid and mixed precision remain outside this header.

## Independent checks

[The tests](tests/check_wilson_fermion.cpp) compare a full point column with the finite-volume Fourier sum on a 2 × 3 × 2 × 5 lattice, also for a source scaled by 10⁻²⁵⁰. Further tests cover doublers, a singular zero mode, the adjoint identity, parity reconstruction and independent site-local Haar gauge rotations in SU(2) and SU(3). The transformed operator, solution and final colour-summed correlator obey their covariance or invariance laws.

This separate SciPy calculation assembles a dense U(1) matrix using Kronecker products. Four simultaneous solves supply the reference propagator and correlator. Time starts at site 5's temporal coordinate, 1. The observed maximum differences were approximately 9.1 × 10⁻¹⁴ in the selected complex components and 7.8 × 10⁻¹⁵ in the correlator.

```python
import numpy as np
from scipy.linalg import solve

shape = (2,2,2,4)
V = np.prod(shape)
X, Y, Z = np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.diag([1,-1])
gamma = [np.kron(Y,s) for s in (X,Y,Z)] + [np.kron(X,np.eye(2))]
r, I = .9, np.eye(4)
D = (.23+4*r)*np.eye(4*V,dtype=complex)
for mu,theta in enumerate([.22,-.16,.57,np.pi]):
    T = np.zeros((V,V),complex)
    for x in range(V):
        pos = list(np.unravel_index(x,shape))
        pos[mu] = (pos[mu]+1)%shape[mu]
        y = np.ravel_multi_index(tuple(pos),shape)
        phase = .3*np.sin(.17*(x+1)*(mu+1))+.21*np.cos(.4*(x+2)-mu)
        T[x,y] = np.exp(1j*(phase+theta*(pos[mu]==0)))
    D -= .5*np.kron(T,r*I-gamma[mu]) + .5*np.kron(T.conj().T,r*I+gamma[mu])
S = solve(D,np.eye(4*V)[:,20:24])
C = np.sum(np.abs(S.reshape(-1,4,4,4))**2,axis=(0,2,3))
print(np.roll(C,-1), S[[0,3,21,97,120],1])
```
