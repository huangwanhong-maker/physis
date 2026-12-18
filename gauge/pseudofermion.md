# Dynamical SU(2) links with two Wilson fermion flavours

`<physis/gauge/pseudofermion.hpp>` combines the [Wilson–Dirac operator](wilson_fermion.md), the [plaquette gradient](wilson_flow.md) and a reversible molecular-dynamics proposal. This is a small-volume reference implementation of hybrid Monte Carlo (HMC) for **two equal-mass fundamental flavours** on a four-dimensional periodic SU(2) lattice. The general method is due to [Duane, Kennedy, Pendleton and Roweth](https://www.sciencedirect.com/science/article/abs/pii/037026938791197X). See [Lüscher, sections 2.4–2.5](https://arxiv.org/abs/1002.4232) for the extended measure and pseudofermion equations.

## Running a chain

```cpp
#include <physis/gauge/pseudofermion.hpp>
#include <morphe/topology/constructions.hpp>

using namespace physis::gauge;
auto lattice = morphe::topology::torus_lattice({2,2,2,4});
GaugeField<SU2Group> links({},lattice);
TwoFlavourHmc model({2,2,2,4}, WilsonParameters{.4}, 1.9,
                    FermionSolver{1e-12,500,true});
calx::random::Stream stream(2026,0,0,0);
AcceptanceDiagnostics diagnostics;
std::vector<double> plaquettes;
for (int i=0; i<40; ++i) {
  auto move = model.update(links,stream,.35,8);
  diagnostics.add(move);
  plaquettes.push_back(links.mean_plaquette());
}
auto rate = diagnostics.fraction();
auto expected = diagnostics.mean_probability();
auto rms = diagnostics.rms_delta_h();
```

These short runs exercise the interface. Choose warm-up, trajectory lengths and spacing by checking stationarity and autocorrelation for the intended observables. **Keep the old state on a rejection**, including when recording observables. A failed solve raises an exception and leaves the gauge field unchanged. Investigate conditioning or solver settings before continuing. Silently treating solver failures as Metropolis rejections could bias the result.

## Measure and forces

The target relative to product Haar measure on unfrozen links is exp(−S_g) det(D†D), where S_g = β Σ𝒇 w𝒇 [1 − Re tr(U𝒇)/2]. D has the mass-normalised convention of `WilsonDirac`. γ₅ Hermiticity makes det D real. Thus det(D†D) gives two flavours. The HMC driver requires β ≥ 0, nonnegative r and strictly positive bare mass. In this range the Hermitian part of D is bounded below by the mass, since each Wilson shift contributes a nonnegative covariant Laplacian. The driver's domain excludes the negative bare masses often used near a tuned critical point.

`refresh` samples independent standard real normal components pₑᵃ for the link momenta, and a complex spinor η with independent real and imaginary variance ½. It forms φ = D†η. Integrating the Gaussian pseudofermions reproduces the determinant. For fixed φ throughout a trajectory,

```text
Y = D⁻† φ = γ₅ D⁻¹ γ₅ φ
X = D⁻¹ Y
H = ½ Σₑₐ pₑᵃ² + S_g + S_f
S_f = φ†(D†D)⁻¹φ = ‖Y‖²
δS_f = −2 Re Y† (δD) X .
```

The Lie algebra basis is Tₐ = −iσₐ/2. For the variation Uₑ(s) = exp(s Tₐ)Uₑ the derivative of Uₑ† is −Uₑ†Tₐ. The force includes both hopping directions and the twist on each seam. `potential` returns the two action terms and the **negative** gradient, including β/4 times `wilson_force` in the gauge part. Even–odd reduction is optional for the two linear solves. It leaves the full determinant in the target.

`integrate` uses a symmetric kick–drift–kick leapfrog. During each drift the links update by left multiplication with exp(Δt pₑᵃTₐ). Frozen links have zero momenta, no force and no drift. Negative duration retraces a trajectory at fixed φ. `integrate` makes a deterministic proposal for diagnostics. `update` additionally refreshes every auxiliary variable and accepts with probability min(1,exp(−ΔH)). On return, `proposal` reports initial and final H, their signed difference, worst full relative solve residual and total Krylov iterations. The acceptance statistics cover all proposals, including rejected ones. Reversibility and conservation are numerical diagnostics. Solver tolerances and roundoff affect detailed balance, so repeat the checks with tighter tolerances when changing lattice or mass.

## Independent validation

[The tests](tests/check_pseudofermion.cpp) check derivatives on every coordinate axis, including twisted seams, against fourth-order centred differences on a hot weighted lattice. They test force covariance under independent site rotations, frozen links, rejection rollback, failure handling and trajectory reversal. For a fixed 0.23 trajectory, refining from 5 to 10 steps reduced the energy defect by a factor of about 3.98.

A separate exact reference uses a 2⁴ lattice with all links frozen at identity except the x link from site zero. By global conjugation take this link to be diag(exp(iα), exp(−iα)). The spin-colour matrix then separates into two 64-dimensional colour blocks. At α = 0.63, the z-directed left velocity corresponds to dα/ds = −½. Holding each φ fixed during differentiation, the fermion force is ½ dS_f/dα. Summing that force for φᵢ = D†eᵢ over a complete orthonormal noise basis gives −½ d log det(D†D)/dα. The force sum differs from a dense determinant derivative by approximately 3 × 10⁻¹¹.

The single free link belongs to six plaquettes. At β = 0.21 the equilibrium density in α is proportional to sin²α exp(6β cos α) det(D†D). Quadrature gives mean cos α = 0.1004716639 and mean cos² α = 0.2522888408. A seeded regression with 16 warm-up and 512 recorded trajectories agrees within 0.0111 and 0.0126 respectively. These are checks on a small conditional distribution. They provide no error estimate for a larger interacting ensemble.

The following SciPy reference is independent of the stencil and CGLS implementations. The quadrature uses the nodes and weights of Gauss–Chebyshev quadrature of the second kind, omitting a common normalisation.

```python
import numpy as np
from scipy.linalg import solve
X, Y, Z = np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.diag([1,-1])
gamma = [np.kron(Y,s) for s in (X,Y,Z)] + [np.kron(X,np.eye(2))]

def D(alpha):
    A = 4.25*np.eye(64,dtype=complex)
    for mu,g in enumerate(gamma):
        T = np.zeros((16,16),complex)
        for x in range(16):
            T[x,x^(8>>mu)] = -1 if mu==3 and x%2 else 1
        if mu==0:
            T[0,8] = np.exp(1j*alpha)
        A -= .5*np.kron(T,np.eye(4)-g)+.5*np.kron(T.conj().T,np.eye(4)+g)
    return A

def logdet(a):
    return 2*sum(np.linalg.slogdet(D(t))[1] for t in (a,-a))

def action(a):
    j = np.arange(128)
    phi = .3*np.sin(.7*j)+.15j*np.cos(.27*j)
    return sum(np.linalg.norm(solve(D(t).conj().T,phi[k::2]))**2
               for k,t in enumerate((a,-a)))

def derivative(f,a=.63,h=.001):
    return (f(a-2*h)-8*f(a-h)+8*f(a+h)-f(a+2*h))/(12*h)

print(action(.63),derivative(action)/2,-derivative(logdet)/2)
for n in [16,32,64]:
    alpha = np.pi*np.arange(1,n+1)/(n+1)
    t = np.cos(alpha)
    det = np.array([logdet(a) for a in alpha])
    weight = np.sin(alpha)**2*np.exp(6*.21*t+det-det.max())
    weight /= weight.sum()
    print(weight@t,weight@(t*t))
```

## Boundaries and newer methods

A force evaluation solves two full Dirac systems. For increasing volumes and light masses, practical alternatives include [Schwarz-preconditioned HMC](https://arxiv.org/abs/hep-lat/0409106), mass splitting, multiple time scales, deflation and multigrid. [Finkenrath's review](https://arxiv.org/abs/2402.11704) discusses dynamical-fermion algorithms at larger scales. [Nagai, Tomiya and Ohno](https://arxiv.org/abs/2602.20516) study automatic differentiation of HMC forces in compiler intermediate representation. This header uses the explicit analytic variation. It does not include rational HMC for other flavour counts, determinant reweighting, SU(3) dynamics, tuned quark masses or continuum extrapolation.
