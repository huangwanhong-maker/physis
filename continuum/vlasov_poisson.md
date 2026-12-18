# Collisionless plasma and gravitational dynamics in 1D1V

`<physis/continuum/vlasov_poisson.hpp>` follows the distribution f(x,v,t) on one spatial and one velocity axis. It also solves the linear dispersion relation for drifting Maxwellian mixtures on an infinite velocity line. The two calculations can test each other for weak perturbations. The nonlinear evolution retains phase mixing, wave coupling and trapping while the grid resolves them.

## Plasma example

```cpp
#include <physis/continuum/vlasov_poisson.hpp>
#include <array>

using namespace physis::continuum::kinetic;
const std::array plasma{Maxwellian{1.,0.,1.}};  // density, drift, standard deviation
VlasovPoisson mesh(32,128,4*std::numbers::pi,8.,1.);
auto f = mesh.perturbed(plasma,1,1e-4);
auto before = mesh.budget(f);
mesh.advance(f,.05,80);                         // 80 steps of length 0.05
auto after = mesh.budget(f);
auto density = mesh.field(f);
auto amplitude = 2.*density.modes[1].real();    // cosine coefficient at k=0.5
auto pole = dispersion_mode(.5,1.,plasma,{1.4,-.15});
```

The same thermal population with coupling −1 models attractive self-gravity. Use `dispersion_mode(.5,-1.,plasma,{0.,.7})` to find the growing Jeans mode. To study a repulsive two-stream instability use `std::array{Maxwellian{.5,-1.,.2},Maxwellian{.5,1.,.2}}` and seed near 0.3i.

## Normalisation and physical limits

```text
∂ₜ f + v ∂ₓ f + a ∂ᵥ f = 0
n(x) = ∫ f dv
a = −∂ₓ ψ
∂ₓ a = g (n − mean(n)) .
```

The periodic domain has length L. Zero mean fixes both ψ and a. With a single mobile charge species, f measures number density per velocity and g = q²/(m ε₀) against a uniform neutralising background. The example sets plasma frequency and thermal velocity to one. The returned acceleration is qE/m. With plane-symmetric gravity, f measures mass density per velocity and g = −4πG. This periodic model removes the homogeneous density from the force source. It describes perturbations of a uniform medium. It has no isolated boundary, cosmic expansion, magnetic field, collisions, or species with different charge-to-mass ratios.

### Space and time discretisation

The array entry `f[i*nv+j]` samples xᵢ = i L/Nₓ and vⱼ = −V + (j+½) 2V/Nᵥ. Supply a function to `sample` or multiply a Maxwellian mixture by 1 + α cos(2πℓ x/L) via `perturbed`. This samples the specified infinite-line densities within the box without renormalising lost tails. The FFT coefficients in `field(f).modes` are Σᵢ nᵢ exp(−2πiℓi/Nₓ)/Nₓ. For k = 2πℓ/L ≠ 0, the acceleration coefficient is g n̂/(ik) and the potential coefficient g n̂/k².

The [Cheng–Knorr splitting](https://doi.org/10.1016/0021-9991(76)90053-X) used here streams for half a step, translates velocities by the full self-consistent force impulse, then streams for another half step. The middle stage leaves the density invariant so one Poisson solve suffices. Each translation uses Fourier phases via `calx::transforms`. This symmetric splitting has second-order time error for smooth resolved solutions. Each step costs O(Nₓ Nᵥ log(Nₓ Nᵥ)) and uses O(Nₓ Nᵥ) memory.

- Velocity is computationally periodic. Increase V until the potential and observables are insensitive to its value. `tail_fraction` reports the fraction of |f| in the two outermost bins at each end. Monitor it throughout a run since particles that already wrapped can return to the interior.
- Velocity resolution sets a recurrence time of order 2π/(|k| Δv) for each free-streaming mode. Refine the grid for long-time damping studies and for fine nonlinear filaments. [Cheng, Gamba and Morrison](https://arxiv.org/abs/1209.6413) discuss recurrence, conservation and positivity in discontinuous Galerkin methods. The spectral translations here have no positivity limiter or anti-aliasing filter. Check the minimum of f before interpreting undershoots.
- On odd grids the translations are unitary and reversible up to roundoff. For an even grid, the unpaired Nyquist cosine translates with a real cosine multiplier, which can damp that coefficient. Its derivative vanishes on the nodes. The Poisson solve excludes the spatial Nyquist mode and reports its density amplitude as `discarded_nyquist`.
- `budget` integrates mass, momentum, kinetic energy, signed potential energy ½∫(n−mean(n))ψ dx and the quadratic Casimir ∫f² dx dv. Velocity wrap can spoil velocity moments. The splitting generally has a finite energy error. Reduce Δt and compare at a fixed physical time. Translation by many cells is allowed, but frequency and nonlinear evolution still require temporal resolution.

## Linear response

For exp(ikx−iωt), k > 0, with components of density nⱼ, drift uⱼ and velocity standard deviation σⱼ, the dispersion function is

```text
ζⱼ = (ω − k uⱼ)/(√2 k σⱼ)
Z(ζ) = i √π w(ζ)
ε(k,ω) = 1 + Σⱼ [g nⱼ/(k σⱼ)²] [1 + ζⱼ Z(ζⱼ)] .
```

For |ζ| < 8 the solver starts with $Z(iy)=i\sqrt{\pi}\exp(y^2)\operatorname{erfc}(y)$ at $y\ge 0$ and advances horizontally by Taylor expansion of $Z'=-2(1+\zeta Z)$. The homogeneous error decays with horizontal displacement from the imaginary axis. Steps have magnitude at most 1/4 and use terms through degree 42. Reflection via $Z(\zeta)+Z(-\zeta)=2i\sqrt{\pi}\exp(-\zeta^2)$ gives the lower half plane. At |ζ| ≥ 8 an inverse-power expansion of the complete bracket and its derivative avoids cancellation of the cold limit. The lower-half-plane continuation includes the exponential residue. Extreme growing exponentials can overflow and are rejected. `response` returns ε and ∂ε/∂ω. `dispersion_mode` uses a local damped Newton search, checks the absolute residual and throws on failure. Initial guesses select branches. Nearby multiple roots and exponentially small imaginary parts require special care. A reported small residual alone cannot resolve the sign of damping below numerical accuracy.

For a single stationary gravitational Maxwellian the marginal wave number is √(−g n)/σ. [Chavanis](https://arxiv.org/abs/1002.0291) analyses the kinetic Jeans problem and stability of multiple velocity populations. A positive imaginary frequency gives exponential growth. In the lower half plane, a Landau pole describes the asymptotic linear response of suitable initial data. A generic initial cosine need not follow a single damped sinusoid at early times.

## Independent checks

[The tests](tests/check_vlasov_poisson.cpp) use exact free streaming, opposite signs of the gravitational and plasma accelerations, the cold limit and the following independently evaluated roots at k = 0.5.

| Distribution | g | ω |
|---|---:|---:|
| Unit stationary Maxwellian | 1 | 1.41566188860 − 0.15335946691i |
| Same Maxwellian | −1 | 0.68720192511i |
| Two equal beams at ±1, σ = 0.2 | 1 | 0.31994350935i |

Seeding a growing eigenfunction with relative amplitude 10⁻⁶, the nonlinear calculation over four time units with Δt = 0.05 recovers the Jeans and two-stream growth rates within 8.7 × 10⁻⁵ and 3.7 × 10⁻⁵, respectively. A separate nonlinear plasma run at α = 0.23 shows a factor 4.006 reduction in energy error when the time step halves.

For the weak plasma cosine perturbation the independent reference integrates the full linear response. Dividing the perturbed mode by the Maxwellian gives q(v,0) = 1 and ∂ₜq = −ikvq − i v ⟨q⟩/k. Gauss–Hermite quadrature and a dense exponential give the normalised density at t = 4, 8, 12 and 16. The maximum discrepancy for amplitude 10⁻⁴ and Δt = 0.05 is about 1.94 × 10⁻⁴. The following SciPy script computes both sets of reference values.

```python
import numpy as np
from scipy.special import roots_hermitenorm, wofz
from scipy.optimize import root
from scipy.linalg import expm

k = .5
for g,sigma,drifts,seed in [(1,1,[0],[1.4,-.15]),(-1,1,[0],[0,.7]),(1,.2,[-1,1],[0,.3])]:
    def eps(x):
        z = (x[0]+1j*x[1]-k*np.array(drifts))/(np.sqrt(2)*k*sigma)
        e = 1+g*np.mean(1+1j*np.sqrt(np.pi)*z*wofz(z))/(k*sigma)**2
        return e.real,e.imag
    print(root(eps,seed,tol=1.e-12).x)
for size in (64,128):
    v,w = roots_hermitenorm(size)
    w /= np.sqrt(2*np.pi)
    A = -1j*(k*np.diag(v)+np.outer(v,w)/k)
    print([(t,(w@expm(t*A)@np.ones(size)).real) for t in (4,8,12,16)])
```

Directions beyond the present dense grid include [interpolating particles](https://arxiv.org/abs/2202.11078) and recent [adaptive tensor-network compression of spectral Vlasov–Poisson dynamics](https://arxiv.org/abs/2602.13092). Such methods seek to reduce memory costs or improve phase-space resolution in larger systems.
