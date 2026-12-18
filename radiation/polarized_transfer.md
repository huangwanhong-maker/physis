# Relativistic transfer of polarized radiation

`<physis/radiation/polarized_transfer.hpp>` propagates the four Stokes specific intensities through a sequence of homogeneous ray segments. The observer frequency is fixed. Each segment supplies its comoving length, local frequency shift and projected polarization basis. A callback evaluates local plasma properties at the **shifted** frequency. The solver handles absorption, polarized emission, dichroism, Faraday rotation and conversion.

## A synchrotron source behind a rotating screen

```cpp
#include <physis/radiation/polarized_transfer.hpp>
#include <array>

using namespace physis::radiation;
constexpr double pc = 3.0856775814913673e16;
std::array ray{
  RaySegment{1e13, .8, .3},    // source, comoving m, nu_obs/nu_local, screen angle
  RaySegment{pc, 1., 0.}       // foreground
};
auto result = polarized_transfer(1.e9, ray, [](std::size_t i, double local_hz) {
  if (i==0) return power_law_synchrotron(local_hz, 1.e9, 3., 1e-33, 1e-14);
  PolarizedCoefficients screen;
  screen.rho[2] = cold_faraday_v(local_hz, 1e6, 1e-10);
  return screen;
});
auto s = result.observed;
auto linear_fraction = s.linear()/s.I;
auto position_angle = s.evpa();      // radians, defined modulo pi
```

The example uses illustrative plasma normalisations. Ray order runs from the distant boundary to the observer. A final optional argument supplies incident Stokes intensities expressed at the observer frequency. A ray generated backwards from the camera must be ordered accordingly. `through` handles a single segment. A coefficient provider receives the zero-based segment index and ν_local in hertz.

## Relativity and polarization conventions

In geometric optics the Stokes vector divided by ν³ is invariant along a vacuum ray when expressed on a parallel-transported screen. Write g = ν_obs/ν_local. The transported variable here is S = g³ S_local referred to the observer screen. For comoving distance ℓ and local coefficients the transfer equation is

```text
dI/dℓ = g³ j_I − α_I I − a · P
dP/dℓ = g³ j_P − α_I P − a I + ρ × P
P = (Q,U,V),     a = (α_Q,α_U,α_V),     ρ = (ρ_Q,ρ_U,ρ_V).
```

The code multiplies only the new local emissivity by g³. Applying this shift repeatedly to an incoming intensity would violate vacuum transport. Local emissivity is in specific-intensity units per metre. In SI the intensities are W m⁻² sr⁻¹ Hz⁻¹, all α and ρ are per metre, and the screen angle is in radians.

The transported basis has oriented axes e₁ and e₂. Positive angles go from e₁ toward e₂. A local positive-Q axis at angle χ maps local Q+iU to exp(2iχ)(Q+iU) on the screen. The same rotation acts on polarized source, dichroism and Faraday coefficient vectors. Positive ρ_V rotates +Q towards +U. Positive ρ_Q converts +U towards +V. Match these signs explicitly when importing coefficients from a code with different handedness. EVPA is ½ atan2(U,Q) and is undefined when linear polarization vanishes. `rotation_depth` is ∫ρ_V dℓ. Half that integral gives the EVPA change through a pure rotating foreground. With internal emission or conversion the observed angle must be computed from the final Q and U.

For metric signature (−,+,+,+), let the photon covector k and fluid four-velocity u give local energy E = −k_μ u^μ. With c = 1, dx^μ = k^μ dλ and the same affine normalisation at the observer, `affine_segment` gives g = E_obs/E and ℓ = E Δλ. Use dimensionless energies with Δλ scaled to metres, or equivalent consistent units. A common rescaling of the photon momentum and observer energy cancels when the affine step is scaled inversely. The helper checks positivity of the measured energies. A metric, geodesic, normalised fluid four-velocity and screen parallel transport are external inputs. The helper cannot verify a null or timelike condition without a metric.

## Local material models

- `thermal_coefficients` sets the emission to the first column of the transfer matrix times the [Planck specific intensity](include/physis/radiation/planck.hpp) at the local frequency and temperature. An unpolarized black body is then an equilibrium solution. The redshifted temperature is gT.
- `power_law_synchrotron` assumes isotropic relativistic electrons with differential number proportional to γ^(−p), p > 1, well within the frequency band set by the electron cutoffs. Supply the scalar emissivity and absorption coefficient at a reference frequency. They scale as ν^((1−p)/2) and ν^(−(p+4)/2). Local +Q is perpendicular to the projected field. The linear fractions of emission and absorption are (p+1)/(p+7/3) and (p+2)/(p+10/3). In a uniform slab this gives a thick-limit Q/I of −3/(6p+13), reversing the thin-limit EVPA by 90 degrees. See [the synchrotron polarization-flip analysis, equations 7–12](https://arxiv.org/html/2409.00171v1). The helper omits intrinsic circular emission and Faraday terms. These may be added separately.
- `cold_faraday_v` gives ρ_V = 2 C nₑ B_∥ (c/ν_local)² with C ≈ 2.63119247 × 10⁻¹³ in SI, nₑ in m⁻³ and B_∥ in tesla, positive toward the observer. It assumes a cold electron–ion plasma at frequencies well above the plasma and cyclotron frequencies. For a static one-parsec screen with 1 electron cm⁻³ and 1 μG this gives [the conventional rotation measure](https://academic.oup.com/mnras/article/502/2/2220/6102531) of about 0.812 rad m⁻². Relativistic particles and pairs require different coefficients.

## Formal solution and numerical limits

The solver requires a physical incident beam and emission, I ≥ √(Q²+U²+V²), and passive modes α_I ≥ |a|. It rejects gain. For isotropic absorption the solver rotates P about ρ and integrates the continuous source with the regular function (exp z − 1)/z. Pure dichroism without Faraday terms separates into I ± P_parallel with rates α_I ± |a|. This retains a transparent eigenmode even at high opacity.

When the polarized terms are coupled, the code uses the exponential of a five-dimensional augmented matrix. An auxiliary constant integrates the emissivity even if the four-dimensional transfer matrix is singular. Normalising the source column before [scaling and squaring](../../calx/numerics/linalg/include/calx/linalg/expm.hpp) avoids a dependence on arbitrary intensity units. The implementation checks for nonfinite results and unphysical polarization beyond floating-point tolerance.

Use segment midpoints and refine the path until all needed Stokes parameters converge. Strongly varying coefficients or projected axes require short segments. Very large combined Faraday and absorption depths can be ill-conditioned in double precision. A large phase may itself be unresolved in its input representation. Unresolved bandwidth, beam averaging and turbulent structure can depolarize a signal. This is a single-frequency, single-ray formal solution. Scattering between rays, plasma refraction, redshift evolution during a segment, radiative feedback and geodesic integration are outside its scope.

## Tests and current methods

[The checks](tests/check_polarized_transfer.cpp) cover an approaching slab at speed 0.6c, the static Schwarzschild shift at radius 6GM/c², affine rescaling, vacuum transport, Kirchhoff equilibrium, a transparent polarizer, self-absorption and the absolute cold-plasma rotation. They reuse [ipole's second source test in section 4.2](https://arxiv.org/abs/1712.03057) for the three polarized equations. Adding an independent scalar emissivity keeps the beam physical and leaves those three equations unchanged.

An independent integration with SciPy DOP853 tests mixed absorption, rotation, conversion and a varying redshift and basis angle. The constant segment agrees within 9 × 10⁻¹⁶ in the largest component error. With 64 midpoint segments on the varying path the error is about 7.4 × 10⁻⁶. Refining from 32 to 64 reduced it by a factor of 3.998.

```python
import numpy as np
from scipy.integrate import solve_ivp

def rhs(x,S):
    g = .73+.2*np.sin(1.1*x)
    angle = 2*(.4*np.cos(1.7*x)-.23*x)
    u,v = np.cos(angle),np.sin(angle)
    R = np.array([[u,-v,0],[v,u,0],[0,0,1]])
    j = np.array([.7,.23,-.08,.02])*g**.65*(1+.2*np.cos(2*x))
    alpha = np.array([.35,.11,.02,-.015])*g**2.2
    rot = R@np.array([.27,-.19,1.2+.1*x])*g**2
    P = S[1:]
    a = R@alpha[1:]
    di = g**3*j[0]-alpha[0]*S[0]-a@P
    dp = g**3*(R@j[1:])-alpha[0]*P-a*S[0]+np.cross(rot,P)
    return np.r_[di,dp]

for ode,L in [(lambda x,s: rhs(.83,s),1.7),(rhs,2.)]:
    answer = solve_ivp(ode,[0,L],[1.2,-.33,.17,.04],method='DOP853',
                       rtol=1e-13,atol=1e-15)
    print(answer.y[:,-1])
```

[The EHT polarized transport comparison](https://arxiv.org/abs/2303.12004) tests complete ray-tracing pipelines and highlights the need to align conventions and plasma models. [KPolaris](https://arxiv.org/abs/2609.26298) explores GPU acceleration for relativistic polarized imaging. The benchmarks above isolate the local transfer and observer-frame composition. They do not validate a complete image pipeline.
