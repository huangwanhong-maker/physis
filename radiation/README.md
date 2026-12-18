# radiation: Radiative Transfer

*Status: draft (2026-12-15): Chandrasekhar's H-function for isotropic scattering at any albedo, the black body's total emission, and Milne's problem, the grey atmosphere in radiative equilibrium, solved exactly ([decision 0033](../development/decisions/0033-the-grey-atmosphere-and-the-h-function.md), proposed).*

[Polarized transfer](polarized_transfer.md) propagates the four Stokes components through moving media along a supplied ray. It includes absorption, emission, rotation, conversion and frequency shifts. [Geodesic transfer](geodesic_transfer.md) constructs these segments from the observer frame, curved spacetime and moving fluid. Scattering between rays and opacity tables remain open.

## 1. Purpose

How light passes through matter that absorbs, emits and scatters it: stated for any medium, so that a domain names only its medium. That a star's atmosphere is grey, or the Sun's effective temperature, belongs to the astronomy domain; the grey atmosphere's temperatures and the light it lets out at each angle belong here.

## 2. Concepts

- **The H-function.** In a semi-infinite plane-parallel medium scattering isotropically with single-scattering albedo ϖ₀, the reflected and emergent light are written with one function H(μ) of the direction cosine (Chandrasekhar 1960). It is computed here from its explicit integral, ln H(μ) = −(μ/π) ∫₀^∞ ln(1 − ϖ₀ arctan(x)/x) dx/(1 + μ²x²), by adaptive quadrature. The integral equation H solves is not used to compute it, so the checks can hold H to it.
- **Milne's problem.** A grey atmosphere in radiative equilibrium carries the same flux σT_eff⁴ at every depth. Its temperature is T⁴(τ) = ¾T_eff⁴(τ + q(τ)), with Hopf's function q (Hopf 1934). Its exact solution gives four results:
  - the emergent intensity, (√3/4π)σT_eff⁴H(μ), which darkens the limb as H(μ)/H(1);
  - q(0) = 1/√3, so the surface is at 0.8112 T_eff;
  - Hopf's constant, q(∞) = α₂/α₁ = 0.7104460896;
  - q(τ) at every depth by an integral over H.
- **Approximations held to it.** Eddington's approximation (q = 2/3, a limb of (2 + 3μ)/5). A quadratic law of limb darkening fitted by least squares over the disc's area, whose normal equations close on the moments of H.

## 3. Content

| Header | Content |
|---|---|
| `h_function.hpp` | `h_function(μ, ϖ₀)`, `h_moment(n, ϖ₀)` |
| `black_body.hpp` | `stefan_boltzmann` (σ from the SI's defining constants), `black_body_intensity(T)` |
| `milne.hpp` | `hopf_constant`, `hopf_function(τ)`; `grey_temperature`, `eddington_temperature`; `grey_emergent_intensity`; `grey_limb_darkening`, `eddington_limb_darkening`; `QuadraticLimbLaw`, `grey_quadratic_limb_law` |

## 4. Checks

`tests/check_h_function.cpp` (15 checks):
- H at 45 pairs (μ, ϖ₀), 10⁻³ ≤ μ ≤ 10 and 0.1 ≤ ϖ₀ ≤ 1, against mpmath's tanh-sinh quadrature at 25 digits (`tests/make_fixtures.py`), to 1.4 × 10⁻¹⁴;
- H against the integral equation it solves, at fifteen (μ, ϖ₀);
- the moments: α₀ = (2/ϖ₀)(1 − √(1 − ϖ₀)); α₁ = 2/√3 in conservative scattering; α₁ to α₃ against mpmath;
- the weak limit, H − 1 = (ϖ₀/2)μ ln((1 + μ)/μ) to first order;
- H(0) = 1 and its approach; H rising; refusals.

`tests/check_milne.cpp` (26 checks):
- σ against CODATA 2018;
- Hopf's constant α₂/α₁ against an integral that does not use H (attributed to Placzek), to 1.3 × 10⁻¹⁵;
- Hopf's function: q(0) = 1/√3; q(τ) against mpmath at seven depths; q rising to q(∞);
- the light that the temperatures send out of the surface equals the emergent intensity of the exact solution at every μ. This holds through an identity over the integral's weight, and once directly from q(τ) itself. It confirms the form of q(τ), whose source was not checked;
- the surface temperatures, grey and Eddington's; the flux leaving the surface;
- the limb, the quadratic law against mpmath, and its residual orthogonal to its basis by quadrature apart from its closed form; refusals.

## 5. Dependencies

`units` (the SI's defining constants, for σ); calx's quadrature. The architecture's `geometry` and `thermodynamics` are not yet used: they will be when opacities and transfer at each frequency come.

## 6. References

- BIPM (2019). *The International System of Units*, 9th ed.
- Chandrasekhar, S. (1960). *Radiative Transfer*. Dover (Oxford 1950).
- Hopf, E. (1934). *Mathematical Problems of Radiative Equilibrium*. Cambridge Tracts in Mathematics and Mathematical Physics 31.
- Placzek, G. and Seidel, W. (1947). Milne's problem in transport theory. *Phys. Rev.* 72, 550.
- Rybicki, G. B. and Lightman, A. P. (1979). *Radiative Processes in Astrophysics*. Wiley.

## 7. Open Questions

- The attributions of the integral for Hopf's constant (to Placzek) and of the form of q(τ) were not checked against their sources; both are held by computation instead.
- Transfer at each frequency: the Planck function, opacities as inputs, and the non-grey atmosphere, which a band's limb darkening needs.
- Anisotropic scattering (H-functions of other characteristic functions) and Rayleigh scattering with polarisation.
