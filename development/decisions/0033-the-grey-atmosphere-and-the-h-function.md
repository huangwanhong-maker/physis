# 0033. The Grey Atmosphere and the H-Function

- **Status:** Proposed (2026-12-15).
- **Date:** 2026-12-15
- **Decided by:** the infrastructure's astronomy domain, whose third step in astrophysics is the surface of a star and the darkening of its limb, which its search for transiting planets presumes (its ADR 0251, proposed). The user asked to "proceed in an good order" through the astrophysics Claude had proposed. Radiative transfer in a grey medium names no star, so Claude wrote it here, beginning `radiation`.

## 1. Context

`radiation` was planned and empty. The astronomy domain's transits use a quadratic law of limb darkening with coefficients presumed from tables, with no model of a star's surface beneath them. The grey atmosphere is the one model of a stellar surface solved exactly, and its solution rests on Chandrasekhar's H-function, which also serves scattering in planetary atmospheres and neutron transport.

## 2. Decision

- **`radiation/h_function.hpp`.** H(μ) for isotropic scattering at any single-scattering albedo 0 < ϖ₀ ≤ 1, and its moments.
  - Computed from the explicit integral ln H(μ) = −(μ/π)∫₀^∞ ln T(x) dx/(1 + μ²x²) by calx's adaptive Gauss–Kronrod quadrature.
  - On [0, 1] the variable is x = t², which turns the logarithmic end at ϖ₀ = 1 into t ln t; on [1, ∞) it is x = 1/u.
  - 1 − arctan(x)/x is summed as its series below x = 1/2, so nothing cancels.
- **`radiation/black_body.hpp`.** σ = 2π⁵k⁴/(15h³c²) from the SI's defining constants.
- **`radiation/milne.hpp`.** Milne's problem: T⁴(τ) = ¾T_eff⁴(τ + q(τ)).
  - The emergent intensity (√3/4π)σT_eff⁴H(μ).
  - Hopf's constant q(∞) = α₂/α₁.
  - Hopf's function q(τ) = q(∞) − (1/(2√3))∫₀¹ e^{−τ/μ} R(μ) dμ, with R(μ) = 1/(H(μ)[(1 − (μ/2)ln((1 + μ)/(1 − μ)))² + (πμ/2)²]). On [9/10, 1] it is integrated in μ = 1 − e^{−s}, where R is smooth.
  - Eddington's approximation.
  - The quadratic law of limb darkening that fits H(μ)/H(1) by least squares over the disc's area, in closed form in α₁, α₂, α₃ and H(1).
- **Tolerances.** calx's estimate |K15 − G7| is the seven-point rule's, while the value is the fifteen-point rule's. Asked for 10⁻¹² relative, the values agree with mpmath to about 10⁻¹⁴, at a seventh of the cost of asking for 10⁻¹⁴. The tolerances are named once in `h_function.hpp`.
- **What stays out:** particular stars and their effective temperatures, which are the astronomy domain's; transfer at each frequency and opacities, left open.

## 3. Alternatives Considered

- **Iterating the integral equation by Nyström's method.** Rejected as the method, kept as the check. H − 1 = O(μ ln μ) near 0, and the kernel 1/(μ + μ′) is nearly singular there, so fixed nodes converge slowly. calx also has no Gauss–Legendre rule to build them on. The explicit integral gives each value on its own, to rounding; the integral equation is then a check that the construction does not use.
- **Hopf's function by Λ-iteration.** Rejected: it needs the exponential integrals, which calx does not hold, and it converges slowly in the deep layers. The integral over H gives q at once.
- **Taking the form of q(τ) from memory.** The form first remembered had the constant √3/2 and gave q(0) = 0.311 instead of 1/√3. Before any code was written, the constant 1/(2√3) was found and the form verified twice in Python:
  - by the light it sends out of the surface, equal to the exact emergent intensity at every μ to 10⁻¹²;
  - by the Λ equation, solved independently, to the accuracy of its grid.

  The checks keep the first of these. A search did not confirm the form's source, nor the attribution of the integral for q(∞) to Placzek (only that Placzek and Seidel 1947 is a Wiener–Hopf treatment of Milne's problem); both are said to be unverified.

## 4. Consequences

- **`check_physis_h_function`, 15 checks:**
  - H against mpmath at 45 (μ, ϖ₀) to 1.4 × 10⁻¹⁴, and against its integral equation;
  - the moments' identities;
  - the weak limit; the behaviour at 0.
- **`check_physis_milne`, 26 checks:**
  - σ;
  - Hopf's constant against Placzek's integral to 1.3 × 10⁻¹⁵;
  - q(0) = 1/√3; the emergent-light identity at five μ, and once from q(τ) itself; q against mpmath;
  - the surface temperatures; the flux leaving the surface; the limb and its quadratic law.

  It runs in about 6 s.
- **What the model says.** The grey surface is at 0.8112 T_eff, cooler than Eddington's 0.8409 T_eff, and deeper than τ = 0.3305, where q = 2/3, it is hotter, since q(∞) = 0.7104 > 2/3. The limb falls to 0.3439 of the centre, against Eddington's 0.4. The best quadratic law over the disc is u₁ = 0.59969, u₂ = 0.03420: nearly Eddington's linear 3/5. It misses the limb's steep last fall, 0.366 against 0.344 at μ = 0.
- **What was found while building:**
  - the remembered constant of q(τ) was wrong (above);
  - the first tolerances, 10⁻¹³ to 10⁻¹⁴, made a check of Hopf's function take a minute for no accuracy gained.
- **Open:**
  - transfer at each frequency and opacities;
  - non-grey atmospheres;
  - anisotropic and polarised scattering;
  - the exponential integrals and a Gauss–Legendre rule in calx, if a module needs them.
