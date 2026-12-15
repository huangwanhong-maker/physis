# 0031. Cold Matter and Stars in Equilibrium

- **Status:** Proposed (2026-12-15).
- **Date:** 2026-12-15
- **Decided by:** the infrastructure's astronomy domain, which begins astrophysics with what is left of stars: white dwarfs and neutron stars (its ADR 0251, proposed). The user asked what astrophysics could be done on a machine of limited disk and computing, and then to "proceed in an good order"; Claude proposed the compact objects first. The laws of degenerate matter and of self-gravitating equilibrium name no star, so Claude wrote them here.

## 1. Context

physis planned `thermodynamics` ("equations of state") and `gravitation` ("general relativity: metrics, post-Newtonian dynamics") with no content. `spacetime` held exact solutions, Schwarzschild's among them, but nothing built a star. A white dwarf needs the degenerate Fermi gas at any degree of relativity. A neutron star needs a cold equation of state and the equations of Tolman, Oppenheimer and Volkoff. Both need the heaviest member of a family of stars.

## 2. Decision

- **`thermodynamics`, begun:**
  - `fermi.hpp`: the completely degenerate ideal Fermi gas, closed forms with binomial series below x = 1/2 where the closed forms cancel;
  - `barotropes.hpp`: cold barotropes written in the enthalpy H = (ε + P)/(ρc²) − 1, so that dP = ρc² dH, as a concept, with:
    - polytropes;
    - piecewise polytropes with ε continuous (Read et al. 2009);
    - degenerate matter;
    - incompressible matter.
  - The speed of sound of polytropes and piecewise polytropes, (c_s/c)² = ΓP/(ε + P). On a piece d ln c_s²/d ln ρ = Γ − 1 − c_s²/c², so its greatest value over densities lies at an end of a piece.
- **`gravitation`, begun:**
  - `lane_emden.hpp`, the Lane–Emden equation integrated in θ, the centre made analytic by y = ξ², z = w^{2/3};
  - `equilibrium.hpp`, spherical equilibria of any barotrope, Newtonian or by Tolman, Oppenheimer and Volkoff. They are integrated in H from its central value to 0 after Lindblom (1992), so that the surface ends a fixed interval, with the state r², μ^{2/3}, μ₀^{2/3} analytic at the centre and a stop at every break of the law. Also the heaviest star by calx's Brent maximiser on ln H_c, and the star of a given mass.
- **Constants.** The masses of the electron, proton and neutron and the atomic mass constant are CODATA 2018's (Tiesinga et al. 2021), in `thermodynamics::codata2018`, until `units` carries versioned constants. G and c are `spacetime`'s.
- **What stays out.** Particular substances and published fits: μ_e of carbon, the SLy crust and Read et al.'s 34 fits are the astronomy domain's.

## 3. Alternatives Considered

- **Integrating in r with a search for the surface.** Rejected: the surface, where P = 0, would be found by an event, and a law with breaks would need events at each. In H both are ends of fixed intervals (Lindblom 1992).
- **The equilibria in `spacetime`.** Rejected: `spacetime` holds solutions of Einstein's equations given in closed form. A star built from matter is gravitation's, as the README planned.
- **The degenerate gas in `statistical_mechanics`.** Rejected for now: the module holds master equations and their entropy. The gas at zero temperature is an equation of state. The partially degenerate gas, when written, may place the Fermi–Dirac integrals there.
- **A tabulated equation of state first.** Deferred: piecewise polytropes reproduce Read et al.'s published stars to 10⁻³ with four numbers and no table.

## 4. Consequences

- **Four check programs, 94 checks:** `check_physis_fermi` (12), `check_physis_barotropes` (39), `check_physis_lane_emden` (16) and `check_physis_equilibrium` (27). Their references are mpmath quadrature and integration at 30 to 40 digits, Schwarzschild's interior solution, Buchdahl's bound, Font et al.'s test star, and the Lane–Emden solution against the equilibria.
- **What was found while building:**
  - a step of the integrator taken over the whole interval before the first sample reached r < 2Gm/c² inside a trial stage, so the first step is now small and such stages are rejected;
  - the closed forms of the Fermi gas lose four digits below x ≈ 10⁻², hence the series;
  - where rounded constants make the pressure fall across a break, H falls with it, and the short interval of H that both pieces reach is read on the upper piece (stated in `barotropes.hpp`).
- **Open:** radial stability by pulsation; rotation, tidal deformability and the moment of inertia; finite temperature; Coulomb corrections; the place of the particle masses.
