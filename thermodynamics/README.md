# thermodynamics: Cold Matter and Its Equations of State

*Status: draft (2026-12-15): the completely degenerate Fermi gas, and cold barotropes (polytropes, piecewise polytropes, degenerate matter, incompressible matter) with their speed of sound ([decision 0031](../development/decisions/0031-cold-matter-and-stars-in-equilibrium.md), proposed).* Equilibrium thermodynamics at finite temperature, phase changes, and the equations of state of seawater and moist air (the common base the README names) are planned.

## 1. Purpose

The laws by which matter's pressure follows from its density, stated so that a domain names only its substance: which particles a white dwarf or a neutron star is made of, and the fitted constants of a published equation of state, belong to the astronomy domain; how a gas of fermions presses at any degree of relativity, and how a law P(ρ) is written so that a star can be built on it, belong here.

## 2. Concepts

- **The degenerate Fermi gas.** Fermions of mass m and degeneracy g filling every state below the Fermi momentum p_F at zero temperature. With x = p_F/(mc), n, P and ε are closed forms in x (Chandrasekhar 1939, ch. X; Shapiro and Teukolsky 1983, ch. 2). Below x = 1/2, where the closed forms lose digits to cancellation, the integrals are summed from their binomial series instead. As x → 0 the gas is a polytrope of index 3/2; as x → ∞, of index 3.
- **The enthalpy as the variable.** A cold barotrope is written in H = (ε + P)/(ρc²) − 1, the specific enthalpy less one. At zero temperature the first law gives dP = ρc² dH. H is the Newtonian specific enthalpy and ln(1 + H) the relativistic one (Lindblom 1992, §2). It vanishes with P at a star's surface. A barotrope is any type giving P, ρ and ε as functions of H, with the values of H where its law changes form (`concept Barotrope`).
- **Polytropes and piecewise polytropes.** P = Kρ^Γ with ε = ρc² + P/(Γ − 1), the relativistic polytrope (Tooper 1965). Polytropes on intervals of density have ε made continuous by a constant a_i on each piece (Read et al. 2009, eqs. 5–8). Where published constants are rounded, the pressure need not join exactly; `pressure_jump` says by how much it does not.
- **The speed of sound.** (c_s/c)² = dP/dε = ρ dH/((1 + H) dρ), which is ΓP/(ε + P) on a polytropic piece (Read et al. 2009, eq. 10). On a piece, d ln c_s²/d ln ρ = Γ − 1 − c_s²/c². So c_s² moves monotonically toward Γ − 1, and its greatest value over an interval of density lies at an end of a piece (derived in `barotropes.hpp`).
- **Degenerate matter.** Ions at rest carry the rest mass, μ_e atomic mass units per electron, and the electrons are a degenerate Fermi gas, without Coulomb corrections. Its enthalpy is the electrons' chemical potential per unit of rest energy, so x is a closed form of H.

## 3. Content

| Header | Content |
|---|---|
| `fermi.hpp` | `codata2018` (the masses of the electron, proton and neutron, and the atomic mass constant), `reduced_planck`; `FermiGas` (`compton_wavelength`, `energy_scale`); `number_density`, `fermi_parameter`, `pressure`, `kinetic_energy_density`, `energy_density`, `kinetic_chemical_potential`, `chemical_potential`, `nonrelativistic_constant`, `ultrarelativistic_constant` |
| `barotropes.hpp` | `concept Barotrope`; `Polytrope` (`index`, `enthalpy_at_density`, `sound_speed_squared`); `join_density`; `PiecewisePolytrope` (`Piece`, `a`, `pressure_jump`, `piece_at_density`, `piece_at_enthalpy`, `enthalpy_at_density`, `piece_sound_speed_squared`, `sound_speed_squared`, `greatest_sound_speed_squared`); `DegenerateMatter` (`ratio`, `fermi_parameter_at`, `enthalpy_at_fermi_parameter`, `enthalpy_at_density`, `nonrelativistic_limit`, `ultrarelativistic_constant`); `Incompressible` |

## 4. Checks

`tests/check_fermi.cpp` (12 checks):
- the pressure and kinetic-energy integrals at thirteen Fermi parameters from 10⁻⁴ to 10⁴, against mpmath's quadrature at 40 digits (`tests/make_fixtures.py`, `tests/fixtures/fermi-reference.txt`), to 10⁻¹³;
- the electron's Compton wavelength against CODATA 2018;
- ε + P = nμ and dε/dn = μ;
- both polytropic limits, with their departures falling as x² and 1/x².

`tests/check_barotropes.cpp` (39 checks), for every kind:
- the definition of H and the first law, dP/dH = ρc²;
- H(ρ(H)) = H;
- the speed of sound against dP/dε by differences.

And what is each kind's own:
- a piecewise polytrope's ε continuous and its a_i equal to Read et al.'s eq. 7 written out;
- the law of c_s² on each piece, and its greatest value against a scan of 200 000 densities;
- degenerate matter tending to its two polytropes;
- refusals.

## 5. Dependencies

`units`; calx is not needed. Used by `gravitation` (equilibrium.hpp).

## 6. References

- Chandrasekhar, S. (1939). *An Introduction to the Study of Stellar Structure*, ch. X. University of Chicago Press.
- Lindblom, L. (1992). Determining the nuclear equation of state from neutron-star masses and radii. *ApJ* 398, 569.
- Read, J. S., Lackey, B. D., Owen, B. J. and Friedman, J. L. (2009). Constraints on a phenomenologically parametrized neutron-star equation of state. *Phys. Rev. D* 79, 124032.
- Shapiro, S. L. and Teukolsky, S. A. (1983). *Black Holes, White Dwarfs and Neutron Stars*, ch. 2–3. Wiley.
- Tiesinga, E. et al. (2021). CODATA recommended values of the fundamental physical constants: 2018. *Rev. Mod. Phys.* 93, 025010.
- Tooper, R. F. (1965). Adiabatic fluid spheres in general relativity. *ApJ* 142, 1541.

## 7. Open Questions

- Where the particle masses should live once `units` carries versioned constants.
- Finite temperature: the partially degenerate gas (Fermi–Dirac integrals), which white dwarfs' cooling and the envelopes of stars need.
- Coulomb and lattice corrections to degenerate matter (Salpeter 1961), and tabulated equations of state read and interpolated thermodynamically consistently.
