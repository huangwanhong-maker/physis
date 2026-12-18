# electromagnetism: Electromagnetism

*Status: draft ([decision 0030](../development/decisions/0030-the-laws-beneath-every-family-of-physical-computing.md), proposed): the magnetisation; Maxwell's equations, potentials and gauges, radiation and fields in media remain planned.* The plan, on complexes by discrete exterior calculus, is in [architecture §2](../docs/architecture.md).

[Time-domain Maxwell fields](maxwell.md) use oriented cell complexes, including nonuniform boxes, conducting walls and passive materials. Examples cover wave propagation, cavity modes and conservation checks.

## 1. Purpose

Electromagnetic fields and the matter that carries them. The module begins with the magnetisation, the first thing asked of it: the dynamics of a single-domain magnet, of chains of exchange-coupled spins and their spin waves, and of rigid magnetic textures, for the magnetic family of physical computing and for any science that needs a magnet's motion. A magnetisation's dynamics needs neither Maxwell's equations nor potentials in the macrospin limit, so these remain planned.

## 2. Concepts

- **The macrospin.** A single-domain magnet of volume V and saturation magnetisation M_s is a unit vector m with energy E = V[−K(m·u)² + (μ₀M_s²/2) Σ_i N_i m_i² − M_s m·B_a]: uniaxial anisotropy K along u, diagonal demagnetising factors N_i and an applied field B_a. Its effective field is B_eff = −(1/(M_s V)) ∂E/∂m.
- **The Landau–Lifshitz–Gilbert equation** (Gilbert 2004) with Slonczewski's spin-transfer torque (Slonczewski 1996), both torques written as fields, is ṁ = −γ m × B + α m × ṁ − γ a m × (m × p) − γ b m × p, with a the damping-like and b the field-like torque towards the polariser p. Solved for ṁ it is a rotation ṁ = Ω × m. Brown's thermal field (Brown 1963) is a Gaussian white field of variance 2αk_BT/(γM_sVΔt) per component and step, in Stratonovich's sense.
- **Heun's method by rotations.** A predictor rotates m by Ω₁Δt, a corrector by (Ω₁ + Ω₂)Δt/2, each by Rodrigues's formula, so that |m| = 1 is kept to rounding whatever the step. The deterministic error is second order in Δt, and the stochastic scheme converges weakly at order one to Stratonovich's solution (García-Palacios and Lázaro 1998).
- **Closed forms** the checks hold it to: Larmor's precession; Kittel's frequency of an ellipsoid (Kittel 1948); the damped relaxation tan(θ/2) = tan(θ₀/2) e^{−αγBt/(1+α²)}; the energy balance dE/dt = −αγM_sV|m × B_eff|²/(1 + α²); the astroid of Stoner and Wohlfarth (1948); the threshold a_c = α(B_K + B_a,∥) and time of switching by spin-transfer torque (Sun 2000); and Néel–Brown relaxation, where x = cos θ diffuses with D(x) = (1 − x²)/(2τ_N) in the potential −σx², its mean first-passage time exact by quadrature and tending to Brown's asymptote τ_N √π e^σ/(2σ^{3/2}).
- **Chains.** N cells of size a coupled by exchange of stiffness A have the exchange field (2A/(M_s a²))(m_{i−1} + m_{i+1} − 2m_i), the discrete form of (2A/M_s)∇²m (Aharoni 2000). A spin wave of wavenumber k has ω₀(k) = γ[B₀ + B_K + (4A/(M_s a²))(1 − cos ka)], tending to Herring and Kittel's γ(B₀ + B_K + (2A/M_s)k²) as ka → 0 (Herring and Kittel 1951). *Caveat.* The chain is stiff: Heun's method amplifies an undamped oscillation by (ωΔt)⁴/8 a step, so the step must resolve the fastest mode, at ka = π. With damping, a drive at ω excites the complex k that solves ω(1 + iα) = ω₀(k), and amplitudes decay over 1/|Im k|.
- **Thiele's equation** (Thiele 1973). A texture that keeps its shape moves with αDv + G ẑ × v = F, G = 4πQM_s t_f/γ the gyrocoupling of a texture of topological charge Q in a film of thickness t_f and D its dissipative dyadic, so that it is deflected from F by the Hall angle tan θ = −G/(αD). The profile of Belavin and Polyakov (1975) has D = 4πM_s t_f/γ.

## 3. Content

| Header | Content |
|---|---|
| `magnetisation.hpp` | namespace `si` (`vacuum_permeability`, `electron_gyromagnetic_ratio`, `bohr_magneton`, `reduced_planck`); `Vec3`, `dot`, `cross`, `norm`, `normalised`, `rotate`; `Macrospin` (`anisotropy_constant`, `barrier`, `thermal_field_deviation`), `effective_field`, `energy`, `angular_velocity`, `derivative`, `step` (Heun by rotations); `larmor_frequency`, `kittel_frequency`, `damped_polar_angle`, `stoner_wohlfarth_switching_field`, `stt_critical_field`, `stt_switching_time`; `neel_time`, `brown_escape_time`, `axial_first_passage_time`, `axial_mean`; `SpinChain`, `effective_fields`, `chain_energy`, `chain_dispersion`, `chain_max_frequency`, `chain_stable_step`, `exchange_dispersion`, `chain_group_velocity`, `chain_wavenumber`, `chain_decay_length`; `thiele_velocity`, `hall_angle`, `axisymmetric_charge`, `axisymmetric_dissipation`, `gyrocoupling`, `ThieleTexture` |

## 4. Checks

`tests/check_magnetisation.cpp` (27): |m| = 1 to rounding over 2·10⁵ steps with damping, spin-transfer torque and a thermal field; Larmor's precession as an exact rotation; Kittel's frequency of a thin film; the damped relaxation of the polar angle; the energy's fall equal to the integrated dissipation, the discrepancy falling at second order; the astroid of Stoner and Wohlfarth at 30° and 45° found by bisection on the dynamics; switching by spin-transfer torque on either side of a_c and its time at 2a_c; the exact Néel–Brown first-passage time tending to Brown's asymptote, its biased forms against free rotational diffusion and Langevin's function, and stochastic LLG's mean first-passage time within three standard errors; a ring's spin waves on the discrete dispersion and its Herring–Kittel limit; the decay length of a driven, damped chain; Belavin and Polyakov's profile with Q = −1 and D = 4π, and a texture moved by RK4 at Thiele's velocity and Hall angle.

## 5. Dependencies

physis `units` (the SI constants); calx `quadrature` (Gauss–Kronrod: the Néel–Brown first-passage times and equilibrium means, and the integrals of an axisymmetric texture) and `random` (the thermal field's keyed streams). The plan's dependencies on `geometry`, `discretisation` and `gauge` (architecture §2) come with Maxwell's equations.

## 6. References

- Gilbert, T. L. (2004), A phenomenological theory of damping in ferromagnetic materials, *IEEE Trans. Magn.* 40, 3443–3449.
- Slonczewski, J. C. (1996), Current-driven excitation of magnetic multilayers, *J. Magn. Magn. Mater.* 159, L1–L7.
- Brown, W. F. (1963), Thermal fluctuations of a single-domain particle, *Phys. Rev.* 130, 1677–1686.
- García-Palacios, J. L. and Lázaro, F. J. (1998), Langevin-dynamics study of the dynamical properties of small magnetic particles, *Phys. Rev. B* 58, 14937–14958.
- Kittel, C. (1948), On the theory of ferromagnetic resonance absorption, *Phys. Rev.* 73, 155–161.
- Stoner, E. C. and Wohlfarth, E. P. (1948), A mechanism of magnetic hysteresis in heterogeneous alloys, *Phil. Trans. R. Soc. A* 240, 599–642.
- Sun, J. Z. (2000), Spin-current interaction with a monodomain magnetic body: a model study, *Phys. Rev. B* 62, 570–578.
- Aharoni, A. (2000), *Introduction to the Theory of Ferromagnetism*, 2nd ed., Oxford University Press.
- Herring, C. and Kittel, C. (1951), On the theory of spin waves in ferromagnetic media, *Phys. Rev.* 81, 869–880.
- Thiele, A. A. (1973), Steady-state motion of magnetic domains, *Phys. Rev. Lett.* 30, 230–233.
- Belavin, A. A. and Polyakov, A. M. (1975), Metastable states of two-dimensional isotropic ferromagnets, *JETP Lett.* 22, 245–248.
- Kalinikos, B. A. and Slavin, A. N. (1986), Theory of dipole-exchange spin wave spectrum for ferromagnetic films with mixed exchange boundary conditions, *J. Phys. C* 19, 7013–7033.

## 7. Open Questions

1. **Dipolar coupling.** Demagnetisation is local, a diagonal tensor per cell, so dipolar coupling along a chain and the dipolar part of a film's spin-wave dispersion (Kalinikos and Slavin 1986) are left out.
2. **Maxwell's equations,** potentials and gauges, radiation and fields in media, on complexes by discrete exterior calculus, remain planned; no family of physical computing has yet asked for a general solver (decision 0030, §3).
3. **μ₀ is defined twice,** as `si::vacuum_permeability` here and as `vacuum_permeability` in `continuum/magnetohydrodynamics.hpp`; neither is in `units`, where it belongs.
