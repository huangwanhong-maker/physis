# continuum

*Status: draft (2026-10-29), [decision 0012](../development/decisions/0012-fields-as-sections.md); kinematic waves and transport on graphs (2026-10-31), [decision 0016](../development/decisions/0016-kinematic-waves-master-equations-and-reaction-diffusion.md).* Balance laws of continuous media on cellulations, in conservation form. The first is heat conduction; then kinematic waves on networks of links, and the advection and diffusion of a scalar on a graph. The Navier–Stokes equations, geophysical fluid dynamics (rotating and stratified flow, shallow-water and primitive equations) and other waves are planned.

[Vlasov–Poisson dynamics](vlasov_poisson.md) includes collisionless plasmas and self-gravitating matter, with linear response and nonlinear phase-space checks.

## 1. Concepts

A balance law says that a conserved quantity $u$, an $n$-form, changes by the divergence of its flux $J$, an $(n-1)$-form, and by its sources: $\partial_tu+dJ=s$. A constitutive relation closes it, such as Fourier's law $J=-k\star dT$ with $u=\rho cT$. On a cellulation the state is the quantity on each top cell and the flux is a number on each facet. Each interior flux enters two cells with opposite signs, so the discrete law conserves exactly what the continuous one does.

The law, the time integrator and the field are separate:

- the law gives the fluxes and the rate;
- the integrator, calx's θ-method, advances the state;
- the result is published as committed versions of a cochain field (physis `fields`, `discretisation`).

The same form holds in one dimension on a network: a density $\rho$ per metre of link carried at a flow $q(\rho)$, $\partial_t\rho+\partial_xq(\rho)=0$ (Lighthill and Whitham 1955; Richards 1956). With a concave $q$, waves travel at $q'(\rho)$ and shocks at $[q]/[\rho]$; Godunov's flux between two cells is $\min(D(\rho_l),S(\rho_r))$, the demand of the cell behind and the supply of the cell ahead (Daganzo 1994; Lebacque 1996). At the nodes, entries admit what the first cell can take, exits take what their supply allows, and junctions share each outgoing link's supply among the demands sent to it by turning fractions, with or without first-in-first-out (Daganzo 1995; Tampère et al. 2011). On a graph whose vertices are cells, a scalar is exchanged across edges by diffusion through conductances and by upwinded advection, again in flux form, so that its content is conserved to rounding.

## 2. Contents

| Header | Content |
|---|---|
| `heat.hpp` | `Material` (conductivity, density, specific heat), `Boundary` (insulated, temperature, flux, exchange), `Budget`; `HeatConduction` on a box: the two-point flux with half-cells' conductances in series, the conductance Laplacian, `flux`, `rate`, `outflow`, `step` (a θ-step, then the energy updated by the fluxes), `steady`, `explicit_step_bound` (Gershgorin's), `quadratic` (½ Σ C T²) |
| `kinematic_waves.hpp` | `Flux` (Greenshields's and the triangular law: `q`, `dq`, `critical`, `capacity`, `demand`, `supply`, `max_speed`), `godunov_flux`, `riemann` (the entropy solution in closed form); `Link`, `KinematicNetwork` (entries, exits, junctions with turning fractions under non-FIFO or FIFO rules, scheduled laws; `start`, `step` with its `Budget`, `cfl`, `link_flows`, `content`) |
| `transport.hpp` | `GraphTransport`: volumes, edges, conductances, advective fluxes; `flux`, `rate`, `stable_step` (the explicit bound of positivity), `step` (Heun, strong-stability preserving), `content`, `matrix`, `steady` (dense, with its content) |
| `lattice_boltzmann.hpp` | `lattice_viscosity`, `lattice_relaxation`, `to_si_viscosity`; `LatticeBoltzmann`: D2Q9 with BGK collisions, Guo's force, bounce-back walls that may move and Brinkman's drag (`set_solid`, `set_drag`, `set_force`, `initialise`, `equilibrium`, `density`, `velocity`, `mass`, `momentum`, `step`) (decision 0030, proposed) |
| `adjoint_design.hpp` | `HeterogeneousWave`, a damped wave in a medium varying cell by cell (`stable_limit`, `apply`, `step`, `run`, `energy`); `Gradient`, `gradient`: a quadratic functional's gradient in every cell's coefficient, damping and source by one discrete adjoint sweep (decision 0030, proposed) |
| `shallow_water.hpp` | `ShallowBoundary`, `ShallowFriction`; `SaintVenant1D`: hydrostatic reconstruction and HLL, well balanced, wetting and drying (`set`, `level`, `velocity`, `volume`, `energy`, `stable_step`, `step`, `advance`); `DamBreak`, Ritter's and Stoker's solutions (`plateau_depth`, `plateau_velocity`, `shock_speed`, `front`, `at`); `shallow_wave_speed` (decision 0030, proposed) |
| [`shallow_water_2d.hpp`](shallow_water_2d.md) | `sheet::Basin` for two-dimensional flow across wet and dry terrain, barriers, Manning drag and passive tracer, with per-face water and mass budgets. |
| `barotropic.hpp` | `BarotropicVorticity`, the equivalent-barotropic vorticity equation on a periodic grid (`Parameters`, `frequency`, `group_velocity`, `perturb`, `energy`, `enstrophy`, `step`, `run`), with a nudging observer (`Nudging`, `regular_stations`, `nudging_decay_rate`) (decision 0030, proposed) |
| `stefan.hpp` | `PhaseChangeMaterial`; `NeumannSolution`, the one- and two-phase Stefan problem (`lambda`, `stefan_number`, `front`, `time_to_reach`, `quasi_steady_time`, `temperature`, `wall_flux`, `heat_through_wall`); `neumann_one_phase_lambda`; `EnthalpySlab`, the enthalpy method (`liquid_fraction`, `melted_depth`, `frozen_depth`, `step`, `run`, `run_until_depth`) (decision 0030, proposed) |
| `hyperbolic_heat.hpp` | `CattaneoMedium` (`wave_speed`, `critical_wavenumber`, `attenuation_length`, `front_decay`); `cattaneo_rates`; `CattaneoMode`, a mode exactly; `CattaneoSlab`, a staggered θ-method; `CattaneoCharacteristics`, the method of characteristics (decision 0030, proposed) |
| `layered_waves.hpp` | `Layer`; `interface_reflection`, `interface_transmission`; `Propagator2`, `layer_propagator`, `stack_propagator`; `Scattering`, `scattering`, `surface_velocity_per_traction`, `surface_amplification`; `End`, `eigen_function`, `eigenfrequencies`; `LayeredLattice` (`impulse_response`); `train_transform`, `sample_at`; `stretching_correlation`, `Stretch`, `stretching_estimate` (decision 0030, proposed) |
| `magnetohydrodynamics.hpp` | `vacuum_permeability`; `alfven_speed`, `sound_speed`, `MagnetosonicSpeeds`, `phase_speeds`; `alfven_segment`, `alfven_line`, `alfven_transit_time`; `magnetic_diffusivity`, `resistive_time`, `lundquist_number`, `SweetParker`, `sweet_parker`, `harris_delta_prime`, `spitzer_resistivity` (declared, unchecked); `rutherford_rate_coefficient`, `classical_width`, `classical_saturated_width`, `ModifiedRutherford`, `BootstrapWidths`, `bootstrap_widths`, `IslandEquilibrium`, `rutherford_equilibria`, `rutherford_time` (decision 0030, proposed) |
| `kuramoto_sivashinsky.hpp` | `KuramotoSivashinsky`, periodic, by ETDRK4 with Kassam and Trefethen's coefficients (`growth_rate`, `to_spectral`, `to_physical`, `step`, `advance`, `mean`, `energy`, `energy_rate`, `largest_lyapunov`) (decision 0030, proposed) |
| `nematic.hpp` | `elliptic_k` (the arithmetic–geometric mean); `freedericksz_field`, `freedericksz_voltage`, `midplane_tilt`, `switch_on_time`, `switch_off_time`; `FreederickszCell`, a director's tilt across a cell by RK4 (`stable_step`, `tilt`, `midplane`, `rate`, `step`, `run`, `energy`); `Defect`, `nematic_difference`, `winding`, `defect_field`, `interaction_energy`, `defect_forces`, `annihilation_time`, `frank_energy` (decision 0030, proposed) |

## 3. Checks

`tests/check_heat.cpp` (17 checks):

- **Exact states.** Two cells against their closed form. A linear profile, and a two-material profile with continuous flux, steady and exact to $10^{-13}$.
- **Budgets.** With a solve of tolerance $10^{-6}$, the budget closes to $10^{-17}$ of the stored energy. Each material's budget, with the heat through their interface, closes too. An insulated body conserves its energy.
- **Stability.** $\tfrac12\sum CT^2$ does not increase at θ ≥ ½. Gershgorin's step is stable, and the explicit scheme just above $2/\lambda_\text{max}$ is not.
- **Convergence** to the decaying sine mode: second order in space, second in time at θ = ½ and first at θ = 1.
- **As a field.** The temperature is a cochain field with committed versions.

`tests/check_kinematic_waves.cpp` (24 checks):

- **The Riemann problem.** Godunov's flux equals q of the Riemann solution at ξ = 0 for 40000 random pairs of both laws; Greenshields's shocks at $v(1-(\rho_l+\rho_r)/\rho_j)$, Lax's entropy condition, the fan's density of wave speed ξ, the triangular fan at $\rho_c$; the integral form $\int\rho\,d\xi=\Xi(\rho_l+\rho_r)+q(\rho_l)-q(\rho_r)$.
- **Convergence** on one link: order 1 in L1 at a shock (time-averaged, as a discrete shock's profile cycles), and $\Delta x\log(\ell/\Delta x)$ at a centred rarefaction (Harabetian 1988).
- **Networks.** A merge, a FIFO diverge and a choked exit: the budget closes to $10^{-14}$ of what passed, densities stay in $[0,\rho_j]$, and demand is refused once the queue reaches an entry. FIFO keeps turning fractions exactly; non-FIFO lets a free movement pass; merges share in proportion to demand; random junctions never exceed a supply or a demand.
- **Spillback** behind a bottleneck at the Rankine–Hugoniot speed (relative error $5\times10^{-5}$); a scheduled opening discharging the queue at the new capacity; a scheduled faster law tightening the CFL bound.

`tests/check_transport.cpp` (15 checks): content kept to rounding under any advection; a uniform state steady exactly under a circulation; the discrete heat kernel $e^{-2gt}I_n(2gt)$ reached at order 2 in time, with the variance $2gt$ exact; a pulse's mean moving at $u/V$; positivity at the explicit bound and its loss beyond; the maximum principle under a circulation; the steady state against the linear system and a long integration.

`tests/check_lattice_boltzmann.cpp` (18 checks): a shear wave's decay giving ν = (τ − ½)/3 at second order; plane Poiseuille flow between bounce-back walls, the parabola plus the slip g(16Λ − 3)/(24ν), none at Λ = 3/16; plane Couette flow exactly; Darcy's law u = F/(ρk) exactly under the implicit drag; Brinkman's channel at second order; mass kept to rounding among obstacles, and momentum rising by the total force each step; a lattice viscosity in SI.

`tests/check_adjoint_design.cpp` (8 checks): in a uniform medium the scheme is `waves.hpp`'s `Basin` step for step; the discrete energy constant undamped in a medium varying tenfold, and never rising damped; reciprocity between two points; the adjoint gradient in a cell's coefficient and damping against centred differences; ∂J/∂s exactly J of a unit source for a functional linear in η; a step beyond the stable limit refused.

`tests/check_shallow_water.cpp` (14 checks): a lake at rest over a bump and an island kept still to rounding; volume kept under friction over a bumpy bed; Stoker's solution meeting the momentum jump condition, its plateau within 0.5% and the L1 error falling at least as dx^0.8; Ritter's dry dam break, 4h_l/9 and 2c_l/3 at the dam; a closed basin's first mode of period 2L/√(gh); quadratic drag exactly; energy falling across a shock; a level boundary filling a channel.

`tests/check_barotropic.cpp` (16 checks): Rossby dispersion ω = Uk − Q_y k/(k² + l² + k_d²) on a grid and in one dimension, with the monograph's EC3 values; damping as e^{−rt}; a packet's energy carried east at the group velocity while its phase moves west; energy and enstrophy kept without damping; the nudging observer's error decaying at r + G with every point observed, and with stations every few points as the exact propagator of the alias blocks, in one and two dimensions.

`tests/check_stefan.cpp` (10 checks): the one-phase λ against its series to third order, and the time to carry the front against its own; two-phase melting meeting the Stefan condition and its energy balance; the enthalpy method keeping energy to rounding, reaching Neumann's front at first order in one-phase melting and agreeing with Neumann's front and wall heat in two-phase freezing.

`tests/check_hyperbolic_heat.cpp` (10 checks): the rates as roots of τs² + s + αk² = 0, the phase speed tending to v; the exact mode against the superposition of the two roots; the staggered θ-method at second order; Fourier's law recovered as τ → 0 at first order, with energy kept; characteristics at Courant number 1 leaving every node beyond the front exactly at its first temperature, the front's discrete law to rounding and within its bound of ΔT e^{−t/(2τ)}, and second order on a periodic mode.

`tests/check_layered_waves.cpp` (17 checks): R² + (Z_b/Z_a)T² = 1 at an interface; a five-layer crust's propagator of determinant 1 and its scattering keeping energy; Haskell's amplification of one layer over a half-space; a uniform string's eigenfrequencies; the lattice's one-step map against the propagator's eigenfrequencies, and its surface response against the propagator's; energy kept by the lattice; causality at the two-way time; the coda law under scaled speeds; the stretching method reading a 2% drop of speed on synthetic coda.

`tests/check_magnetohydrodynamics.cpp` (15 checks): μ₀ against CODATA 2018; the slow, Alfvén and fast branches against the eigenvalues of linearised ideal MHD, and their limits along and across the field; reflection at a density jump; the eigenfrequencies of a uniform and of a two-density line-tied line; the Harris sheet's Δ′ against the outer equation integrated; Sweet and Parker's flux balance; the classical Rutherford island, the bootstrap-driven island's threshold and saturated widths, and the lead time by quadrature against integration.

`tests/check_kuramoto_sivashinsky.cpp` (6 checks): linear growth at k² − k⁴; the mean kept; the energy balance; Galilean invariance; ETDRK4's order between 3 and 4.4; the largest Lyapunov exponent at L = 22 positive and between 0.03 and 0.06.

`tests/check_nematic.cpp` (17 checks): K(k) at 0 and 1/√2 in closed form and at 0.9 by Simpson's rule; the threshold V_c = π√(K/ε_a); a small tilt decaying below threshold, growing at 1/τ_on above it and decaying at 1/τ_off with no field (Jakeman and Raynes 1972); the steady midplane tilt against (2/π)K(sin θ_m) = E/E_c, and 2√(E/E_c − 1) near threshold; relaxation never raising the energy, and the tilted state below the planar one above threshold; windings ±1/2 around a defect and 0 around a neutral pair; a ±1/2 pair's Frank energy growing by (πK/2) ln(r₂/r₁); the forces as minus the gradient of the energy, summing to zero; an overdamped pair meeting after ζ(r₀² − a²)/(2πK).

## 4. Dependencies

`discretisation` (geometric complexes, boxes, cochain fields), `fields` (versions); calx `integrators` (the θ-method), `linalg` (sparse rows, conjugate gradients; dense solves for the steady state on a graph; general eigenvalues in `barotropic.hpp`), `solvers` (roots for Stoker's plateau, Neumann's λ, a layered medium's eigenfrequencies and Rutherford's equilibria), `optimisation` (the minimiser of `layered_waves.hpp`), `transforms` (the FFT of `barotropic.hpp` and `kuramoto_sivashinsky.hpp`), `random` (`barotropic.hpp`'s perturbations) and `quadrature` (Gauss–Kronrod in `magnetohydrodynamics.hpp`). In the checks, physis `dynamics`, calx `quadrature`, `expm` and `symmetric_eigen`.

## 5. References

- Fourier, J. (1822), *Théorie analytique de la chaleur*, Firmin Didot, Paris.
- Desbrun, M., Hirani, A. N., Leok, M. and Marsden, J. E. (2005), Discrete exterior calculus, arXiv:math/0508341.
- Eymard, R., Gallouët, T. and Herbin, R. (2000), Finite volume methods, in *Handbook of Numerical Analysis* VII, 713–1020 (the two-point flux and its convergence).
- Hairer, E. and Wanner, G. (1996), *Solving Ordinary Differential Equations II*, 2nd ed., Springer.
- Daganzo, C. F. (1994), The cell transmission model, *Transp. Res. B* 28, 269–287; (1995), part II: network traffic, *Transp. Res. B* 29, 79–93.
- Greenshields, B. D. (1935), A study of traffic capacity, *Proc. Highway Res. Board* 14, 448–477.
- Harabetian, E. (1988), Rarefactions and large time behavior for parabolic equations and monotone schemes, *Commun. Math. Phys.* 114, 527–536.
- Jin, W.-L. and Zhang, H. M. (2003), On the distribution schemes for determining flows through a merge, *Transp. Res. B* 37, 521–540.
- Lebacque, J.-P. (1996), The Godunov scheme and what it means for first order traffic flow models, *Proc. 13th Int. Symp. Transportation and Traffic Theory*, 647–677.
- LeVeque, R. J. (2002), *Finite Volume Methods for Hyperbolic Problems*, Cambridge University Press.
- Lighthill, M. J. and Whitham, G. B. (1955), On kinematic waves II: a theory of traffic flow on long crowded roads, *Proc. R. Soc. A* 229, 317–345.
- Newell, G. F. (1993), A simplified theory of kinematic waves in highway traffic, *Transp. Res. B* 27, 281–313.
- Richards, P. I. (1956), Shock waves on the highway, *Oper. Res.* 4, 42–51.
- Shu, C.-W. and Osher, S. (1988), Efficient implementation of essentially non-oscillatory shock-capturing schemes, *J. Comput. Phys.* 77, 439–471.
- Tampère, C. M. J., Corthout, R., Cattrysse, D. and Immers, L. H. (2011), A generic class of first order node models for dynamic macroscopic simulation of traffic flows, *Transp. Res. B* 45, 289–309.

## 6. Open Questions

1. **Cellulations other than boxes**, where the line between centroids is not along the conormal and the two-point flux is not consistent: a multipoint flux, or a circumcentric dual.
2. **Nonlinear laws** (a conductivity that depends on temperature; advection): a Newton iteration in the step.
3. **The coupling of laws across interfaces** (formalism Proposition 3.4), where a Robin condition joins two media's own laws.
4. **Queues at entries.** An entry refuses what its link cannot take and counts it; a point queue (a vertical store before the link) would keep it, at the cost of a state beyond the cells.
5. **Higher order and other fluxes** for kinematic waves: a MUSCL reconstruction, and fluxes that are not concave (crowds at very high density), where Godunov's flux is no longer min(demand, supply).
