# mechanics: Classical Mechanics

*Status: draft (2026-10-29): the two-body problem (decision 0009); discrete mechanics and rigid bodies ([decision 0013](../development/decisions/0013-discrete-mechanics-and-the-law-of-a-field-known-in-part.md), [theory](../docs/theory/discrete-mechanics.md)); flight in space (2026-12-17): transfers, encounters, relative motion, first orbits, low thrust, the restricted problem of three bodies, perturbations, regularisation and entry ([decision 0034](../development/decisions/0034-the-mechanics-of-flight-in-space.md), proposed).* Constrained discrete Lagrangians are planned (README §2); several bodies are `gravitation`'s.

## 1. Purpose

The motion of bodies under forces, stated so that a domain names only its bodies and its constants: the Earth's GM and its orbits belong to the navigation bridge and to astronomy, the conic a body follows about any centre of attraction to physis.

## 2. Concepts

- **Motion from a discrete action.** A system is its Lagrangian, written once over its number type. Its motion is the stationary path of a discrete action $\sum_k L_d(q_k, q_{k+1})$, by the midpoint or the trapezoidal rule, stepped by the discrete Euler–Lagrange equations with the exact Jacobian of calx's jets. The map is symplectic, and every symmetry's momentum is conserved exactly (discrete Noether). Forces not from a potential enter by the discrete Lagrange–d'Alembert principle, and coupling is a term of the action ([theory §1–3](../docs/theory/discrete-mechanics.md)).
- **The path integral is the same action.** Its time imaginary, the discrete action of a closed path is `field_theory`'s lattice action on the cycle of the time steps, and the lattice's $\langle x^2\rangle$ tends to the quantum oscillator's ([theory §5](../docs/theory/discrete-mechanics.md)).
- **Rigid bodies.** Mass properties are composed from parts by Steiner's theorem. Motion on $\mathbb R^3 \times SO(3)$ is by the Lie group variational integrator, its rotation solved in Cayley's parameter. The free body keeps its energy exactly (Moser and Veselov's discrete top), and a wrench comes from a potential $U(x, R)$ by jets ([theory §4](../docs/theory/discrete-mechanics.md)).
- **The two-body problem.** A point moving about a centre of attraction μ/r² follows a conic, fixed by six classical elements: the semi-latus rectum p, the eccentricity e, the inclination i, the right ascension of the ascending node Ω, the argument of periapsis ω and the true anomaly ν. The elements of a state follow from its angular momentum, its node and its eccentricity vector; where an angle is undefined (a circular orbit has no periapsis, an equatorial one no node) the element taken in its place is named (Vallado 2013, Algorithms 9–10).
- **Kepler's equation** E − e sin E = M on an ellipse and e sinh H − H = M on a hyperbola, solved by Halley's and Newton's steps from Danby's start; a parabola's by Barker's equation in closed form.
- **Propagation by universal variables.** A state is carried over a time on any conic by the universal anomaly χ, the Stumpff functions c₂ and c₃ and the Lagrange coefficients (Vallado 2013, Algorithm 8; Battin 1999, §4.5): one method for ellipses, parabolas and hyperbolas, with no singularity at e = 1.
- **The derivative of a flow.** Targeting, stability and the covariance of an orbit all rest on Φ = ∂x(t)/∂x₀. Kepler's is in closed form on every conic, through the universal anomaly's implicit equation; any other field's is `dynamics`'s `transition`.
- **Lambert's problem** joins two places in a given time, by Izzo's method: one solution with no whole turn, and two for each number of turns that the time admits.
- **The restricted problem of three bodies.** Two primaries on circles, and a body of no mass in their turning frame. Its symmetric periodic orbits cross a plane twice at right angles (two equations in three unknowns), so that they come in families followed by continuation. Their monodromy gives their stability and the directions of their manifolds.
- **Thrust in little.** Edelbaum's transfer in closed form where the thrust is small beside gravity; elsewhere the maximum principle, the costates carried with the state and the fuel-optimal bang-bang reached from the smooth energy-optimal by a homotopy.
- **Frames of an orbit.** Right-handed triads moving with the body, as motions to the inertial frame with their rates: RTN (radial, transverse, normal), LVLH (local vertical, local horizontal, as NASA flies the ISS: z to the centre, y against the orbit's normal), VNC (velocity, normal, co-normal) and the perifocal PQW. Their rates follow from differentiating the vectors that define them, under the central force or any acceleration given.

## 3. Content

| Header | Content |
|---|---|
| `variational.hpp` | `DiscreteLagrangian<N, L>` (midpoint, trapezoid; its value, $D_1$, $D_2$, $D_{12}$ by jets), `VariationalIntegrator` (Newton on the forced discrete Euler–Lagrange equations), `momentum`, `velocity` (the Legendre transform and its inverse), `energy`, `momentum_map`, `euclidean_action` |
| `rigid_body.hpp` | `MassProperties`, `solid_box`, `point_mass`, `combine`, `principal_axes`; `RigidBodyState`, `Wrench`, `potential_wrench`, `potential_energy`, `place`, `angular_velocity`, `kinetic_energy`, `angular_momentum`; `RigidBodyIntegrator` (the Lie group variational integrator) |
| `two_body.hpp` | `Elements`, `OrbitKind`; `elements(r, v, μ)`, `state(elements, μ)`, `perifocal_to_inertial`; `eccentric_anomaly`, `hyperbolic_anomaly`, `mean_anomaly`, `true_anomaly` and the conversions between anomalies; `stumpff`, `propagate(r, v, Δt, μ)`; `OrbitFrame`, `orbit_frame(kind, r, v, a, μ)` |
| `kepler_transition.hpp` | `KeplerTransition`, `propagate_with_transition` |
| `lambert.hpp` | `LambertSolution`, `Sense`, `lambert`, `lambert_all` |
| `impulses.hpp` | `rocket_dv`, `propellant_fraction`, `Stage`, `optimal_staging`; `vis_viva`, `circular_speed`, `escape_dv`, `orbital_period`; `hohmann`, `bielliptic`, `hohmann_with_plane_change`, `turn_dv`, `phasing`; `Primer`, `primer` |
| `relative_motion.hpp` | `RelativeState`, `relative_state`, `inertial_state`; `clohessy_wiltshire`, `relative_transition`, `carry`; `two_impulse_rendezvous` |
| `encounters.hpp` | `turn_angle`, `periapsis_for_turn`, `impact_parameter`; `sphere_of_influence`, `hill_radius`, `tisserand`; `BPlane`, `b_plane`; `flyby`, `PoweredFlyby`, `powered_flyby`, `capture_dv` |
| `orbit_determination.hpp` | `gibbs`, `herrick_gibbs`; `DirectionSighting`, `AnglesOnlyOrbit`, `angles_only` |
| `low_thrust.hpp` | `Equinoctial`, `equinoctial`, `equinoctial_rates`; `edelbaum`; `sail_acceleration`, `sail_best_cone_angle`, `sail_spiral_angle`; `energy_optimal`, `fuel_optimal` |
| `restricted_three_body.hpp` | `RestrictedThreeBody`, `HillProblem`, `EllipticRestricted`, `BicircularProblem`; `jacobi_constant`, `libration_point`, `collinear_modes`, `triangular_points_stable`; `PeriodicOrbit`, `Held`, `correct_symmetric`, `follow_family`, `lyapunov_family`, `halo_family`, `family_member`, `vertical_index`; `manifold` |
| `perturbations.hpp` | `central_acceleration`, `zonal_acceleration`, `third_body_acceleration`, `drag_acceleration`, `sunlight`, `radiation_acceleration`; `j2_rates`, `inclination_for_node_rate`, `critical_inclination`, `frozen_eccentricity`, `nodal_period`, `drag_per_revolution`; `LidovKozai`, `lidov_kozai_rate`, `lidov_kozai_greatest_eccentricity` |
| `regularisation.hpp` | `to_ks`, `from_ks`, `ks_field`, `ks_bilinear` |
| `entry.hpp` | `AtmosphericFlight`, `AllenEggers`, `equilibrium_glide_range`, `equilibrium_glide_density`, `stagnation_heating`, `GravityTurn` |
| `lattices.hpp` | `Spring`, `Lattice`; `Hermitian`, `dynamical_matrix`, `HermitianEigen`, `hermitian_eigen` (by the real symmetric embedding), `frequencies`; `monatomic_chain`, `monatomic_frequency`, `diatomic_chain`, `diatomic_frequencies`, `diatomic_gap`, `diatomic_gap_decay`; `ssh_chain`, `ssh_frequencies`, `winding_number`, `EdgeMode`, `ssh_edge_mode`; `resonant_chain`, `effective_mass`, `negative_mass_band`; `honeycomb`, `valley_K1`, `berry_flux` (Fukui, Hatsugai and Suzuki's links); `Entry`, `Assembly`, `finite_chain`, `Modes`, `modes`, `response` (band LU under Rayleigh damping); `BistableChain` (`overdamped_speed`, `kink_speed`, `sound_speed`, `field`), `front_position` (decision 0030, proposed) |

## 4. Checks

`tests/check_variational.cpp` (25 checks):
- the trapezoidal integrator is Störmer–Verlet to rounding;
- the midpoint rule on the oscillator conserves $H$ exactly and turns by $2\arctan(h\omega/2)$;
- the angular momentum of an orbit is conserved to $4\times10^{-13}$ at a step that misses its energy by $10^{-3}$;
- two bodies coupled by an interaction conserve their momentum to rounding;
- two oscillators and their spring follow their discrete normal modes exactly;
- a charge in a magnetic field moves on an exact discrete circle, and a change of gauge shifts its momenta by $e\nabla\chi$ and leaves its motion;
- the damped oscillator and hyperbolic motion converge at order 2;
- the relativistic Legendre transform and its inverse;
- symplecticity and symmetry;
- the Euclidean action is the lattice action, and the lattice's $\langle x^2\rangle$ tends at order $a^2$ to $(\hbar/2m\omega)\coth(\beta\hbar\omega/2)$.

`tests/check_rigid_body.cpp` (18 checks):
- composed boxes are the box, and a dumbbell's inertia is $\mu(|d|^2I - dd^{\mathsf T})$;
- principal axes;
- a potential's wrench against differences;
- the free body conserves $R\Pi$, $|\Pi|$ and its energy to rounding, stays on $SO(3)$, and $\Pi(T)$ converges at order 2 to Euler's equations;
- the symmetric top converges at order 2 to its closed form;
- a small box librates at $\sqrt{3(\mu/r^3)(I_2 - I_1)/I_3}$;
- orbit and attitude conserve their total angular momentum to rounding while exchanging it.

`tests/check_two_body.cpp` (30 checks): elements against Vallado's own RV2COE at his Example 2-5 and 119 random orbits (to 10⁻¹²); round trips through every kind of orbit; Kepler's equation to rounding for e up to 0.999 and on hyperbolas, Barker's equation; propagation against calx's Dormand–Prince integration of the equations of motion (a low orbit, a Molniya orbit, a hyperbolic flyby, to 10⁻⁹ of the radius over a day), energy and angular momentum kept, a period returning the body to its place; the frames' orthonormality and their rates against central differences along the orbit. The reference values are made by `tests/make_fixtures.py` with python-sgp4's copy of Vallado's code.

Flight in space (decision 0034), five programs:
- `tests/check_transfers.cpp` (49): Kepler's transition matrix against differences and symplectic; Lambert's problem on Vallado's Example 7-5 and 600 random problems, with up to four turns, each flown to its target; Vallado's Examples 6-1 and 6-2; the primer vector above 1 exactly where a third impulse is cheaper; relative motion against Kepler's; flybys against the hyperbola flown.
- `tests/check_determination.cpp` (7): Vallado's Example 7-3; 200 orbits recovered from three directions each.
- `tests/check_low_thrust.cpp` (21): Kéchichian's transfer to geostationary orbit, 5.78 km/s in 191.26 days; Gauss's equations, Edelbaum's law and a sail's spiral integrated; optimal transfers against their neighbours.
- `tests/check_three_body.cpp` (34): the Earth–Moon and Sun–Earth libration points; Howell's halo orbit of 1984; the L₂ family to the 9:2 near-rectilinear orbit; a distant retrograde orbit; manifolds at their orbit's own rate.
- `tests/check_perturbations.cpp` (28) and `tests/check_entry.cpp` (10): each secular rate and closed form against the motion integrated.

`tests/check_lattices.cpp` (22 checks): the monatomic and diatomic bands from the dynamical matrix against their closed forms, and the diatomic gap at θ = π; the two-spring chain's bands, its winding 1 for k₂ > k₁ and 0 otherwise, and on walls two edge modes at √((k₁ + k₂)/m) falling by −k₁/k₂ per cell, with none in the gap when k₁ > k₂; no band of the resonant chain within its band of negative effective mass; the honeycomb touching at K with equal masses and split there with unequal ones, its Berry flux 0 over the zone and within 0.05 of −1/2 about K and of +1/2 about K′; a damped oscillator's response, and a diatomic chain's falling by e^{−κ} per cell in its gap; a bistable front at Nagumo's speed on a fine chain and pinned on a coarse one, and the kink with mass tending to Nagumo's speed and staying below the speed of sound.

## 5. Dependencies

physis `geometry` (rotations, motions and their rates); calx `differentiation` (jets) and `linalg` (small dense systems, the symmetric eigenproblem; band LU in `lattices.hpp`); physis `dynamics` (the flow with its derivative) and calx `integrators`, `solvers`, `optimisation` and `quadrature` for flight in space; calx `random`, and physis `field_theory`, in the checks.

## 6. References

- Lee, T., Leok, M. and McClamroch, N. H. (2007). Lie group variational integrators for the full body problem. *Comput. Methods Appl. Mech. Engrg.* 196, 2907–2924.
- Marsden, J. E. and West, M. (2001). Discrete mechanics and variational integrators. *Acta Numerica* 10, 357–514.
- Moser, J. and Veselov, A. P. (1991). Discrete versions of some classical integrable systems and factorization of matrix polynomials. *Commun. Math. Phys.* 139, 217–243.
- Vallado, D. A. (2013). *Fundamentals of Astrodynamics and Applications*, 4th ed. Microcosm Press.
- Battin, R. H. (1999). *An Introduction to the Mathematics and Methods of Astrodynamics*, revised ed. AIAA.
- Danby, J. M. A. (1988). *Fundamentals of Celestial Mechanics*, 2nd ed. Willmann-Bell.
- Izzo, D. (2015). Revisiting Lambert's problem. *Celest. Mech. Dyn. Astron.* 121, 1.
- Howell, K. C. (1984). Three-dimensional, periodic, 'halo' orbits. *Celest. Mech.* 32, 53.
- Koon, W. S., Lo, M. W., Marsden, J. E. and Ross, S. D. (2011). *Dynamical Systems, the Three-Body Problem and Space Mission Design*. Marsden Books.
- Lawden, D. F. (1963). *Optimal Trajectories for Space Navigation*. Butterworths.
- Kéchichian, J. A. (1997). Reformulation of Edelbaum's low-thrust transfer problem using optimal control theory. *J. Guid. Control Dyn.* 20, 988.
- Stiefel, E. L. and Scheifele, G. (1971). *Linear and Regular Celestial Mechanics*. Springer.
- CCSDS 500.0-G-4 (2019). *Navigation Data — Definitions and Conventions* (local orbital frames).
