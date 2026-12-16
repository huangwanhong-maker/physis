# gravitation: Bodies Under Gravity, and Matter That Holds Itself Up

*Status: draft (2026-12-15): the Lane–Emden equation, and spherical stars of any cold barotrope in hydrostatic equilibrium, Newtonian or general relativistic, with their heaviest member ([decision 0031](../development/decisions/0031-cold-matter-and-stars-in-equilibrium.md), proposed); orbits and light about a Kerr black hole and the shadow it casts ([decision 0032](../development/decisions/0032-orbits-and-light-about-a-kerr-black-hole.md), proposed); several bodies, bodies that are not points, post-Newtonian and secular motion (2026-12-17, [decision 0034](../development/decisions/0034-the-mechanics-of-flight-in-space.md), proposed).* Tidal potentials (potential fields in general are `analysis`'s, decision 0010), and images of light from matter about a hole (ray tracing with emission) are planned.

## 1. Purpose

The equilibria that gravity makes of matter, and the paths of matter and light about a black hole, stated so that a domain names only its matter and its star: what a white dwarf or a neutron star is made of belongs to the astronomy domain; how any cold barotrope (thermodynamics) holds itself up against its own gravity, and which of its stars is the heaviest, belong here.

## 2. Concepts

- **Several bodies.** Their Newtonian motion by three methods, each for its own use: any configuration accurately (DOP853); a planetary system for long times, its energy bounded (Wisdom and Holman's symplectic map); a cluster in which any two may meet (Hermite's method). MEGNO tells a quiet motion from a chaotic one.
- **Bodies that are not points.** A field outside a sphere by spherical harmonics, in Pines's form, which has no singularity at the poles; a homogeneous polyhedron in closed form, whose Laplacian also tells whether a point is inside.
- **The first post-Newtonian order.** What general relativity adds to orbits, light and clocks in the Solar System, and what gravitational waves take from a pair.
- **Secular motion.** Averaged over their revolutions, planets exchange shape and tilt as coupled oscillators: the theory of Laplace and Lagrange.
- **The Lane–Emden equation.** The Newtonian equilibrium of a polytrope, ξ⁻²(ξ²θ′)′ = −θⁿ, whose first zero ξ₁ and ω₁ = −ξ₁²θ′(ξ₁) give a star's radius and mass (Chandrasekhar 1939, ch. IV). θ itself is taken as the independent variable, so the surface ends a fixed interval and no zero is searched for. y = ξ² and z = w^{2/3} make the centre analytic.
- **Equilibria in the enthalpy.** Newtonian hydrostatic equilibrium, and the equations of Tolman (1939) and Oppenheimer and Volkoff (1939) in general relativity, integrated in a barotrope's enthalpy H from its central value to 0 (Lindblom 1992, §2). The surface is again the end of a fixed interval, and the integration stops at every break of a piecewise law. With r², μ^{2/3} and μ₀^{2/3} as the state (μ = Gm/c²), the centre is analytic. A star reports its gravitational and rest masses, its radius, compactness and surface redshift, and a profile.
- **Orbits and light about a Kerr hole.** Equatorial circular orbits with their energy, angular momentum and angular velocity in closed form; the photon, marginally bound and innermost stable orbits, and the efficiency of a thin disc (Bardeen, Press and Teukolsky 1972). Spherical photon orbits and the shadow's edge on a distant observer's sky (Bardeen 1973; Teo 2003). The shadow's area and centroid are taken by quadrature, α increasing monotonically along the orbits. Seen from the equator, the shadow's height is 2√27 M at every spin. Seen from the axis of an extreme hole it is 4(1 + √2) M across.
- **The heaviest star.** Along a family of stars the mass reaches a maximum at a central enthalpy beyond which the stars are unstable to radial collapse. `maximum_mass` finds it by calx's Brent maximiser on ln H_c and says whether it lies inside the interval sought; `star_of_mass` finds the star of a given mass on one side of it.

## 3. Content

| Header | Content |
|---|---|
| `lane_emden.hpp` | `LaneEmdenPoint`, `LaneEmden` (`central_condensation`), `LaneEmdenOptions`, `lane_emden(n)`, `lane_emden_closed_form(n, ξ)` (n = 0, 1, 5); `PolytropicStar`, `polytropic_star` |
| `n_body.hpp` | `MassPoint`, `System`, `integrals`, `to_centre_of_mass`; `NewtonianField<N>`, `move<N>`; `wisdom_holman`; `hermite`; `Megno`, `megno<N>`; `figure_eight`, `hill_stability_separation` |
| `extended_body.hpp` | `GravityField`, `attraction<T>`; `Polyhedron` (`at`, `volume`); `roche_limit`, `synchronous_radius` |
| `post_newtonian.hpp` | `relativistic_acceleration`, `frame_dragging_acceleration`, `einstein_infeld_hoffmann`; `periapsis_advance`, `lense_thirring_node_rate`, `geodetic_precession_rate`; `light_deflection`, `shapiro_delay`, `orbital_clock_rate`, `orbital_clock_periodic`; `radiation_decay`, `period_decay`, `merger_time` |
| `secular.hpp` | `laplace_coefficient`; `Planet`, `LaplaceLagrange` |
| `kerr.hpp` | `Sense`; `equatorial_photon_orbit`, `marginally_bound_orbit`, `innermost_stable_orbit`; `CircularOrbit`, `circular_orbit`, `radiative_efficiency`; `PhotonOrbit`, `spherical_photon_orbit`, `radial_potential`, `radial_potential_derivative`; `SkyPoint`, `Shadow`, `shadow` |
| `equilibrium.hpp` | `Gravity` (Newtonian, relativistic); `Shell`, `Star` (`compactness`, `surface_redshift`), `EquilibriumOptions`, `equilibrium(eos, H_c, gravity)`; `HeaviestStar`, `maximum_mass`; `star_of_mass` |

## 4. Checks

`tests/check_lane_emden.cpp` (16 checks):
- the closed forms of n = 0, 1 and 5, profiles included;
- n = 3/2 to 9/2 against mpmath's integration of the standard form at 30 digits (`tests/make_fixtures.py`), to 10⁻¹¹;
- the central condensation 54.18 of n = 3;
- polytropic stars and refusals.

`tests/check_equilibrium.cpp` (27 checks):
- Newtonian polytropes against Lane–Emden to 10⁻¹⁰;
- degenerate matter in both its limits, with Chandrasekhar's mass;
- a law in two pieces against one;
- Schwarzschild's interior solution to 10⁻⁹, and Buchdahl's bound approached;
- the test star of numerical relativity (Font et al. 2002, §V A: 1.4 M_☉, 14.15 km);
- the Newtonian limit; rest and gravitational masses;
- the heaviest star and the star of a mass;
- independence of the samples and the tolerance.

`tests/check_kerr.cpp` (26 checks), with M = 1 m:
- Schwarzschild's orbits;
- for spins to 0.99 in both senses: E = 1 at the marginally bound orbit, E least at the innermost stable one, and the photon orbit where (2) and (5) agree;
- every circular orbit a geodesic of the metric, with E and L its constants, by physis's Christoffel symbols;
- spherical photon orbits as double roots of R;
- the shadow: the circle of a = 0, the area by quadrature against the sampled edge, the equatorial extent and height, the near-axis circle, the extreme limits;
- rays traced from 1000 M through the metric: photons just inside the edge fall in and those just outside escape.

Decision 0034's, four programs:
- `tests/check_n_body.cpp` (15): the integrals; the figure of eight closed after its period; the symplectic map of second order, its error in proportion to the planets' masses, its energy bounded and its path retraced; Hermite's scheme of fourth order; MEGNO on a quiet system and a crowded one.
- `tests/check_extended_body.cpp` (17): harmonics against point masses whose coefficients are known, also at a pole; a cube's potential in closed form; Poisson's equation within and without.
- `tests/check_post_newtonian.cpp` (16): Mercury's 42.98″ a century, in closed form and integrated; PSR B1913+16's periastron, loss of period and time left; the frame dragging of LAGEOS and Gravity Probe B; light at the Sun; the clocks of GPS.
- `tests/check_secular.cpp` (10): Jupiter and Saturn as Murray and Dermott give them; two planets over a secular cycle against their motion integrated.

## 5. Dependencies

`thermodynamics`, `spacetime` (G and c, the Kerr metric), `mechanics` (Kepler's propagation in the symplectic map) and `dynamics`; calx's integrators, linear algebra, optimisation, solvers and quadrature; the checks also use `geometry`'s geodesics.

## 6. References

- Wisdom, J. and Holman, M. (1991). Symplectic maps for the n-body problem. *Astron. J.* 102, 1528.
- Werner, R. A. and Scheeres, D. J. (1997). Exterior gravitation of a polyhedron. *Celest. Mech. Dyn. Astron.* 65, 313.
- Pines, S. (1973). Uniform representation of the gravitational potential and its derivatives. *AIAA J.* 11, 1508.
- Murray, C. D. and Dermott, S. F. (1999). *Solar System Dynamics*, ch. 7. Cambridge.
- Peters, P. C. (1964). Gravitational radiation and the motion of two point masses. *Phys. Rev.* 136, B1224.
- Bardeen, J. M. (1973). Timelike and null geodesics in the Kerr metric. In C. DeWitt and B. S. DeWitt (eds.), *Black Holes (Les Houches 1972)*, 215. Gordon and Breach.
- Bardeen, J. M., Press, W. H. and Teukolsky, S. A. (1972). Rotating black holes: locally nonrotating frames, energy extraction, and scalar synchrotron radiation. *ApJ* 178, 347.
- Buchdahl, H. A. (1959). General relativistic fluid spheres. *Phys. Rev.* 116, 1027.
- Chandrasekhar, S. (1939). *An Introduction to the Study of Stellar Structure*, ch. IV and XI. University of Chicago Press.
- Font, J. A. et al. (2002). Three-dimensional numerical general relativistic hydrodynamics. II. Long-term dynamics of single relativistic stars. *Phys. Rev. D* 65, 084024.
- Horedt, G. P. (2004). *Polytropes: Applications in Astrophysics and Related Fields*, ch. 2. Kluwer.
- Lindblom, L. (1992). Determining the nuclear equation of state from neutron-star masses and radii. *ApJ* 398, 569.
- Misner, C. W., Thorne, K. S. and Wheeler, J. A. (1973). *Gravitation*, ch. 23. Freeman.
- Oppenheimer, J. R. and Volkoff, G. M. (1939). On massive neutron cores. *Phys. Rev.* 55, 374.
- Schwarzschild, K. (1916). Über das Gravitationsfeld einer Kugel aus inkompressibler Flüssigkeit nach der Einsteinschen Theorie. *Sitzungsberichte der Preussischen Akademie der Wissenschaften*, 424.
- Teo, E. (2003). Spherical photon orbits around a Kerr black hole. *Gen. Rel. Grav.* 35, 1909.
- Tolman, R. C. (1939). Static solutions of Einstein's field equations for spheres of fluid. *Phys. Rev.* 55, 364.

## 7. Open Questions

- Radial stability beyond the turning point of the mass: the eigenvalues of radial pulsation (Chandrasekhar 1964), which would say which side of a maximum is stable without appeal to the turning-point theorem.
- Rotating stars, tidal deformability (the Love number k₂) and the moment of inertia, the observables that Read et al. (2009) tabulate beside the mass and radius.
- Images: light from emitting matter traced to an observer, which the observed rings of M87* and Sgr A* need, beyond the shadow's edge.
- `analysis` holds potential fields outside a sphere in general (its magnetic use is planetary science's), and `extended_body.hpp` the gravity of one in Pines's form, for orbits: whether the two sums should become one.
