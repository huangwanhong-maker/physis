# Glossary

*Status: draft, 2026-10-28.* The sign, orientation and normalisation conventions physis fixes once (CLAUDE.md §6), and the notation of its modules with the names in the code. Created with [decision 0005](../development/decisions/0005-symmetry-spacetime-fields-and-gauge.md); conventions of modules written earlier are added as they are fixed.

## 1. Conventions Fixed Once

| Convention | Choice | Where it shows |
|---|---|---|
| Units | SI internally, radians for angles; quantities read with their units at the boundaries | `units` |
| Metric signature | (−, +, +, +), the timelike coordinate x⁰ = ct first | `geometry`, `spacetime`, `symmetry` (Lorentz) |
| Units of spacetime models | coordinates in metres; a mass as its gravitational length GM/c², a charge as √(G/(4πε₀)) Q/c², in metres | `spacetime` |
| Christoffel symbols | Γ^a_{bc} = ½ g^{ad}(∂_b g_{dc} + ∂_c g_{db} − ∂_d g_{bc}) | `geometry` |
| Riemann tensor | R^a_{bcd} = ∂_c Γ^a_{db} − ∂_d Γ^a_{cb} + Γ^a_{ce} Γ^e_{db} − Γ^a_{de} Γ^e_{cb}; Ricci R_{bd} = R^a_{bad} (Misner, Thorne and Wheeler 1973, "+ + +") | `geometry` |
| Rotations | active, right-handed; `rotation_matrix(axis, θ)` the active rotation, `frame_rotation(axis, θ)` the passive one (SOFA's Rᵢ(θ), which turns the axes by θ and so a fixed vector's coordinates by −θ) | `symmetry`, `geometry` |
| Quaternions | Hamilton's, stored (w, x, y, z), q = cos(θ/2) + sin(θ/2) n acting as the active rotation by θ about n; q and −q are one rotation; `Rotation::su2()` gives the SU(2) element (w, −x, −y, −z) of `symmetry`'s convention | `geometry` |
| Euler sequences | named by their axes in order of application ("ZYX"); intrinsic: each turn about the body's new axis, R = R₁(α) R₂(β) R₃(γ); extrinsic: about the fixed axes, the reverse product; the middle angle in [−π/2, π/2] (Tait–Bryan) or [0, π] (proper) | `geometry` |
| Motions between frames | x_target = R x_source + b, with rates v_target = R v + Ṙ x + ḃ; a `StateTransform` holds (R, Ṙ, b, ḃ); composition (A ∘ B) applies B first; the angular velocity ω = vee(Ṙ Rᵀ), in the target's axes | `geometry` |
| Frame graph | a tree; each frame's edge is the motion from it to its parent; a relation's edge the motion from its first frame to its second by another route; the holonomy of a relation is the motion once round its loop, from its first frame, through the relation and back along the tree | `geometry` |
| Classical orbital elements | p, e, i, Ω, ω, ν (Vallado 2013); the undefined angles of circular or equatorial orbits replaced by u = ω + ν, ϖ = Ω + ω or λ = Ω + ω + ν, which `Elements::kind` names | `mechanics` |
| SU(2) | U = a₀ I + i a·σ, a unit quaternion; su(2) spanned by T_k = −(i/2) σ_k, exp(θ n·T) the active rotation by θ about n; class angle θ with a₀ = cos(θ/2); the cover SU(2) → SO(3) by R(U)_ij = ½ tr(σ_i U σ_j U†) | `symmetry` |
| Spins | passed as twice their value (`two_j`), so that half-integers are exact integers | `symmetry`, `quantum_gravity` |
| Recoupling symbols | Racah's formulas with the Condon–Shortley phase; 6j symbols in the Racah–Wigner normalisation | `symmetry` |
| Quantum integers | [n] = sin(nπ/r)/sin(π/r) at q = e^{iπ/r} | `symmetry`, `quantum_gravity` |
| Lattice theories | dimensionless (lattice units, a = 1; ħ = 1); physical scale enters where a caller sets a lattice spacing or a mass | `field_theory`, `gauge` |
| Gauge transformations | U_e ↦ g_tail U_e g_head⁻¹ | `gauge` |
| Holonomy of a 2-cell | the product of the link variables along its attaching word, from its base: U_f = Π U_e^{±1} | `gauge` |
| Wilson action | S = β Σ_f (1 − Re tr U_f / N) | `gauge` |
| Invariant field theories (decision 0006) | complex fields φ of rank r, Gaussian measure with ⟨φ_a φ̄_b⟩ = δ_ab; an interaction is the trace invariant I_B of its bubble, entering as e^{−λ_B I_B}; a Feynman graph's N-power is its number of faces of colours (0, i), colour 0 the propagators | `field_theory`, `quantum_gravity` |
| Bubbles | bipartite r-coloured graphs, black vertices φ, white vertices φ̄, colour i contracting the i-th indices | morphe `bubbles.hpp` |
| Condensate cosmology | Planck units, ħ = c = 1 with G a parameter; time is relational, the value of a massless scalar field φ | `quantum_gravity` |
| Spherical harmonics (decision 0010) | Schmidt's semi-normalised associated Legendre functions without the Condon–Shortley phase, P̆ₙᵐ (calx `special_functions`); fully normalised P̄ₙᵐ = √(2n + 1) P̆ₙᵐ for gravity; ψ the planetocentric latitude, λ the east longitude | `analysis` |
| Internal potential | V = a Σₙ (a/r)ⁿ⁺¹ Σₘ (gₙᵐ cos mλ + hₙᵐ sin mλ) P̆ₙᵐ(sin ψ), B = −∇V; components north X, east Y, down Z; gₙᵐ, hₙᵐ in the field's unit | `analysis` |
| Fields (decision 0012) | a query (t, x) in the field's time and on its frame's axes (m); an answer is valid (with an optional note) or refused as outside, missing or invalid, with a reason, never a zero; vectors on the frame's axes unless the fibre names a basis | `fields` |
| Provenance | in the order of derivation physical, archive, model, assimilated, synthetic; a composite takes the most derived of its parts' (`most_derived`) | `fields` |
| Samplings | a sphere's row i at latitude 90° − (i + ½)·180°/n_lat from the north, column j at −180° + (j + ½)·360°/n_lon, index i·n_lon + j; a plane's index i + n_u j; a volume's i + n₀(j + n₁k), the first axis fastest, its axes the rows of a matrix | `fields` |
| Orientation of facets | a facet's conormal ν_f is that of its own orientation (a 2-cell's normal by the right-hand rule round its attaching word); σ(i, f) = +1 when ν_f points out of the top cell i; the incidences satisfy d(i, f) = o_i σ(i, f) | `discretisation` |
| Fluxes of a balance law | J_f through a facet along its conormal, from the cell behind it to the cell ahead; a cell's energy changes by −h Σ_f σ(i, f) J_f | `continuum` |
| Kinematic waves (decision 0016) | a link runs from its tail to its head; densities per metre of link, flows per second; a state holds each link's cells from tail to head; interface 0 at the tail, C at the head; a node's incoming and outgoing links, the rows and columns of its turning fractions β, in the order of the links' indices; boundary data read at the start of a step | `continuum` |
| Graph Laplacian (decision 0016) | L = degree − adjacency (weighted, or divided by a spacing squared), symmetric positive semidefinite with zero row sums; diffusion enters as −L D c; a graph's transport flux F_e from an edge's first vertex to its second | `continuum`, `chemistry` |
| Grey atmospheres (decision 0033) | τ the optical depth measured inward from the surface; μ = cos θ from the outward normal, 0 ≤ μ ≤ 1 for light leaving; the net flux σT_eff⁴ outward; intensities per steradian, so that the flux is 2π∫ I μ dμ | `radiation` |
| Kerr orbits (decision 0032) | 0 ≤ a < M; a Sense prograde turns with the hole; α = −ξ/sin θ_o, so prograde photons appear at α < 0; a shadow's edge runs counter-clockwise from its prograde end | `gravitation` |
| Cold barotropes (decision 0031) | written in H = (ε + P)/(ρc²) − 1, so that dP = ρc² dH at T = 0; ρ the rest-mass density, ε the energy density with the rest energy; a star integrated from its central H to H = 0, its surface; masses in geometric units μ = Gm/c² inside the integration, kg at the interface | `thermodynamics`, `gravitation` |
| Markov jump processes (decision 0016) | k_ij the rate from i to j (the diagonal of the matrix ignored); distributions are row vectors, dp/dt = pQ; the stationary current J_ij = π_i k_ij − π_j k_ji; entropy production in units of k_B per unit time, relative entropies and mixing in nats | `statistical_mechanics` |
| Fourier transform | to be fixed with the transforms of `analysis` and `discretisation` | — |

## 2. Notation

| Symbol | Meaning | Units | Code |
|---|---|---|---|
| g_{ab}, g^{ab} | metric and its inverse | dimensionless in charts of lengths | `MetricField`, `inverse` |
| Γ^a_{bc}, R^a_{bcd}, R_{ab}, R, G_{ab}, C_{abcd} | Christoffel symbols, Riemann, Ricci, scalar, Einstein, Weyl | m⁻¹, m⁻² | `christoffel`, `curvature` |
| K = R_{abcd} R^{abcd} | Kretschmann scalar | m⁻⁴ | `kretschmann` |
| M, Q, a, ℓ | gravitational length, charge length, spin length, curvature radius | m | `spacetime` models |
| gₙᵐ, hₙᵐ, a | Gauss coefficients of an internal potential, its reference radius | the field's unit; m | `HarmonicPotential` |
| X, Y, Z | north, east, down components of a potential field | the field's unit | `FieldValue::north`, `east`, `down` |
| Rₙ(r) | Lowes–Mauersberger spectrum, the power of degree n at radius r | the field's unit squared | `lowes_spectrum` |
| A nᵝ ρ²ⁿ, (1 − ρ) a | a spectral law and its effective depth | the field's unit squared; m | `SpectralLaw`, `SpectralLaw::depth` |
| ε_h, θ | deficit angle at a hinge, dihedral angle | rad | `regge.hpp` |
| j, two_j, m | spin, twice the spin, magnetic number | — | `recoupling.hpp` |
| {j₁ j₂ j₃; j₄ j₅ j₆} | 6j symbol | — | `wigner_6j`, `quantum_6j` |
| χ_j(θ) | character of the spin-j representation of SU(2) | — | `character_su2` |
| c_R(β) | character-expansion coefficient of the Boltzmann weight | — | `gauge` exact |
| β | inverse gauge coupling | — | `gauge` |
| U_e, U_f | link variable, plaquette (2-cell) holonomy | — | `gauge` |
| w² = Σ_j [2j+1]² | total quantum dimension | — | `total_quantum_dimension_squared` |
| ω | Gurau degree of a coloured graph | — | morphe `ColouredGraph::degree` |
| ε_g(n) | Harer–Zagier numbers: gluings of a 2n-gon into genus g | — | `quantum_gravity` |
| R, Ṙ, b, ḃ | a motion's rotation, its rate, its translation and its rate | —, s⁻¹, m, m/s | `StateTransform::r, r_dot, b, b_dot` |
| θ, d | the angle of a motion's screw and its slide along the axis (Chasles) | rad, m | `Deviation::angle, slide` |
| p, e, i, Ω, ω, ν | semi-latus rectum, eccentricity, inclination, right ascension of the ascending node, argument of periapsis, true anomaly | m, —, rad | `Elements::p, e, i, raan, argp, nu` |
| E, H, M | eccentric, hyperbolic and mean anomalies | rad | `eccentric_anomaly`, `hyperbolic_anomaly`, `mean_anomaly` |
| χ, ψ, c₂, c₃ | universal anomaly, χ²/a, Stumpff functions | m^½, —, — | `propagate`, `stumpff` |
| μ | the attracting body's gravitational parameter GM | m³ s⁻² | passed by the caller |
| φ ∈ Γ(E), B | a field, a section of a bundle E over its base B | the fibre's | `fields::Descriptor`, `AnyField` |
| ρ | a reduction of the fibre | — | `Magnitude`, `Component`, `Radial`, `Horizontal`, `OnAxes` |
| J, ∇·v, ∇×v | a vector field's Jacobian, its divergence and curl | per m | `Derivative`, `divergence`, `curl` |
| R(z) | a one-step method's stability function on a mode of eigenvalue λ, z = hλ (RK4: Σ_{k≤4} z^k/k!; θ-method: (1 − (1 − θ)z)/(1 + θz)) | — | `integral_curve`; calx `theta_factor` |
| o_i, σ(i, f), ν_f | a top cell's orientation, the side of a facet's conormal, the conormal | — | `Measures`, `Facets` |
| T = R′ ∘ W | the transfer of cochains to a refinement, the de Rham map of the Whitney interpolant | — | `transfer` |
| u, J, s, G_f, C_i, L | energy per cell, heat through a facet, sources, a facet's conductance, a cell's heat capacity, the conductance Laplacian d G dᵀ | J, W, W, W/K, J/K, W/K | `HeatConduction` |
| θ | the weight of the new state in a θ-step | — | calx `theta_step` |
| L(t, q, v), L_d(t, q_k, q_{k+1}) | a Lagrangian; its discrete Lagrangian over a step h (midpoint or trapezoid) | J; J s | `DiscreteLagrangian` |
| D₁L_d, D₂L_d, D₁₂L_d | the discrete Lagrangian's derivatives in its first and second places, and its mixed block | J s m⁻¹; J s m⁻² | `DiscreteLagrangian::derivatives` (`d1`, `d2`, `d12`) |
| p_k, f_d^± | a discrete momentum (the discrete Legendre transform); the discrete forces of Lagrange–d'Alembert | kg m/s; kg m/s | `PhaseState::p`, `VariationalIntegrator` |
| J(q, p) = ⟨p, ξ_Q(q)⟩ | the momentum map of a symmetry with generator ξ_Q | the momentum's | `momentum_map` |
| S_E | the Euclidean action of a closed path | J s | `euclidean_action` |
| m, c, J | a body's mass, centre of mass and inertia about it (body axes) | kg, m, kg m² | `MassProperties` |
| R, Π, Ω = J⁻¹Π | attitude (body → space), angular momentum and angular velocity in body axes | —, kg m²/s, s⁻¹ | `RigidBodyState::R, Pi`, `angular_velocity` |
| J_d = ½ tr(J) I − J, F_k = R_kᵀ R_{k+1}, f | the nonstandard inertia; a step's relative rotation; its Cayley parameter, F = (I − f^)⁻¹(I + f^) | kg m², —, — | `RigidBodyIntegrator::cayley_step` |
| f, M | a wrench: force (space) and moment about the centre (body axes) | N, N m | `Wrench`, `potential_wrench` |
| x = p_F/(mc), λ = ħ/(mc), g | Fermi parameter, reduced Compton wavelength, degeneracy | —, m, — | `FermiGas`, `fermi_parameter` |
| P, ε, ρ, H | pressure, energy density (with rest energy), rest-mass density, specific enthalpy less one | Pa, J m⁻³, kg m⁻³, — | `Barotrope::pressure`, `energy_density`, `rest_density`; the argument `h` |
| K, Γ, a_i | a polytrope's constant and index, and a piece's constant of ε (Read et al. 2009, eq. 7) | SI (P = Kρ^Γ), —, — | `Polytrope`, `PiecewisePolytrope::Piece`, `a` |
| μ_e | atomic mass units per electron | — | `DegenerateMatter::mu_e` |
| c_s | adiabatic speed of sound, (c_s/c)² = dP/dε | m s⁻¹ (as a fraction of c) | `sound_speed_squared` |
| θ, ξ, n, ξ₁, ω₁ | Lane–Emden function and radius, polytropic index, first zero, −ξ₁²θ′(ξ₁) | — | `LaneEmden::xi1`, `omega1` |
| M, M₀, R, 2GM/(Rc²), z | gravitational mass, rest (baryon) mass, radius, compactness, surface redshift | kg, kg, m, —, — | `Star::mass`, `rest_mass`, `radius`, `compactness`, `surface_redshift` |
| E, L, Ω | a circular orbit's energy per unit rest energy, angular momentum per unit mass and c, angular velocity dφ/d(ct) | —, m, m⁻¹ | `CircularOrbit` |
| r_ph, r_mb, r_ms | the circular photon, marginally bound and innermost stable orbits | m | `equatorial_photon_orbit`, `marginally_bound_orbit`, `innermost_stable_orbit` |
| ξ = L/E, η = Q/E², R(r) | a photon's constants (Q Carter's) and its radial potential | m, m², m⁴ | `PhotonOrbit`, `radial_potential` |
| θ_o, α, β | an observer's colatitude from the spin axis, and celestial coordinates perpendicular to and along the projected axis | rad, m, m | `shadow`, `SkyPoint` |
| ϖ₀ | single-scattering albedo, 0 < ϖ₀ ≤ 1 | dimensionless | `albedo` |
| H(μ), α_n | Chandrasekhar's H-function for isotropic scattering, and its moments ∫₀¹ H μⁿ dμ | dimensionless | `h_function`, `h_moment` |
| τ, μ | optical depth; direction cosine from the outward normal | dimensionless | `tau`, `mu` |
| q(τ), q(∞) | Hopf's function, and Hopf's constant α₂/α₁ | dimensionless | `hopf_function`, `hopf_constant` |
| T_eff, σ | effective temperature, defined by the net flux σT_eff⁴; Stefan and Boltzmann's constant | K, W m⁻² K⁻⁴ | `effective_temperature`, `stefan_boltzmann` |
| u₁, u₂ | coefficients of the quadratic limb law 1 − u₁(1 − μ) − u₂(1 − μ)² | dimensionless | `QuadraticLimbLaw` |
| K(x, y) = Cov(V(x), V(y)), Cov(B(x), B(y)) | the covariance of a random potential field's potential and field at two points | the coefficients' unit² (× m² for V) | `PotentialCovariance`, `TabulatedCovariance` |
| Φ(t, t₀) = ∂x(t)/∂x₀ | a flow's state transition matrix | mixed | `Transition::phi`, `KeplerTransition::phi` |
| v∞, C₃ = v∞² | the hyperbolic excess velocity, and its square | m/s, m²/s² | `v_infinity` |
| λ, x (Lambert) | ±√(1 − c/s), negative beyond half a turn; Izzo's variable, a = s/(2(1 − x²)) | — | `lambert`, `LambertSolution::x` |
| B·T̂, B·R̂ | the aim's components in the plane normal to the incoming asymptote | m | `BPlane::BT`, `BR` |
| μ, C (three bodies) | the mass ratio m₂/(m₁ + m₂), the smaller primary at x = 1 − μ; Jacobi's constant 2Ω − v², without μ(1 − μ) | — | `RestrictedThreeBody::mu`, `jacobi_constant` |
| ν₁, ν₂ | a periodic orbit's stability indices ½(λ + 1/λ) | — | `PeriodicOrbit::index` |
| p, f, g, h, k, L | modified equinoctial elements | m, —, —, —, —, rad | `Equinoctial` |
| C̄_nm, S̄_nm | a gravity field's coefficients, fully normalised; U ≥ 0, the acceleration ∇U | — | `GravityField` |
| Z, W | the zero-effort miss in place and in velocity | m, m/s | `zem_zev` |
