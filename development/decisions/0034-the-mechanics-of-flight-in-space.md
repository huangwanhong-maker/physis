# 0034. The Mechanics of Flight in Space: Transfers, Three Bodies and More, Bodies That Are Not Points, and Control

- **Status:** Proposed (2026-12-17).
- **Date:** 2026-12-17
- **Decided by:** the user asked, "Could us implement all astrodynamics and related algorithms?" (the infrastructure's ADR 0254, proposed). The laws and methods that name no body of the Solar System are physis's. Claude chose what they are and wrote them.

## 1. Context

`mechanics` had the two-body problem (elements, Kepler's equation, universal propagation, the frames of an orbit). `gravitation` had stars in equilibrium and the Kerr hole, with "n-body problems", "spherical-harmonic gravity fields" and "post-Newtonian dynamics" planned. `control` was planned and empty. Every trajectory beyond Kepler's was missing, and so was the derivative of a flow, on which targeting, stability and orbit determination rest.

## 2. Decision

One foundation for all of it: **a field is written once over its number type**, so that the same code gives its flow, its state transition matrix and its adjoint.

### 2.1 `dynamics`

`transition.hpp`: the flow of a field and its derivative Φ, by calx's DOP853 with Jacobians by jets, with events and the differential of a Poincaré map.

### 2.2 `mechanics`

| Header | Content |
|---|---|
| `kepler_transition.hpp` | Φ of the two-body problem on any conic, in closed form through the implicit root |
| `lambert.hpp` | Lambert's problem by Izzo's method, with every number of revolutions |
| `impulses.hpp` | the rocket equation and optimal staging; Hohmann's, bi-elliptic, plane-changing and phasing manoeuvres; Lawden's primer vector, which says whether another impulse would save |
| `relative_motion.hpp` | Hill's and Clohessy and Wiltshire's equations; relative motion about any conic; rendezvous in two impulses |
| `encounters.hpp` | the B-plane, flybys unpowered and powered, spheres of influence, Tisserand's parameter, capture |
| `orbit_determination.hpp` | Gibbs's and Herrick and Gibbs's methods; a first orbit from three directions, every solution returned |
| `low_thrust.hpp` | modified equinoctial elements and Gauss's equations; Edelbaum's transfer; energy- and fuel-optimal transfers by the maximum principle; solar sails |
| `restricted_three_body.hpp` | the circular, elliptic and bicircular problems and Hill's; libration points and their linear motion; symmetric periodic orbits with families by continuation (Lyapunov, halo, near-rectilinear); stability indices; invariant manifolds |
| `perturbations.hpp` | zonal harmonics, third bodies, drag, radiation with a conical shadow; J₂'s secular rates, frozen and sun-synchronous orbits; the Lidov–Kozai mechanism |
| `regularisation.hpp` | Kustaanheimo and Stiefel's transformation, through collisions |
| `entry.hpp` | flight in an atmosphere; Allen and Eggers's ballistic entry; equilibrium glide; heating; the gravity turn |

### 2.3 `gravitation`

| Header | Content |
|---|---|
| `n_body.hpp` | N bodies: integrals, the field, Wisdom and Holman's symplectic map, Hermite's method, MEGNO as a measure of chaos |
| `extended_body.hpp` | spherical harmonics by Pines's sum, without a singularity at the poles; homogeneous polyhedra in closed form (Werner and Scheeres); Roche's limit |
| `post_newtonian.hpp` | Schwarzschild's, Lense and Thirring's and Einstein, Infeld and Hoffmann's accelerations; the advance of a periapsis, the bending and delay of light, clocks on orbits; decay by gravitational waves (Peters) |
| `secular.hpp` | Laplace's coefficients and the secular theory of Laplace and Lagrange |

### 2.4 `control`, begun

| Header | Content |
|---|---|
| `linear.hpp` | controllability and observability, the linear–quadratic regulator, the steady observer, sampling |
| `attitude.hpp` | Wahba's problem with its covariance, the multiplicative extended Kalman filter with gyroscopes' bias, eigenaxis regulation |
| `guidance.hpp` | guidance by zero-effort miss and velocity, linear-tangent ascent, powered descent by lossless convexification |

### 2.5 What stays out

Every body, its constants, its air and its ephemeris: the Earth's, the Moon's and the planets' are the navigation bridge's (ADR 0254).

## 3. Alternatives Considered

- **A module `astrodynamics`.** Rejected: its contents are mechanics, gravitation and control, each used by others. A polyhedron's attraction serves geophysics, and a regulator serves robotics.
- **The transition matrix by finite differences.** Rejected as the method, kept as the check.
- **Periodic orbits by a general collocation.** Deferred: the mirror theorem gives the symmetric families with two equations. Quasi-periodic tori and asymmetric orbits would need it.

## 4. Consequences

- **Checks, 257 new in fourteen programs:**

  | Program | Checks | Held among others to |
  |---|---|---|
  | `check_physis_transition` | 8 | a linear field's exponential; differences; volume kept |
  | `check_physis_transfers` | 49 | Vallado's examples; 600 random transfers flown to their targets |
  | `check_physis_determination` | 7 | Vallado's example; 200 orbits recovered from three directions each |
  | `check_physis_low_thrust` | 21 | Kéchichian's transfer to geostationary orbit; the laws integrated |
  | `check_physis_three_body` | 34 | Howell's halo orbit of 1984; the 9:2 near-rectilinear orbit |
  | `check_physis_perturbations` | 28 | secular rates against integration |
  | `check_physis_entry` | 10 | Allen and Eggers's closed form |
  | `check_physis_n_body` | 15 | the figure of eight; energy bounded under the symplectic map |
  | `check_physis_extended_body` | 17 | point masses of known harmonics; a cube's potential in closed form |
  | `check_physis_post_newtonian` | 16 | Mercury's 42.98″ a century; PSR B1913+16; LAGEOS and Gravity Probe B; the clocks of GPS |
  | `check_physis_secular` | 10 | Murray and Dermott's Jupiter and Saturn |
  | `check_physis_linear_control` | 12 | the double integrator in closed form; the cost paid against x₀ᵀPx₀ |
  | `check_physis_attitude` | 13 | the errors' spread against the covariance stated |
  | `check_physis_guidance` | 17 | the optimum's cost; every departure slower; the relaxation exact |

- **Found while building:**
  - a stability index of Howell's orbit was remembered wrongly; SciPy's integration settled it at ν₂ = 0.980853;
  - D'Souza's equation for the time to go is exact under gravity, so it is tested so;
  - Murray and Dermott's frequencies are reproduced within 6 × 10⁻⁴ because their mean motions are the observed ones.
- **Open:** quasi-periodic tori; resonant and distant retrograde families named; indirect optimisation with many revolutions; flexible bodies and slosh; the direct transcription of general optimal control.
