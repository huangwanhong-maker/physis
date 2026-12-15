# 0032. Orbits and Light About a Kerr Black Hole

- **Status:** Proposed (2026-12-15).
- **Date:** 2026-12-15
- **Decided by:** the infrastructure's astronomy domain, whose second step in astrophysics is the shadows of black holes, set against the two that the Event Horizon Telescope has imaged (its ADR 0251, proposed). The user asked to "proceed in an good order" through the astrophysics Claude had proposed. The orbits and the shadow of a Kerr hole name no hole, so Claude wrote them here.

## 1. Context

`spacetime` held the Kerr metric with its horizons, its Kretschmann scalar and the innermost stable circular orbit (Bardeen, Press and Teukolsky 1972), and `geometry` integrated geodesics of any metric. Nothing gave the other circular orbits, their energy and angular momentum, the photon orbits, or the shadow a hole casts, which is the observable of the images of M87* and Sgr A*.

## 2. Decision

- **`gravitation/kerr.hpp`**, on `spacetime::Kerr` with 0 ≤ a < M:
  - equatorial circular orbits: E, L and Ω in closed form; the photon, marginally bound and innermost stable orbits; the efficiency of a thin disc, 1 − E_ms (Bardeen, Press and Teukolsky 1972);
  - spherical photon orbits, ξ and η (Bardeen 1973; Teo 2003), and the radial potential R(r);
  - the shadow on a distant observer's sky at any inclination off the axis. Its edge is sampled counter-clockwise. Its area and centroid come by quadrature: dξ/dr < 0, so α increases along the orbits and A = (2/sin θ_o) ∫ β (−dξ/dr) dr. Also reported: its extent, and its least and greatest radii about the centroid.
- **Two results derived and checked.** Seen from the equator, the shadow's height is 2√27 M at every spin: η is stationary at r = 3M with η = 27M², whatever a. Seen from the axis of an extreme hole it is 4(1 + √2) M across: ξ = 0 at r = (1 + √2) M, where η + a² = 4(3 + 2√2) M². Over spins and inclinations, the mean diameter found on a grid lies between these and 2√27 M.
- **What stays out:** particular holes, their masses and distances, and the images, which are the astronomy domain's; and light from emitting matter traced to an image, left open.

## 3. Alternatives Considered

- **The shadow by ray tracing alone.** Rejected as the method, kept as the check: the closed forms give the edge exactly and at once, and rays traced through `geometry`'s geodesics from 1000 M confirm that photons just inside it fall in and those just outside escape.
- **Methods on `spacetime::Kerr`.** Rejected: `spacetime` holds exact solutions and their geometry. Orbits of particles and light about a hole are gravitation's "light propagation", as the README planned. `Kerr::isco` stays where it is and is used.
- **The area from the sampled polygon.** Rejected: its error falls only as the square of the number of samples. The quadrature is held to the polygon instead, to 1.3 × 10⁻⁷ with 7998 points.

## 4. Consequences

- **`check_physis_kerr`, 26 checks:**
  - Schwarzschild's orbits;
  - E = 1, dE/dr = 0 and E_ms = (1 − 2M/(3r_ms))^{1/2} at their orbits for spins to 0.99 in both senses;
  - the photon orbit where two formulas of different origin agree;
  - every circular orbit a geodesic, by Christoffel symbols from automatic differentiation;
  - spherical orbits as double roots of R;
  - the shadow's circle, area, extent, height and near-axis and extreme limits;
  - the rays traced.
- **What was found while building:** the sampled edge first ran clockwise, which the shoelace check caught.
- **Open:** images with emission (a thin disc, or a model of hot gas), which the rings that the Event Horizon Telescope measured need; light from orbits that cross the axis; the extreme hole itself.
