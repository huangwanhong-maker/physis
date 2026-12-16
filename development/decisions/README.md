# Decision Log

Each record captures one decision that shapes the structure, interfaces or tooling of physis.

- Records are numbered and never rewritten.
- When a decision changes, a new record supersedes the old one, and the old record's status is updated to point to it.

## 1. Index

| No. | Decision | Status |
|---|---|---|
| [0001](0001-record-architecture-decisions.md) | Record architecture decisions | Accepted |
| [0002](0002-scope-boundaries-and-dependencies.md) | Scope, boundaries and dependencies | Accepted |
| [0003](0003-provisional-javascript-stand-in.md) | A provisional JavaScript stand-in | Accepted, provisionally |
| [0004](0004-the-continuum-units-and-dynamics.md) | The continuum: new modules, and the first C++ in units and dynamics | Accepted, provisionally |
| [0005](0005-symmetry-spacetime-fields-and-gauge.md) | Symmetry, spacetime, fields, gauge and quantum gravity | Accepted, provisionally |
| [0006](0006-the-generation-of-spacetime-by-field-theories.md) | The generation of spacetime by field theories | Accepted, provisionally |
| [0007](0007-exact-z2-contraction-and-finite-heat-bath.md) | The exact contraction of ℤ₂ gauge theories, couplings by 2-cell, and the heat bath of finite groups | Accepted, provisionally |
| [0008](0008-cochains-hodge-and-the-sphere.md) | Cochains and the Hodge decomposition; points on the sphere | Accepted, provisionally |
| [0009](0009-rotations-frames-and-the-two-body-problem.md) | Rotations, moving frames and their holonomy; the two-body problem | Accepted, provisionally |
| [0010](0010-potential-fields.md) | Potential fields outside a sphere, their spectra, and random fields with a given spectrum | Accepted, provisionally |
| [0011](0011-point-groups-stranded-fields-and-reaction-kinetics.md) | Point groups, stranded field theories on finite groups, and reaction kinetics | Accepted, provisionally |
| [0012](0012-fields-as-sections.md) | Fields as sections, geometric complexes, and the first balance law | Accepted, provisionally |
| [0013](0013-discrete-mechanics-and-the-law-of-a-field-known-in-part.md) | Discrete mechanics, rigid bodies, and the covariance of a random potential field | Accepted, provisionally |
| [0014](0014-articulated-bodies-in-the-plane-and-compliant-contact.md) | Articulated bodies in the plane, and compliant contact | Accepted, provisionally |
| [0015](0015-stationary-random-fields.md) | Stationary random fields read at any point | Accepted, provisionally |
| [0016](0016-kinematic-waves-master-equations-and-reaction-diffusion.md) | Kinematic waves, master equations, and reaction–diffusion on graphs | Accepted, provisionally |
| [0017](0017-bodies-in-a-fluid-and-lagrangian-dynamics.md) | Bodies in a fluid, and the Euler–Lagrange equations solved for the acceleration | Accepted, provisionally |
| [0018](0018-composition-lumping-hybrid-processes-and-memory.md) | Open systems composed, what coarse descriptions forget, hybrid processes, memory, and fields on cells | Accepted, provisionally |
| [0019](0019-triangle-surfaces-their-sections-and-solids.md) | Triangle surfaces in space: their sections, the solids they bound, and close pairs of points | Accepted, provisionally |
| [0020](0020-chains-on-a-classified-set-and-the-probability-of-a-record.md) | Chains on a classified set, and the probability of a record of events | Accepted, provisionally |
| [0022](0022-the-laws-beneath-physical-computing.md) | The laws beneath physical computing: chaos and bifurcations, waves and rotating flow, networks of conductances, fluctuations, kinetics of any form and dual rails | Accepted, provisionally |
| [0023](0023-h3.md) | H3, the hexagonal grid of the Earth | Accepted, provisionally |
| [0024](0024-polygons-triangulated.md) | Polygons triangulated: by ears, and their constrained Delaunay triangulation | Accepted, provisionally |
| [0025](0025-clipping-insets-and-rays.md) | Clipping, insets and rays: a lot's envelope and a ray toward the Sun | Accepted, provisionally |
| [0026](0026-roofs-as-straight-skeletons.md) | Roofs as straight skeletons: the lower envelope of slabs over the motorcycle graph | Accepted, provisionally |
| [0027](0027-a-stated-tolerance-for-kirchhoff-networks.md) | A stated tolerance for Kirchhoff networks | Accepted |
| [0028](0028-open-quantum-systems-of-finite-dimension.md) | Open quantum systems of finite dimension: the GKSL generator as a matrix, its stationary state, spectrum and propagator, and quantum jumps | Accepted, provisionally |
| [0029](0029-networks-of-conduits.md) | Networks of conduits with monotone laws: Kirchhoff's current law with an increasing loss on each edge (pipes, pumps), by Todini and Pilati's global gradient algorithm | Accepted, provisionally |
| [0030](0030-the-laws-beneath-every-family-of-physical-computing.md) | The laws beneath every family of physical computing: the modules `optics` and `electromagnetism` begun, delays and observers, shallow and layered flows, heat beyond Fourier, spin models and Langevin dynamics, adaptive networks, gene expression, registers of qubits, lattices, hysteresis, nematics, sheaves and threshold cascades | Proposed |
| [0031](0031-cold-matter-and-stars-in-equilibrium.md) | Cold matter and stars in equilibrium: `thermodynamics` begun with the degenerate Fermi gas and cold barotropes in the enthalpy, with their speed of sound; `gravitation` begun with the Lane–Emden equation, spherical equilibria Newtonian and by Tolman, Oppenheimer and Volkoff, and the heaviest star | Proposed |
| [0032](0032-orbits-and-light-about-a-kerr-black-hole.md) | Orbits and light about a Kerr black hole: circular orbits, the photon, marginally bound and innermost stable orbits and a thin disc's efficiency; spherical photon orbits; the shadow on a distant observer's sky, its area by quadrature, held to rays traced through the metric | Proposed |
| [0033](0033-the-grey-atmosphere-and-the-h-function.md) | The grey atmosphere and the H-function: `radiation` begun with Chandrasekhar's H-function at any albedo from its explicit integral, σ from the SI's constants, and Milne's problem solved exactly (the emergent intensity, Hopf's constant and function, the surface temperature), with Eddington's approximation and the quadratic limb law that fits it | Proposed |
| [0034](0034-the-mechanics-of-flight-in-space.md) | The mechanics of flight in space: a field's flow with its derivative; transfers, encounters, relative motion, first orbits, low thrust, the restricted three-body problem, perturbations, regularisation and entry in `mechanics`; N bodies, extended bodies, post-Newtonian and secular motion in `gravitation`; `control` begun | Proposed |

## 2. Template

```markdown
# NNNN. Title

- **Status:** Proposed | Accepted | Superseded by NNNN
- **Date:** YYYY-MM-DD
- **Decided by:** …

## 1. Context
## 2. Decision
## 3. Alternatives Considered
## 4. Consequences
```
