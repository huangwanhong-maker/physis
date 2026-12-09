# 0030. The Laws beneath Every Family of Physical Computing: Light, Magnetisation, Delays and Observers, Shallow and Layered Flows, Heat beyond Fourier, Spin Models, Adaptive Networks, Gene Expression, Registers of Qubits, Lattices, Hysteresis, Nematics, Sheaves and Threshold Cascades

- **Status:** Proposed, awaiting the user's review (2026-12-10).
- **Date:** 2026-12-10
- **Decided by:**
  - **The request.** The user asked the infrastructure to implement a simulator for every substrate of their monograph *Emerging Computing for Climate Change* (82 chapters) and of their four chemistry-computing and five fluid-computing manuscripts that can be simulated: "Then implement all ones's simulators that can implement", and "please comprehensively implement" ([ADR 0218](https://github.com/huangwanhong-maker/Noetarium-The-Science-and-Humanity-Infrastructure/blob/main/development/decisions/0218-a-simulator-for-every-family.md), proposed).
  - **What Claude did.** Decision 0022 applied: everything those simulators need that names no device was written here first, with its checks, and this record.

## 1. Context

Decision 0022 gave the fluids, chemical and molecular families what they stood on. The monograph names fourteen more families of substrates: light in meshes, delay loops and combs; magnets and spin waves; memristors; p-bits and thermodynamic samplers; oscillator machines; heat that is switched, rectified and stored; the solid Earth, plasmas and power grids as computers; quantum registers; cells, tissues and networks that adapt; lattices of springs, hysterons and liquid crystals. Each needs physics that names no device: the propagation of light, the motion of a magnetisation, a delay equation, an observer of a linear system, a shallow layer over a bed, a free boundary, heat with a finite speed, a spin model with its dynamics, a network whose conductances follow their flows, a promoter that switches, a register of qubits, a lattice's bands, a hysteron, a nematic director. None was in physis.

## 2. Decision

Two modules are new: `optics`, and `electromagnetism`, which was planned and begins with the magnetisation. The other headers join existing modules.

| Module | Header | Content | Checks |
|---|---|---|---|
| `optics` (new) | `unitary_meshes.hpp` | Mach–Zehnder elements, Reck's and Clements's decompositions of any unitary, and the singular-value decomposition by which two meshes and a column of attenuators realise any matrix | `check_physis_unitary_meshes` (18): Clements exact to 1.4 × 10⁻¹⁵ |
| `optics` | `propagation.hpp` | Fields in one and two transverse dimensions propagated by the angular spectrum and Fresnel's kernel, thin masks, and pulses in a fibre by the split-step method (Goodman, Agrawal) | `check_physis_propagation` (22) |
| `optics` | `detection.hpp` | Photodetection: Poisson photoelectrons, responsivity, Johnson and shot noise, the bits a detector resolves, the standard quantum limit per sample | `check_physis_detection` (14) |
| `electromagnetism` (new) | `magnetisation.hpp` | The macrospin by the Landau–Lifshitz–Gilbert equation with Slonczewski's torque and a thermal field, chains of exchange-coupled spins and their spin waves, Thiele's equation of a rigid texture | `check_physis_magnetisation` (27) |
| `dynamics` | `delay.hpp` | Delay differential equations by the method of steps, their linear stability and Hopf points | `check_physis_delay` (12) |
| `dynamics` | `phase_oscillators.hpp` | Phase models with injection locking at harmonics: the oscillator Ising and Potts machines, their Hessians and equilibria | `check_physis_phase_oscillators` (14) |
| `dynamics` | `inertial_oscillators.hpp` | The second-order Kuramoto model with governors: the swing equation of a power network and its aggregate frequency response | `check_physis_inertial_oscillators` (17) |
| `dynamics` | `observers.hpp` | Observability by rank, the Popov–Belevitch–Hautus test, Gramians, Luenberger observers, the Kalman–Bucy observer of a scalar state | `check_physis_observers` (13) |
| `continuum` | `lattice_boltzmann.hpp` | The D2Q9 lattice Boltzmann method with BGK collisions, forcing by Guo's scheme and porous media by Brinkman's term | `check_physis_lattice_boltzmann` (18): Poiseuille, Brinkman to second order |
| `continuum` | `adjoint_design.hpp` | The damped wave equation in a medium of varying speed, and the gradient of a misfit with respect to the medium by one discrete adjoint solve: inverse design | `check_physis_adjoint_design` (8): the adjoint against finite differences to 1.7 × 10⁻⁸ |
| `continuum` | `shallow_water.hpp` | de Saint-Venant's equations with a bed and friction, well balanced at rest, and the exact dam breaks | `check_physis_shallow_water` (14) |
| `continuum` | `barotropic.hpp` | The barotropic quasi-geostrophic equation on a β-plane, Rossby waves, and a nudging observer of it | `check_physis_barotropic` (16) |
| `continuum` | `stefan.hpp` | The two-phase Stefan problem: Neumann's similarity solution and the enthalpy method held to it | `check_physis_stefan` (10) |
| `continuum` | `hyperbolic_heat.hpp` | Heat with a finite speed: Cattaneo and Vernotte's law, its waves and their damping | `check_physis_hyperbolic_heat` (10) |
| `continuum` | `layered_waves.hpp` | Waves at vertical incidence through layers of different impedance: reflection and transmission, the impulse response by layer stripping, and a field line of varying density | `check_physis_layered_waves` (17) |
| `continuum` | `magnetohydrodynamics.hpp` | The three branches of linear waves, the shear Alfvén wave along a field line of varying density, the resistive scales and the Rutherford equation of an island's width | `check_physis_magnetohydrodynamics` (15) |
| `continuum` | `kuramoto_sivashinsky.hpp` | The Kuramoto–Sivashinsky equation, pseudo-spectral with exponential time differencing | `check_physis_kuramoto_sivashinsky` (6) |
| `statistical_mechanics` | `ising.hpp` | The Ising model with arbitrary couplings: exact enumeration, cuts, QUBO written as Ising, Glauber's and Metropolis's single-site dynamics as Markov chains with their detailed balance checked | `check_physis_ising` (18) |
| `statistical_mechanics` | `langevin.hpp` | Linear stochastic differential equations sampled exactly (Van Loan's method), the stationary law by Lyapunov's equation, the work on the system and the heat to the bath | `check_physis_langevin` (18) |
| `statistical_mechanics` | `heat_chains.hpp` | Chains of particles with harmonic, quartic and on-site potentials between two baths: conductance, rectification and negative differential thermal resistance | `check_physis_heat_chains` (10) |
| `statistical_mechanics` | `replicator.hpp` | The replicator–mutator equation of two types, the Moran and Wright–Fisher processes of a finite population, Eigen's quasispecies threshold | `check_physis_replicator` (24) |
| `discretisation` | `adaptive_networks.hpp` | Networks whose conductivities adapt to their flows (Tero's *Physarum*, Hu and Cai's vessels, channels scoured by what runs through them) on Kirchhoff's solver | `check_physis_adaptive_networks` (22) |
| `discretisation` | `contrastive.hpp` | Energy-based systems that learn: equilibrium propagation and coupled learning, their gradients against the exact one | `check_physis_contrastive` (12) |
| `chemistry` | `gene_expression.hpp` | The two-state telegraph promoter, bursty expression and Hill regulation: moments, Fano factors and the beta–Poisson law | `check_physis_gene_expression` (19) |
| `chemistry` | `pumping.hpp` | The stochastic pump: currents pumped by rates driven round a loop, as the line integral of a connection independent of the speed | `check_physis_pumping` (15) |
| `chemistry` | `timescales.hpp` | The elimination of fast variables from nonlinear kinetics: Tikhonov's slow manifold and its first correction, Michaelis and Menten among the cases | `check_physis_timescales` (9) |
| `quantum` | `registers.hpp` | Registers of qubits as vectors and density matrices, the standard gates in place, Pauli strings, partial traces, reset, local channels and measurement | `check_physis_registers` (12) |
| `quantum` | `spin_models.hpp` | Hamiltonians of spin-½ lattices as sums of Pauli strings: exact diagonalisation, time evolution exactly and by the second-order product formula with its error bound, open evolution by Strang splitting | `check_physis_spin_models` (18) |
| `mechanics` | `lattices.hpp` | Mass–spring lattices: Bloch bands in one and two dimensions, the finite chain's forced response, the Su–Schrieffer–Heeger chain and the honeycomb's valley flux, chains of bistable elements and their transition fronts | `check_physis_lattices` (22) |
| `statistical_mechanics` | `hysteresis.hpp` | Hysterons, the Preisach model with its memory and Everett function, interacting hysterons and their transition graphs | `check_physis_hysteresis` (19) |
| `continuum` | `nematic.hpp` | Nematics in the one-constant approximation: the Fréedericksz transition of a cell, the relaxation of its director, defects of a planar director as charged particles | `check_physis_nematic` (17) |
| `discretisation` | `sheaves.hpp` | Cellular sheaves of real vector spaces on a graph: the coboundary, the sheaf Laplacian and cohomology, harmonic extension and sheaf diffusion; connection sheaves, whose frustration measures the holonomy of their cycles (Hansen and Ghrist, Singer and Wu) | `check_physis_sheaves` (16): the constant sheaf's graph Laplacian, rank–nullity, the frustration 2 − 2 cos(θ/m) of a cycle |
| `statistical_mechanics` | `threshold_cascades.hpp` | Threshold cascades on graphs (Granovetter, Watts, Centola and Macy) with a committed set: the final adopted set as the least fixed point of a monotone map, its closed forms on the complete graph and the ring lattice, and Granovetter's mean field | `check_physis_threshold_cascades` (11) |

Three choices were made on the way:

1. **Provisional where a second user is not yet in sight.** `ising.hpp`, `langevin.hpp` and `phase_oscillators.hpp` say in their headers that they were added for the physical-computing domain. Each is general, but the module's planned ensembles and spin models (Heisenberg, transverse-field) may yet absorb them.
2. **`electromagnetism` begins with the magnetisation, not with Maxwell's equations.** Its plan stays: Maxwell's equations, potentials and gauges, radiation, fields in media, and on complexes by discrete exterior calculus. A magnetisation's dynamics needs none of them in the macrospin limit, and it was the first thing asked of the module.
3. **What the domain still holds, to come here.** Some laws were written in the domain for want of time, each marked there: coanda's mean passage time and porous's self-dual lattice, Preisach relays and effective-medium conductance (`statistical_mechanics`, `discretisation`); the Korteweg–de Vries soliton and the Lugiato–Lefever equation (`continuum`, `optics`); flux-form shallow water and the erodible tube network (`continuum`, `discretisation`); Bose occupation (`statistical_mechanics`).

## 3. Alternatives Considered

- **These methods in the domain.** Rejected, as in decision 0022: they name no device.
- **A new foundation for optics.** Rejected: propagation, detection and meshes are physics, and the domains of the Earth will need the same propagation for radiation.
- **A general Maxwell solver before the magnetisation.** Rejected for now: no family asked for one.

## 4. Consequences

- physis gains two modules and 33 headers with as many check programs, 513 checks, all passing. The last two, `sheaves.hpp` and `threshold_cascades.hpp`, came with the domain's provisional `language` family.
- The planned `electromagnetism` is begun; the planned spin models of `statistical_mechanics` and the planned delay and stochastic dynamics of `dynamics` are written in part.
- Open: whether `sheaves.hpp`, which computes on real stalks, and morphe's exact sheaf cohomology over ℚ should share one interface; the moves listed in §2.3; a Maxwell solver; Heisenberg and transverse-field models in `statistical_mechanics` beside the quantum ones in `quantum/spin_models.hpp`.
