# quantum: Quantum Theory

*Status: draft (2026-11-13): the open two-level system; open systems of any finite dimension ([decision 0028](../development/decisions/0028-open-quantum-systems-of-finite-dimension.md)).* Sparse generators for many qubits and mean-field closures are planned (the infrastructure's [map of the mathematics](https://github.com/huangwanhong-maker/The-Science-Infrastructures/blob/main/docs/mathematics.md), §5).

[Matrix product states](matrix_product.md) support spin-chain observables, entanglement spectra, and real or imaginary time evolution with explicit truncation diagnostics.

[Quantum memory](process_tensor.md) covers correlated initial states, multi-time interventions, process reconstruction and diagnostics for truncating a transfer tensor expansion.

[Sampled channel divisibility](divisibility.md) bounds the distance to physical postprocessing in half diamond norm. It handles singular channels, identifies ambiguous predictions and turns a separating measurement into a test on fresh trials.

[Bosonic bath memory](heom.md) adds scaled hierarchical equations of motion with Matsubara, Padé and damped-mode correlations, hierarchy-wide operations, connected spectra and convergence checks against QuTiP.

The guide to [thermal generators and mean forces](thermal.md) compares energy-resolved and clustered Lindblad models, tracks heat and entropy production, and relates equilibrium conductance to current fluctuations. An oscillator example tests strong-coupling thermodynamics, local thermometry and transport as the cutoff increases.

[Gaussian bosonic systems](gaussian.md) cover continuous and periodic open dynamics, homodyne measurements, entanglement and two-time spectra. [Continuous monitoring and feedback](gaussian_monitoring.md) gives finite-exposure likelihoods, conditional covariances and steady control costs.

[Quantum measurement records](records.md) cover finite-dimensional counting and quadrature detection, noisy reports, feedback with classical memory, inference from later evidence and finite-time rare-event ensembles.

[Qubit noise spectroscopy](noise.md) reconstructs nonnegative spectral bands from finite pulse experiments. A diamond spin example tests predictions at held-out pulse counts and measures how harmonics outside the modeled band can bias the result.

[Liouvillian modes and measurement response](relaxation.md) isolate coalescing decay modes, compare transient growth to physical distinguishability, evaluate pulse and frequency sensitivity and bound errors in a two-phase model of a shelved emitter.

[Stationary currents](currents.md) connect relaxation modes to ordered cross correlations, noise spectra, periodically sampled counts and long-time cumulants. Multiple outputs can report the same event.

[Rare jump ensembles](rare.md) connect biased continuous-time records to driven Lindblad models. The examples estimate a rare photon tail and compare which changes in a drive, decay rate or output phase a counter can resolve.

## 1. Purpose

Quantum states and their dynamics, closed and open, for the sciences that need them: quantum optics, quantum information, chemistry, and the quantum neuromorphic models of neuroscience.

## 2. Concepts

- **An open system** is described by its density matrix, which obeys the GKSL master equation: a Hamiltonian part and, for each channel of loss, a jump operator L (Gorini, Kossakowski and Sudarshan 1976; Lindblad 1976). For a two-level system the density matrix is a Bloch vector in the unit ball, and the master equation is an affine flow on it, the optical Bloch equations, integrated exactly as a linear system of physis `dynamics`.
- **The generator as a matrix.** For a system of dimension n, ρ is written as the real vector of its 2n² real and imaginary parts and the generator 𝓛ρ = −i[H, ρ] + Σ_k (L_k ρ L_k† − ½{L_k†L_k, ρ}) as the real matrix of order 2n² that acts on it (ħ = 1, the rates inside the jump operators; Breuer and Petruccione 2002, Eq. 3.63). It keeps the trace and Hermitian matrices. Its eigenvalues lie in the closed left half-plane; a stationary state solves 𝓛ρ = 0 with tr ρ = 1, and is the only one exactly when one eigenvalue is at zero, which is reported; the gap is the slowest rate of relaxation; e^{𝓛t} is the propagator. *Caveat.* A source that writes a rate γ outside the dissipator has L = √γ times its operator, and one that writes a factor 2 outside has L = √(2κ) a: the usual source of factors of two.
- **Quantum trajectories** unravel the same evolution into pure states (Dalibard, Castin and Mølmer 1992; Carmichael 1993). Between detected jumps the unnormalised state evolves by the non-Hermitian effective Hamiltonian, and its squared norm is the probability that no jump has yet occurred. At a jump the state is reset by L. Averaged over trajectories, it is the density matrix.
- **The two descriptions agree.** The mean waiting time between photons of a trajectory is the inverse of the master equation's emission rate, a bond the checks test directly.

## 3. Content

| Header | Content |
|---|---|
| `two_level.hpp` | `TwoLevel` (Omega, Delta, gamma, gamma_phi); `exp2`, the exponential of a 2×2 complex matrix by Cayley and Hamilton; `effective_hamiltonian`, `no_jump_propagator`; `Bloch`, the master equation as a linear system; `stationary`, `excited`, `emission_rate` |
| `lindblad.hpp` | `Operator` (a complex matrix) with `dagger`, `trace`, `kron`, `power`, `expectation`; `pauli_x`, `pauli_y`, `pauli_z`, `lowering`, `annihilation(n)`, `basis_state`, `pure_state`; `exponential`; `Lindbladian`, `lindbladian(H, jumps)`; `spectrum`; `stationary` → `Stationary{state, dimension, gap}`; `evolved`, `propagator`, `stepped`; `purity`; `jump_path` → `JumpPath`, a pure state with its jumps (decision 0028) |
| [`noise.hpp`](include/physis/quantum/noise.hpp), [`noise_fit.hpp`](include/physis/quantum/noise_fit.hpp) | `noise::Sequence` and `Repeated` for finite filters, Gaussian attenuation and telegraph coherence. `noise::reconstruct` and `Information` for constrained inference, identifiability, leakage and experimental design |
| [`currents.hpp`](include/physis/quantum/currents.hpp) | `open::currents::Monitor` for signed jump reports, shot noise, finite gates, continuous and discrete spectra and cumulants through order eight |
| [`rare.hpp`](include/physis/quantum/rare.hpp), [`rare_paths.hpp`](include/physis/quantum/rare_paths.hpp) | `open::rare::Driven` for the stationary quantum Doob transform, directional current costs and finite-time importance sampling |
| [`rare_response.hpp`](include/physis/quantum/rare_response.hpp), [`rare_information.hpp`](include/physis/quantum/rare_information.hpp) | Stationary sensitivities, kinetic precision bounds and quantum information rates for Hamiltonian and jump perturbations |
| [`records.hpp`](include/physis/quantum/records.hpp) | `records::Instrument`, `count_bins`, `weak_step`, readout and control, filtering, retrodiction, additive statistics, Doob transform and field calibration ([guide](records.md)) |
| `registers.hpp` | `Gate1`, `Gate2`; namespace `gates` (`identity`, `x`, `y`, `z`, `h`, `s`, `t`, `phase`, `rx`, `ry`, `rz`, `product`, `adjoint`, `controlled`, `cnot`, `cz`, `swap`); `PauliMasks`, `pauli_masks`, `pauli_phase`, `pauli_operator`; namespace `local_channels` (`amplitude_damping`, `dephasing`, `depolarising`, `bit_flip`); `StateRegister` (`apply`, `apply_pauli`, `expectation`, `probability_one`, `probabilities`, `measure`, `sample`, `density`, `reduced`), `overlap`; `DensityRegister` (`apply`, `channel`, `replace`, `reset`, `expectation`, `zz`, `measure`, `sample`, `reduced`); `operator_of` (decision 0030, proposed) |
| `spin_models.hpp` | `PauliTerm`, `PauliSum`, `pauli_product`, `PauliMap`, `as_map`, `commutator`, `coefficient_norm`, `apply`, `energy`, `dense`; `Spectrum`, `diagonalise`, `evolve_exactly`, `propagator_of`; `apply_pauli_rotation`, `trotter_step`, `evolve_by_product_formula`, `product_formula_error_bound`; `transverse_field_ising_chain`, `transverse_field_ising_ground_energy`, `ising_with_couplings`, `xxz_chain`, `xx_open_ground_energy`; `Atom`, `van_der_waals`, `blockade_radius`, `rydberg_diagonal`, `rydberg_drive`, `rydberg`; `matrix_product`, `LocalRates`, `OpenSpinEvolution` (decision 0030, proposed) |

## 4. Checks

`tests/check_quantum.cpp`: `exp2` against calx's `expm` of the real form, on random matrices and a Jordan block; the propagator between detections against its closed form on resonance; the stationary Bloch vector against the exact flow run long, and, without dephasing, against the textbook population; the Bloch ball kept; the mean waiting time against the inverse emission rate.

`tests/check_lindblad.cpp` (23): the generator keeps the trace and Hermitian matrices, and a propagated state stays a state, for random Hamiltonians and jumps; spontaneous emission (the excited population e^{−γt}, the coherence, the spectrum {0, −γ, −γ/2 ± iω}, the lower level as the only stationary state, the gap γ/2); pure dephasing, whose stationary states are a space of dimension 2, reported as such; a driven atom at resonance (the stationary excited population Ω²/(γ² + 2Ω²) and the eigenvalues −γ/2 and −3γ/4 ± √(γ²/16 − Ω²) of Torrey 1949, which meet at γ = 4Ω); a damped oscillator from a coherent state (⟨a⟩ = α e^{−(κ/2 + iω)t}, ⟨a†a⟩ = |α|² e^{−κt}) and with a thermal bath (stationary ⟨a†a⟩ = n̄); two spins that do not interact, as the product of their states; the mean of quantum jumps of a driven, decaying atom against the master equation within its standard error, and a path of pure decay that jumps once at most.

`tests/check_registers.cpp` (12): gate identities (HZH = X, S² = Z, T² = S, CNOT through CZ, SWAP from three CNOTs) on a random state; Pauli expectations in place against Kronecker products; the density and state registers after one random circuit; a local Kraus channel against `kraus_apply`, the depolarising channel shrinking the Bloch vector by 1 − p; partial traces against `partial_trace_a` and `partial_trace_b`; the entanglement entropies of Bell, GHZ, W and product states; reset of one qubit of a Bell pair; teleportation over 400 runs; measurement's frequencies and collapse.

`tests/check_spin_models.cpp` (18): the transverse-field Ising ring's ground energy against the free-fermion sum (Pfeuty 1970); the open XX chain against its single-particle energies; the Heisenberg ring of four, and [H, Σ Z_i] = 0; the Pauli algebra and dense matrices against Kronecker products, the Rydberg diagonal bit by bit; one atom driven as sin²(Ωt/2), and two atoms within the blockade driven at √2 Ω to within 4(Ω/V)²; exact evolution keeping ⟨H⟩, the second-order product formula at order 2 and below the commutator bound of Childs et al. (2021); open evolution by Strang splitting against the exact GKSL propagator at order 2, with a qubit's T₁ and T₂.

[The record checks](tests/check_records.cpp) compare 243 word probabilities under a change of measure and verify the continuous homodyne limit against an [independent QuTiP and SciPy calculation](tests/reference_records.py).

[The rare-event checks](tests/check_rare.cpp) cover a blinking emitter, transport symmetry and gauge invariance. An [independent SciPy calculation](tests/rare_reference.py) checks 20 tilted generators and five complex information matrices, then compares a rare photon probability with propagation in count sectors.

## 5. Dependencies

physis `dynamics`; calx `linalg` (through `dynamics`, and directly in `lindblad.hpp`: the matrix exponential, eigenvalues and least squares) and `random` (the stream of a path of quantum jumps); in the checks `quadrature`.

## 6. References

- Gorini, V., Kossakowski, A. and Sudarshan, E. C. G. (1976), Completely positive dynamical semigroups of N-level systems, *J. Math. Phys.* 17, 821–825.
- Lindblad, G. (1976), On the generators of quantum dynamical semigroups, *Commun. Math. Phys.* 48, 119–130.
- Dalibard, J., Castin, Y. and Mølmer, K. (1992), Wave-function approach to dissipative processes in quantum optics, *Phys. Rev. Lett.* 68, 580–583.
- Carmichael, H. (1993), *An Open Systems Approach to Quantum Optics*, Springer.
- Plenio, M. B. and Knight, P. L. (1998), The quantum-jump approach to dissipative dynamics in quantum optics, *Rev. Mod. Phys.* 70, 101–144.
- Cohen-Tannoudji, C. and Dalibard, J. (1986), Single-atom laser spectroscopy: looking for dark periods in fluorescence light, *Europhys. Lett.* 1, 441–448.
- Breuer, H.-P. and Petruccione, F. (2002), *The Theory of Open Quantum Systems*, Oxford University Press.
- Torrey, H. C. (1949), Transient nutations in nuclear magnetic resonance, *Phys. Rev.* 76, 1059–1068.

## 7. Open Questions

1. **N-level systems and many qubits:** states and operators of general dimension, tensor products, Liouvillians as matrices, and their sparse exponentials through calx.
2. **Spin models** (Ising, transverse-field) with open dynamics, shared with `statistical_mechanics`, and their mean-field closures.
