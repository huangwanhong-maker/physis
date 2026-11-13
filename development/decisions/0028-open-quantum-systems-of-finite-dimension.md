# 0028. Open Quantum Systems of Finite Dimension

- **Status:** Accepted, provisionally (2026-11-13).
- **Decided by:** the user, who asked that the infrastructure's work on dynamical systems cover "both classical, and (open) quantum" ones, and Claude. The infrastructure's ADR 0103.

## 1. Context

`quantum` held the open two-level system: its master equation as an affine flow on the Bloch vector, and its trajectories. Its README named the next step as an open question: states and operators of general dimension, tensor products, and Liouvillians as matrices.

The infrastructure founded kinesis, a foundation for dynamical systems, whose language declares an open quantum system by a Hamiltonian and jump operators on a product of factors (a spin and a cavity, say). kinesis studies what a generator does over time; the generator of Gorini, Kossakowski, Sudarshan and Lindblad is a law of physics, and by the rule between the two libraries it is written here.

## 2. Decision

1. **`quantum/lindblad.hpp`** holds open systems of any finite dimension:
   - operators as complex matrices, with the adjoint, the trace, the Kronecker product, powers and expectations; the Pauli matrices, the lowering operator, the annihilation operator of an oscillator cut at a level, basis states and pure states;
   - the generator 𝓛ρ = −i[H, ρ] + Σ_k (L_k ρ L_k† − ½{L_k†L_k, ρ}), with ħ = 1 and the rates inside the jump operators, as the real matrix of order 2n² that acts on the real and imaginary parts of ρ;
   - its spectrum; its stationary state, by least squares on 𝓛ρ = 0 and tr ρ = 1 together, with the number of eigenvalues at zero reported, since the stationary state is unique only when that number is one; the gap;
   - the propagator e^{𝓛t} by calx's matrix exponential, and a state evolved or stepped by it;
   - the purity of a state;
   - quantum jumps: a pure state under the non-Hermitian H_eff = H − (i/2) Σ L_k†L_k, exact over a step, with a jump placed at the end of the step in which the norm crossed its drawn level.
2. **The two-level system stays** as it is, in `two_level.hpp`: it is the case n = 2 written on the Bloch vector, with closed forms the general header does not have.
3. **One convention for rates.** A source that writes a rate γ outside the dissipator has L = √γ times its operator; one that writes a factor 2 outside has L = √(2κ) a. The header says so, since this is the usual source of factors of two.

## 3. Alternatives Considered

- **In kinesis, with the language that declares such systems.** The generator is physics: it belongs with the two-level system and with the trajectories already here. kinesis reads a declaration into this header's operators and asks this header for what the generator does.
- **Superoperators as complex matrices of order n².** The real form of order 2n² serves calx's real linear algebra as it stands (its exponential, its eigenvalues, its least squares), at the cost of a factor of four in memory, which does not matter at the dimensions meant.
- **The stationary state as an eigenvector at zero.** An eigenvector says nothing when the eigenvalue is repeated. Least squares with the trace gives a state in every case, and the count of eigenvalues at zero says whether it is the only one.
- **Sparse generators and Krylov exponentials.** Wanted for many qubits. The cost here is that of dense matrices of order 2n², fit for n up to a few tens; the sparse form is left for when a system asks for it.

## 4. Consequences

- 23 checks (`quantum/tests/check_lindblad.cpp`) against closed forms: the generator keeps the trace and Hermitian matrices, and a propagated state stays a state; spontaneous emission (populations, coherence, the spectrum {0, −γ, −γ/2 ± iω}, the gap γ/2); pure dephasing, whose stationary states are a space of dimension 2, which is reported; a driven atom at resonance (the stationary population Ω²/(γ² + 2Ω²) and Torrey's eigenvalues, which meet at γ = 4Ω); a damped oscillator from a coherent state, and with a thermal bath; two spins that do not interact; and the mean of quantum jumps against the master equation within its standard error.
- The README's first open question is answered in part: general dimension, tensor products and the generator as a matrix are written; sparse exponentials are not.
- Not written: measurement and its records; mean-field closures; time-dependent Hamiltonians; the adjoint generator on observables as an object of its own.
