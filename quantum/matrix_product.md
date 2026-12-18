# Entanglement and time evolution of open spin chains

Use `<physis/quantum/matrix_product.hpp>` for pure qubit chains with modest Schmidt ranks. The register and gate conventions carry over. Site 0 is the leftmost, most significant spin. A two-site gate beginning at site i acts on (i, i+1), with i first in its tensor product.

```cpp
#include <physis/quantum/matrix_product.hpp>

using namespace physis::quantum;

auto h = xxz_chain(6, .5, 0., false);  // open XX chain, Pauli convention
auto bonds = bond_hamiltonians(h);
MatrixProductState psi("010101");
auto run = tebd(psi, bonds, 1., 100, BondLimit{32, 1e-12});
auto entropy_nats = psi.entropy(3);      // sites 0,1,2 versus 3,4,5
auto z2 = psi.expectation("IIZIII");
auto energy = psi.energy(h);
auto backward = tebd(psi, bonds, -1., 100);
auto return_probability = std::norm(psi.amplitude("010101"));
```

For longer chains, supply one Hermitian `Operator(4)` per bond. This avoids the machine-word size limit of `PauliSum` masks. For example, a 96-site open XX model with coupling J has 95 copies of `J*(pauli_operator("XX")+pauli_operator("YY"))`. Products of Pauli letters in `expectation` also work on long chains. Dense conversion via `MatrixProductState::from(StateRegister, limit)` or `dense_register()` costs exponentially in length. Export defaults to a 20-site guard.

## Representation and error controls

For each bit string, multiply the matrices selected at each site. The two outer bond dimensions are one. With N spins and maximum internal dimension χ, storage is O(Nχ²). A Pauli expectation or overlap by successive transfer contractions costs O(Nχ³). `bra.overlap_amplitude(ket)` returns the complex inner product.

On the left of a moving centre, tensors have orthonormal columns when the physical and left indices are grouped. On the right, they have orthonormal rows when the physical and right indices are grouped. Consequently a local singular value decomposition at the centre is a Schmidt decomposition of the full state. A one-sided complex Jacobi algorithm handles rectangular matrices directly. A sweep over the columns of a balanced two-site matrix costs O(χ³). The solver throws if 100 sweeps fail to converge.

- `schmidt(k)` returns the descending nonzero **probabilities** p at the cut after k sites, with 1 ≤ k < N. `entropy(k)` is −Σ p log p, bounded by log χ at that cut.
- `apply(Gate1, i)` normalises the result and returns its previous norm. For a measurement filter the squared norm is the branch probability. A zero state is rejected.
- `apply(Gate2, i, limit)` returns the retained rank, discarded probability and pre-truncation norm. `BondLimit{maximum, discard}` removes the smallest Schmidt weights up to the specified tail probability, then enforces the hard rank cap. A zero cap means unlimited. The cap can force larger loss. A numerical floor of eight double-precision epsilons on normalised singular amplitudes applies even with default limits and when moving the centre.
- For **one** split the squared overlap with the exact normalised gate output is 1 − discarded. For a sequence, `largest_discard`, `summed_discard` and `peak_bond` are diagnostics. Repeated truncations can accumulate coherently. Test convergence of each observable independently in time step and rank.

## Real and imaginary time

Use H in angular frequency units with ℏ = 1 and time in matching units. `bond_hamiltonians` accepts adjacent two-site terms, shares interior one-body terms equally over neighbouring bonds, assigns endpoint terms to their only bond, and places a constant on the first bond. A term spanning nonadjacent sites is rejected.

Each time-evolving block decimation (TEBD) step sweeps forward and backward, applying a half step on every bond in each direction. This symmetric splitting gives second-order error at fixed total time in the absence of truncation. Local gates use the spectral decomposition of the four-dimensional Hamiltonians. A common real energy offset is removed before testing Hermiticity and diagonalising, then carried separately as a phase or log scale. This keeps weak couplings resolvable next to a large scalar term. Real-time gates are exp(−i H Δt/2). Negative times are allowed.

For `tebd(psi, bonds, tau, steps, limit, ChainTime::imaginary)`, each gate is exp(−H Δτ/2), with τ ≥ 0. The minimum local eigenvalue is shifted out and its scale restored in `log_norm`. This records the log norm of the unnormalised, successively truncated product, including the square root of each retained weight. Large steps can still underflow excited components. Ground state projection needs initial overlap and sufficient time relative to the inverse gap. Check saturation, time-step dependence and rank dependence. A finite-time energy alone cannot establish ground state convergence.

## Independent checks

[The tests](tests/check_matrix_product.cpp) compare complex circuits with a dense register, Schmidt weights with reduced density spectra, Bell-state compression with its exact fidelity, a probability of 10⁻²⁰ with its analytic value, and GHZ correlations across 96 sites. In the one-excitation sector of the open XX chain the hopping is 2J. The independent sine modes have wave numbers πm/(N+1) and energies 4J cos k. For N = 96, J = 0.29, t = 1.1, one excitation at site 2 and 64 steps, the maximum complex amplitude error is about 4.0 × 10⁻⁶ with rank two.

A full 32-dimensional matrix exponential provides a separate reference. The following Python fragment generates the expected complex amplitude, magnetisation, entropy across the second bond, and imaginary-time energy. The measured entropy error falls by a factor 3.9997 from 32 to 64 steps.

```python
from functools import reduce
import numpy as np
from scipy.linalg import expm

X, Y, Z = np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.diag([1,-1])
def op(i, a, b=None):
    row = [np.eye(2)]*5
    row[i] = a
    if b is not None:
        row[i+1] = b
    return reduce(np.kron, row)

H = sum(.37*(op(i,X,X)+op(i,Y,Y)+.83*op(i,Z,Z)) for i in range(4))
H = H+.23*op(0,X)-.19*op(1,Y)+.58*op(2,Z)+.12*op(3,Y,X)
psi = expm(-.71j*H)[:,10]    # |01010>
p = np.linalg.svd(psi.reshape(4,8), compute_uv=False)**2
print(psi[10], psi.conj()@op(2,Z)@psi, -p@np.log(p))
phi = expm(-.7*H)[:,10]
phi /= np.linalg.norm(phi)
print(phi.conj()@H@phi)
```

## Method choices

[Vidal's efficient simulation criterion](https://arxiv.org/abs/quant-ph/0301063) connects the cost of spin-chain simulation to entanglement. [His time-evolution algorithm](https://arxiv.org/abs/quant-ph/0310089) combines local gates with adaptive Schmidt truncation. This implementation uses the same local decomposition and a symmetric sweep schedule. Variational energy minimisation by [DMRG](https://arxiv.org/abs/1008.3477) can avoid a long imaginary-time projection. [Paeckel et al.](https://arxiv.org/abs/1901.05824) compare product formulae, Krylov methods and time-dependent variational projection, including errors for long-range interactions.

Recent directions include [matrix-product operators as general-purpose compressed linear algebra](https://arxiv.org/abs/2601.03035) and [heuristics for two-dimensional spin dynamics](https://arxiv.org/abs/2511.23438). These extensions remain open here. Entanglement growth can make even one-dimensional quenches exponentially expensive. This implementation has no symmetry blocks, periodic closure, long-range evolution, finite-temperature purification or guarantee that a small fixed bond dimension captures late-time dynamics.
