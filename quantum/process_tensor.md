# Quantum memory, interventions and transfer tensors

Use `<physis/quantum/process_tensor.hpp>` for discrete-time dynamics of a finite system S coupled to a retained finite memory M. Each time interval applies the same completely positive trace-preserving (CPTP) map on S ⊗ M. A local intervention acts on S immediately **before** each interval. The system index is slow and the memory index fast. Joint initial states may already be correlated.

Three different questions motivate the interfaces.

| Question | Method |
|---|---|
| What happens for this particular sequence of operations? | `MemoryChannel::response` propagates the joint state, with cost linear in the sequence length for fixed dimensions. |
| How does the output depend on any intervention sequence of a given length? | `MemoryChannel::process` constructs an explicit process tensor. `ProcessTensor::reconstruct` estimates the same tensor from selected experimental branches. |
| Can a few unperturbed reduced maps predict later unperturbed maps? | `TransferTensors` fits a discrete convolution. The fit assumes time-translation invariance and uses a fixed initial memory state independent of system preparation. |

## A qubit with a retained SWAP partner

```cpp
#include <physis/quantum/process_tensor.hpp>
#include <array>

using namespace physis::quantum;
using namespace physis::quantum::open;

auto id = Operator::identity(2);
auto ground = .5*(id+pauli_z());     // computational |0>
auto excited = id-ground;
auto swap = .5*(kron(id,id)+kron(pauli_x(),pauli_x())+
                kron(pauli_y(),pauli_y())+kron(pauli_z(),pauli_z()));
MemoryChannel model(2, 2, {swap});
auto joint = kron(excited,ground);
auto process = model.process(joint,2);
auto controls = std::array{Intervention{id},Intervention{ground}};
auto output = process.response(controls);
auto probability = trace(output).real();    // 1. The second SWAP restores |1>.
auto direct = model.response(joint,controls);
auto diagnostics = process.audit();
auto maps = model.maps(ground,2);           // times 1 and 2
TransferTensors fit(2,maps);
auto prediction = fit.maps(12);
auto audit = certify_cptp(prediction.back(),2);
```

Each `Intervention` contains the Kraus operators belonging to **one** outcome, or to an operation with outcomes forgotten. Their sum of K†K must be ≤ I. The response is the unnormalised final density matrix. Its trace is the joint probability of the requested branches. Divide by that trace only for a possible event and only when a conditional state is wanted. Here “ground” names a chosen computational state. The channel interface imposes no energy ordering.

## Multi-time Choi convention

Following the [process tensor construction of Pollock et al.](https://arxiv.org/abs/1512.00589), cut the system wire before each update. Save its current state as one leg, introduce a pair in the unnormalised state Σᵢ |ii⟩, and send one half into the next update. The memory is only traced out at the end. For L interventions on a d-dimensional system the resulting matrix Υ has order d^(2L+1), trace d^L, and chronological legs

```text
[system before operation 0, output of operation 0,
 system before operation 1, output of operation 1, ..., final system].
```

In the unnormalised input-first Choi convention of `channels.hpp`, contracting an operation traces its two legs against J(operation)ᵀ. The entrywise implementation pairs equal row and column indices without complex conjugation. The resulting map is multilinear, including for entangled initial system and memory.

`audit()` works on X = Υ/d^L. A physical estimate is Hermitian, positive semidefinite, trace one and satisfies the causal trace constraints. Tracing out the last system must leave the shorter normalised process tensored with I/d. The implementation recursively checks each prefix and reports the largest Frobenius residual. The optional minimum eigenvalue tests the Hermitian part. Use `audit(false)` to skip the dense eigensolve. The product defect is the Frobenius distance from X to the product of its initial system marginal and successive two-leg channel marginals. For valid processes, zero corresponds to [operational Markov factorisation](https://arxiv.org/abs/1801.09811). The distance is a basis-independent diagnostic, with no claim of monotonicity under general processing.

### Tomography

`tomography_preparations(d)` returns d² projectors. It lists |i⟩ first, then for each i < j in lexicographic order the projectors on (|i⟩ + |j⟩)/√2 and (|i⟩ + i|j⟩)/√2. `reconstruct_map` uses their trace-one outputs in this order. For the full process, `tomography_branches(d)` returns d⁴ individual Kraus operators |prepare⟩⟨measure|, with measure the slow index and prepare the fast one. Each requires a separate trial setting. They do not form one jointly normalised instrument.

```cpp
auto probes = tomography_branches(2);
std::vector<Operator> table;
for (const auto& a : probes)
  for (const auto& b : probes)
    table.push_back(model.response(joint,std::array{Intervention{a},Intervention{b}}));
auto reconstructed = ProcessTensor::reconstruct(2,2,table);
```

The latest operation varies fastest. Keep the **unnormalised** output for each combination, including zeros. The inversion expands matrix units as linear combinations of the projectors, transposing each effect axis. Linear inversion amplifies experimental noise and need not return a physical process. Inspect the audit before interpretation. No physicality projection, regularisation, statistical uncertainty model or adaptive control tree is included.

## Transfer tensors

For cumulative maps Eₙ measured at a uniform spacing with E₀ the identity, the [Cerrillo–Cao transfer tensors](https://arxiv.org/abs/1307.7743) satisfy

```text
Tₙ = Eₙ − Σ_{k=1}^{n−1} Tₖ Eₙ₋ₖ
Eₙ ≈ Σ_{k=1}^{min(n,L)} Tₖ Eₙ₋ₖ .
```

Juxtaposition means map composition. Internally the code reshuffles Choi entries to row-major Liouville matrices before multiplication. `kernel(k)` returns the Choi representation at lag k, starting at 1. Kernels need not be channels. Both `maps` methods return cumulative maps at steps 1 through count, omitting E₀. `fit.maps(count, depth)` uses all fitted lags by default. The recurrence requires no inverse of Eₙ and recovers the supplied sequence at full depth. Extrapolation can be unstable and violate positivity. Check held-out maps and CPTP conditions at every required time. A finite environment dimension does not ensure finite kernel support.

## Independent checks and interpretation

[The checks](tests/check_process_tensor.cpp) include two distinguishing cases.

- A channel measures system and memory bits (a,b), then prepares (a AND b,a). For memory initialised to zero, every unperturbed map resets the system to zero. Its later transfer tensors vanish, exactly as in a fresh reset channel. Preparing |1⟩ before the second update reveals the initial bit in the retained-memory model. The two possible output states have trace distance one. This is memory invisible to any witness based only on the unperturbed maps.
- A coherent excitation exchange of angle π/4 gives signed amplitudes cos(nπ/4) when the partner starts at |0⟩. Equatorial trace distance revives by two in total over eight steps. A two-lag forecast incorrectly assigns excited population −1/8 at step three. A genuine SWAP instead has an exact two-lag recurrence, verified over 46 unseen steps.

A damped exchange reference was independently evaluated with QuTiP 5.4.0 and a direct SciPy matrix exponential. The following computation gives joint branch probability 0.4962914427102497. The tests compare the full complex output, reconstruct a two-slot process from 256 branches, and check a rotation and complex projector outside the probe table.

```python
import qutip as q
import numpy as np
from math import sqrt

zero, one = q.basis(2,0), q.basis(2,1)
I, X, Y = q.qeye(2), q.sigmax(), q.sigmay()
k = q.tensor
U = (-.47j/2*(k(X,X)+k(Y,Y))).expm()
ket = sqrt(.6)*k(zero,zero) + np.exp(.7j)*sqrt(.4)*k(one,one)
rho = ket.proj()
D = [zero.proj()+sqrt(.82)*one.proj(), sqrt(.18)*zero*one.dag()]
for A in [(-.22j*Y).expm(), (I+Y)/2, zero.proj()+.8j*one.proj()]:
    V = U*k(A,I)
    rho = V*rho*V.dag()
    rho = sum(k(I,L)*rho*k(I,L.dag()) for L in D)
print(rho.ptrace(0).full(),rho.tr())
```

## Limits and research directions

A single joint channel can encode a repeated interaction with fresh ancillas through its Kraus representation. [Ciccarello et al.](https://arxiv.org/abs/2106.11974) review microscopic collision models and continuous limits. The explicit process here costs O(d^(4L+2)) entries, with an additional memory-dimension squared during construction. The default largest matrix order is 1024 for explicit tensor generation or tomography, adjustable by the final argument. Direct branch propagation avoids that exponential dependence.

Recent directions include [time-invariant process tensor compression with matrix product operators](https://arxiv.org/abs/2603.06840) and [learning memory kernels from gate dynamics](https://arxiv.org/abs/2601.07934). For measurement sequences a [multi-time kernel](https://arxiv.org/abs/2007.03234) contains information missing from single-time transfer tensors. The present implementation keeps explicit small processes and single-time extrapolation separate. It assumes a stationary step for the simulator, finite dimensions and exact local control, and makes no inference about continuous-time divisibility between samples.
