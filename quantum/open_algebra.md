# Algebra and counting in finite open quantum systems

[open_algebra.hpp](include/physis/quantum/open_algebra.hpp) and [counting.hpp](include/physis/quantum/counting.hpp) work with the existing `physis::quantum::Operator` and `Lindbladian`. They identify a generator from its Choi derivative, determine which operators and subsystems remain protected, project an initial state onto its stationary component, and compute statistics of resolved jump records. Functions live in `physis::quantum::open`. Link `physis::quantum`, `calx::linalg` and `calx::random` with C++20.

```cpp
#include <physis/quantum/counting.hpp>
#include <array>
#include <iostream>

int main() {
  using namespace physis::quantum;
  // Spontaneous emission and incoherent pumping in the (up,down) basis.
  auto a = lowering();
  auto l = lindbladian(Operator(2),{std::sqrt(1.3)*a,std::sqrt(0.6)*dagger(a)});
  auto p = open::ergodic_projection(l);
  auto steady = p.apply(basis_state(2,0));
  std::array efficiency{1.,0.};
  auto counts = open::count_moments(l,steady,4.,efficiency);
  std::cout << counts.mean << " " << counts.variance << " "
            << open::intensity_correlation(l,steady,0.73,efficiency) << '\n';
  calx::random::Stream rng(17,0,0,0);
  auto record = open::event_path(l,{1.,0.},4.,rng);
  for (auto event : record.jumps) std::cout << event.time << " " << event.channel << '\n';
}
```

Choose one time unit throughout. With $\hbar=1$, Hamiltonian entries are angular frequencies and jump amplitudes include the square root of the rate. An excited qubit is index zero for `lowering()`. Use the explicitly specified basis in models that instead lower an oscillator or damp a register qubit.

## Scope in Physis

| Existing code | Additional question answered here |
|---|---|
| [Lindblad matrices](include/physis/quantum/lindblad.hpp), stationary least squares and fixed-step jump paths | Which stationary state follows from a particular initial state, and at what continuous times do jumps occur? |
| [Channel representations](include/physis/quantum/channels.hpp), Kraus, Choi, Stinespring and CPTP checks | Is a proposed infinitesimal map a generator, and which canonical rates and Hamiltonian generate it? |
| [Information](include/physis/quantum/information.hpp), [registers](include/physis/quantum/registers.hpp) and [spin models](include/physis/quantum/spin_models.hpp) | Which full matrix factors and classical sectors survive noise? |
| [Time-dependent and non-Markovian diagnostics](include/physis/quantum/non_markovian.hpp) | What are the exact finite-time count moments for one time-independent Markovian model? |

The [gauge](../gauge/) and [quantum gravity](../quantum_gravity/) libraries represent holonomies, finite-group projections, state sums and spin networks. A symmetry sector can enter the present calculation once its finite Hilbert-space operators and physical noise are supplied. No choice of a dissipative physical time, bath or monitoring instrument follows from a Euclidean lattice weight alone.

## From a derivative to canonical GKSL form

The [Gorini–Kossakowski–Sudarshan](https://doi.org/10.1063/1.522979) and [Lindblad](https://doi.org/10.1007/BF01608499) structure theorem gives the generator of a continuous completely positive, trace-preserving semigroup. For the Schrödinger picture,

$$
\mathcal L(X)=-i[H,X]+\sum_a \left(L_a X L_a^\dagger-\tfrac12\{L_a^\dagger L_a,X\}\right).
$$

`open::generator_choi(l)` returns $J=\sum_{ij}|i\rangle\langle j|\otimes \mathcal L(|i\rangle\langle j|)$, with input first and **no normalization by d**. It is the derivative of `lindblad_to_choi(l,t)` at zero. Hermiticity preservation, zero output partial trace and conditional complete positivity characterize this derivative. Set $|\Omega\rangle=\sum_i |ii\rangle$, $Q=I-|\Omega\rangle\langle\Omega|/d$. Then $QJQ\succeq0$. [Wolf and colleagues](https://arxiv.org/abs/0711.3172) explain the difference between testing a generator and deciding whether a measured finite-time channel can be embedded in a semigroup.

`diagnose_generator(j,d,tol)` reports the Frobenius norm, Hermiticity and trace errors, minimum eigenvalue of the projected matrix and a combined decision. Errors are compared to `tol` times the derivative norm. `canonical_form` rejects invalid derivatives. Its positive projected eigenvalues above threshold are the [canonical rates](https://doi.org/10.1103/PhysRevA.89.042120). Reshape their eigenvectors and multiply by the square roots of the rates to obtain orthogonal traceless jumps. Subtract the corresponding dissipator from the supplied map, leaving $\mathcal R$. Its Hamiltonian in the trace-zero gauge is

$$
H_{ai}=\frac{i}{d}\sum_k\mathcal R(|i\rangle\langle k|)_{ak}.
$$

The Hamiltonian Hermiticity check removes a common real energy shift from its relative scale. Dense Liouville dimensions are checked before forming products of Hilbert dimensions. The returned `Canonical` includes `generator`, `rates` and `relative_error` from reconstructing the entire Choi derivative. Equal rates allow basis changes within a degenerate eigenspace. The number of retained modes depends on tolerance when dissipative scales differ greatly. A channel logarithm, branches, noisy data fitting and uncertainty in experimental tomography require separate inference.

## Stationary structure and protected dynamics

`ergodic_projection(l)` and `channel_projection(j,d)` compute the Cesàro mean of a semigroup or of repeated channel applications. In an orthonormal Hermitian basis, let A be the real representation of $\mathcal L$, or $\Phi-I$ for a channel. Column-pivoted QR on A and its transpose gives orthonormal bases R of stationary operators and C of conserved observables. Their pairing gives

$$
\mathcal P=R(C^\mathsf{T}R)^{-1}C^\mathsf{T}.
$$

This oblique projection preserves every conserved expectation. For example, decay from level 2 into levels 0 and 1 at rates 1 and 3 sends its initial population to those levels in proportions ¼ and ¾. A Euclidean projection onto the kernel alone loses that population. [Albert and Jiang](https://arxiv.org/abs/1310.1523) discuss conserved quantities in systems with several steady states. A purely oscillatory mode averages to zero, so the projected state need not be the pointwise infinite-time limit.

`Ergodic::apply(rho)` acts linearly. Supply a density operator to obtain a density operator. The Hermitian bases `stationary` and `conserved` themselves can include traceless or indefinite elements. `choi` represents the full projection, checked for Hermiticity, complete positivity, trace preservation and idempotence. `residual` gives the absolute Frobenius norm of the Choi matrix of $\mathcal L\mathcal P$ or $(\Phi-I)\mathcal P$.

Three separate notions of protection are useful.

1. `commutant(d,operators)` spans the Hermitian part of the commutant of the supplied matrices and their adjoints. The complex span gives the whole algebra.
2. `noiseless_algebra(l)` starts with the jump commutant and repeatedly keeps its largest subspace invariant under $X\mapsto i[H,X]$. This enforces the commutant conditions on all Hamiltonian iterates, while allowing coherent rotations within a protected factor. [Deschamps et al.](https://arxiv.org/abs/1412.3239) and [Fagnola, Sasso and Umanità](https://arxiv.org/abs/1712.00637) analyze this algebra and its relation to fixed points. For nonfaithful steady states, the space of fixed observables need not coincide with the noise commutant.
3. `audit_code(l,P)` tests unitary evolution of states initially in the range of an orthogonal projector. It checks $L_aP=c_aP$ and leakage $(I-P)H_{\rm eff}P$ with $H_{\rm eff}=H+\frac{i}{2}\sum_a(c_a^*L_a-c_aL_a^\dagger)$. This Hamiltonian includes the scalar-jump correction. `effective` gives $PH_{\rm eff}P$. A dark subspace can accept population from outside and need not reduce all jump adjoints. See [Agredo, Fagnola and Rebolledo](https://re.public.polimi.it/retrieve/e0c31c08-26ba-4599-e053-1705fe0aef77/JA_FF_RR_JMP_55_2014.pdf).

The code audit measures the relative jump defect after subtracting a multiple of the identity from each jump. It retains the full common eigenvalue in the Hamiltonian correction and restores the scalar energy in the returned operator. The leakage threshold uses the nonscalar effective Hamiltonian norm, with a separate roundoff allowance for cancellation of the correction. A large, physically redundant jump proportional to the identity leaves this decision unchanged.

`Algebra::centre` spans the center. Joint spectral splitting of its Hermitian elements gives minimal central projectors. In each sector the protected algebra is $M_m(\mathbb C)\otimes I_r$ up to a unitary change of basis. The dimension of the compressed algebra is $m^2$, computed from the trace of the compression on the orthonormal algebra basis. The sector rank is $mr$. `logical` and `multiplicity` report m and r. The implementation returns central projectors and dimensions. It leaves the choice of encoder basis within a sector to the application.

## Counting and continuous jump times

The record depends on the **physical jump representation**. A unitary rotation of the jump operators or addition of a scalar jump can leave the density evolution unchanged while changing detector statistics. For example a sole jump $\sqrt\gamma I$ produces a Poisson record of rate $\gamma$ and no dissipation. Canonicalizing such a generator removes that record.

For detector efficiencies $0\le\eta_a\le1$, set $\mathcal J(X)=\sum_a\eta_a L_a X L_a^\dagger$. An empty list counts all channels. The result combines detected jumps in one counter. The [counting-field description](https://arxiv.org/abs/2303.04270) gives

$$
G(z,t)=\mathbb E[z^{N(t)}]=\operatorname{tr}\exp\!\big[t(\mathcal L+(z-1)\mathcal J)\big]\rho_0 .
$$

`count_generating` evaluates G at complex z. At zero this is the no-count probability. At $z=e^{i\chi}$ it is a characteristic function. For a weak perturbation over a long interval, adding $(z-1)\mathcal J$ to $\mathcal L$ can lose the perturbation to roundoff. In that regime an auxiliary block computes the difference between the tilted and unconditional propagators before squaring. Only the unconditional map obeys the trace-preservation constraint.

`count_moments` propagates the density and its first two derivatives at $z=1$ with one triangular block exponential for a short interval. The diagonal is $\mathcal L$ and the subdiagonal blocks are $\mathcal J$ and $2\mathcal J$. To reach the requested time, compose intervals by doubling. Let P, D, F be the value, first and second derivatives of the generating map after multiplication by $\exp[-c(z-1)]$. Doubling gives

$$
(P,D,F,c)\mapsto(P^2,\ DP+PD,\ FP+2D^2+PF,\ 2c).
$$

At each stage remove the residual mean $u=\mathrm{tr}(D\rho_0)$ by replacing D with $D-uP$, F with $F-2uD+u^2P$ using the old D, and c with $c+u$. For a unit-trace input this leaves $\mathrm{tr}(F\rho_0)=\mathrm{Var}(N)-\langle N\rangle$ up to the squared residual first derivative. This avoids subtracting two large raw moments to obtain the variance. The API still returns the physical mean, variance and second factorial moment $\langle N(N-1)\rangle$.

`intensity_correlation` requires a stationary state with positive detected flux. It returns $\mathrm{tr}(\mathcal J e^{\tau\mathcal L}\mathcal J\rho)/\mathrm{tr}(\mathcal J\rho)^2$, excluding the coincident shot-noise delta function. To control long-time drift, unconditional maps receive columnwise trace corrections during doubling. A trace defect at or above $10^{-10}$ raises an error.

`event_path` uses a pure initial ket and records **all** channels under ideal monitoring. It evaluates $K=-iH-\frac12\sum_a L_a^\dagger L_a$, bisects the monotone survival probability $\|e^{Kt}\psi\|^2$ against one uniform threshold and chooses a channel with weights $\|L_a e^{Kt}\psi\|^2$. The internal survival calculation subtracts the real scalar $H_{00}I$ from H, so the arbitrary energy origin cannot affect jump times. The reported kets restore the phase $\exp(-iH_{00}t)$ at each recorded **absolute** time. For large energy offsets the phase can be sensitive to rounding of event times even when probabilities are resolved. Propagation restarts after each jump. The path includes time zero, normalized post-jump states and the final state. This event-driven method resolves multiple emissions within any interval. It uses dense exponentials per crossing. [Quantum Gillespie sampling](https://arxiv.org/abs/2303.15405) offers other ways of exploiting waiting-time structure. Missed counts generally give a mixed conditional state. The finite-efficiency statistics here apply to the unconditional record distribution.

## Evidence, limits and recent directions

[Algebra checks](tests/check_open_algebra.cpp) and [counting checks](tests/check_counting.cpp) use analytic two-level rates, transient branching, coherent and periodic evolution, collective dephasing, an entangled basis change, Bernoulli, Poisson and antibunched sources. They compare empirical branching and count moments with analytic predictions. Long-record checks include unit-rate Poisson means up to $10^{17}$, the integrated antibunching correlation for an inefficient detector, and a stationary mixture of bright and dark sectors. Scalar shifts of jumps and Hamiltonian energy have separate regression checks. Error cases cover invalid generators, channels, densities, projectors and detectors.

[The fixture generator](tests/fixtures/open_reference.py) uses [QuTiP](https://qutip.readthedocs.io/en/stable/) 5.4.0 and NumPy on a complex driven three-level model. Run `python tests/fixtures/open_reference.py` here to regenerate the small numerical reference header. Tests need no Python. A GCC build matched the QuTiP finite-time Choi matrix to $1.4\times10^{-15}$ in Frobenius norm and the independently integrated master equation to $4.1\times10^{-13}$. Five three-operator correlations agreed to $2\times10^{-15}$. A separate 64-point characteristic-function inversion gave mean 0.7591646162 and variance 0.5459619962 for two partially monitored channels at time 3.7, agreeing with the block-exponential variance to $2.1\times10^{-13}$.

The dense Liouville representation uses $O(d^4)$ storage and typical cubic-in-Liouville-dimension operations cost $O(d^6)$. Keep systems small. Examine relative rank thresholds and residuals when separating slow decay from exact stationarity. Compare across tolerances for nearly degenerate sectors. In nonergodic models the centered derivative maps can still contain terms quadratic in time when distinct sectors emit at different rates. The code estimates sensitivity from the remaining action of P on trace-zero inputs, the norms of the centered derivatives and the number of short intervals. It rejects estimates whose heuristic roundoff risk exceeds $10^{-5}(1+|\mathrm{Var}(N)|)$. This check can be conservative. It is no substitute for a long-time convergence study. Extremes of duration, nearly persistent modes and highly oscillatory tilted maps can require greater precision. No finite-time record identifies the correct physical unraveling by itself.

Recent directions address complementary limits. [Algebraic and adiabatic reduction](https://doi.org/10.1088/2058-9565/ae9182) targets reduced models that preserve positivity and trace. [Quantum-jump parameter estimation](https://arxiv.org/abs/2402.06556) uses the information in nonrenewal trajectories. Two 2026 preprints examine [classical shadows for Lindblad tomography](https://arxiv.org/abs/2602.14694) and [local structure learning](https://arxiv.org/abs/2606.23652). The present code assumes supplied finite-dimensional operators or an infinitesimal map. It does not infer local generators from measurement data or claim many-body scaling.
