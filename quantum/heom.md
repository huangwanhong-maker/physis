# Bosonic bath memory and hierarchical equations of motion

[`heom.hpp`](include/physis/quantum/heom.hpp) propagates a finite-dimensional quantum system coupled to independent Gaussian bosonic environments. The model stores memory in auxiliary density operators (ADOs). Apply a pulse to **every** ADO and the next evolution retains the system–bath correlations created before the pulse. This is also the basis of the two-time correlation calculation.

The target is `physis::quantum`, namespace `physis::quantum::heom`. The system Hamiltonian and couplings are Hermitian, with units ℏ = k_B = 1. Additional Markovian losses use the same jump-operator convention as [`lindblad.hpp`](include/physis/quantum/lindblad.hpp). The Hamiltonian is time independent. Any desired Hamiltonian counterterm belongs in the supplied operator.

## A driven qubit in a Drude–Lorentz bath

```cpp
#include <physis/quantum/heom.hpp>
#include <cmath>
#include <iomanip>
#include <iostream>

int main() {
  using namespace physis::quantum;
  namespace h = physis::quantum::heom;
  auto H = Complex(.31) * pauli_x() + Complex(.18) * pauli_z();
  auto bath = h::drude_lorentz(pauli_z(), .13, .7, .85, 2, h::Expansion::pade);
  h::Hierarchy model(H, {bath}, 4, {Complex(std::sqrt(.071)) * lowering()});

  auto initial = model.prepare(basis_state(2, 0));
  auto state = model.advance(initial, 1.25, 192);
  auto check = model.diagnose(state);
  std::cout << std::setprecision(10) << model.size() << " ADOs\n"
            << state.reduced()(0, 0).real() << " population\n"
            << state.reduced()(0, 1) << " coherence\n"
            << check.minimum_eigenvalue << " minimum eigenvalue\n";
  auto steady = model.stationary();
  std::cout << steady.reduced()(0, 0).real() << " stationary population\n";
}
```

Two Padé thermal poles plus one Drude pole give 35 ADOs through tier four, including the physical root. The time-1.25 population is about 0.8011285241, coherence 0.0368963510 + 0.2473362750i and stationary population 0.3532093116. These are results **at the declared truncation**.

For the same two thermal poles, [QuTiP's HEOM solver](https://qutip.readthedocs.io/en/stable/apidoc/heom.html) gives the following populations at time 1.25.

| Expansion | Depth 3 | Depth 4 | Depth 6 |
|---|---:|---:|---:|
| Matsubara | 0.801209223 | 0.801207976 | 0.801208017 |
| Padé | 0.801129855 | 0.801128524 | 0.801128567 |

The change from depth four to six is much smaller than the difference between these bath expansions. Refining the hierarchy alone would miss the larger error source. Neither column supplies a general accuracy guarantee.

## Bath representation

[`bosonic_bath.hpp`](include/physis/quantum/bosonic_bath.hpp) represents the regular part of a bath correlation for positive lag by

$$
C(t)=\sum_k c_k e^{-\nu_k t},\qquad
C(t)^*=\sum_k \tilde c_k e^{-\nu_k t},\qquad \Re\nu_k>0.
$$

- `Bath(Q, white)` associates one bath with a Hermitian system operator. The optional white component of the full correlation is $2\Delta\delta(t)$, where `white` is the nonnegative one-sided area $\Delta$. It contributes a jump $\sqrt{2\Delta}Q$ on every tier.
- `decay(rate,c)` adds a real decay and sets $\tilde c=c^*$. `pair(damping,omega,c_plus,c_minus)` adds conjugate rates $\nu_\pm=\text{damping}\pm i\omega$ and swaps conjugates, $\tilde c_\pm=c_\mp^*$. This swap matters even in the vacuum where one forward coefficient vanishes.
- `correlation(t)` gives the regular sum and uses conjugate symmetry at negative lags. Zero returns the right limit of the finite sum. `spectrum(omega)` includes the white term and uses the two-sided convention $2\Re[\Delta+\sum_k c_k/(\nu_k-i\omega)]$. Negative spectra remain visible. A fitted correlation must still be checked for physical admissibility, detailed balance if applicable, and accuracy over the relevant frequencies and times.

The helper `damped_mode(Q,g,omega,kappa,occupation)` represents a harmonic oscillator coupled by $gQ(a+a^\dagger)$ with Lindblad occupation decay rate $\kappa$. Its two rates are $\kappa/2 \pm i\omega$, with coefficients $g^2(\bar n+1)$ and $g^2\bar n$. This is the stationary correlation of that **damped mode model**. Matching Gaussian correlations is what allows a comparison with the explicit oscillator dynamics, as discussed by [Tamascelli et al.](https://doi.org/10.1103/PhysRevLett.120.030402). A broadened single mode need not obey exact continuum thermal detailed balance at every frequency.

### Drude–Lorentz conventions and tail

`drude_lorentz(Q, lambda, gamma, temperature, nk, expansion, terminator)` uses $J(\omega)=2\lambda\gamma\omega/(\gamma^2+\omega^2)$ at positive frequency and the [QuTiP bosonic environment convention](https://qutip.readthedocs.io/en/stable/guide/environments/bosonic.html). The decay $\nu_0=\gamma$ has $c_0=\lambda\gamma[\cot(\gamma/(2T))-i]$. The `nk` additional thermal terms have

$$
\nu_j=T\zeta_j,\qquad c_j=\frac{4\lambda\gamma T\kappa_j\nu_j}{\nu_j^2-\gamma^2}.
$$

Matsubara terms use $\zeta_j=2\pi j$ and $\kappa_j=1$. The [Padé decomposition](https://pubmed.ncbi.nlm.nih.gov/21721611/) uses the continued fraction of the hyperbolic cotangent. Form a symmetric tridiagonal matrix of order $2N$ for $N$ thermal terms. The diagonal vanishes and off-diagonals are $1/\sqrt{(2k+3)(2k+5)}$, starting at $k=0$. For each negative eigenvalue $u_j$ with unit eigenvector $v_j$, take $\zeta_j=-2/u_j$ and $\kappa_j=\zeta_j^2 |v_j(0)|^2/12$. These are the residues of the continued fraction from the first diagonal element of its Jacobi resolvent. Calx supplies the symmetric eigensolver.

The default terminator replaces omitted area by $\Delta=2\lambda T/\gamma-\Re\sum c_k/\nu_k$. This matches zero-frequency weight, without resolving the actual fast tail. A high-temperature series avoids cancellation in $1/x-\cot(x)$. A materially negative remainder rejects the chosen truncation. Increase `nk` and inspect convergence. Exact or nearly coincident Drude and expansion poles need a limiting form with polynomial factors and are rejected. This helper requires positive temperature. At low temperature seek convergence in the bath correlation or spectral window, especially when using a small number of poles.

## Scaled hierarchy

For occupation vector $n$, write $s_k=\max(|c_k|,|\tilde c_k|)$. The stored ADO $R_n$ is the conventional one divided by $\sqrt{\prod_k n_k!\,s_k^{n_k}}$. The root $R_0$ is the system density. The scaled equations follow [Shi et al.](https://doi.org/10.1063/1.3077918) with separate forward and reverse coefficients for conjugate poles.

$$
\begin{aligned}
\dot R_n &= (\mathcal L-\textstyle\sum_k n_k\nu_k)R_n\\
&\quad-i\sum_k\sqrt{(n_k+1)s_k}[Q_k,R_{n+e_k}]\\
&\quad-i\sum_{k:n_k>0}\sqrt{n_k/s_k}
 (c_k Q_k R_{n-e_k}-\tilde c_k R_{n-e_k}Q_k).
\end{aligned}
$$

$\mathcal L$ is the Hamiltonian plus any declared jump and white contributions. $Q_k$ is the coupling for the bath owning pole $k$. The hierarchy keeps all occupations of total degree at most `depth` and drops edges to higher tiers. This cutoff is independent of the bath terminator. For $M$ poles and depth $D$ there are $\binom{M+D}{D}$ ADOs, even though each ADO has only nearest-tier neighbors. `Limits` defaults to 100,000 ADOs and 1,000,000 edges and can be changed explicitly. An ADO alone stores $d^2$ complex numbers for system dimension $d$. Allow for intermediate stages, labels and edges as well.

`label(i)` lists nonzero pole occupations in ascending pole order. The bath list and then each bath's insertion order define the pole indices. `state.auxiliary(i)` is scaled. `model.unscaled(state,i)` restores the conventional units when representable. `prepare(rho)` checks a normalized positive density matrix and sets every nonroot ADO to zero for a factorized preparation. States retain their originating hierarchy identity. Switching to another truncation requires a new run.

## Memory through pulses, measurements and correlations

```cpp
#include <physis/quantum/heom.hpp>
#include <iostream>

int main() {
  using namespace physis::quantum;
  namespace h = physis::quantum::heom;
  h::Bath noise(pauli_z());
  noise.decay(1.2, .11);
  h::Hierarchy model(Operator(2), {noise}, 10);
  auto start = model.prepare(Complex(.5) * (Operator::identity(2) + pauli_x()));
  auto at_pulse = model.advance(start, .8, 90);
  auto echo = model.advance(model.intervene(at_pulse, {pauli_x()}), .8, 90);
  auto reset = model.advance(model.prepare(at_pulse.reduced()), .8, 90);
  std::cout << echo.reduced()(0, 1) << ' ' << reset.reduced()(0, 1) << '\n';

  auto maps = model.maps(.2, 4, 18);
  auto physical = certify_cptp(maps.back(), 2);
  open::TransferTensors kernels(2, maps);
  std::cout << physical.min_choi_eigenvalue << ' '
            << operator_frobenius_norm(kernels.kernel(2)) << '\n';
}
```

The echo tests colored Gaussian dephasing. With $C(t)=c e^{-\gamma t}$ and $f(t)=(\gamma t-1+e^{-\gamma t})/\gamma^2$, a single free interval multiplies the coherence by $\exp[-4cf(t)]$. For a flip between two equal intervals the factor is

$$
\exp\!\left[-4c\left(2 f(t)-\frac{(1-e^{-\gamma t})^2}{\gamma^2}\right)\right].
$$

Resetting the bath between intervals removes the cross term. The example's real coherence makes the immediate reduced state invariant under the flip. Its subsequent coherence nevertheless depends on the retained memory.

- `intervene(state, kraus)` applies a trace-nonincreasing system operation to every block. The root trace is the unnormalized branch weight. `insert(state, left, right)` performs linear left and right multiplication, including for non-Hermitian correlation inputs.
- `correlation(state,A,B,lag,steps)` computes $\langle A(t+\tau)B(t)\rangle$ by inserting $B$ on the left of **all** blocks, advancing the branch and tracing with $A$. The earlier state can already contain memory.
- `maps(interval,count,steps_per_interval)` propagates each system matrix unit from a factorized bath. It returns input-first Choi matrices of time-zero maps at equally spaced times. Inspect them with `certify_cptp` before using [transfer tensors](process_tensor.md). The returned maps do not specify general multi-time interventions.

## Solvers and diagnostics

`advance(state,duration,steps)` uses fixed-step [Cox–Matthews ETDRK4](https://www.sciencedirect.com/science/article/pii/S0021999102969950). It exponentiates the scalar damping of each ADO exactly and treats the system generator and neighboring-tier couplings explicitly. A series for the exponential integrator's $\varphi$ functions avoids subtractive cancellation near zero. The sparse graph is shared across steps. One right-hand side evaluation uses [`Lindbladian::apply`](include/physis/quantum/lindblad.hpp) on each ADO and system-operator products along each edge. No full hierarchy matrix is required. Step-size stability still depends on the Hamiltonian, explicit couplings and jumps.

For smaller runs, `advance_radau` uses Calx's adaptive implicit Radau solver with an exact constant Jacobian. The real vector interleaves real and imaginary parts of each row-major matrix entry, root first. Radau, `stationary` and `connected_transform` allocate dense matrices of order $2d^2 N_\text{ADO}$ with a default configurable cap of 512 real components. Sparse exponential propagation does not have this dense cap.

`stationary()` requires a unique solution. For the full hierarchy generator $G$ it solves $Gx=0$ with real and imaginary constraints on the unit trace of the root, using pivoted QR. `connected_transform(A,B,frequencies,eta)` forms the stationary branch $b=(B-\langle B\rangle) x$ on every tier. At each angular frequency it solves

$$
(G+(i\omega-\eta)I)y=-b,\qquad \operatorname{Tr}(y_0)=0
$$

and returns $\operatorname{Tr}(A y_0)$. The trace constraint removes the stationary component at DC. This is a **one-sided** transform of the connected correlator, with optional positive broadening $\eta$. For a decaying stationary Hermitian autocorrelation, twice its real part gives the two-sided spectrum under this convention. The solver rejects rank deficiency and inaccurate residuals. Convergence of the actual time integral still requires stable dynamics and decay, or sufficient broadening. Check the stationary state's physicality separately.

A practical convergence study varies three controls independently.

1. Increase thermal pole count or switch bath expansions. Compare correlations, spectra, detailed balance and the integrated tail over the frequencies and times that matter.
2. Increase hierarchy depth and compare observables and reduced trace distances at several times. `diagnose` reports scaled Frobenius norms by tier, unit-trace defect, Hermiticity error and the minimum eigenvalue of the Hermitian part. A small final tier alone cannot bound the truncation error.
3. Halve the integration step, then compare small instances to adaptive Radau. Inspect the Choi spectrum of sampled maps. Finite bath fits and hard hierarchy truncation can violate positivity even when trace and Hermiticity look accurate. No trace correction, eigenvalue clipping or channel projection hides these defects.

## Method selection and recent work

| Need | Method and limitations |
|---|---|
| Markovian loss or dephasing | Use the existing finite-dimensional GKSL operators. They also serve as the local generator on each ADO. |
| A supplied time-local memory model | [`non_markovian.hpp`](include/physis/quantum/non_markovian.hpp) propagates prescribed time-dependent channels and provides information-backflow witnesses. |
| Strong coupling to structured Gaussian noise | [Tanimura's review](https://pubmed.ncbi.nlm.nih.gov/32668942/) describes the HEOM construction and its domain of applicability. This implementation uses finite sums of decaying exponentials and finite tiers. |
| Fewer terms at low temperature | [Free-pole correlation fitting](https://arxiv.org/abs/2202.04059) addresses the large number of thermal terms often required. `Bath::pair` and `decay` accept externally fitted terms. The fit and its validation remain external. |
| Very large auxiliary spaces | [Tree tensor network HEOM](https://pubmed.ncbi.nlm.nih.gov/40919968/) and the 2026 [TENSO package](https://pubmed.ncbi.nlm.nih.gov/42455769/) compress the hierarchy with tensor networks. The current representation stores every retained ADO explicitly. |
| Extensions beyond stationary Gaussian sums | Recent directions include [nonstationary complex-time hierarchies](https://doi.org/10.1103/jw66-2z61) and [quantum–classical HEOM](https://pubmed.ncbi.nlm.nih.gov/43007003/). These are survey pointers. |

The present solver assumes independent Gaussian baths with Hermitian system couplings. Fermionic parity, cross-correlated bath operators, nonlinear bath couplings, time-dependent driving within steps, imaginary-time thermal preparation and arbitrary initial system–bath correlations would require different equations or state preparation. Stationary solutions and subsequent pulses do retain correlations generated by this model.

## Verification

Run from the infrastructure repository root. The C++ suite requires only the sibling foundations.

```sh
out=build/earth-next/quantum
cmake -S foundations/physis -B "$out/gcc" -DPHYSIS_CHECKS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build "$out/gcc" --target check_physis_heom
ctest --test-dir "$out/gcc" --output-on-failure -R '^check_physis_heom$'
```

[`check_heom.cpp`](tests/check_heom.cpp) tests Gaussian dephasing with a complex phase shift, Hahn echoes, independent baths, the GKSL limit, exact Lorentzian line shapes, transfer tensors, nonphysical fits, step refinement and the implicit solver. The independent [reference script](tests/reference_heom.py) regenerates the benchmark numbers offline in an environment with QuTiP 5.4.0, NumPy and SciPy.

```sh
python3 foundations/physis/quantum/tests/reference_heom.py
```

It compares Matsubara and Padé expansion coefficients, white remainders, root and first unscaled auxiliary entries and stationary states with [QuTiP's bosonic HEOM](https://qutip.readthedocs.io/en/stable/guide/heom/bosonic.html). A separate test couples the same qubit to an explicitly simulated thermal oscillator with $g=0.23$, $\omega=1.15$, $\kappa=0.66$ and $\bar n=0.15$, without the additional qubit jump. The oscillator calculation checks Fock cutoffs 14 and 18. The ordered correlator $\langle Z(2.06)X(1.25)\rangle$ is approximately $0.0429803618-0.9025724692i$. The hierarchy calculation uses only the pair of damped-mode poles and converges toward this result as depth increases.
