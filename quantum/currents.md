# Which relaxation modes appear in a measured current?

A two-state emitter switches slowly between bright and dim emission. A second detector with the same mean count rate might see no such variation. The mean, the evolution generator and the observation channel answer different questions about the time record.

[`currents.hpp`](include/physis/quantum/currents.hpp) computes stationary fluctuations of several currents reported by a **single** continuous-time quantum jump process. Its C++20 target is `physis::quantum`. Supply a constant Hamiltonian in angular frequency units and jumps including the square roots of their rates. All durations and frequencies must use the same time unit. The implementation is dense and intended for small systems.

## Two contacts

An excitation enters at rate 1.2 when the system is empty. It leaves at rate 3.1 when the system is occupied. In this basis `lowering()` takes state 0 to state 1, so 0 denotes occupied. Both contacts are recorded perfectly.

```cpp
#include <physis/quantum/currents.hpp>
#include <cmath>
#include <iostream>

int main() {
  using namespace physis::quantum;
  using namespace physis::quantum::open::currents;
  auto generator = lindbladian(Operator(2),
    {std::sqrt(1.2)*dagger(lowering()), std::sqrt(3.1)*lowering()});
  Monitor m(generator, counters(Vector{1, 1}));
  std::cout << "gap " << m.dynamics().gap << "   rate " << m.mean()[0] << '\n';
  std::cout << "S01 at angular frequency 4   " << m.spectrum(4)(0,1) << '\n';
  auto net = m.cumulants(Vector{1, -1}, 4);
  std::cout << "net variance per time, long run   " << net[1] << '\n';
  auto v = m.covariance(2.);
  std::cout << "net variance in two time units   "
            << v(0,0) + v(1,1) - 2*v(0,1) << '\n';
  std::cout << "gate cross spectrum   " << m.gate_spectrum(.7, 1., .2)(0,1) << '\n';
}
```

Write $a=1.2$, $b=3.1$, $w=a+b$ and $j=ab/w$. Both mean currents are $j$. The traceless dynamics have coherence decay $w/2=2.15$ and population decay $w=4.3$. The slowest mode is absent from the contact correlations. With output 0 later than output 1 the regular part is $ja^2 e^{-wt}/w$. With the order reversed it is $jb^2 e^{-wt}/w$. Their difference gives the phase of the cross spectrum.

The integrated signed difference is the change in occupation, bounded by one regardless of duration. Its variance in a window of length $T$ is $2ab(1-e^{-wT})/w^2$. Dividing by $T$ yields zero in the long-time limit. A nonzero finite-window result and vanishing asymptotic variance are consistent.

## Detector model

`Detector{outputs, jumps, background}` has one list of mutually exclusive reports per physical jump in the order used to construct the Lindbladian. Supply `Report{probability, increments}` for each possible observation, where `increments` has one signed real value per output. The remaining probability corresponds to a miss. The optional background holds independent Poisson processes, each with its own rate and simultaneous increment vector. A jump or background event can contribute to several readouts at the same instant.

```cpp
#include <physis/quantum/currents.hpp>
#include <iostream>

int main() {
  using namespace physis::quantum;
  using namespace physis::quantum::open::currents;
  auto emitter = lindbladian(1.4*pauli_x(), {lowering()});
  Detector d{2, {{{.5, {1, 0}}, {.15, {0, 1}}, {.1, {1, 1}}}},
             {{.02, {1, 0}}}};
  Monitor m(emitter, d);
  auto early_late = m.between(.4, .2, .6);
  std::cout << m.shot()(0,1) << "   simultaneous coefficient\n"
            << early_late(0,1) << "   output 0 later than 1\n";
}
```

In this example the two counters fire together on 10% of decays and both miss 25%. `counters(efficiencies)` instead makes a separate unit counter for each physical jump. Misses still contribute to the unconditional physical dynamics. Jump definitions are part of the experiment. A rotation of the jump basis that leaves the unconditional generator unchanged can change every reported current.

For the recycling map $\mathcal R_j(X)=L_j X L_j^\dagger$ and random mark $q_j$, use the first-moment maps $\mathcal J_a=\sum_j E[q_{ja}]\mathcal R_j$. The physical contribution to the mean is $r_a=\mathrm{tr}(\mathcal J_a\rho_*)$. The simultaneous coefficient is

$$
D_{ab}=\sum_j E[q_{ja}q_{jb}]\ \mathrm{tr}(\mathcal R_j\rho_*).
$$

Independent background rates add their own first and second raw mark moments to these quantities. They have no regular correlation at positive lag. Mutually exclusive reports can have zero instantaneous cross term while their later correlations remain nonzero. The model assumes memoryless reporting. Saturation, feedback and later conditioning need [finite records](records.md).

## Stationary dynamics and spectral convention

On an orthonormal basis $F_i$ of traceless Hermitian matrices define $G_{ij}=\mathrm{tr}(F_i\mathcal L F_j)$. The code solves for $\rho_*$ starting from the maximally mixed state by inverting the restricted drift. This removes the stationary pole without shifting the other relaxation modes. `dynamics()` reports the density, residual norm, eigenvalues with multiplicity and gap $\min(-\operatorname{Re}\lambda)$ on this subspace. The gap is infinite for a one-dimensional Hilbert space with no relaxation modes.

Set $A_{ai}=\mathrm{tr}(\mathcal J_a F_i)$ and $B_{ib}=\mathrm{tr}[F_i(\mathcal J_b\rho_* - r_b\rho_*)]$, using physical contributions alone. For $t>0$,

$$
C(t)=A e^{Gt}B,\qquad C(-t)=C(t)^\top.
$$

`correlation(t)` returns this **connected** covariance density for nonnegative delay, with the later output indexing rows. At zero it gives the right limit. `shot()` is the coefficient of the additional $D\delta(t)$. `spectrum(omega)` includes that term and uses a two-sided angular frequency with Fourier phase $e^{-i\omega t}$,

$$
S(\omega)=D+M(\omega)+M(\omega)^\dagger,\qquad
M(\omega)=A(i\omega I-G)^{-1}B.
$$

The units are the product of the two report increments per unit time. Check $S(-\omega)=\overline{S(\omega)}$ and Hermitian positive semidefiniteness. Auto spectra are real. Cross spectra may be complex even for a model with purely classical populations. There is no coherent line from the squared mean in the connected spectrum.

## Finite and repeating gates

Let $P(t)=e^{Gt}$, $F(t)=\int_0^t P(s)\,ds$ and $K(t)=\int_0^t(t-s)P(s)\,ds$.

* `covariance(t)` returns the covariance of integrated reports, $V(t)=tD+A K(t) B+[A K(t) B]^\top$.
* `between(first, gap, last)` for nonoverlapping intervals returns $A F(\mathrm{last})P(\mathrm{gap}) F(\mathrm{first}) B$. Adjacent gates share no instantaneous contribution.
* `gate_spectrum(width, period, phase)` returns the discrete spectrum of **totals** over exposures of width $T$ repeated every $h\ge T$. Phase $\theta$ is in radians per period, between $-\pi$ and $\pi$. The expected total per gate is $T$ times `mean()`. For a sequence of average rates divide the spectral matrix of totals by $T^2$.

The sum over positive lags is geometric. Define
$$
Z=A(e^{i\theta}I-P(h))^{-1} F(T)P(h-T)F(T)B.
$$
The answer is $V(T)+Z+Z^\dagger$. This includes aliases from frequencies above the sampling band. Contiguous gates satisfy $S_\mathrm{gate}(0)=T S(0)$. The implementation computes the short-time integrals by block matrix exponential. It doubles the interval with $F(2t)=F(t)+P(t)F(t)$ and $K(2t)=2K(t)+F(t)^2$, storing $K(t)/t$ to avoid a large quadratic intermediate. These identities also hold at a defective eigenvalue.

## Higher cumulants

For a linear combination of reports `cumulants(weights, order)` returns the derivatives of the scaled log moment generating function at zero, starting at the mean and ending at the requested order, from one through eight. These are long-time cumulants **per unit time**. No factorial or imaginary units enter the output. Define

$$
\mathcal L(u)=\mathcal L+\sum_j (E[e^{u\,w\cdot q_j}]-1)\mathcal R_j.
$$

Let $\lambda(u)$ be the eigenvalue branch from zero and $R(u)$ its unit-trace right eigenmatrix. Write $R_0=\rho_*$ and $R_k$ for derivatives, with trace zero for $k>0$. At each order $k$, compute

$$
Y_k=\sum_{r=1}^k {k\choose r}\mathcal L^{(r)}(0)R_{k-r},\qquad
\lambda_k=\mathrm{tr}\,Y_k,
$$
$$
-\mathcal L R_k=Y_k-\sum_{r=1}^k{k\choose r}\lambda_r R_{k-r}.
$$

The same restricted inverse solves every order. Independent background cumulants add the corresponding raw moments times their rates afterwards. The second derivative must equal $w^\top S(0)w$. Higher derivatives can be poorly conditioned, especially near a nearly degenerate stationary state. Check stability under changes of units and compare with derivatives of the tilted generator when accuracy matters.

## What a narrow peak says

Suppose a classical two-state switch changes direction at rate $k$ each way. Counts have Poisson rates 1 and 4 conditional on the state. An equivalent diagonal quantum jump has entries 1 and 2. With stationary populations $1/2$ the mean is 2.5 and

$$
S(\omega)=2.5+\frac{4.5(2k)}{(2k)^2+\omega^2}.
$$

As $k$ decreases the peak grows and narrows. Replacing the diagonal jump by $\sqrt{2.5}\,I$ leaves the populations and mean unchanged, but the spectrum is flat. This replacement also changes dephasing, so the control compares population dynamics. A finite-system peak alone cannot identify a dissipative phase transition. Examine a size sequence with a consistent rate convention, symmetry sector and detector, and compare the gap with matrix elements of the observed current.

[Landi et al.](https://arxiv.org/abs/2303.04270) relate continuous monitoring and counting statistics. [Flindt et al.](https://arxiv.org/abs/1002.4506) give high-order recursions including non-Markovian corrections. The implementation uses the Markovian specialization. [Current correlations near dissipative transitions](https://arxiv.org/abs/2502.01136) motivate examining the spectrum together with the gap. Two 2026 preprints study [quantum reservoirs](https://arxiv.org/abs/2609.20345) and [driven optomechanics](https://arxiv.org/abs/2607.12044). Applying finite-dimensional methods to a bosonic model also requires convergence in the occupation cutoff.

## Limits and independent checks

* The monitor requires a unique stationary state and strictly decaying modes in the traceless subspace. A pure stationary state is allowed. For a persistent sector use [stationary projections](open_algebra.md) and select an appropriate physical subspace first. For finite-time counts from arbitrary initial states use [counting](open_algebra.md#counting-and-continuous-jump-times).
* The relative tolerance defaults to $10^{-8}$. It governs mode separation relative to the restricted matrix one-norm, reciprocal conditioning, inverse residuals and stationarity. An unresolved slow mode raises an exception. Strong nonnormality can make the computed poles sensitive to perturbations. The reported inverse condition estimate applies to the stationary solve. It is not an error bound on individual poles.
* Near cancellation, judge errors against the scale of the terms. The two-contact example has zero net long-time variance and can return a signed residue of order $10^{-15}$. Combining large nearly equal covariances for very long windows can erase a bounded remainder. Use the conservation identity where one is available.
* For Hilbert dimension $d$ there are $m=d^2-1$ real traceless dimensions. Dense resolvents and exponential blocks cost order $m^3$. Each physical jump stores a restriction with $m^2$ entries. Limit both system size and number of outputs. Matrix elements and moments must fit in double precision.

Run from the Physis root with sibling foundations available.

```sh
cmake -S . -B build/current -DCMAKE_BUILD_TYPE=Release -DPHYSIS_CHECKS=ON
cmake --build build/current --target check_physis_currents
ctest --test-dir build/current -R '^check_physis_currents$' --output-on-failure
python quantum/tests/currents_reference.py build/current/quantum/check_physis_currents
```

The [C++ tests](tests/check_currents.cpp) include the alternating contacts, compound Poisson reports, resonance fluorescence at and away from a coalescing pair of poles, a hidden slow mode, direct lag sums, independent alias sums and time-unit rescaling. The [SciPy comparison](tests/currents_reference.py) uses a coherent three-level model with four jump channels, three outputs and correlated backgrounds. Its full complex generator is assembled by Kronecker products. A rank-one shift removes the stationary pole. Adaptive quadrature checks both kinds of gates. Cauchy integrals on two complex circles check the first eight derivatives of the tilted eigenvalue for three signed directions. The 334 scalar and complex comparisons include cross spectra with their signed phase.
