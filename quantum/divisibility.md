# Comparing quantum channels across observation times

Suppose the same input preparation is observed after two different delays. Could a physical operation on the earlier output reproduce the later observations for **every** input, including those entangled with a reference? How would the answer change with finite counting noise? And how precisely would that operation predict the response to a new state?

Write $A,B$ for two completely positive trace-preserving (CPTP) channels from the initial time. Call a candidate intermediate CPTP channel $V$ a relay. This module measures

$$
\delta(A,B)=\min_V \tfrac12\|B-V\circ A\|_\diamond \in[0,1].
$$

Zero means that some relay works on the sampled pair. A positive lower bound excludes all such relays within the specified error model. The optimization never inverts $A$. A completely erased direction can reappear and disprove divisibility.

The test describes a sequence of **one-time** input-output maps. Even exact CP-divisibility at all sampled times leaves room for memory under interventions. For the latter question see [process tensors](process_tensor.md) and [causal breaks](tomography.md). A fit here also leaves behavior between samples undetermined.

## Quick start

Link the header-only C++20 target `physis::quantum`. The first pair compares complete dephasing in the computational basis followed in the data by a return to identity. The second pair repeats the dephased map at both times and asks what a hypothetical relay could do to a fresh input.

```cpp
#include <physis/quantum/divisibility_data.hpp>
#include <physis/quantum/divisibility_prediction.hpp>
#include <iostream>

namespace dv = physis::quantum::divisibility;
using namespace physis::quantum;

int main() {
  auto z = basis_state(2, 0);
  auto a = dv::Channel::from_choi(2, kraus_to_choi({z, basis_state(2, 1)}));
  auto b = dv::Channel::identity(2);
  auto fit = dv::compare(a, b);
  auto& c = fit.certificate;
  if (!fit.converged || !dv::verify(a, b, c)) return 1;
  auto test = dv::probe(a, b, c);
  auto rank = dv::identifiability(a, b);
  std::cout << rank.rank << ' ' << c.distance.lower << ' '
            << c.distance.upper << ' ' << test.probability(b) - test.cap() << '\n';

  auto anchor = dv::compare(a, a);
  auto plus = .5 * (Operator::identity(2) + pauli_x());
  for (const auto& input : {z, plus}) {
    auto p = dv::predict(a, a, anchor.certificate, .01, input, input);
    if (!p.minimum.converged || !p.maximum.converged ||
        !dv::verify(a, a, .01, input, input, p)) return 2;
    std::cout << p.outer().lower << ' ' << p.outer().upper << '\n';
  }
}
```

The first line gives rank 2, a half-diamond distance of $1/2$ and a binary advantage close to $1/2$. In the second experiment any relay within 0.01 of reproducing the observations must return outcome zero with probability at least 0.99 on input $|0\rangle$. The same evidence allows every survival probability from 0 to 1 on $|+\rangle$. Both the identity and a Pauli $Z$ flip preserve every observed diagonal state.

| Header | Main operations |
|---|---|
| [divisibility.hpp](include/physis/quantum/divisibility.hpp) | `Channel`, `compose`, `compare`, `verify` |
| [divisibility_probes.hpp](include/physis/quantum/divisibility_probes.hpp) | `distinguish`, `qubit_growth`, `identifiability`, `probe`, `verify` |
| [divisibility_data.hpp](include/physis/quantum/divisibility_data.hpp) | `reconstruct`, `propagate`, `validate_probe`, `profile` |
| [divisibility_prediction.hpp](include/physis/quantum/divisibility_prediction.hpp) | `predict`, `Prediction::outer`, `Prediction::inner`, `verify` |

`Channel(d,state)` takes an input-first **trace-one** Choi operator $J/d$ with input marginal $I/d$, as in [tomography](tomography.md). `Channel::from_choi(d,J)` accepts the ordinary unnormalized Choi matrices of [channels.hpp](include/physis/quantum/channels.hpp). `state()` returns the normalized matrix, `choi()` returns $J$ and `compose(a,v)` applies `a` first. Use equal input and output dimensions $d\ge2$ throughout. Reversed leg order or an output-first tensor convention changes the problem.

## Diagnostics before optimization

For a chosen pair of inputs, `distinguish` returns the trace distances $D_A,D_B$. Contractivity under a relay and two applications of the triangle inequality give $\delta(A,B)\ge\max(0,D_B-D_A)/2$. For a qubit, write the Bloch transformations as $r\mapsto M r+c$. The translations cancel. `qubit_growth` returns the largest eigenvalue of

$$M_B^T M_B-M_A^T M_A$$

and an optimizing antipodal pair. This is the largest difference of **squared** trace distances on the antipodal sphere. Its sign detects the existence of a strictly reviving pair for that window. It does not maximize the unsquared difference or its sum along a trajectory. Use [non_markovian.hpp](include/physis/quantum/non_markovian.hpp) to integrate backflow for a fixed pair or inspect a given time-local generator.

For example consider the Pauli channel with probabilities $(1-2p,p,p,0)$ in order $I,X,Y,Z$. From $p=0.12$ to $p=0.20$ the maximum squared increase is $-0.2176$. Every distinct ordinary pair contracts, yet $\delta=0.03$. One analytic check uses Pauli twirling to restrict the relay to Pauli channels. By symmetry take equal flip probabilities $r$ for $X,Y$ and probability $s$ for $Z$. Relative to the desired later distribution, the identity component has excess $0.16-1.28r-0.76s$, and the $Z$ component has excess $0.24r+0.76s$. Their positive parts sum to at least $0.03$ for nonnegative $r,s$. The choice $r=1/8,s=0$ attains it. For Pauli channels the half-diamond distance equals total variation of these probabilities, by testing on a Bell pair and bounding by the same classical mixture distance.

`identifiability` finds the numerical kernel of $A$ on traceless Hermitian matrices using pivoted QR. If the full Hermitian rank is $r$, a compatible Hermiticity-preserving trace-preserving linear extension has $(d^2-r)(d^2-1)$ free real parameters **before positivity**. Existence of a linear extension requires $\ker A\subseteq\ker B$. The reported leakage is the maximum Hilbert–Schmidt gain of $B$ on the numerical kernel. Its maximizing direction is split into positive and negative parts to supply normalized input states. The witness charges their actual earlier separation. Numerical rank decisions alone do not certify indivisibility. Vary `tolerance` near a small singular direction, or compare the channels directly.

## Distance and certificates

In the rest of the guide $A,B,X$ also denote the normalized Choi matrices of the early, late and relay channels. Let $T$ trace out the output so $T^*(Y)=Y\otimes I$. The composition is linear in the relay,

$$[C_A(X)]_{ir,js}=d\sum_{kl}A_{ik,jl}X_{kr,ls}.$$

An input-first Choi matrix explains the lack of conjugation on $A$ in this formula. The adjoint uses the conjugate coefficients. The solver implements the following primal program.

$$
\begin{aligned}
\text{minimize}\quad & d\,\lambda_{\max}(T Z)\\
\text{subject to}\quad & X\succeq0,\quad T X=I/d,\\
& Z\succeq0,\quad Z\succeq B-C_A(X).
\end{aligned}
$$

A feasible relay and its cover $Z$ give an upper bound. To see the operational meaning of the lower bound, choose a density matrix $\sigma$ and $0\preceq Q\preceq\sigma\otimes I$. The value $d\langle Q,B\rangle$ is a binary success probability. For any Hermitian $Y$ satisfying $Y\otimes I\succeq C_A^*(Q)$ the corresponding success under every relay is at most $\operatorname{tr}Y$. Thus the dual objective is

$$ d\langle Q,B\rangle-\operatorname{tr}Y. $$

Here $\langle X,Y\rangle=\operatorname{Re}\operatorname{tr}(X^\dagger Y)$. Maximizing the advantage of a binary test against a fixed channel difference gives its half-diamond norm. Minimax on the compact convex channel and tester sets allows a single test against all relays. Dualizing the relay support and the tester support gives the two programs above. The primal admits a full-rank relay and a strictly larger positive cover. The formulation follows the [channel discrimination approach of Nery and colleagues](https://doi.org/10.1103/PhysRevA.111.022206) and [Watrous's completely bounded norm programs](https://arxiv.org/abs/1207.5726), with normalization chosen here to report half distance.

### Numerical controls

`compare` uses [Chambolle–Pock splitting](https://doi.org/10.1007/s10851-010-0251-1). The linear part sends $(X,Z)$ to $(-X,-Z,-Z-C_AX,TZ)$. The first three dual steps project onto the positive cone. The last projects onto density matrices. The primal relay step enforces $TX=I/d$. In a Kraus representation $C_A$ acts on the first factor by transposed Kraus operators. This is unital and completely positive, so the Schwarz inequality gives $\|C_A\|_{2\to2}\le\sqrt d$ in Hilbert–Schmidt norm. Indeed $C_A^*(I)$ has operator norm at most $d$. Together with $\|T\|_{2\to2}=\sqrt d$, the squared norm of the stacked map is bounded by $\max(1+2d,3+d)$. The product of primal and dual step sizes is $0.98^2$ divided by this bound.

Every `check_every` iterations, the solver shifts and normalizes its relay to restore positivity and tests three possible covers, including the positive part of the residual. It repairs the dual inequalities by spectral shifts and retains the best lower and upper values independently. `verify` checks these objective bounds, trace equations and cone constraints from the actual matrices. Checks use floating-point eigensolvers with absolute tolerances. A numerical enclosure is subject to roundoff.

`Options` defaults to a $10^{-7}$ absolute gap, 12,000 iterations, checks every 20 steps and `balance` equal to one. Increasing the balance scales the primal step up and the dual step down. `converged=false` means the target gap was missed. Use the remaining interval or increase the budget. A small positive upper bound only supports approximate compatibility. Demand a lower bound exceeding numerical and experimental errors for a rejection.

The dense comparison uses $O(d^4)$ scalar storage per pair. The link contraction and spectral projections use matrices of order $d^2$ and about $O(d^6)$ operations per iteration for dense cubic eigensolves. The intended regime is qubits, qutrits and other small systems. The tomography space imposes its own size guard.

## Prediction under partial identification

`predict` asks what could happen if a state $S$ were sent through a hypothetical relay and tested by a binary effect $E$. It bounds $\operatorname{tr}[E V(S)]$ over **all** relays satisfying $\tfrac12\|B-V\circ A\|_\diamond\le c$. Use a declared tolerance $0<c\le1$. For $c<1$ the supplied comparison certificate must exhibit a relay whose actual cover cost is strictly below $c$. That slack permits numerical repair even when $A$ is singular.

Set $G=d S^T\otimes E$ and impose $TZ\preceq cI/d$ in the primal feasible set above. Maximize $\langle G,X\rangle$ and repeat with $-G$ to find the minimum. An upper bound for either signed payoff is

$$
\frac{\operatorname{tr}Y+c\operatorname{tr}R}{d}-\langle B,Q\rangle,\qquad
0\preceq Q\preceq R\otimes I,\quad Y\otimes I\succeq G+C_A^*Q.
$$

This time the dual $R$ is positive without a trace-one constraint. If a candidate cover exceeds the budget, mix the candidate relay and cover with the supplied feasible pair. Convexity of $\lambda_{\max}$ gives an admissible weight. Each endpoint retains both a feasible pair and dual multipliers. `outer()` encloses the entire range and `inner()` gives the interval between the two achieved scores. Check both `converged` flags and the two gaps.

This is a model sensitivity calculation. A particular relay's behavior on an input outside the observed image may be completely unidentified. Even uniqueness within a class of relays cannot establish that an experiment which intervenes on a correlated system and environment follows that relay. With measurement radii $r_A,r_B$ the outer interval at budget $\min(1,c+r_A+r_B)$ covers the predictions of all relays fitting the true endpoints at tolerance $c$, on the simultaneous confidence event.

## Sampling uncertainty and validation

`reconstruct(data,alpha,snapshots)` accepts a [tomography experiment](tomography.md) on a single channel. Supply calibrated testers with independent trials, a fixed design and complete information on the affine channel space. Incomplete designs are rejected. For each snapshot the implementation estimates $m=d^2(d^2-1)$ real orthonormal coordinates in the tangent space of the normalized Choi matrix. The basis consists of Hermitian input matrices tensored with traceless Hermitian output matrices.

1. Use `tomography::Information` at the fixed depolarizing center. Compute simultaneous Hoeffding intervals for the linear contrasts, allocating total failure probability `alpha` across $m$ times `snapshots` coordinates. This accounts for the multinomial outcomes within each setting by bounding the range of the per-trial score. The square root of the sum of squared radii gives a Frobenius radius $r$.
2. Project the linear estimate onto the normalized CPTP set. Euclidean projection is nonexpansive. A projection objective gap $g$ contributes at most $\sqrt{2g}$ to the distance of the computed point from the exact projection.
3. Use a half-diamond radius $\min(1,d^{3/2}(r+\sqrt{2g})/2)$. For a normalized Choi perturbation $H$, any purified input sandwiches $dH$ by $\sqrt{\sigma}\otimes I$ on each side. Schatten Hölder bounds the trace norm by $d\|\sqrt{\sigma}\otimes I\|_4^2\|H\|_F\le d^{3/2}\|H\|_F$.

`propagate` expands the numerical interval by $r_A+r_B$ and clips to $[0,1]$. This works uniformly over adaptive choices of a relay or a pair within a simultaneously covered family. It follows from contractivity under postprocessing and the triangle inequality. Systematic calibration errors require separate bounds. The default radius covers only sampling noise under the stated model.

### Fresh binary experiment

`probe` converts the dual lower witness to a state and binary measurement. On reference and system, prepare the normalized vector with amplitudes $(\sqrt{\sigma})_{ij}$ and send only the second factor through the channel. Measure the effect

$$
(\sigma^{-1/2}\otimes I)\,Q\,(\sigma^{-1/2}\otimes I).
$$

Before inversion mix the tester with a fair coin on a maximally entangled input, by default at weight $10^{-6}$. This preserves validity and controls small eigenvalues. Recompute the actual measurement's dual cap against all fitted relays, including the earlier channel's output marginal. `verify(early,probe)` separately contracts the preparation and readout to check the payoff.

After selecting the probe, collect **independent** Bernoulli trials on the later channel. `validate_probe` inverts the one-sided binomial Chernoff bound $n\,D_{\rm KL}(\hat p\Vert p_L)=\log(k/\alpha)$, where $k$ is the number of held-out tests. It handles zero and all successes separately. Subtract any supplied absolute readout bias, the postprocessing cap and the early channel radius to give a lower bound on $\delta$. The early-channel confidence budget and this holdout budget add. The holdout score uses no late-channel radius because the new trials directly estimate the selected late probability. Reusing the trials that selected the witness defeats this calibration.

### Multiple delays

`profile` takes a chronological sequence of `Snapshot{point,radius}` and compares every pair. `accumulated` encloses the sum of distances over **adjacent** steps. This sum can exceed one. Composition of feasible relays implies $\delta(A,C)\le\delta(A,B)+\delta(B,C)$. Consequently the sum of lower bounds over any partition of the time axis also bounds the adjacent sum from below. A dynamic program finds the largest such partition bound, allowing a poorly measured intermediate channel to be skipped. The upper bound sums adjacent upper endpoints. Use simultaneous radii for the whole scan. The cost is quadratic in the number of samples times the cost per comparison. The result depends on the sampling grid.

## Reproducible experiment

[The simulator](examples/divisibility_model.hpp) couples a system qubit to a driven ancillary qubit. Parameters are dimensionless, with $\hbar=1$ and the exchange strength setting the time scale. In system-environment order,

$$
H=\tfrac12(X\otimes X+Y\otimes Y)+0.11Z\otimes I+0.18I\otimes X+0.07Y\otimes Z.
$$

The jumps are $\sqrt{0.14}\,I\otimes |0\rangle\langle1|$ and $\sqrt{0.015}\,Z\otimes I$. Each trial initializes the environment at $\operatorname{diag}(0.92,0.08)$. The joint Lindblad propagator evolves four independent input preparations for each delay. A partial trace and [map reconstruction](include/physis/quantum/process_tensor.hpp) yield reduced channels. These are simulated observations.

| Diagnostic | Result |
|---|---|
| Sample times | 0, 0.77, 1.5, 2.35, 3.08 |
| Half-diamond distance from time 1.5 to 3.08 | 0.5332376 to 0.5332378 |
| Sum over four consecutive windows | 0.5853993 to 0.5854000 |
| Compatible relay survival of $\lvert0\rangle$ at budget 0.57, times 1.5 and 3.08 | About 0.408782 to 0.830930 |
| Fitted distance from simulated counts | About 0.533664 |
| Simultaneous interval after sampling uncertainty | 0.446715 to 0.620613 |
| Fresh binary test | 17,079 successes in 20,000 trials |
| Lower bound using new trials and early uncertainty | 0.483847 |

[The executable](examples/divisibility.cpp) first compares the model channels. It then generates independent counts for the two selected times using `std::mt19937_64` seeded with 930753. Each time uses 20,000 trials per combination of six Pauli eigenstate preparations and three Pauli readouts. A further 20,000 trials measure the fitted binary witness. The example allocates 0.025 to the two-channel confidence family and 0.025 to the holdout, for joint coverage at least 95% under the sampling assumptions.

From the Physis project root run

```sh
cmake -S . -B build/divisibility -DPHYSIS_CHECKS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/divisibility --target example_physis_divisibility \
  check_physis_divisibility check_physis_divisibility_probes \
  check_physis_divisibility_prediction check_physis_divisibility_data
ctest --test-dir build/divisibility -R '^check_physis_divisibility' --output-on-failure
build/divisibility/quantum/example_physis_divisibility
python quantum/tests/divisibility_reference.py build/divisibility/quantum/example_physis_divisibility
```

The Python command is optional. [The reference implementation](tests/divisibility_reference.py) uses QuTiP 5.4.0, CVXPY 1.9.4, SCS 3.4.0, NumPy 2.5.5 and SciPy 1.18.1 in the tested environment. It evolves an entangled reference, system and environment directly by Runge–Kutta integration, recovering the five normalized Choi matrices within $2.6\times10^{-13}$ Frobenius error. It solves a separate two-cover block formulation of the diamond norm on unnormalized matrices, using Kraus decompositions and SCS. Across 12 comparisons the largest absolute difference from a C++ interval midpoint was $9.4\times10^{-8}$ or less. Two additional constrained programs give endpoint probabilities 0.408782168 and 0.830930372. A final relay optimization gives success 0.3197588121 against the binary witness, below the computed cap 0.3197588495. The script also checks the tomography by Pauli regression and tests the readout on a full joint propagation.

## Scope and reading

* [Breuer, Laine and Piilo](https://arxiv.org/abs/0908.0238) use trace-distance revivals. [Rivas, Huelga and Plenio](https://arxiv.org/abs/0911.4270) use CP-divisibility. [Hall and colleagues](https://arxiv.org/abs/1009.0845) analyze canonical rates and a Pauli example illustrating the difference.
* [Heinosaari and colleagues](https://arxiv.org/abs/1205.0641) study extensions of partially specified operations. [Buscemi and Datta](https://arxiv.org/abs/1408.7062) relate divisibility to information order. [Chruściński, Rivas and Størmer](https://arxiv.org/abs/1710.06771) clarify the role of noninvertibility. [Milz and colleagues](https://arxiv.org/abs/1901.05223) explain why divisible maps can coexist with correlations seen by multi-time interventions.
* [Thinh and colleagues](https://arxiv.org/abs/1808.00358) develop process tomography confidence regions. The simple coordinate bounds here can become conservative with increasing dimension. They assume calibrated preparation and measurement and a common repeatable process.
* [Settimo and colleagues](https://arxiv.org/abs/2506.08103) compare divisibility in Schrödinger and Heisenberg pictures. This module uses Schrödinger postprocessing. [Seif and colleagues (2026 preprint)](https://arxiv.org/abs/2602.13145) investigate single-snapshot Pauli channels and generator assumptions. [Goodwin and colleagues (2026)](https://arxiv.org/abs/2601.07934) learn memory dynamics from gate data. The present comparisons make no assumption of a time-independent Lindblad embedding or a fitted memory kernel.
