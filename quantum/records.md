# Quantum measurement records over a finite experiment

A detector integrates light during a sequence of exposures. It misses some photons, sometimes fires in the dark and saturates at two counts. A pulse can depend on what was reported. What is the probability of an entire record? How does later evidence change the inferred result of an intermediate probe? Can an experiment be biased so that unusually active records occur often enough to sample?

[`records.hpp`](include/physis/quantum/records.hpp) handles these questions with finite-dimensional quantum instruments in `physis::quantum::records`. Link `physis::quantum` with C++20. All examples use $\hbar=1$. Times must be consistent with the inverse-frequency units of the Hamiltonian, and jump operators include the square root of their rates.

| Use | Operation | Semantics |
| --- | --- | --- |
| Build a monitored step | `from_kraus`, `count_bins`, `weak_step` | General instruments, finite-exposure photon counts, jump and quadrature readout |
| Modify the apparatus | `readout`, `feedback`, `memory_control` | Classical report errors, immediate conditional pulses, control with a persistent classical register |
| Condition on observations | `filter`, `sample` | Replay a record or generate one with a supplied random stream |
| Use past and future evidence | `backward_effects`, `retrodict` | Probabilities for a specified intervening measurement |
| Analyse correlated observations | `additive_moments` | Mean and variance of any additive real score and the final ensemble state |
| Change the record distribution | `doob_transform`, `target_mean` | Finite-time exponential bias or a calibrated target mean |

Use [`counting.hpp`](include/physis/quantum/counting.hpp) for ideal event times, generating functions and uncapped count moments under a fixed Lindbladian. [Gaussian monitoring](gaussian_monitoring.md) treats bosonic quadratures through conditional means and covariances. The discrete instruments here allow non-Gaussian finite-dimensional states, sequences of different measurements and record-dependent control. A [process tensor](process_tensor.md) addresses memory in the environment beyond the state propagated here.

## Worked experiment with a saturated counter

In the existing basis `lowering()` maps level 0 to level 1. The model below has decay, pumping and dephasing. Five exposures use two drives. The detector reports 0, 1 or at least 2. On selected exposures a report of one triggers a $Y$ pulse and a saturated report triggers an $X$ pulse. The example infers a missing probe result and finds a field that raises the expected **reported** sum from about 1.0845 to 2.2672.

```cpp
#include <physis/quantum/records.hpp>
#include <array>
#include <cassert>
#include <cmath>
#include <iostream>

int main() {
  using namespace physis::quantum;
  using namespace physis::quantum::records;

  const auto I = Operator::identity(2), X = pauli_x(), Y = pauli_y(), Z = pauli_z();
  const auto rho = .5*(I + .23*X - .41*Y + .66*Z);
  const auto loss = lowering();
  const std::vector<Operator> jumps{std::sqrt(.79)*loss, .4*dagger(loss), .3*Z};
  const std::array efficiency{.72, .15, .08};
  const std::array duration{.81, 1.3, .57, .77, .39};

  Schedule experiment;
  for (Index k = 0; k < duration.size(); ++k) {
    const auto h = k%2 ? -.13*X + .31*Y + .07*Z : .37*X + .11*Y - .23*Z;
    const auto bins = count_bins(lindbladian(h,jumps), duration[k], 2, efficiency, .035);
    experiment.push_back(k == 0 || k == 2 || k == 3 ? feedback(bins,{I,Y,X}) : bins);
  }
  const Outcomes word{0,1,2,1,0};
  const auto forward = filter(experiment,rho,word);
  const auto future = backward_effects(experiment,word);
  const auto probe = from_kraus({{.5*(I+Y)}, {.5*(I-Y)}});
  const auto past = retrodict(probe,forward.states[2],future[2]);
  std::cout << "log probability " << forward.log_probability
            << ", P(+Y | evidence, probe inserted) " << past[0] << '\n';

  const Scores score(experiment.size(),{0,1,2});
  const auto natural = additive_moments(experiment,rho,score);
  const auto fit = target_mean(experiment,rho,score,2.2671724576441026,-2.,1.);
  assert(std::abs(fit.field + .84) < 1e-9);
  std::cout << "mean " << natural.mean << " -> " << fit.achieved.mean
            << ", field " << fit.field << ", log Z " << fit.ensemble.log_partition << '\n';

  calx::random::Stream rng(43,1,0,0);
  const auto rare = sample(fit.ensemble.steps,fit.ensemble.initial,rng);
  double q = 0;
  for (Index k = 0; k < experiment.size(); ++k) q += score[k][rare.outcomes[k]];
  const double log_weight = fit.field*q + fit.ensemble.log_partition;
  const auto replay = filter(experiment,rho,rare.outcomes);
  assert(std::abs(rare.log_probability + log_weight - replay.log_probability) < 1e-9);
}
```

The selected word has log probability −8.59146602948. An intervening $Y$ measurement **between** the second and third exposures would give probability 0.47013216074 for its positive branch conditional on that word. These are different experiments. The first likelihood assumes the original uninterrupted sequence. The probe calculation includes the physical disturbance of the inserted measurement.

## Instruments and detectors

Write $\mathcal M_{k,y}$ for the unnormalized map at step $k$ given outcome $y$. Each map is completely positive (CP). The total $\sum_y\mathcal M_{k,y}$ preserves trace. A `Schedule` is a vector of instruments with common Hilbert dimension. Duration, detector setup, Hamiltonian, alphabet and feedback can change between steps. Copies of an instrument share immutable matrices.

`from_kraus({{K00,K01}, {K10}})` groups alternatives that generate the **same** report. The first branch is $K_{00}\rho K_{00}^\dagger + K_{01}\rho K_{01}^\dagger$. Adding amplitudes instead would describe coherent alternatives. A physically impossible label can be supplied as one zero matrix.

The lower-level `Instrument(d,maps)` takes dense row-major Liouville matrices. In the existing `Operator` row order,

$$
M_{ad+b,id+j} = [\mathcal M(|i\rangle\langle j|)]_{ab},
\qquad M_K=K\otimes\overline K .
$$

`map(y)` and `total()` expose these matrices. `apply(y,x)`, `pullback(y,x)` and `average(x)` act linearly on arbitrary operators. `probabilities(rho)` requires a density matrix. Construction checks each input-first Choi matrix $J_{id+a,jd+b}=M_{ad+b,id+j}$ for Hermiticity and positive semidefiniteness relative to its own norm. This prevents a dominant outcome from masking an invalid small branch. Trace preservation is checked on the summed adjoint acting on the identity.

### Exact finite exposures at constant rates

Let $\mathcal L$ be the full GKSL generator. For detector efficiencies $\eta_\ell$ and independent Poisson dark rate $\nu$,

$$
\mathcal J(\rho)=\sum_\ell\eta_\ell L_\ell\rho L_\ell^\dagger+\nu\rho,
\qquad \mathcal A=\mathcal L-\mathcal J .
$$

`count_bins(model, exposure, N, efficiencies, dark_rate)` counts **all** detected channels together. An empty efficiency span selects unit efficiency. Dark events advance the counter without changing the instantaneous state. Start the count sectors at $(\rho,0,\ldots,0)$ and evolve

$$
\begin{aligned}
\dot\rho_0&=\mathcal A\rho_0,\\
\dot\rho_n&=\mathcal A\rho_n+\mathcal J\rho_{n-1} &&(0<n<N),\\
\dot\rho_N&=\mathcal L\rho_N+\mathcal J\rho_{N-1}.
\end{aligned}
$$

One block matrix exponential yields all branch maps. The last equation continues the **full** dynamics after saturation, collecting every count $n\ge N$. Summing recovers $\dot\rho=\mathcal L\rho$. This avoids computing a rare tail by subtracting two nearly identical probabilities. For example the checks resolve a two-or-more Poisson probability near $5\times10^{-25}$. $N=1$ is a threshold detector. Scores $0,1,\ldots,N$ count clipped reports. Increase $N$ and test convergence if actual photon totals are of interest.

The model assumes no dead time, no count-dependent dynamics inside an exposure and time-independent rates for that exposure. A feedback pulse occurs **after** the report. Splitting a long exposure and summing the subcounts with saturation gives the same distribution if the apparatus remains unchanged and feedback is deferred until the end.

An undriven decaying two-level system cannot emit twice. In a rotated basis, cancellation can leave a tiny indefinite matrix for this forbidden outcome. For zero dark rate, the implementation checks any failed CP audit of a multiple-count map with Frobenius norm at most $64d^2\epsilon_{\rm mach}$ against a separate support calculation. Start with the full Hilbert space, take the span of all detected jump images, and close it under $-iH-\sum_j L_j^\dagger L_j/2$ and all jumps with nonzero missed fraction. Repeat for subsequent counts. If that space vanishes, the failed map is set to zero. The rank test uses reorthogonalization with a threshold of $32d\epsilon_{\rm mach}$ times each generator's norm. Near this numerical rank boundary results can depend on precision. A small CP branch is retained, including real tails below machine epsilon.

### Continuous monitoring through complete discrete steps

`weak_step` constructs an exactly complete discrete instrument. Its continuous-time interpretation is an approximation that must be checked under refinement. This construction supports simultaneous observed jumps, homodyne readout, heterodyne readout and unobserved reservoirs.

```cpp
#include <physis/quantum/records.hpp>
#include <cmath>
#include <iostream>

int main() {
  using namespace physis::quantum;
  using namespace physis::quantum::records;
  const auto c = lowering();
  const auto system = lindbladian(.5*pauli_x(),{c, .2*dagger(c), .3*pauli_z()});
  const auto step = weak_step(system,.002,
      {{Measurement::homodyne,.8,.2}, {Measurement::heterodyne,.5}, {Measurement::count,.9}});
  Schedule experiment(500,step.instrument);
  std::vector<double> current;
  for (const auto& signal : step.signals) current.push_back(signal.increments[0].real());
  const auto start = basis_state(2,0);
  const auto stats = additive_moments(experiment,start,Scores(experiment.size(),current));
  std::cout << "integrated quadrature mean " << stats.mean
            << ", standard deviation " << std::sqrt(stats.variance) << '\n';
  calx::random::Stream rng(123,1,0,0);
  const auto observed = sample(experiment,start,rng);
  for (Index k = 0; k < observed.outcomes.size(); ++k) {
    const auto& signal = step.signals[observed.outcomes[k]];
    if (signal.click) std::cout << "click in bin " << k << ", jump " << *signal.click << '\n';
  }
}
```

For timestep $\Delta t>0$ set

$$
U=e^{-iH\Delta t/2},\quad
K_0=U\sqrt{I-\Delta t\sum_j L_j^\dagger L_j}\,U,\quad
K_j=\sqrt{\Delta t}\,U L_j U .
$$

The jump indices in this equation start at one. The API uses zero-based indices. The radicand must be positive semidefinite. These operators obey $K_0^\dagger K_0+\sum_jK_j^\dagger K_j=I$. Their unconditioned evolution is $\rho+\Delta t\,\mathcal L\rho+O(\Delta t^2)$. The unitary splitting alone gives no second-order guarantee for dissipation.

Each detector has a type, efficiency in $[0,1]$ and quadrature phase in radians. `Detector{}` is hidden. An explicitly selected active detector defaults to unit efficiency. For each sign combination $r$, define a complex coefficient $b_j(r)$.

| Type | $b_j(r)$ | `Signal` |
| --- | --- | --- |
| `hidden` | 0, $\eta_j=0$ | No readout |
| `count` | 0 | Separate click branch of weight $\eta_j$ multiplying $K_j\rho K_j^\dagger$ |
| `homodyne` | $\sqrt{\eta_j}e^{-i\phi_j}u_j$ | Real increment $u_j\sqrt{\Delta t}$ |
| `heterodyne` | $\sqrt{\eta_j/2}e^{-i\phi_j}(u_j-i v_j)$ | Complex increment $(u_j+i v_j)\sqrt{\Delta t}$ |

Each $u_j,v_j$ ranges over $\{-1,+1\}$. With $R$ sign combinations the corresponding no-count branches are

$$
\mathcal M_r(\rho) =
\frac{1}{R}\left[
 A_r\rho A_r^\dagger + \sum_j(1-\eta_j)K_j\rho K_j^\dagger
\right],
\qquad A_r=K_0+\sum_j b_j(r)K_j.
$$

The uniform algebraic sum over signs cancels cross terms and recovers each observed quadrature channel with coefficient $\eta_j$. Adding the hidden terms and click branches completes the channel. Actual outcome probabilities depend on the state. At most one count occurs per step and its quadrature increments are zero. An increment is indexed by the jump channel, and `click` carries the detected channel when present.

For homodyne detection the leading conditional mean increment is $\sqrt{\eta_j}\langle e^{-i\phi_j} L_j+e^{i\phi_j} L_j^\dagger\rangle\Delta t$, with leading variance $\Delta t$. Each heterodyne component has the same leading noise variance and half the effective efficiency. Divide the complex increment by $\sqrt{2}$ for the convention with complex noise variance $\Delta t$. This finite-alphabet approximation requires no Gaussian random variates. A raw continuous laboratory voltage needs an explicit observation model before it can be replayed as discrete data.

## Readout, control and inference

`readout(ideal,p)` takes a column-stochastic report matrix $p_{y|a}$ and constructs $\sum_a p_{y|a}\mathcal M_a$ for observed symbol $y$. Combining all columns into a single row of ones erases the label but preserves the physical measurement channel. `feedback(device,U)` applies a unitary $U_y$ to each selected output. Apply `readout` first if the pulse uses the noisy report. Apply it afterwards if only the archived data are corrupted.

`memory_control(settings,next)` stores a finite **classical** register with the register first in the tensor product. In register state $a$ use `settings[a]`, report $y$ and write $b=$ `next[a][y]`. The joint Kraus operators have form $|b\rangle\langle a|\otimes K_{a,y,\alpha}$. Input coherence between different settings is discarded. This allows an earlier report to change later generators and still permits exact ensemble calculations without enumerating all histories. The settings share the same alphabet and Hilbert dimension.

```cpp
#include <physis/quantum/records.hpp>
#include <physis/quantum/information.hpp>
#include <cassert>
#include <cmath>

int main() {
  using namespace physis::quantum;
  using namespace physis::quantum::records;
  const auto zero = basis_state(2,0), one = basis_state(2,1);
  const auto plus = .5*(Operator::identity(2)+pauli_x());
  const auto minus = .5*(Operator::identity(2)-pauli_x());
  const auto Z = from_kraus({{zero},{one}});
  const auto X = from_kraus({{plus},{minus}});
  // A positive Z outcome selects X for one step. Either X outcome restores the Z setting.
  const auto controller = memory_control({Z,X},{{1,0},{0,0}});
  const auto path = filter(Schedule(3,controller),kron(zero,plus),{0,1,1});
  assert(std::abs(std::exp(path.log_probability)-.125) < 1e-12);
  const auto system = partial_trace_a(path.states[2],2,2);
  assert(operator_frobenius_norm(system-minus) < 1e-12);
}
```

For observations $y_0,\ldots,y_{T-1}$, `filter` applies the recursion

$$
B_k=\mathcal M_{k,y_k}(\rho_k),\qquad
p_k=\operatorname{Tr} B_k,\qquad
\rho_{k+1}=B_k/p_k,\qquad
\log P(y)=\sum_k\log p_k .
$$

`sample` draws each outcome from its conditional probabilities using the given `calx::random::Stream`. Both return the initial state and every updated state. Index $k$ of `states` is **before** outcome $k$. Zero-weight histories have no conditional state and raise an exception.

The future effect of the remaining observed record satisfies $E_T=I/d$ and $E_k\propto\mathcal M_{k,y_k}^\dagger(E_{k+1})$, with trace normalized to one for numerical stability. `backward_effects` returns these matrices. The normalization drops out of `retrodict` for a probe with branch maps $\mathcal B_a$,

$$
P(a\mid\text{evidence, probe})=
\frac{\operatorname{Tr}[E_k\mathcal B_a(\rho_k)]}
     {\sum_b \operatorname{Tr}[E_k\mathcal B_b(\rho_k)]}.
$$

For an insertion immediately before step $k$ use `states[k]` and `effects[k]`. For the hidden label of an actual measurement at $k$ whose report was erased, use the original probe, `states[k]` and `effects[k+1]`, with a single erased-outcome branch at $k$ in the replayed schedule. The formula depends on the complete probe operation. A normalized product of the forward and backward matrices need not be a density matrix.

## Additive observables and rare records

`Scores` has one row per step and one finite real entry per outcome. It defines $Q(y)=\sum_k q_{k,y_k}$. Examples include clipped counts, signed particle transfers and integrated homodyne currents. Scaling the entire observation window changes these definitions. In particular, increasing the number of saturated counters at fixed duration can change the measured score.

### Moment propagation with correlations

Write $\rho$ for the current ensemble state, $\mu$ for the accumulated mean, $V$ for the variance and $C=\mathbb E[(Q-\mu)\rho_{\rm cond}]$ for a centered operator. Initialize $C=0$ and $\mu=V=0$. For a step with $p_j=\operatorname{Tr}\mathcal M_j(\rho)$, let $m=\sum_jp_jq_j$ and $a_j=q_j-m$. Then

$$
\begin{aligned}
\rho' &= \sum_j\mathcal M_j(\rho), & \mu' &= \mu+m,\\
C' &= \sum_j [\mathcal M_j(C)+a_j\mathcal M_j(\rho)],\\
V' &= V + \sum_j [a_j^2 p_j + 2a_j \operatorname{Tr}\mathcal M_j(C)] .
\end{aligned}
$$

`additive_moments` uses this recurrence. The cross term carries all previous correlations. Ten ideal repetitions of the same projective test on an unchanged eigenstate yield a variance of $100p(1-p)$ when the first result has probability $p$. Pulses that force alternating outcomes instead give a fixed total and zero variance. Subtracting a common score before centering preserves small differences on a large baseline.

### Finite-time quantum Doob transform

For real field $s$, `doob_transform` implements

$$
P_s(y)=\frac{e^{-s Q(y)}P(y)}{Z(s)},\qquad
Z(s)=\sum_y e^{-sQ(y)}P(y).
$$

Negative fields favor larger scores. Start with $G_T=I$ and propagate positive matrices backwards,

$$
G_k = \sum_j e^{-s q_{k,j}}\mathcal M_{k,j}^\dagger(G_{k+1}) .
$$

For finite fields and finite scores every $G_k$ is positive definite in exact arithmetic. Indeed a strictly positive lower bound at the next step survives multiplication by the smallest positive weight and the unital summed adjoint. With $R_k=\sqrt{G_k}$, the transformed initial state and outcome maps are

$$
\tilde\rho_0=R_0\rho_0R_0/Z,\quad Z=\operatorname{Tr}(G_0\rho_0),
\qquad
\widetilde{\mathcal M}_{k,j}(A)
=e^{-s q_{k,j}}R_{k+1}\mathcal M_{k,j}(R_k^{-1}A R_k^{-1})R_{k+1}.
$$

Each transformed instrument preserves trace on average by the backward equation. The inner square roots cancel when these maps are composed. Since $R_T=I$, a given record has the same final normalized state in the two experiments, while intermediate conditional states can differ. **Use both `Biased::initial` and `Biased::steps`.** Substituting the original initial state generally destroys the desired likelihood ratio.

The implementation subtracts the most favoured active score at each step before exponentiation, normalizes the backward matrix by its mean eigenvalue and accumulates the removed constants in `log_partition`. It reports the smallest observed eigenvalue ratio. A ratio at or below `relative_floor` (default $10^{-11}$), disappearing active weights or a failed transformed-instrument audit causes an exception. Rescale the observable or reduce the field or horizon when support cannot be resolved. Replacing the inverse by an arbitrary pseudoinverse can change the distribution.

For expectation estimates from the biased experiment, the per-record log weight returning to the physical law is $s Q+\log Z$. A large change of measure can leave one or two records carrying most of an estimate. Report weight concentration and uncertainty under independent repetitions. An exponential bias changes the likelihood of a range of scores. It does not fix an exact observed sum.

### Choosing a field

Differentiating the finite sum gives

$$
\frac{d}{ds}\log Z=-\mathbb E_s Q,\qquad
\frac{d}{ds}\mathbb E_s Q=-\operatorname{Var}_s Q.
$$

`target_mean` takes a target, lower field and upper field. Supply endpoints whose driven means bracket the target and whose effects are numerically resolvable. The solver evaluates moments under each transformed experiment and takes a Newton step using the negative variance. It bisects if the derivative vanishes or the proposal would leave the bracket. It returns the field, moments, actual transformed experiment and evaluation count. Stopping tolerance is absolute in score units. A flat response, an unattainable target within the given bracket or exhausted evaluation budget is reported explicitly.

## Scale, accuracy and evidence

For Hilbert dimension $d$, every stored branch uses $d^4$ complex values. The Choi positivity check requires a dense eigendecomposition of order $d^2$. A count threshold $N$ requires an exponential of order $(N+1)d^2$, bounded by `order_limit` (default 1,024). The weak alphabet has $2^{n_{\rm hom}+2n_{\rm het}}+n_{\rm count}$ symbols, bounded by `outcome_limit` (default 4,096). The weak and controller constructors also bound the total number of branch matrix entries by `map_entry_limit` (default $2^{24}$). A register of size $r$ replaces $d$ by $rd$. Additional working memory is needed during construction. These are dense methods for small systems. Diagonalizing every transformed branch can dominate long runs.

Use consistent frequency units. The weak instrument rejects a radicand eigenvalue below $-10^{-13}$ and sets negative roundoff at the boundary to zero. Operator and state audits use a tolerance of $2\times10^{-10}$, with relative Choi tests per branch. Filtering normalizes each state independently and logs the successive probabilities. This addresses small **products** of probabilities. Probabilities below floating-point range in a single exposure still cannot be recovered. Split exposures where the observation model permits it. Refine timestep, detector saturation, Hilbert truncation and field separately.

### Portable and independent checks

From the workspace root, with CMake and a C++20 compiler, run the [portable suite](tests/check_records.cpp).

```sh
work="$PWD/build/earth-next/qtraj"
mkdir -p "$work/tmp" "$work/cache"
export TMPDIR="$work/tmp" XDG_CACHE_HOME="$work/cache"
cmake -S foundations/physis -B "$work/check" -DCMAKE_BUILD_TYPE=Release
cmake --build "$work/check" --target check_physis_records
ctest --test-dir "$work/check" -V -R '^check_physis_records$'
```

The optional [independent calculations](tests/reference_records.py) require only Python with QuTiP, NumPy and SciPy installed. Run `python3 foundations/physis/quantum/tests/reference_records.py`. The reference run used QuTiP 5.4.0, NumPy 2.1.3 and SciPy 1.15.3. All inputs are synthetic. These comparisons verify the mathematics and implementation without claiming experimental validation.

1. **Counting.** QuTiP constructs a column-stacked Liouvillian and recycling map. Fourier inversion of $\exp(t[\mathcal L+(z-1)\mathcal J])$ on the complex unit circle gives the resolved count maps. The oracle compares 64 and 128 points to check wraparound in this particular experiment. It enumerates every one of the $3^5=243$ words directly, obtains its probability and reweights by its total score. It inserts the $Y$ probe explicitly. No block count propagator, backward effect or Doob factorization is used in that reference.
2. **Continuous homodyne.** With $A=\sqrt{\eta}e^{-i\phi}L$, the integrated homodyne signal has generating evolution $\mathcal L(\rho)+z(A\rho+\rho A^\dagger)+z^2\rho/2$. The oracle extracts its first two Taylor coefficients on a complex circle and compares unconditional evolution with QuTiP `mesolve`. The C++ suite checks the weak instrument against this continuum reference at fixed total duration 1.2, phase 0.37, efficiency 0.72 and field −0.84.
3. **Structure.** Tests cover exact Poisson dark counts, photon-loss tails, exposure subdivision, complex qutrit basis changes, irreversible report loss, register feedback, missing evidence, positivity defects, signed scores, constant offsets, impossible records, complete word likelihood ratios and ill-conditioned tilts.

Absolute errors for the homodyne refinement experiment are shown below. Density error uses the Frobenius norm. The mean error has a small leading coefficient and reaches its asymptotic regime later than the variance.

| Steps | Mean | Variance | Log partition | Density |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 7.5804e−5 | 1.9816e−2 | 1.0495e−2 | 5.4242e−3 |
| 64 | 4.9517e−5 | 9.8901e−3 | 5.2885e−3 | 2.6894e−3 |
| 128 | 2.7633e−5 | 4.9405e−3 | 2.6545e−3 | 1.3391e−3 |
| 256 | 1.4532e−5 | 2.4692e−3 | 1.3299e−3 | 6.6815e−4 |
| 512 | 7.4440e−6 | 1.2343e−3 | 6.6558e−4 | 3.3373e−4 |

## Methods and research directions

- [Rouchon's introduction to stochastic master equations](https://arxiv.org/abs/2208.07416) derives monitoring models from repeated measurements. [Wonglakhon, Wiseman and Chantasri](https://arxiv.org/abs/2408.14105) analyse positivity, normalization and higher-order unravelings. The weak step above uses a square-root completion with a first-order continuum limit. Trace preservation by itself gives no error estimate.
- [Gammelmark, Julsgaard and Mølmer](https://arxiv.org/abs/1305.0681) develop the past quantum state. [Guevara and Wiseman](https://arxiv.org/abs/1503.02799) address the related task of inferring a state from partly observed records. Here `retrodict` answers a specified probe question. Inferring an unobserved bath record requires a model of the missing measurement.
- [Landi, Kewming, Mitchison and Potts](https://arxiv.org/abs/2303.04270) connect continuous measurement to counting statistics. [Menczel and colleagues, PRX Quantum (2026)](https://journals.aps.org/prxquantum/abstract/10.1103/4hc1-l8w4) investigate relations between count ensembles and first-passage times. A saturated final count gives a threshold-crossing probability for a nondecreasing counter. A signed score can cross a threshold and return below it.
- [Cilluffo and colleagues](https://arxiv.org/abs/2007.15659) study discrete-time trajectory bias at the level of Kraus operators. [Carollo and colleagues](https://arxiv.org/abs/2101.04138) discuss large deviations of jump and diffusive processes. The implementation here keeps both time boundaries, allows a changing instrument and uses no stationary eigenvector approximation.
- [Rosal and colleagues](https://arxiv.org/abs/2512.11078) analyse feedback where the last detected channel controls subsequent dynamics. `memory_control` offers a discrete version with a general finite transition table. A detector with continuous memory or a physical delay line requires additional modelling.
- [Gupta and colleagues (2026)](https://arxiv.org/abs/2610.03026) investigate quantum resources for rare-event sampling. Resource comparisons for implementing a stochastic process on quantum hardware are separate from this classical dense-matrix simulation.
