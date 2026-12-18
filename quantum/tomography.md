# Reconstructing open quantum dynamics from counts

A qubit is prepared, observed, prepared again and observed again. Does the first preparation still predict the last observation after we hold the intermediate state fixed? Answering this question requires identifying which joint probabilities the apparatus measured, which process parameters they constrain and how much uncertainty remains after finite sampling.

[Tomography](include/physis/quantum/tomography.hpp) constructs physical measurement models and projects noisy estimates. [Statistical inference](include/physis/quantum/tomography_fit.hpp) fits independent multinomial counts, tests identifiability and estimates linear observables. Both are C++20 headers in `physis::quantum::tomography`. They complement the direct evolution and inversion of exact output operators in [process tensors](process_tensor.md). They require calibrated preparations, instruments and measurements.

## A channel from eighteen settings

The following data have exactly the expected frequencies for a qubit channel that retains 60% of each input Bloch vector. The six inputs and three measurement axes identify all 12 real channel parameters. The final observable is the probability of $Y+$ given $Y+$. Using complex states here also checks the Choi transpose convention.

```cpp
#include <physis/quantum/tomography_fit.hpp>
#include <array>
#include <iostream>

int main() {
  using namespace physis::quantum;
  using namespace physis::quantum::tomography;
  const std::array axes{pauli_x(), pauli_y(), pauli_z()};
  auto basis = [](const Operator& p) {
    const auto id = Operator::identity(2);
    return Effects{.5 * (id + p), .5 * (id - p)};
  };
  std::vector<Setting> settings;
  for (unsigned i = 0; i < 3; ++i)
    for (unsigned sign = 0; sign < 2; ++sign)
      for (unsigned j = 0; j < 3; ++j) {
        const auto input = basis(axes[i])[sign];
        const unsigned successes = i == j ? (sign ? 20 : 80) : 50;
        settings.push_back({channel_tester(input, basis(axes[j])), {successes, 100 - successes}});
      }
  Experiment data(Space::channel(2), std::move(settings));
  const auto model = fit(data);
  const Information info(data);
  if (!model.converged() || !info.complete()) return 1;
  const auto y = basis(pauli_y());
  const auto test = info.contrast(channel_tester(y[0], y)[0]);
  if (!test.interval) return 2;
  const auto output = choi_apply(data.space().choi(model.estimate), y[0]);
  std::cout << info.rank() << ' ' << trace(y[0] * output).real() << ' '
            << test.interval->estimate << ' ' << test.interval->radius << '\n';
}
```

The first three values are `12 0.8 0.8`. One estimate maximizes likelihood subject to physicality. The other is a linear estimate with a finite-sample confidence bound. They need not coincide on noisy data.

## Which matrix is being inferred?

Order tensor legs chronologically, with the last index varying fastest. Each system leg has the same dimension $d\ge 2$. Internally **every estimate $X$ has trace one**. A comb describes a sequence of channels with possible hidden memory. Its input is open to the experimenter. A process starts with the system supplied by the experiment.

| Space | Legs | Matrix order $n$ | Trace in the external Choi convention |
|---|---|---:|---:|
| `Space::state(d)` | initial output | $d$ | 1 |
| `Space::channel(d)` | input, output | $d^2$ | $d$ |
| `Space::comb(d,L)` | $L\ge1$ input-output pairs | $d^{2L}$ | $d^L$ |
| `Space::process(d,K)` | initial output, $K$ input-output pairs | $d^{2K+1}$ | $d^K$ |

`space.choi(X)` validates and restores the external normalization for `choi_apply` or `open::ProcessTensor(d,K,space.choi(X))`. Divide a raw external Choi matrix by `space.choi_trace()` before fitting a projection. The legs of a complete tester evaluate probabilities by $p_j=\operatorname{Re}\operatorname{Tr}(E_j^\dagger X)$.

* For states, a setting contains POVM effects and their counts.
* `channel_tester(input, readout, controls)` starts with $d\,\rho^T$. `process_tester(d, controls, readout)` omits this factor. Each intermediate instrument contributes $d\,J(B_a)^T$ for the observed branch $a$. Append the terminal measurement effect. Both transposes are ordinary matrix transposes in the computational basis.
* An `Instrument` is a list of CP branches. Each branch is a Kraus list. Jointly the branches must preserve trace. `measure_prepare(effects, preparations)` realizes $\rho\mapsto\operatorname{Tr}(M_a\rho)\sigma_a$. Equal preparations implement a causal break. Distinct ones allow classical feed-forward from that outcome. Other instruments, including coherent rotations and noisy measurements, can be supplied directly.
* A setting records all outcomes in lexicographic order, with terminal outcome fastest. Include zero counts and measured failure events. Renormalizing a selected branch loses information about its occurrence rate. Use separate settings for different choices of pulse. The convenience constructors use a fixed sequence of instruments. Custom joint testers can represent more general adaptive designs.

Each effect must be positive. A valid tester can sum to something other than the identity. Its sum must evaluate to one throughout the causal affine space. `validate_tester` checks this condition at $I/n$ and on all tangent directions. The user remains responsible for the physical correspondence between the control pulses and those matrices.

## Geometry, optimization and stopping

Write $B$ for the last output and $A$ for its input. For a normalized deterministic comb, causality requires

$$
\operatorname{Tr}_B X=X_{\mathrm{prev}}\otimes I_A/d,\qquad
X_{\mathrm{prev}}=\operatorname{Tr}_{AB}X.
$$

This condition repeats on the prefix down to a scalar or an initial state. It prevents a choice of later input from changing earlier probabilities. Trace preservation of a single channel on all inputs together would miss such backward signals. The real dimension of the allowed affine space satisfies $r(n)=n^2-(n/d)^2+r(n/d^2)$ with $r(1)=0$ and $r(d)=d^2-1$. Two qubit intervals have 204 parameters with an open initial input. One intervention on a supplied qubit state gives 51.

`space.affine(H)` takes the Hermitian part and applies the orthogonal projector

$$
P(H)=H+\left[P_{\mathrm{prev}}(\operatorname{Tr}_{AB}H)\otimes I_A/d
                     -\operatorname{Tr}_B H\right]\otimes I_B/d .
$$

The final tensor factor gives the minimum Frobenius norm lift of a correction to the partial trace. The base operation sets trace one by a scalar shift. Replacing one by zero gives the linear tangent projector `space.tangent(H)`, denoted $T$.

`physical_projection(space, raw)` minimizes half the squared Frobenius distance to the raw estimate. It uses Dykstra corrections to alternate between the causal affine space and the density matrices. The latter projection subtracts a common threshold from the eigenvalues and truncates at zero, with threshold chosen for trace one. The real representation has each eigenvalue twice. Projecting that representation to trace two and averaging both copies avoids choosing complex eigenvectors in almost degenerate clusters. On convergence, a small negative eigenvalue from finite precision is removed by mixing with the maximally mixed matrix. The residual measures separation of the two projection steps before this repair. Inspect `converged` and `gap`. A capped projection may still be indefinite.

For counts $c_{sj}$ with totals $N_s$, grand total $N$ and frequencies $f_{sj}$, `fit(data)` minimizes

$$
F(X)=\frac{1}{N}\sum_{s,j:c_{sj}>0}c_{sj}\log\frac{f_{sj}}{p_{sj}(X)}.
$$

This convex loss is the multinomial deviance divided by $2N$. All log units are natural. A positive count predicted with zero probability gives infinite loss. Empty cells contribute zero. Projected descent starts at $I/n$, adapts the trial step by successive gradient differences and backtracks along the feasible segment. `FitOptions` sets iteration, line search and inner projection budgets. `Stop::iterations`, `Stop::projection` and `Stop::line_search` preserve the last feasible iterate and indicate incomplete optimization.

Both optimizers report a first-order bound. Let $H$ be the gradient plus any normal to the affine constraints. The Dykstra normal divided by the step is convenient in likelihood fitting. Since every feasible displacement is orthogonal to the added normal, convexity gives

$$
F(X)-F(X_*)\le\max_{Y\ \mathrm{feasible}}\langle H,X-Y\rangle
\le\langle H,X\rangle-\lambda_{\min}(H).
$$

The last bound minimizes the linear functional over all density matrices. It remains valid at a rank-deficient optimum in exact arithmetic. `Fit::gap` bounds excess negative log likelihood **per shot**. For projection the corresponding `Projection::gap` bounds excess half squared distance, so distance to the exact projection is at most $\sqrt{2\,\mathrm{gap}}$. These are floating-point diagnostics, separate from statistical uncertainty. A small likelihood gap alone cannot establish a unique estimate.

## Identifiable quantities and confidence

`Information(data)` uses the fixed full-rank reference $X_0=I/n$. An alternative interior point can be supplied. For each outcome, expand the Hermitian tangent effect in real orthonormal coordinates. The expected Fisher information on the affine hull is $D^T D$ with rows

$$
D_{sj}=\sqrt{N_s/p_{sj}(X_0)}\,\operatorname{vec}(T E_{sj})^T.
$$

Fixed outcomes have zero derivative. A pivoted QR of $D$ gives the numerical rank directly. Compare `rank()` with `parameters()`. Restricted input states can hide coherences. Unitary intermediate controls alone can leave entire multi-time directions unmeasured. Positivity may add information at special boundary points, which this affine test does not assume.

For a Hermitian observable $A$, `contrast(A, alpha, comparisons)` solves $D^T w=\operatorname{vec}(T A)$ for the minimum-norm weights. An unresolved direction leaves both `standard_error` and `interval` empty. Otherwise $\|w\|_2$ is the regular local standard error at the reference. The returned interval uses a separate linear estimate with weights $b_{sj}=w_{sj}\sqrt{N_s/p_{sj}(X_0)}$,

$$
\hat a=\langle A,X_0\rangle+\sum_{sj}b_{sj}[f_{sj}-p_{sj}(X_0)].
$$

For independent trials with predetermined settings and $m$ prespecified comparisons, the [Hoeffding inequality](https://mathworld.wolfram.com/HoeffdingInequality.html) and a union bound give the simultaneous radius

$$
\sqrt{\frac{\log(2m/\alpha)}{2}
  \sum_s\frac{(\max_j b_{sj}-\min_j b_{sj})^2}{N_s}}
 +\sqrt{2}\,\epsilon .
$$

The range is over all mutually exclusive outcomes of one shot. The last term covers the residual $\epsilon$ in the linear system using the Frobenius diameter of density matrices. The linear estimate may exceed physical limits. The interval applies to the observable, including when the true state is on the boundary. Fix the reference and comparison family independently of the shots, or use separate pilot data. Choosing weights from the same fitted data invalidates this guarantee. Drift, miscalibrated instruments and correlated trials can invalidate both uncertainty calculations.

`break_contrast` takes a span in outcome order 00, 01, 10, 11. For example, use `break_contrast(Counts{800,200,200,800}, .05, 20)`. It contrasts the two conditional probabilities of final outcome 0. Fix the re-prepared state and all subsequent operations across histories. Given positive row totals $n_0,n_1$, the corresponding radius is $\sqrt{\log(2m/\alpha)(1/n_0+1/n_1)/2}$. A nonzero `absolute_lower` witnesses conditional dependence under the experiment assumptions. A null result for a few controls cannot prove Markovianity. Classical correlations, device drift or a faulty break can all produce apparent dependence. This test does not distinguish quantum memory from those alternatives.

## A reproducible two-device experiment

[Giarmatzi, Jones, Gilchrist, Pakkiam, Fedorov and Costa, *Quantum* 9, 1952 (2025)](https://quantum-journal.org/papers/q-2025-12-18-1952/) measured a superconducting qubit through two intervals on a University of Queensland processor and on IBM Perth. The [source archive at revision 154235f8](https://github.com/Christina-Giar/NMN-tomo/tree/154235f8bbf5e70eb71c325370a67b1894490452) supplies joint shot counts and independent semidefinite projections. The example uses the UQ run `97,97` and the first Perth timing pair `21.333,21.333`, in ns.

### Reproduction

Run from the infrastructure root with the Calx, Morphe and Physis checkouts present. The normal build and CTest checks are offline. The optional [reference script](examples/tomography_reference.py) uses Python 3, NumPy and curl. `--solve` adds SciPy, CVXPY and Clarabel. Only `--fetch` permits a download. Files are SHA-256 checked before parsing. The experiment never executes the source notebook.

```sh
out="$PWD/build/quantum-tomography"
mkdir -p "$out/tmp" "$out/cache"
export TMPDIR="$out/tmp" XDG_CACHE_HOME="$out/cache" PYTHONPYCACHEPREFIX="$out/cache"
cmake -S foundations/physis -B "$out/release" -DCMAKE_BUILD_TYPE=Release -DPHYSIS_CHECKS=ON
cmake --build "$out/release" -j2 --target example_physis_tomography check_physis_tomography check_physis_tomography_fit
ctest --test-dir "$out/release" --output-on-failure -R '^check_physis_tomography'

# Optional independent validation environment
python3 -m pip install --target "$out/packages" numpy scipy cvxpy clarabel
export PYTHONPATH="$out/packages" OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
for device in uq ibm
do
  python3 foundations/physis/quantum/examples/tomography_reference.py \
    "$out/release/quantum/example_physis_tomography" "$out/observations" \
    --fetch --solve --device "$device"
done
```

Omit `--fetch` on subsequent runs. The input files are `NMN_lab_rslts.json` and `NMN_tomog_rerun.json`. With `--solve`, `Ws/Wphys_all.mat` is cached as `Wphys_all.mat`. For the published projection check the script compares the **entire trace-one matrix** with the corresponding archived `Wph_uq_9797` or `Wph_ibm_2121` divided by four.

### Two groupings of the same events

The archive labels the intermediate preparation **actually realized**, which depends on the first measurement. The [pulse protocol in section 3](https://arxiv.org/pdf/2308.00750) produces antipodal states for opposite outcomes with a common rotation. An archive key such as `xp,x,xp,x` identifies the initial state, first measurement axis, realized second state and final axis. The two outcome bits are in time order. A row of the archive groups events across two different pulse choices.

* To replicate the original linear inversion, keep that grouping. Normalize each archive row by its own total. Take signed Pauli moments for the four legs, using the sum of the two Z branches for the identity moment and transposed Pauli matrices on the input legs. For each unnormalized signed moment the coefficient of the corresponding Pauli string in $X$ is $1/64$ times that moment. This includes the factor $1/4$ for trace-one normalization. Apply `physical_projection`. The reference is the archived matrix, since the paper also discusses uncertainty from measurement and resampling.
* For the likelihood, pair outcomes `00,01` from the designated second state with `10,11` from its antipode. These counts belong to one intermediate pulse. Both pulse choices are used and every event appears once. Each of the 324 pulse settings now sums to exactly 9,216 shots at UQ or 8,000 at Perth. Use these actual archived totals. The nominal trial count in the protocol description differs.
* The [C++ experiment](examples/tomography.cpp) constructs the corresponding instrument, fits a two-stage comb and compares it with a product of two channels. In the product model each probability factors into the first outcome probability and a second probability conditional on the realized preparation. Grouping counts by input and readout separately for each interval therefore gives the two independent channel maximizations. The product fit is a restricted null model for the same records.

### Prediction on withheld controls

The example also refits both models on 258 settings and evaluates predictions on 66 held-out settings. Enumerate the 162 pulse pairs from zero, with fastest index last. The order is initial preparation ($X+,X-,Y+,Y-,Z+,Z-$), first readout axis, intermediate preparation axis and final readout axis. Axes run $X,Y,Z$. Hold out both signs of each pair whose index is divisible by five. This keeps every original archive row within one group. The training design still spans all 204 directions. Both estimators start fresh without using the full-data fit.

### Numerical checks

The table reports a GCC Release run. The independent solution used Python 3.13, NumPy 2.5.5, SciPy 1.18.1, CVXPY 1.9.4 and Clarabel 0.11.1. Small differences in iteration counts and last digits are expected.

| Quantity | UQ | IBM Perth |
|---|---:|---:|
| Archived shots | 2,985,984 | 2,592,000 |
| Design rank / parameters | 204 / 204 | 204 / 204 |
| Deviance of product fit | 74,426.34 | 7,880.65 |
| Deviance of projected linear inversion | 52,381.89 | 5,877.76 |
| Deviance of causal likelihood fit | 27,884.45 | 1,952.13 |
| Held-out deviance of product fit | 15,400.01 | 1,501.53 |
| Held-out deviance of causal fit | 8,765.30 | 399.07 |
| Likelihood gap bound per shot | $9.36\times10^{-8}$ | $9.51\times10^{-8}$ |
| Frobenius distance to archived projection | $1.94\times10^{-6}$ | $2.60\times10^{-6}$ |
| Likelihood difference per shot against independent solver | $1.05\times10^{-10}$ | $4.04\times10^{-10}$ |
| Frobenius distance to independent likelihood fit | $1.97\times10^{-6}$ | $4.65\times10^{-7}$ |
| Projected mutual information in nats | 0.23012 | 0.04256 |
| Fitted mutual information in nats | 0.19450 | 0.03078 |
| Projected negativity | 0.02166 | 0.00402 |
| Fitted negativity | 0.00902 | 0.00123 |

The reference likelihood solver builds Pauli testers independently and optimizes over positive Hermitian $X$ of order 16 with a separate prefix variable $Y$ of order 4. It imposes $\operatorname{Tr}_4 X=Y\otimes I/2$ and $\operatorname{Tr}_2 Y=I/2$ where subscripts indicate the output legs numbered from one. These explicit constraints avoid the recursive projector. The script also checks all setting normalizations, trace identities, positivity and deviance from the C++ result. An independent least-squares solve on the 204 admissible Pauli strings checks rank, linear weights and confidence radius.

### What the measurements support

**A fixed reset contrast.** In the idealized control model, force re-preparation of $Z+$ regardless of the first result, discard that result, then compare final $Z+$ probabilities following initial $Z+$ and $Z-$. This contrast vanishes for every product of channels. With the fixed center as reference, the linear estimate and its individual 95% Hoeffding radius are $0.06149\pm0.01155$ at UQ and $0.00567\pm0.01240$ at Perth. Only the first interval excludes zero. This is a model-based estimate of an intervention assembled from multiple settings.

**An outcome-conditioned comparison.** Scan the 324 comparisons with the intermediate preparation held fixed, using a 95% simultaneous bound per device. The largest lower bounds on absolute differences are 0.3074 at UQ and 0.3381 at Perth. At Perth the largest contrast occurs at `zp,z,xp,x`. The two conditional success fractions are 7,929/7,941 and 29/72. The small second branch is particularly vulnerable to readout misclassification. Conditioning on an earlier outcome asks a different question from varying the input and discarding that outcome.

**Interpretation.** Modeling correlations improves likelihood on both devices, including the withheld pulse settings. This split assesses transfer across controls within the same run. Predicting performance on a future calibration needs separate runs. Absolute deviances are large even after fitting the comb, given 972 independent frequencies and 204 real parameters. This flags possible calibration errors, model mismatch or extra variation. A simple chi-square calibration is unreliable at positivity boundaries. Mutual information and partial-transpose negativity across the two input-output pairs also change appreciably with the estimator. They are point summaries. A claim of quantum memory would require appropriate uncertainty on the witness and control of preparation, measurement, leakage and drift errors. The confidence bounds above cover sampling under their stated assumptions only.

## Method choices and limits

* [Chiribella, D’Ariano and Perinotti](https://arxiv.org/abs/0904.4483) develop the deterministic quantum network constraints. [Pollock et al.](https://arxiv.org/abs/1801.09811) connect operational Markovianity to breaks in the causal history. The fail case in [the geometry tests](tests/check_tomography.cpp) sends a future input signal into an earlier output despite positivity and unit trace.
* [Knee et al.](https://arxiv.org/abs/1803.10062) study CPTP projection with gradient descent for channels. [White et al.](https://arxiv.org/abs/2106.11722) address process tensor tomography, likelihood methods and low-memory models. Here every prefix is enforced explicitly. The [inference tests](tests/check_tomography_fit.cpp) include analytic interior and boundary optima, restricted probes, a complex noisy rotation and identification of a retained SWAP partner from synthetic Bell correlations.
* [Thinh et al.](https://arxiv.org/abs/1808.00358) construct process confidence regions suitable for nonlinear figures of merit. [De Gois and Kleinmann](https://arxiv.org/abs/2308.01851) derive bounds for state estimation from transformed multinomial samples. This implementation targets individual linear quantities with bounded-difference intervals. For unknown state preparation and measurement operators, [gate set tomography](https://arxiv.org/abs/2009.07301) addresses self-consistent calibration and gauge freedom.
* [Spacetime classical shadows](https://arxiv.org/abs/2210.15333) target selected correlations across space and time. A [2026 proposal by Roy et al.](https://arxiv.org/abs/2604.01482) uses one coherently retained qubit ancilla to generate complete correlated probes without mid-circuit measurement and reset. [Learning memory generators](https://arxiv.org/abs/2601.07934) offers a different route when a dynamical model and its memory timescale are the main interest. These methods require different experiments or structural assumptions.
* Use small systems and short histories. Storing $m$ dense effects costs $O(mn^2)$ complex entries, and each spectral projection is cubic in $n$. `Information` factors a real matrix with $m$ rows and $n^2$ columns. The default matrix order guard of 1024 limits construction. Fitting can become expensive well below it. With three qubit intervals there are already 3,276 real parameters. Consider shorter windows, targeted observables or tensor-network compression before materializing large designs. The implementation assumes equal leg dimensions, fixed time order, fixed known control maps and independent shots.
