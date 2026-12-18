# Qubit noise spectroscopy with finite pulse sequences

How much can a spin tell us about fluctuations in its surroundings? A pulse train selects a range of frequencies. Its sidelobes and higher harmonics can respond to sources far from the frequency of interest. This guide estimates a noise spectrum from measured coherences and tests how much the answer depends on the assumed support.

[`noise.hpp`](include/physis/quantum/noise.hpp) computes pulse responses and two exact dephasing models. [`noise_fit.hpp`](include/physis/quantum/noise_fit.hpp) fits the measured signal, determines estimable combinations of powers and scores proposed measurements. Both are C++20 headers in `physis::quantum::noise`, available through the `physis::quantum` target.

## Run the checks and experiment

Run from the infrastructure root. A standard Physis build uses the sibling Calx and Morphe checkouts. The checks and default example are offline.

```sh
b="$PWD/build/earth-next/noise-spectroscopy"
mkdir -p "$b/tmp"
export TMPDIR="$b/tmp" PYTHONPYCACHEPREFIX="$b/pycache"
cmake -S foundations/physis -B "$b/release" -DCMAKE_BUILD_TYPE=Release -DPHYSIS_CHECKS=ON
cmake --build "$b/release" --target check_physis_noise check_physis_noise_fit example_physis_noise
ctest --test-dir "$b/release" -R '^check_physis_noise' --output-on-failure
"$b/release/quantum/example_physis_noise"
```

The [optional reference](examples/noise_reference.py) requires Python 3, NumPy, SciPy and `curl` for the first download. It fetches seven small text files from the authors' repository at a pinned revision, verifies each SHA-256 digest and streams the 350 measurements to the [C++ example](examples/noise.cpp). Omit `--fetch` for subsequent offline checks. No experimental data are bundled.

```sh
python3 foundations/physis/quantum/examples/noise_reference.py \
  "$b/release/quantum/example_physis_noise" "$b/diamond" --fetch
```

### Diamond spin case

[Martina et al.](https://arxiv.org/abs/2301.05079) studied an electronic spin at a nitrogen-vacancy center in diamond in the presence of a carbon-13 spin bath. Their [public experiment directory](https://github.com/trianam/noiseSpectroscopyNV/tree/8fd086ca9b08ca7142ac441cb7c95999e58b3bee/experimentalData/experimental_data_2021) and [archived research software](https://zenodo.org/records/10786712) supply the data for this independent reconstruction. We use the three rows of each 2021 trace as first delay $t_1$ in microseconds, observed coherence and its reported uncertainty. Each file contains 19 delays from 1.65 to 1.83 µs and 31 from 2.75 to 3.05 µs. The spacing between pulses in the paper is $\tau=2t_1$, so the duration is $T=2Nt_1$. Substituting $t_1$ for $\tau$ would shift the inferred frequencies by a factor of two.

The reported 403.2 G field and 1.0705 kHz/G gyromagnetic ratio place the carbon-13 Larmor frequency near 431.6 kHz. The longest exposures exceed 290 µs. The selected timing windows probe the resonance through the third and fifth harmonics. This motivates testing an excess spectrum near 432 kHz, while retaining the entire finite-time response. The reconstruction uses a separate spectrum convention, basis and train/test split from the paper's neural-network comparison.

* Fit 250 measured contrasts at $N=1,8,16,24,32$ and predict all 100 contrasts at $N=40,48$. All delays remain in the analysis, including noisy estimates below zero or above one.
* Compare a white floor, a floor plus eight nonnegative 5 kHz bands from 412 to 452 kHz, and the same model with a first-difference penalty $2(\theta_{j+1}-\theta_j)$ on adjacent band heights in inverse microseconds. The floor is exempt. These are illustrative modeling choices. The support uses external knowledge of the field.
* Let $z$ be prediction error divided by the reported uncertainty. The table uses an average over points, with no degrees-of-freedom correction. Mean absolute error (MAE) is in coherence units.

| Model | Training mean $z^2$ | Held-out mean $z^2$ | Held-out MAE |
|---|---:|---:|---:|
| White floor | 20.35360 | 36.59453 | 0.367415 |
| Floor and bands | 1.44964 | 2.50440 | 0.081302 |
| Smoothed bands | 1.45215 | 2.51063 | 0.080967 |

The narrow-band models predict the longer sequences considerably better than the floor alone. Smoothing makes little difference to predictive accuracy. Held-out scatter still exceeds the model with independent reported errors. Calibration drift, correlations across delays, finite pulses, bath dynamics beyond classical Gaussian noise and neglected frequencies all warrant checks before interpreting the heights physically. This holdout tests another range of pulse counts within one experiment. A new apparatus or magnetic field would be a different test.

**A resolution check.** For the unsmoothed fit the central 427–437 kHz band has inferred excess angular-frequency variance $0.0279965$ µs$^{-2}$. The local, unconstrained noise scale from the nine-column design is $0.0008961$ µs$^{-2}$. Two fitted heights sit at zero. The local scale assumes a fixed spectrum model and gives no confidence interval for the constrained estimate.

Suppose the true spectrum also contains an independent, weak line. `leakage` returns how much the local linear estimate of the central variance would change per unit of added line variance. It uses the full data tangent space at the fit, allowing signed perturbations even of the zero heights.

| Line frequency | Local response |
|---|---:|
| 432 kHz | 0.9715 |
| 144 kHz | 5.6770 |
| 86.4 kHz | −18.8715 |

A weak omitted fundamental can mimic a larger central signal. The negative coefficient is possible because the estimator subtracts weighted observations to isolate a band. These derivatives diagnose vulnerability to a modeling error. They neither demonstrate the existence of those lines nor describe a finite perturbation after re-optimizing with active constraints. A useful follow-up design would include timings sensitive to the fundamental near 432 kHz and measurements that distinguish the two lower frequencies.

**Independent calculations.** The example constructs each train by repeating one Hahn block and integrates a 16-node Gauss rule on phase-limited panels. The Python reference independently sums all pulse jumps, uses a 48-node Gauss rule per band, fits with SciPy's bounded trust-region solver from a nonzero start and obtains minimum-norm contrast weights by SVD. It checks every design entry, fitted height, prediction, reported score, rank and line diagnostic. In the validation run, the largest absolute discrepancy in predicted coherence across the three fits was about $5.1\times10^{-9}$. Agreement checks the computation under common modeling assumptions.

## Model and units

In the rotating frame let $H/\hbar=\beta(t) Z/2$, with real, zero-mean, stationary classical frequency noise. Perfect instantaneous transverse $\pi$ rotations switch the sign $y(t)=\pm1$. Work in the toggling frame with the known final rotation removed. Define

$$
Y(\omega)=\int_0^T y(t)e^{i\omega t}\,dt,\qquad
C(u)=\langle\beta(t+u)\beta(t)\rangle
=\frac{1}{2\pi}\int_{-\infty}^{\infty} S(\omega)e^{-i\omega u}\,d\omega.
$$

For a Gaussian process, averaging the accumulated phase gives

$$
W=\left\langle e^{-i\int_0^T y(t)\beta(t)\,dt}\right\rangle=e^{-\chi},
\qquad
\chi=\frac12\int_0^T\int_0^T y(t)y(s)C(t-s)\,ds\,dt
=\frac{1}{2\pi}\int_0^\infty S(\omega)\,\lvert Y(\omega)\rvert^2\,d\omega .
$$

Here $S$ is an **even two-sided angular-frequency density**. With time in µs, inputs $\omega$ are in rad/µs, $S$ in µs$^{-1}$ and $Y$ in µs. Radians are dimensionless. For an axis in MHz use $\omega=2\pi f$. For a flat excess height $\theta$ over a positive interval of width $\Delta f$ and its mirror, the contribution to $C(0)$ is $2\theta\Delta f$. A one-sided density defined by $C(0)=\int_0^\infty P(f)\,df$ gives $S(2\pi f)=P(f)/2$ if both describe the same angular-frequency fluctuations. Noise specified in cycles per unit time needs the additional $(2\pi)^2$ conversion of the fluctuating variable's variance.

* `white(seq)` gives $T/2$ by Parseval for unit flat density on the infinite axis. `line(seq,w)` gives $\lvert Y(w)\rvert^2/2$ for unit covariance $\cos(w u)$, including a static Gaussian frequency offset at zero. A deterministic detuning instead adds a phase proportional to $Y(0)$.
* `bands(seq,edges)` returns coefficients for piecewise constant heights in adjacent angular frequency intervals. `integrate(seq,lo,hi,S,min_panels)` integrates one positive interval of an arbitrary nonnegative density. Split at sharp features and refine the panel count and cutoff independently. A feature missed by all nodes can give a spurious zero. Phase width per panel is at most $2\pi$ at lag $T$. The budget is one million panels per call.
* `Sequence(T,times)` takes absolute, strictly increasing pulse times inside the exposure. `cpmg(T,N)` uses $(j-1/2)T/N$, with $j=1,\ldots,N$. Zero pulses give Ramsey and one gives Hahn echo. `uhrig(T,N)` uses $T\sin^2[\pi j/(2N+2)]$. `binary(T,signs)` takes equal-duration signs beginning at $+1$.
* `filter` sums exact interval integrals $\pm\Delta t\,e^{i\omega t_{\rm mid}}\operatorname{sinc}(\omega\Delta t/2)$ with $\operatorname{sinc}(x)=\sin(x)/x$. This retains the DC limit. The independent jump formula away from zero is $i\omega Y=(-1)^N e^{i\omega T}-1+2\sum_{j=1}^N(-1)^{j-1}e^{i\omega t_j}$.
* `Repeated(block,M)` uses the finite geometric sum $\sum_{k=0}^{M-1}[(-1)^N e^{i\omega T_{\rm block}}]^k$ with a removable resonance limit. No pulse is added at a seam. This costs one block per frequency, including for odd pulse counts. Large accumulated phases eventually lose precision in floating point. Check convergence with respect to timing accuracy before trusting a narrow null or high harmonic.

## Equal spectra, different coherence

`ornstein_uhlenbeck(seq,sigma,tau)` returns **the exponent** $\chi$ for covariance $\sigma^2e^{-|u|/\tau}$. In dimensionless time $v=t/\tau$, accumulate $f'=y-f$ from zero. Integration by parts gives

$$
\chi=(\sigma\tau)^2\left[\tfrac12 f(T/\tau)^2+\int_0^{T/\tau} f(v)^2\,dv\right].
$$

Each constant-sign interval is integrated analytically. Splitting the square into its mean and variation avoids cancellation for slow noise, including the small Hahn signal $\chi\simeq\sigma^2T^3/(12\tau)$. The associated density is $2\sigma^2\tau/(1+\omega^2\tau^2)$.

`telegraph(seq,a,gamma)` returns **the signed coherence** $W$ of a stationary field taking values $\pm a$ with symmetric escape rate $\gamma$. The two conditional amplitudes give the real system

$$
\frac{d}{dt}\begin{pmatrix}W\\V\end{pmatrix}
=\begin{pmatrix}0&-a y\\a y&-2\gamma\end{pmatrix}
\begin{pmatrix}W\\V\end{pmatrix},\qquad (W(0),V(0))=(1,0).
$$

The interval exponential handles underdamping, critical damping and the fast-switching limit. The covariance agrees with the Gaussian case at $\sigma=a$, $\tau=1/(2\gamma)$. With $T=1.5$, $a=2.5$, $\gamma=0.3$ and no pulses, Gaussian coherence is 0.004881 and telegraph coherence is −0.575216. This is a counterexample to inferring full dynamics from the power spectrum. [The analytical checks](tests/check_noise.cpp) independently evolve a qubit coupled by $Z\otimes Z$ to an incoherently flipping ancilla using the Lindblad solver, with explicit $X$ operations on the qubit. They also compare the OU solution with frequency quadrature, check white and static limits, and resolve a comb near a million repetitions.

## From coherences to estimable quantities

```cpp
#include <physis/quantum/noise_fit.hpp>
#include <array>
#include <iostream>

int main() {
  using namespace physis::quantum::noise;
  std::vector<Datum> data;
  for (double time : {0.5, 1., 2.}) {
    auto echo = cpmg(time, 1);
    data.push_back({{white(echo), line(echo, 0)}, std::exp(-.1*time), .02});
  }
  const std::vector<double> initial{.2, 0.};
  Information echoes(data, initial);
  Sequence ramsey(1.);
  Datum extra{{white(ramsey), line(ramsey, 0)}, std::exp(-.4), .02};
  if (!echoes.forecast(extra).adds_direction) return 1;
  data.push_back(extra);
  auto fit = reconstruct(data);
  if (!fit.converged()) return 2;
  const auto bound = Information(data, fit.power).contrast(std::array{0., 1.});
  if (!bound) return 3;
  std::cout << fit.power[0] << ' ' << fit.power[1] << ' ' << bound->standard_error << '\n';
}
```

The echo train cancels a static offset. A single Ramsey observation separates the static variance 0.6 from the white density 0.2. For more general designs each row supplies the response vector $A_i$, measured contrast $d_i$, positive uncertainty $s_i$, known visibility $v_i$ and offset $b_i$. The last two default to 1 and 0. `predict` uses $m_i=b_i+v_i\exp(-A_i\theta)$. The fit minimizes

$$
\sum_i [(m_i-d_i)/s_i]^2+\lVert L\theta\rVert_2^2,\qquad \theta_j\ge0.
$$

The response and powers are finite and nonnegative. The optional rows of `FitOptions::penalty` define $L$. They may contain signed differences. No penalty is applied by default. Include a response of 1 for an unknown constant nonnegative log attenuation if it can be distinguished from other losses. A white contribution and independent exponential relaxation can be exactly confounded.

The implementation uses a diagonally scaled, damped Gauss–Newton step with pivoted QR. Components held at zero obey the one-sided gradient condition. A step pointing out of the feasible face at zero triggers a smaller solve. Backtracking enforces descent, using the distance to the first boundary. `projected_gradient` measures the maximum feasible descent component of the half-loss gradient divided by the corresponding augmented Jacobian column norm. `converged()` tests this local criterion. Use several `initial` vectors if different spectra predict similar observations. The loss is generally nonconvex. `Stop` distinguishes convergence, the iteration limit, stagnation, numerical extinction and a sufficient test for no finite optimum when one unpenalized column can improve every affected row by growing without bound. More general unbounded directions may exist. Inspect the fitted spectrum, active bounds and residuals even after convergence.

For an independent Gaussian error model, the local data information matrix is $J^\mathsf{T}J$, with $J_{ij}=-(m_i-b_i)A_{ij}/s_i$. `Information` excludes penalty rows and positivity constraints. With $JP=QR$, a requested contrast $c^\mathsf{T}\theta$ is estimable if $R^\mathsf{T}u=P^\mathsf{T}c$ is consistent. The leading rank block determines $u$ and the remaining columns test consistency. `contrast(c)` returns an empty optional for an unresolved direction. Otherwise its minimum-norm weighting of raw measurements is $\operatorname{diag}(1/s_i)Q_r u$, and the local standard error is $\lVert u\rVert_2$. The relative pivot cutoff defaults to $10^{-10}$. Check different cutoffs, consistent parameter scales and the magnitude of the bound. A formally identifiable direction can be practically useless.

`forecast` tests whether a proposed independent measurement has a component outside the estimated row space. Within the current subspace it returns the log determinant gain $\log(1+\lVert u\rVert^2)$ with $c$ equal to the candidate's whitened derivative. It compares local sensitivities at a supplied spectrum. An extremely weak new direction may remain below the rank threshold in a new fit. `leakage` uses the returned measurement weights $h$ to compute $-\sum_i h_i(m_i-b_i)B_i$ for an omitted component with response vector $B$. Evaluate it on candidate lines or broader shapes before committing to a restricted model. [Inference checks](tests/check_noise_fit.cpp) cover duplicated columns, exact linear contrasts, visibility calibration, active bounds, design gain and an independent finite perturbation of a hidden line.

### Scope and further methods

* [Uhrig](https://arxiv.org/abs/quant-ph/0609203) and [Cywiński et al.](https://arxiv.org/abs/0712.2225) explain how pulse timing controls low-frequency sensitivity. [Álvarez and Suter](https://arxiv.org/abs/1106.3463) use repeated controls for colored-noise spectroscopy. A finite train retains a full interference pattern and higher harmonics even under ideal control.
* [Regularized dynamical decoupling spectroscopy](https://pubmed.ncbi.nlm.nih.gov/34581335/) and [Bayesian noise spectroscopy](https://arxiv.org/abs/1707.05088) address the unstable inverse problem from different angles. This implementation uses a quadratic penalty and known independent contrast errors. Photon counts at low signal, time-correlated drift, uncertain visibility and shared reference measurements need an appropriate likelihood or covariance model. For uncertainty on a constrained or penalized fit, repeat the full inference on independently resampled acquisition blocks or fit a generative model.
* [Huang et al. (2025)](https://doi.org/10.1103/PhysRevApplied.23.054090) use correlated random pulses to measure designed spectral functionals. [Their 2026 extension](https://arxiv.org/abs/2601.02516) studies independent binary measurements and piecewise-linear spectra. `binary` can evaluate specified sequences. Compressed sensing guarantees, random pulse synthesis and total generalized variation inference lie outside these routines.
* [Bergli and Faoro](https://arxiv.org/abs/cond-mat/0609073) analyze telegraph noise under pulsing. [Sung et al.](https://arxiv.org/abs/1903.01043) probe non-Gaussian noise with a superconducting qubit. [Steven et al. (2026)](https://arxiv.org/abs/2604.07682) develop control-specific time-ordered polyspectra. An even second-order density alone cannot identify higher cumulants, operator ordering, bath backaction or the asymmetric quantum spectrum.
* For finite-width control, transverse couplings, dissipative pulses, measurement backaction or strongly coupled quantum environments, consider [quantum measurement records](records.md), [bosonic bath dynamics](heom.md) or [multi-time processes](process_tensor.md). None of the ideal pulse formulas here establish non-Markovianity of a general quantum channel.
