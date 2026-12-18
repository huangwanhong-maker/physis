# Rare photon records and the precision of stationary currents

How often does a two-level emitter produce at least six photons in four lifetimes? Which
change to its drive or decay rate would make this likely? How much of the available
information can a counter recover? The examples here use a finite-dimensional, time-independent
Lindblad model with a specified set of output channels. Times are in the units of the
supplied inverse rates, with $\hbar=1$.

| Task | API in `physis::quantum::open::rare` |
|---|---|
| Construct the dynamics and detector that realize an exponential bias in the bulk of a long record | [`Driven`](include/physis/quantum/rare.hpp) |
| Scan one linear combination of outputs or invert its mean current | [`point`, `target`](include/physis/quantum/rare.hpp) |
| Compute the finite-time generating function and sample reweighted paths | [`window`, `sample`, `estimate`](include/physis/quantum/rare_paths.hpp) |
| Compare rate and time rescaling bounds on current variance | [`response`](include/physis/quantum/rare_response.hpp) |
| Find which Hamiltonian and jump perturbations can be distinguished using the output | [`information`](include/physis/quantum/rare_information.hpp) |

## A rare photon count

```cpp
#include <physis/quantum/rare_paths.hpp>
#include <physis/quantum/rare_response.hpp>
#include <array>
#include <cmath>
#include <iostream>
#include <vector>

int main() {
  using namespace physis::quantum;
  namespace r = open::rare;
  const auto atom = lindbladian(.5 * pauli_x(), {lowering()});
  const auto detector = open::currents::counters(std::array{1.});
  const r::Vector one{1};
  const auto typical = r::point(atom, detector, one, 0);
  const auto selected = r::target(atom, detector, one, 1.5, 0, 7);
  std::cout << typical.current << ' ' << typical.susceptibility << '\n';
  std::cout << selected.bias << ' ' << selected.cost << '\n';

  // A fixed proposal close to the desired long-time rate.
  const r::Driven proposal(atom, detector, r::Vector{5.2});
  const auto exact = r::window(proposal, basis_state(2, 1), 4);
  std::cout << exact.log_mgf << '\n';
  calx::random::Stream stream(1321, 17, 0, 0);
  std::vector<r::Hit> hits;
  for (int i = 0; i < 4096; ++i) {
    const auto x = r::sample(proposal, {0, 1}, 4, stream);
    hits.push_back({x.log_weight, x.totals[0] >= 6});
  }
  const auto e = r::estimate(hits);
  if (e.log_probability)
    std::cout << e.hits << ' ' << std::exp(*e.log_probability)
              << ' ' << *e.relative_standard_error << '\n';
}
```

Here `lowering()` emits from level 0 into level 1. The initial state is the ground state.
The ideal detector counts each physical event. With unit decay rate and unit Rabi
frequency the leading root of the optical Bloch block satisfies
$(\theta+1/2)(\theta^2+\theta+1)=e^k/2$. Its first two derivatives at zero are
$1/3$ and $1/9$. The variance per unit time lies below the Poisson value because
excitation takes time after an emission.

The target rate $6/4$ corresponds to $k\simeq5.168$. The nearby proposal
$k=5.2$ has rate $1.51586$. In this particular model its effective dynamics
has a simple physical interpretation. The transformed jump is still rank one,
and its ground state lies in the $yz$ plane. A rotation about $x$ brings it
back to the original decay basis while preserving the drive axis. The resulting
decay rate and Rabi frequency in the original units are
$\gamma'=1+2\theta=8.87257$ and
$\Omega'=\sqrt{\theta^2+\theta+1}=4.52003$.
One can also read these parameters from the cubic by shifting its root by
$\theta(5.2)$. These control values describe the biased ensemble. Inferring
the original finite-time probability still requires the endpoint factors.

In the seeded test **2,231 of 4,096** proposal trajectories hit the tail.
The reweighted estimate was $2.14048\times10^{-8}$ with estimated standard error
$6.73\times10^{-10}$. Independent propagation of sectors for counts 0 through 5
and a final absorbing sector for 6 or more gives $2.10037\times10^{-8}$.
The event has an effective sample size of 812. The effective sample size
of the weights over *all* paths is only 1.26 and the mean weight is 1.1693.
This proposal concentrates on large counts. Reusing it for the probability
of zero counts or dividing by the observed mean weight would be risky.

## Specify what the detector counts

A [`currents::Detector`](currents.md) assigns each physical jump $J_j$ a list
of mutually exclusive reports. Report $r$ has probability $p_{jr}$ and vector
increment $a_{jr}$. Unassigned probability means a missed jump. Each independent
Poisson background has rate $\kappa_b$ and increment $b$. A mark may be signed
and affect several outputs. Sampling a report has no further quantum backaction.
Changing the Lindblad representation can change which events are detectable.

For the vector of totals $A_t$ the convention here is
$\theta(k)=\lim_{t\to\infty}t^{-1}\log\mathbb E\,\exp(k\cdot A_t)$.
**Positive** bias favors larger totals, so switch sign for work using $e^{-sA_t}$.
The [trajectory ensemble formulation of Garrahan and Lesanovsky](https://doi.org/10.1103/PhysRevLett.104.160601)
and the [continuous monitoring review by Landi et al.](https://doi.org/10.1103/PRXQuantum.5.020201)
give the physical context. For real $k$, define

$$
w_j=1+\sum_r p_{jr}(\exp(k\cdot a_{jr})-1),\qquad
\mathcal L_k(X)=\mathcal L(X)+\sum_j(w_j-1)J_j X J_j^\dagger .
$$

The scalar background contribution
$\theta_b=\sum_b\kappa_b(\exp(k\cdot b)-1)$ is added *after* the spectral solve.
A large independent background therefore cannot mask a small physical gap in the
eigensolver. The code keeps both $w_j$ and $w_j-1$ for accuracy near zero and under strong
negative bias. Extreme tilts can still exhaust floating-point range or resolve
a report probability too small for a finite-precision random stream.

## The stationary Doob transform

Let $\theta_s$ be the simple real leading eigenvalue of $\mathcal L_k$ in real-part
order. The right state $r$ and adjoint left effect $\ell$ obey
$\operatorname{Tr}r=\operatorname{Tr}(\ell r)=1$. The effect must be positive
definite. A right state with zero eigenvalues is allowed. Put $D=\sqrt{\ell}$,
$H_e=H-i\sum_j J_j^\dagger J_j/2$ and $\theta=\theta_s+\theta_b$.
Following the [quantum Doob construction of Carollo et al.](https://doi.org/10.1103/PhysRevA.98.010103),
`Driven::model()` and `Driven::detector()` use

$$
J'_j=\sqrt{w_j}\,D J_j D^{-1},\qquad
H'=\tfrac12(K+K^\dagger),\quad K=D H_e D^{-1},
$$

$$
p'_{jr}=p_{jr}\exp(k\cdot a_{jr})/w_j,\qquad
\kappa'_b=\kappa_b\exp(k\cdot b).
$$

An arbitrary real energy origin is removed before applying the transformation.
Both the Hamiltonian and the jumps can change. A physical realization may constrain
which terms can be controlled, as explored in [Esteve et al. on transport optimization](https://doi.org/10.1103/bgx2-wmpr).
The identity
$\mathcal L'(D X D)=D(\mathcal L_k(X)-\theta_s X)D$
ensures trace preservation and gives the bulk state `steady()` equal to $D r D$.
Tilting the driven process again by $u$ gives growth
$\theta(k+u)-\theta(k)$. Consequently `gradient()` and `hessian()` are the
mean and zero-frequency covariance per unit time of the transformed detector,
computed by [`currents::Monitor`](currents.md) with coincident shot noise included.

`diagnostics()` reports the real-part gap, the eigenvalue condition
$\|\ell\|_F\|r\|_F$, the ratio of extreme effect eigenvalues, normalized left and
right residuals, the similarity error on a full Hermitian basis and the distance
to an independently solved stationary state. A single-level system has infinite
gap by convention. The real Hermitian basis has $d^2$ coordinates for Hilbert
dimension $d$. Dense storage grows as $d^4$ and eigensolves as $d^6$.
Unresolved gaps, ambiguous leading modes, singular effects and poorly conditioned
inverses raise exceptions. The default relative tolerance is $10^{-9}$.
A gap alone cannot diagnose sensitivity of nonnormal generators.

## Directional rate functions and crossovers

`point(L, detector, v, s)` evaluates the field $k=sv$. Its current is
$j=v^T\nabla\theta$, its susceptibility is $\chi=v^T\nabla^2\theta\,v$ and
its cost is $I_v(j)=sj-\theta(sv)$. These are rates per unit time.
`absolute_rate` and `shot` use the first absolute and second raw projected
mark moments. `target` bisects on a supplied field interval. It requires
strict bracketing, local curvature resolved relative to the shot term and
a current residual scaled by the local absolute mark rate. Use a smooth branch
throughout. Sampling finitely many fields cannot rule out a crossing between them.
For more general empirical observables see the [level 2.5 treatment by Carollo,
Garrahan and Jack](https://doi.org/10.1007/s10955-021-02799-x).

The [three-level example](tests/rare_cases.hpp) has real symmetric couplings
$H_{01}=1$ and $H_{02}=\epsilon$ with a single jump
$J=2|0\rangle\langle1|$. Slow returns from level 2 create long dark periods.

| $\epsilon$ | Gap at 0 | $\chi(0)$ | $j(-0.05)$ | $j(0.05)$ |
|---:|---:|---:|---:|---:|
| 0.20 | 0.371588 | 0.927976 | 0.351926 | 0.444301 |
| 0.10 | 0.074546 | 3.32561 | 0.237363 | 0.541160 |
| 0.05 | 0.017083 | 12.9250 | 0.041718 | 0.653665 |

These finite, nonzero couplings give an increasingly sharp activity crossover.
A thermodynamic phase transition would require additional limiting arguments.
At exactly zero coupling there are disconnected sectors. The implementation
rejects the degenerate unbiased generator and the singular biased effects.

## Exact finite-window correction

For a density matrix $\rho_0$, `window` evaluates

$$
M=D^{-1} e^{t\mathcal L'}(D\rho_0 D)D^{-1},\qquad
\log \mathbb E\,e^{k\cdot A_t} = \theta t + \log\operatorname{Tr}M .
$$

The returned `final` is $M/\operatorname{Tr}M$. At long times this terminal
state tends to $r$, while the driven state deep inside the record tends to
$D r D$. Even a single decaying excitation has a nontrivial finite-time
generating function when its stationary current vanishes.

`sample` starts a pure ket $\psi$ in $D\psi/\|D\psi\|$, simulates the transformed
continuous-time jumps using `event_path` and attaches reports and background
events. The initial ket is normalized on input. Given the driven terminal ket
$\phi_t$, the inverse transformation recovers `original_final` up to phase.
The no-jump propagators and jump products telescope to give

$$
\text{log_weight}=\log\frac{dP}{dP'}=
t\theta-k\cdot A_t+\log\|D\psi\|^2+\log\|D^{-1}\phi_t\|^2.
$$

This density ratio includes missed events and the final time without a jump.
The identity is exact for the model. The simulation uses numerical event-time
root finding and finite-precision draws. The default event budget of 100,000
covers physical jumps and background arrivals. Use `driven.jumps` with `reports`
for the physical times, channels and optional report indices, and
`background_times` for each independent source.

For independent paths, `estimate` computes the ordinary mean of
$w_i\,\mathbf 1_{E_i}$ in log space and its relative standard error from the
sample variance. It reports $(\sum_i w_i)^2/\sum_i w_i^2$ both overall and
restricted to hits. With no hits the probability and error remain absent.
These empirical diagnostics can miss unobserved high-weight paths. Vary the bias
and repeat with independent streams. For finite sequences of instruments with
an exactly normalized time-dependent transformed law see [measurement records](records.md).

## Current sensitivity and precision

A measured mean can respond differently to a change of the clock, a change
in a single decay rate, and a change in the coherent drive. The following
calculation uses stationary currents per unit time and their asymptotic
covariance $C=\lim_{t\to\infty}\operatorname{Cov}(A_t)/t$.

```cpp
#include <physis/quantum/rare_information.hpp>
#include <array>
#include <iostream>

int main() {
  using namespace physis::quantum;
  namespace r = open::rare;
  const auto l = lindbladian(.5 * pauli_x(), {lowering()});
  const auto d = open::currents::counters(std::array{1.});
  const auto response = r::response(l, d);
  const auto p = response.precision(r::Vector{1});
  std::cout << p.current << ' ' << p.variance << ' ' << p.common_response << '\n';
  std::cout << p.common_floor << ' ' << p.speed_floor << '\n';

  // Log drive amplitude, log decay rate and output phase.
  const r::Tangent drive{l.hamiltonian, {Operator(2)}, {}};
  const r::Tangent decay{Operator(2), {.5 * lowering()}, {}};
  const r::Tangent phase{Operator(2), {Complex(0, 1) * lowering()}, {}};
  const auto metric = r::information(l, d, std::array{drive, decay, phase});
  std::cout << metric.parameters.rank << ' ' << metric.currents.rank << '\n';
  std::cout << metric.floor(0, 0) << ' ' << metric.covariance(0, 0) << '\n';
  std::cout << metric.quantum(2, 2) << ' ' << metric.from_means(2, 2) << '\n';
}
```

### Rate controls and speed

`response(L, detector)` considers independent logarithmic controls
$J_j\mapsto e^{u_j/2}J_j$ at fixed $H$, followed by independent log rates for
the backgrounds. The activity $a$ sums **physical** jump rates $q_j$, including
misses, and background rates. The entries of `derivative` are
$G_{ij}=\partial\mathbb E[A_{t,i}/t]/\partial u_j$ in the stationary limit.
A physical channel contributes both the direct rate change and the response of
the stationary state $\rho$,

$$
\partial_j\rho=R\,\mathcal D[J_j]\rho,\qquad
R X=(-\mathcal L)^{-1}_{\operatorname{Tr}=0}(X-\rho\operatorname{Tr}X).
$$

$\mathcal D[J]$ denotes the full Lindblad dissipator. Backgrounds contribute
only the direct rate change. The quantum information rate for these controls
is diagonal with entries $q_j$. For a scalar projection $v$ with current $j$,
write $g=v^TG$. The fixed-drive [kinetic response bound](https://doi.org/10.1103/PhysRevLett.134.020401)
and the stronger bound after optimizing over controls read

$$
\frac{(\sum_i g_i)^2}{a}
\ \le\ \sum_{i:q_i>0}\frac{g_i^2}{q_i}
\ \le\ v^T C v .
$$

`precision(v)` returns the two left-hand sides as `common_floor` and
`resolved_floor`. These vanish for an entirely dark stationary record.
Simultaneous clock rescaling changes $H$ as well as the rates. It gives
`speed_floor` equal to $j^2/F_{\rm clock}$, with

$$
F_{\rm clock}=a-8\operatorname{Tr}(H R Y),\qquad
Y=-\tfrac12\{H,\rho\}+\tfrac i4[\sum_j J_j^\dagger J_j,\rho].
$$

This follows from the two-sided generator for [time rescaling under continuous
measurement](https://doi.org/10.1103/PhysRevLett.125.050601).
For the example above $j=a=1/3$ and $C=1/9$. The common fixed-drive derivative
is $1/9$, while $F_{\rm clock}=3$. Both scalar floors are $1/27$.
Blindly applying $j^2/a$ would give $1/3$ and exceed the actual variance.
The [Markovian response relation](https://doi.org/10.1103/ps1b-8l1x)
and a [2026 preprint on susceptibility and partial activity](https://arxiv.org/abs/2607.01035)
address more general perturbations. Here every channel and control is specified
in a time-independent Markov model.

### General controls and identifiability

A `Tangent` supplies derivatives $K_a=\partial_a H$ and $B_{aj}=\partial_a J_j$
for a real parameter $a$, and log-rate derivatives $\beta_{ab}$ for each
background. Provide one derivative for every channel, including zeros.
The marks and report probabilities are held fixed. The current Jacobian $G$
includes $R(\partial_a\mathcal L)\rho$ and the direct change of every jump
intensity. A shift of the energy origin or a common rotation of the internal
basis should contribute no information per unit time.

The [geometry of quantum Markov dynamics developed by Guță and Kiukas](https://arxiv.org/abs/1601.04355)
gives a convenient way to remove this ambiguity. Solve an adjoint Poisson
equation for a traceless representative $P_a$,

$$
E_a=K_a+\tfrac i2\sum_j(J_j^\dagger B_{aj}-B_{aj}^\dagger J_j),\qquad
-\mathcal L^\dagger(P_a)=E_a-I\operatorname{Tr}(\rho E_a).
$$

The components $U_{aj}=B_{aj}-i[P_a,J_j]$ in the resulting frame give

$$
F_{ac}+i W_{ac}
=4\sum_j\operatorname{Tr}(\rho\,U_{aj}^\dagger U_{cj})
+\sum_b\kappa_b\beta_{ab}\beta_{cb}.
$$

`quantum` is $F$, the information rate of the full joint system and output
with all physical channels available and the independent Poisson contributions
included. `imaginary` is the antisymmetric form $W$. A nonzero $W$ signals
incompatible directions for simultaneous quantum estimation.
The usual interpretation in terms of identifiable output states assumes a
regular ergodic model with a faithful stationary state. For a rank-deficient
state the calculation provides the joint overlap curvature, with no general
claim about identifying all output parameters.

The two matrix inequalities

$$
C\succeq G F^+ G^T,\qquad F\succeq G^T C^+ G
$$

give the variance `floor` and the information `from_means` available to
linear combinations of the measured totals. The latter leaves out information
potentially carried by waiting times and higher correlations. On the resonant
atom a phase applied to the jump has full information $4/9$ per unit time,
yet its count response is zero. Combining the drive and decay derivatives
makes the variance floor equal to the observed $1/9$ for this detector. A phase-sensitive measurement would be needed
to distinguish those outputs. A rotation of the internal basis instead
gives zero even in the joint metric.

`parameters` and `currents` report the eigensystems of $F$ and $C$,
their numerical ranks and cutoffs. Columns are in ascending eigenvalue order.
The pseudoinverses retain positive eigenvalues above the larger of the
relative threshold and a roundoff threshold based on the unprojected
jump contributions or shot noise. Discarding directions weakens each bound.
Scale controls and signals into comparable units before using the reported
ranks, especially close to singular directions. These are asymptotic
response inequalities. They give neither a finite-time confidence interval
nor a guarantee of jointly attaining the full quantum precision.

## A thermodynamic test under local detailed balance

The [two-reservoir model](tests/rare_cases.hpp) has Hamiltonian $\sigma_z/2$
and upward and downward rates $(a,b)=(0.8,1.3)$ at one contact and
$(c,d)=(0.2,1.1)$ at the other. Count $+1$ for excitation and $-1$ for
relaxation at the first contact. The populations close under a classical
two-state chain. With $R_0=a+b+c+d$ the exact growth is

$$
\theta(s)=\tfrac12\left[\sqrt{R_0^2+4ad(e^s-1)+4bc(e^{-s}-1)}-R_0\right].
$$

Writing $\mathcal A=\log(ad/bc)$ gives
$\theta(s)=\theta(-\mathcal A-s)$ and
$I(-j)-I(j)=\mathcal A j$. The stationary current is
$j=(ad-bc)/R_0$. Bias $-\mathcal A$ reverses it. With the local rate ratios
interpreted as thermal detailed balance, $\mathcal A j$ is the steady entropy
production rate in units of Boltzmann's constant. The
[classical current bound](https://doi.org/10.1103/PhysRevLett.116.120601)
then implies $\mathcal A C\ge 2j$ for this positive current. Arbitrary
coherent emissions, missed counts and dark backgrounds have no automatic
identification with heat. `cost()` reports the trajectory large-deviation
cost, and a thermodynamic interpretation needs separate physical input.

## Reproduce the checks

Run from the infrastructure root with the sibling foundations available.
Link examples against the C++20 target `physis::quantum`. Python, NumPy and
SciPy are only needed for the independent comparison.

```sh
b=build/earth-next/rare-quantum/gcc
cmake -S foundations/physis -B "$b" -DCMAKE_BUILD_TYPE=Release -DPHYSIS_CHECKS=ON
cmake --build "$b" --target check_physis_rare check_physis_currents
ctest --test-dir "$b" -R '^check_physis_(rare|currents)$' --output-on-failure
python3 foundations/physis/quantum/tests/rare_reference.py --binary "$b/quantum/check_physis_rare"
```

The [C++ checks](tests/check_rare.cpp) cover a compound Poisson process, the
optical Bloch cubic, two-reservoir symmetry, a dark stationary state, gauge
invariance, redundant controls, degenerate sectors, time-unit changes and
direct likelihoods of 56 marked paths under both laws. The [SciPy reference](tests/rare_reference.py)
uses column-stacked complex operators, independent left and right eigenvectors,
contour derivatives of isolated poles and dense finite-time propagation for
20 tilted models. It checks five Jacobians by fourth-order differences and
five complex information matrices by mixed derivatives of the bra and ket
overlap generator. The last calculation checks the importance sampler against
the absorbing count sectors. No dataset is needed.
