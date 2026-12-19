# Liouvillian modes, transient amplification and measurement response

A driven qubit can have two decay rates whose splitting is extremely sensitive to the drive. Can a population measurement actually see that splitting? When can a slowly relaxing three-level emitter be replaced by a classical two-state system? Both problems require tracking how a physical preparation populates modes and how a measurement samples them.

Link C++20 code to `physis::quantum`. The functions are in `physis::quantum::open::relaxation`. The models are finite-dimensional time-independent Lindblad generators with $\hbar=1$. Use one time unit throughout. Jump **amplitudes** have units of inverse square root time.

| Question | API |
| --- | --- |
| Which coordinates carry relaxation and which encode trace? | [`Dynamics` and `abscissae`](include/physis/quantum/relaxation.hpp) |
| How large can perturbations become and can states become easier to distinguish? | [`gain` and `pseudospectrum`](include/physis/quantum/transient.hpp) |
| Which decays contribute to a signal when eigenvectors coalesce? | [`cluster`, `power_profile` and `ModeSignal`](include/physis/quantum/spectral_clusters.hpp) |
| How does a physical readout respond to a control? | [`step_response`, `harmonic`, `binary` and `information`](include/physis/quantum/susceptibility.hpp) |
| Can two long-lived phases predict every initial state to a specified accuracy? | [`TwoPhase`](include/physis/quantum/metastability.hpp) |

## A superconducting qubit and a shelved emitter

```cpp
#include <physis/quantum/metastability.hpp>
#include <physis/quantum/susceptibility.hpp>
#include <physis/quantum/transient.hpp>
#include <iomanip>
#include <iostream>

int main() {
  using namespace physis::quantum;
  namespace r = open::relaxation;
  auto e = basis_state(2,0), g = basis_state(2,1);
  auto l = lindbladian(.525 * pauli_x(), {std::sqrt(4.4)*lowering(), std::sqrt(.05)*pauli_z()});
  r::Dynamics d(l);
  r::Circle pair{-3.35,.5};
  auto profile = r::power_profile(d,pair);
  r::ModeSignal signal(d,pair,e,g,e);
  auto pulse = r::step_response(d,e,.65,{pauli_x()});
  auto readout = r::binary(pulse,e);
  std::cout << std::setprecision(8) << *profile.modes.centroid << ' '
            << profile.ranks[0] << ' ' << profile.ranks[1] << '\n'
            << signal.sample(.65).selected << ' ' << readout.probability << ' '
            << readout.slope << ' ' << readout.fisher.value() << ' '
            << r::information(pulse).fisher << '\n';
  Operator bright(3), h(3);
  bright(0,1) = h(0,1) = 1;
  h(0,2) = .04;
  r::Dynamics emitter(lindbladian(h+dagger(h), {bright}));
  r::TwoPhase phases(emitter, {0.,.1}, basis_state(3,2));
  std::cout << phases.slow_decay() << ' ' << phases.next_decay() << ' '
            << phases.error(100.).uniform_bound << '\n';
}
```

The output gives the centroid and first two ranks, then the contrast, excited population, population derivative, classical information and quantum information. The last line gives the two leading decay rates of the emitter and a uniform prediction error bound.

```text
-3.35 1 0
0.035980525 0.06741302 0.038830301 0.023983269 0.12867542
0.0017744736 0.24998404 0.0015915536
```

### Why the poles can be misleading

The [Chen et al. transmon experiment](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.128.110402) couples a qubit to an engineered environment. We reproduce the model with the [Fig. 1 theory parameters](https://arxiv.org/pdf/2111.04754#page=2). These are $\gamma_e=4.4$ and $\gamma_\phi=0.1$ per microsecond. The paper also gives approximate device rates of $4.5$ and $0.2$. We use the theory curves' parameters throughout, with drives $J=0.1$ and $1.8$ rad/μs from the figure and a third drive calculated below. This is a model benchmark without a fit to measured shots.

In basis $(|e\rangle,|g\rangle)$ use $H=J\sigma_x+\Delta\sigma_z/2$, and jumps $\sqrt{\gamma_e}|g\rangle\langle e|$ and $\sqrt{\gamma_\phi/2}\,\sigma_z$. Write $a=\gamma_e/2+\gamma_\phi$, $b=\gamma_e$ and $\delta=b-a$. The Bloch vector obeys

$$
\dot r =
\begin{pmatrix}
-a&-\Delta&0\\
\Delta&-a&-2J\\
0&2J&-b
\end{pmatrix}r+
\begin{pmatrix}0\\0\\-b\end{pmatrix}.
$$

At resonance the transverse $x$ mode decays at $a$. The remaining two poles are

$$
\lambda_\pm=-(a+b)/2\ \pm\sqrt{\delta^2/4-4J^2}.
$$

At $J_\star=|\delta|/4=0.525$ these coalesce at $-3.35$. The two-dimensional block has one eigenvector and a generalized eigenvector. Its nilpotent part has rank one and square zero. The difference between the excited populations starting from $|e\rangle$ and $|g\rangle$ is exactly $(1-1.05t)e^{-3.35t}$. A preparation and readout along $x$ can miss the entire coalescing subspace. The detuned choice $\Delta=\delta/\sqrt{27}$ and $J=\delta\sqrt{2/27}$ instead gives a single order-three block at $-(2a+b)/3$. Tests verify the polynomial of degree two multiplying the exponential. [A 2026 trapped-ion study](https://www.nature.com/articles/s41467-026-68705-9) explores higher-order Liouvillian exceptional points in another platform.

The population derivative in the example is with respect to $J$ for an initially excited qubit at fixed time $0.65$ μs. The pole splitting has a square-root singularity. The population, its derivative and both reported information values vary smoothly there. The quantum information is for the final system alone. Environmental records, repeated adaptive trials and additional ancillas are different experiments. [Ghosh and Bhattacharya (2026 preprint)](https://arxiv.org/abs/2610.37660) study discrimination time scaling for gapped finite-dimensional systems near such points. For information in a counting record see [rare jump ensembles](rare.md).

## Which norm grows?

In an orthonormal traceless Hermitian basis $B_j$, write $\rho=I/d+\sum_j x_j B_j$. Then $\dot x=Gx+b$ with $G_{ij}=\operatorname{Tr}(B_i\mathcal L(B_j))$ and $b_i=\operatorname{Tr}(B_i\mathcal L(I/d))$. `Dynamics` rebuilds from the Hamiltonian and jumps, removes an irrelevant energy shift and stores $G$ and $b$. `project` drops the trace component. `evolve` includes the affine drift by augmenting $x$ with one constant coordinate. `transfer` propagates **differences** by $T=e^{tG}$. `steady` requires a well-resolved unique solution of $Gx=-b$ and checks positivity and residual.

`abscissae` reports the maximum real part of a pole, the largest eigenvalue of $(G+G^T)/2$ and $\|GG^T-G^TG\|_F/\|G\|_F^2$. The second number is the initial slope of $\|T\|_2$. A negative spectral abscissa can coexist with a positive slope. See [Daryanoosh (2026 preprint)](https://arxiv.org/abs/2604.16869) on transient growth and simulation sensitivity. Our quantities all use the traceless sector and the Hilbert–Schmidt metric.

`gain` finds the largest singular value $s$ of $T$ by a symmetric dilation. Split the corresponding input operator into positive and negative parts and normalize each. The resulting orthogonal states attain $s$ as a Hilbert–Schmidt ratio. Their output trace distance $D=\|\rho_+-\rho_-\|_1/2$ yields success probability $(1+D)/2$ with equal priors and the returned Helstrom effect. Iterations alternate between that effect and the extreme eigenstates of its pullback. The scalar part of the pullback has no influence on these states.

For traceless Hermitian $X$, balancing the positive and negative eigenvalues gives

$$
\sqrt{2}\|X\|_F\le\|X\|_1\le C_d\|X\|_F,\qquad
C_d=2\sqrt{\lfloor d^2/4\rfloor/d}.
$$

Consequently the best witness and $\min(1,C_d s/\sqrt{2})$ bracket the maximum output trace distance over input pairs without an ancilla. The bounds coincide for a qubit. In larger dimensions the alternating search can stop below the optimum. For a three-level model with unit-rate $1\to0$ decay and depolarization rate $0.01$, `gain` at $t=1$ gives $s=1.06214434$ and a witness distance $0.99004983$. The reset is isotropic on differences and the decay leaves levels 0 and 2 distinguishable, so $e^{-0.01t}$ is the exact optimum. Growth of $s$ alone cannot establish information backflow. For divisibility tests see [sampled channel divisibility](divisibility.md).

`pseudospectrum` returns $\epsilon(z)=\sigma_{\min}(zI-G)$ via a complex-to-real embedding and symmetric dilation. This is the smallest unrestricted complex perturbation in spectral norm that makes $z$ a pole. Such perturbations need not respect Lindblad structure. At resolved points with $\Re z>0$, $\Re z/\epsilon(z)$ is a sampled lower bound on $\sup_{t\ge0}\|T(t)\|_2$ from the Laplace transform. The returned threshold is a roundoff heuristic. Unresolved gains are omitted. [Mitchell (2020)](https://epubs.siam.org/doi/abs/10.1137/19M1275127) treats optimization of the continuous-time Kreiss constant beyond sampling.

## Grouping modes

For a circle with real center $c$ and radius $r$, `cluster` evaluates the Riesz projector

$$
P=\frac{1}{2\pi i}\oint (zI-G)^{-1}dz
  \ \approx \ \frac1N\sum_{k=0}^{N-1}(z_k-c)(z_k I-G)^{-1}
$$

at equally spaced angular midpoints, pairing conjugates. Such contours retain conjugate pairs. This is dense resolvent quadrature, related to [non-Hermitian FEAST](https://arxiv.org/abs/1506.04463). The projector may be oblique. Its trace counts algebraic multiplicities, and $\mu=\operatorname{tr}(GP)/\operatorname{tr}(P)$ is the centroid of a nonempty cluster.

Nodes double until refinement, idempotence, commutation and trace checks pass, with additional positive clearance required. For $A=zI-G$ and computed inverse $R$, the node estimate $(1-\|I-AR\|_F)/\|R\|_F$ bounds $\sigma_{\min}(A)$ below in exact arithmetic. Subtracting $2r\sin(\pi/(2N))$ from the smallest estimate accounts for every point between nodes by Lipschitz continuity. This guards against a pole near the contour. It does not enclose rounding or certify quadrature error. Increase the node budget or move a problematic contour.

`power_profile` returns the norms and numerical ranks of $[(G-\mu I)/s]^k P$ for $k=1,2,\ldots$, with $s=\|G\|_1$ in the matrix one-norm, falling back to the radius for a zero generator. Its cutoff is relative to $\|P\|_2$. A rank sequence $2,1,0$ supports a triple Jordan chain under the single-pole hypothesis. Close distinct roots can mimic that sequence. Check the analytic model, cutoff dependence and contour sensitivity before drawing conclusions. Individual QR poles can lose roughly half the digits at a double root.

`ModeSignal` projects the difference of two preparations and propagates the selected and complementary contributions directly. Each component can be signed even for a positive observable. For one pole of multiplicity $m$, `moments` gives $u_k=o^T[(G-\mu I)/s]^k P(x_a-x_b)$, with $o$ the observable coordinates. The selected signal equals $e^{\mu t}\sum_{k=0}^{m-1}u_k(st)^k/k!$. For distinct poles inside a circle, use `sample` for the full time dependence.

## Perturbing the physical dynamics

`Direction` supplies $H'$ and optionally one $L'_j$ for every jump. For a positive rate $\gamma$ multiplying a dissipator, differentiate $L=\sqrt{\gamma}A$ by using $A/(2\sqrt{\gamma})$. This parametrization is singular at zero. Perturbations are local and assume a differentiable physical model.

* `step_response` fixes the initial state and varies the model throughout the pulse. With augmented affine matrices $A$ and $A'$, the upper-right block of the exponential of $t\left(\begin{smallmatrix} A&A'\\0&A\end{smallmatrix}\right)$ gives the [Fréchet derivative of the exponential](https://epubs.siam.org/doi/10.1137/080716426). The implementation rescales that block before exponentiation.
* `harmonic` solves $(i\omega I-G)y=\operatorname{project}(\mathcal L'(\rho_\mathrm{ss}))$. For cosine drive the response is $\Re(y)\cos(\omega t)-\Im(y)\sin(\omega t)$. At zero frequency it is the stationary derivative. A unique steady state and resolved frequency are required. Convergence to this periodic solution requires decay of the other modes.
* `binary` evaluates $p=\operatorname{Tr}(E\rho)$ and its slope at fixed $0\le E\le I$. The per-trial information $p'^2/[p(1-p)]$ is omitted within $10^{-12}$ of a boundary. `information` solves $(\rho S+S\rho)/2=\rho'$ on the resolved support and returns $\operatorname{Tr}(\rho'S)$, the score $S$, rank and residual. It retains support-to-null coherences and rejects an inconsistent tangent. See [Liu et al. on arbitrary-rank states](https://arxiv.org/abs/1312.6910). The pointwise value at a change of rank can differ from the nearby limit.

## Predicting a metastable plateau

Our emitter follows the three-level construction of [Macieszczak et al.](https://arxiv.org/abs/1512.05801), using illustrative parameters. In units of the bright decay rate the Hamiltonian has real off-diagonal entries $H_{01}=1$ and $H_{02}=0.04$ and their conjugates. Only $|1\rangle\to|0\rangle$ radiates. The two leading decay rates differ by a factor of about 141.

`TwoPhase` requires a unique steady state and a simple real negative pole $\lambda$ separated in real part from faster modes. It factors the rank-one projector as $r l^T$ with $l^T r=1$. A supplied observable orients the slow direction. For the corresponding traceless operators $R,L$ define $F=L-\operatorname{Tr}(L\rho_\mathrm{ss})I$ with extreme eigenvalues $c_-,c_+$. The effect $E=(F-c_-I)/(c_+-c_-)$ gives an initial plus weight $p_0$. Then

$$
p_\infty=-c_-/(c_+-c_-),\quad
p(t)=p_\infty+(p_0-p_\infty)e^{\lambda t}.
$$

The classical transition rates to plus and minus are $-\lambda p_\infty$ and $-\lambda(1-p_\infty)$. Raw endpoints $\rho_\mathrm{ss}+c_\pm R$ can have negative eigenvalues. Each is projected onto the density matrices by the [tomography](tomography.md) spectral simplex method. `predict` mixes these physical states. Endpoint repair can bias the stationary mixture and spoil exact repeatability of the phase measurement.

`error(t)` bounds the trace distance for **every** initial state without an ancilla by

$$
\min\left(1,\ \frac{C_d}{2}\|T(t)-e^{\lambda t}r l^T\|_2
 \sqrt{1+\operatorname{Tr}\rho_\mathrm{ss}^2-2\lambda_{\min}(\rho_\mathrm{ss})}
 +\max_\pm D_\pm\right),
$$

where $D_\pm$ are the half trace norms of the endpoint corrections. The square root bounds $\|\rho_0-\rho_\mathrm{ss}\|_F$ by expanding the square. Convexity bounds the remaining mixture correction. This estimate includes the fast transient and requires a full propagator, so it is a validation tool. A phase model alone can give a poor short-time prediction.

At $t=100$ the predicted dark population starting dark is $0.850431$ versus $0.851737$ from full propagation. The trace distance is $0.001311$ and the uniform bound is $0.001592$, dominated by endpoint repair. A useful plateau has both a small bound and a slow weight that has not yet equilibrated.

## Reproduce and check

From the workspace root with the foundations initialized, use a disposable build directory. All standard C++ checks run offline.

```sh
out=build/earth-next/extra-quantum/release
cmake -S foundations/physis -B "$out" -G Ninja -DPHYSIS_CHECKS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build "$out" --target example_physis_relaxation check_physis_relaxation \
  check_physis_transient check_physis_spectral_clusters check_physis_susceptibility \
  check_physis_metastability
ctest --test-dir "$out/quantum" --output-on-failure \
  -R '^check_physis_(relaxation|transient|spectral_clusters|susceptibility|metastability)$'
"$out/quantum/example_physis_relaxation"
python foundations/physis/quantum/tests/relaxation_reference.py "$out/quantum/example_physis_relaxation"
```

The [example](examples/relaxation.cpp) writes whitespace-separated rows. `pulse` gives $J,t,p,p',F_\mathrm{binary},F_Q$ with $-1$ for missing binary information. `scan` gives $J$, the two ordered real parts, absolute imaginary part and the same four readout values at $t=0.65$. `harmonic`, `cluster` and `pseudo` report frequency response, ranks and pseudospectral distances. `gain` gives time, Hilbert–Schmidt gain, both trace witnesses and the upper bound. `phases` gives rates, weights and repairs. `dark` gives time, exact and reduced dark populations, trace distance, uniform bound and discarded gain.

The optional [Python comparison](tests/relaxation_reference.py) was run with Python 3.13, NumPy 2.1.3, SciPy 1.15.3 and QuTiP 5.4.0. It checks all 753 rows using complex column-vectorized generators, a trace-null basis from a separate SVD, SciPy's exponential derivative, the qubit Bloch formula for information and full left/right eigenvectors for the slow mode. The largest absolute difference was $3.3\times10^{-8}$ or smaller for individual poles at the double root and below $1.1\times10^{-12}$ for the other columns.

The implementation is dense and limited to Hilbert dimensions 2 through 10. Matrices have order $d^2-1$ before real embeddings and dilations. Each contour sample costs $O(d^6)$ arithmetic. Exponentials reject scaled matrix one-norms above $10^6$. Use physical units that avoid floating-point overflow and check convergence near unresolved scales. Prediction bounds describe exact model arithmetic, with numerical diagnostics in double precision. They exclude parameter uncertainty and model error.
