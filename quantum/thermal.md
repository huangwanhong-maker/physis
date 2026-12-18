# Thermal generators, strong coupling and local thermometry

Two modeling choices have observable consequences. Which transition energies can the reservoirs resolve? Which parts of an interacting system can the experimenter measure? The first example below varies the splitting between two lines. The second keeps an oscillator inside the quantum system, increases its truncation and compares temperature information before and after ignoring the oscillator.

These are finite quantum models in `physis::quantum::thermal`. Use C++20 and link `physis::quantum`. The conventions are $\hbar=k_B=1$, finite positive temperature, natural logarithms, Hermitian couplings, and **positive heat into the system**. All rates are per unit time. A noise value denotes the long-time variance or covariance of integrated heat divided by time, with no extra factor of two.

| Question | Entry point |
| --- | --- |
| How does a Gibbs state change under a static perturbation? | [`gibbs` and `response`](include/physis/quantum/thermal_equilibrium.hpp) |
| What state and thermodynamic properties remain after eliminating a bath? | [`mean_force` and `reaction_coordinate`](include/physis/quantum/thermal_equilibrium.hpp) |
| How much information does a local measurement recover? | [`thermometry` and `Thermometer::readout`](include/physis/quantum/thermometry.hpp) |
| Which jumps and heat quanta follow from a set of spectra? | [`transitions`, `davies` and `clustered`](include/physis/quantum/thermal_generator.hpp) |
| How do currents, entropy production and linear response compare? | [`balance` and `conductance`](include/physis/quantum/heat_transport.hpp) |
| Can a larger system be treated with populations alone? | [`populations`](include/physis/quantum/thermal_populations.hpp) |

## A first calculation

Compute the heat current from the hot reservoir through a two-level system. In a separate experiment, quantify the temperature information available from measuring a spin coupled to an oscillator in the spin's computational basis.

```cpp
#include <physis/quantum/heat_transport.hpp>
#include <physis/quantum/thermometry.hpp>
#include <iomanip>
#include <iostream>

int main() {
  using namespace physis::quantum;
  namespace t = thermal;
  auto x = pauli_x();
  auto model = t::davies(basis_state(2, 1), {
      t::ohmic(1.1, x, .012), t::ohmic(.55, x, .007)});
  open::currents::Monitor monitor(model.generator(), model.detector());
  auto flow = t::balance(model, monitor.dynamics().steady);
  std::cout << std::setprecision(10) << flow.reservoirs[0].heat << ' '
            << *flow.production << ' ' << monitor.spectrum(0)(0, 0).real() << '\n';

  auto pair = t::reaction_coordinate(.58 * pauli_z() + .28 * x, x, 1.6, .92, 16);
  auto sensor = t::thermometry(pair.total, pair.bare_bath, .73);
  auto read = sensor.readout({basis_state(2, 0), basis_state(2, 1)});
  std::cout << sensor.global_fisher << ' ' << sensor.local_fisher << ' '
            << read.fisher << '\n';
}
```

The first row gives hot current `0.001065798427`, total entropy production `0.000968907661` and hot current noise `0.0024441266`. The second gives the full, optimal spin-only and fixed-basis Fisher informations `1.656040599`, `0.278081436` and `0.09734798616`. Only the first example assumes a unique mixing Lindblad dynamics. The second works directly with the equilibrium density matrix.

## From couplings to a thermal generator

[Davies (1974)](https://doi.org/10.1007/BF01608389) gives a weak-coupling limit in which system Bohr frequencies determine the secular blocks. [Trushechkin (2021)](https://arxiv.org/abs/2103.12042) develops the extension to nearly degenerate frequencies. [Potts, Kalaee and Wacker (2021)](https://doi.org/10.1088/1367-2630/ac3b2f) discuss the thermodynamic role of finite energy resolution. Here the caller supplies both a coherent Hamiltonian $H$ and a commuting reference $H_0$ for transition energies.

* `davies(H, baths)` takes $H_0=H$. Well-separated lines and weak, short-memory reservoirs motivate this choice.
* `clustered(H, H0, baths)` retains $-i[H,\rho]$ and uses the spectrum of $H_0$ for every dissipator. A controlled use has splittings in $H-H_0$ of the order of the weak-coupling rates, slower than the decay of bath correlations, with distinct groups well separated and spectra approximately flat within each group. A commutator check alone cannot establish this hierarchy. No Lamb shift is estimated. Include any justified commuting correction in $H$.
* A retained reaction coordinate can move a strong interaction inside $H$. Any remaining reservoirs still require a weak-coupling justification. For models with appreciable bath memory, see [hierarchical equations](heom.md) and [process tensors](process_tensor.md).

Let $P_e$ be a spectral projection of $H_0$. For each Hermitian coupling $Q_a$, `transitions` constructs the lowering blocks

$$
A_a(\omega)=\sum_{e'-e=\omega}P_e Q_a P_{e'},\qquad \omega\ge 0.
$$

Contributions at equal frequency are added **before** forming recycling terms. This transfers coherence between adjacent steps of a harmonic ladder. The zero block includes all matrix elements within each degenerate manifold.

A `Reservoir{T, couplings, emission}` callback returns a Hermitian positive semidefinite matrix $C(\omega)$ in the convention $\sum_{ab} C_{ab} A_a\rho A_b^\dagger$. For $C=\sum_r\lambda_r v_r v_r^\dagger$, each emission jump is $L_r=\sqrt{\lambda_r}\sum_a v_{ra}A_a$. Absorption uses $e^{-\omega/(2T)}L_r^\dagger$. This implements the Kubo–Martin–Schwinger relation $C(-\omega)=e^{-\omega/T}C(\omega)^T$ even for complex cross spectra. $C(0)$ must be real and generates a single set of channels. `scalar_bath` wraps a scalar emission callback. `ohmic(T,Q,a,cutoff)` uses

$$
C(\omega)=a\,\omega\,e^{-\omega/\mathrm{cutoff}}/(1-e^{-\omega/T}),\qquad C(0)=aT.
$$

The default cutoff is infinite. Include all multiplicative spectral and coupling constants in the supplied rates. Callbacks are sampled at active frequencies and should be deterministic. Construct a new bath to change temperature. A custom emission callback can depend on temperature, so keep its parameters consistent with the supplied `T`.

Each `Transport` owns a [Lindbladian](include/physis/quantum/lindblad.hpp). The stored coherent Hamiltonian has a scalar identity removed to reduce cancellation. `events()` maps its jumps in order to bath index, signed heat $q$ and the residual $\|[H_0,L]-q L\|_F/\|L\|_F$. `detector()` supplies one signed output per bath to [stationary currents](currents.md) or [rare jump ensembles](rare.md).

### Energy, irreversibility and response

For reservoir dissipator $D_i$, `balance` evaluates both $J_i=\mathrm{Tr}(H_0 D_i\rho)$ and the independently counted $\sum_r q_r \mathrm{Tr}(L_r\rho L_r^\dagger)$. It also reports the coherent energy flow $\mathrm{Tr}(H D_i\rho)$. The sums reproduce the time derivatives of the respective energies, and the two first-law residuals can be inspected. For full-rank states, [Spohn's inequality (1978)](https://doi.org/10.1063/1.523789) gives

$$
\sigma_i=-\mathrm{Tr}\big[(D_i\rho)\log\rho\big]-J_i/T_i\ge0
$$

because each bath fixes the Gibbs state of $H_0$ at its temperature. Using the coherent energy in this inequality can defeat the fixed-state argument. At a singular state logarithmic derivatives can diverge. Energy outputs remain available and the entropy rate and production optionals are empty. The calculation preserves the sign of numerical residuals.

At a common $T$, `conductance` returns $M_{ij}=\partial J_i/\partial T_j$ and the corresponding stationary-state derivatives. With $\rho_G$ the reference Gibbs state, differentiate $D_j(T)\rho_G(T)=0$ to obtain $(\partial_T D_j)\rho_G=-D_j\partial_T\rho_G$. For independently varied smooth reservoirs with fixed Hamiltonians, solve

$$
\mathcal L X_j=D_j\partial_T\rho_G,\qquad \mathrm{Tr}(X_j)=0,\qquad
M_{ij}=\mathrm{Tr}\big[H_0(D_iX_j-\delta_{ij}D_j\partial_T\rho_G)\big].
$$

A pivoted QR solve works in a traceless Hermitian basis. `residual` is the maximum absolute Frobenius residual. A rank-deficient or numerically unresolved stationary response raises an exception. The two-contact test checks $S(0)=T^2(M+M^T)$ using the current monitor and re-solves at perturbed temperatures independently.

### Near-degenerate V system

The [example](examples/thermal_models.hpp) uses [Gerry and Segal (2023), Eqs. 35, 38, 40–41 and Fig. 5](https://arxiv.org/pdf/2212.11307#page=11). In units of the upper excitation energy, $H=\mathrm{diag}(0,1-\Delta,1)$. Both baths couple the ground to the two excited states with relative amplitudes $(1,1)$ on the left and $(1,-0.5)$ on the right. Temperatures are $4$ and $3.99$, each Ohmic strength is $0.01$. The clustered model uses $H_0=\mathrm{diag}(0,1,1)$. These are calculations at selected parameters, with no measured data or Redfield fit.

| $\Delta$ | Clustered hot current | Resolved hot current | Clustered variance rate | Resolved variance rate |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.000000662509 | 0.000000662509 | 0.00211473 | 0.00211473 |
| 0.003 | 0.000000672458 | 0.000006003373 | 0.00214648 | 0.01916277 |
| 0.03 | 0.000001503127 | 0.000005776938 | 0.00479798 | 0.01843999 |
| 0.3 | 0.000005754720 | 0.000003825077 | 0.01836907 | 0.01220965 |

At exact degeneracy both constructions sum the two transition amplitudes. Resolving every positive splitting drops that interference discontinuously. At $\Delta=0.03$ the clustered coherence $\rho_{12}$ (zero-based indices) is about $7.4263\times10^{-5}+3.0352\times10^{-5}i$. The coherent hot energy flow is $1.44936\times10^{-6}$. Increasing $\Delta$ eventually violates the assumption behind the original cluster. Comparing both models exposes that sensitivity. Selecting a model requires independent scale information. With identical couplings at exact degeneracy a dark state survives and no unique stationary response exists.

[Transport checks](tests/check_thermal_transport.cpp) also compare an exchange-coupled pair of spins with the analytic steady solution obtained by eliminating the intersite coherence. In the V system with real couplings and a larger thermal bias they test the fluctuation relation $\theta(s)=\theta(-\Delta\beta-s)$ for the long-time scaled log moment of $e^{sQ_\mathrm{hot}}$, where $\Delta\beta=1/T_\mathrm{cold}-1/T_\mathrm{hot}$. Time reversal can require a distinct reversed model for other couplings.


## Equilibrium at finite coupling

`gibbs(H,T)` diagonalizes the centered Hamiltonian, shifts energies by their minimum for Boltzmann weights and restores the energy origin for absolute quantities. `response(H,T,V)` differentiates with respect to $\lambda$ in $H+\lambda V$ at fixed $T$. In the energy basis,

$$
\dot\rho_{ii}=p_i(\langle V\rangle-V_{ii})/T,\qquad
\dot\rho_{ij}=\frac{p_j-p_i}{E_j-E_i}V_{ij}\quad (i\ne j).
$$

Equal energies use $-p_i/T$ in the divided difference. Small gaps use `expm1`. The outputs include $\dot F=\langle V\rangle$, $\ddot F=\mathrm{Tr}(V\dot\rho)$, and derivatives of energy and entropy. The off-diagonal response matters even when $\dot F=0$.

`mean_force(total,bare_bath,T)` expects system first, bath second in the tensor product. It returns both interacting marginal states, their mutual information and the system's reduced von Neumann entropy. Following the partition-ratio convention surveyed by [Talkner and Hänggi (2020)](https://arxiv.org/abs/1911.11660), define

$$
Z^*=Z_{SB}/Z_B,\qquad X^*=X_{SB}-X_B\quad (X=F,U,S,C),\qquad
H^*=F^* I-T\log \rho_S .
$$

Here $B$ alone uses the **uncoupled** bath Hamiltonian. The subtraction fixes the scalar term in $H^*$ and the thermodynamic convention. $C^*$ can have either sign. Taking a Gibbs state of $H^*$ at the matching temperature reproduces the marginal and the partition function. Its temperature dependence matters when interpreting energy and entropy.

[Cresser and Anders (2021)](https://arxiv.org/abs/2104.12606) study weak and ultrastrong limits. [McCaul (2026 preprint)](https://arxiv.org/abs/2602.13146) develops an influence-functional construction. [González, Chakraborty and Rivas (2026)](https://doi.org/10.1103/pwws-21cx) explore a different, intrinsic definition tied to local control. Our implementation uses finite matrix traces with a specified bare bath. Comparisons between conventions should state which entropy and free energy were used.

### Local thermometry

`thermometry(total,bare_bath,T)` assumes the Hamiltonians are independent of $T$. Its derivatives are with respect to temperature. For a full-rank marginal write $R=\partial_T\rho_S$ and $\rho_S=\sum_i p_i |i\rangle\langle i|$. The reduced derivative follows by tracing the derivative of the global Boltzmann weights. Two different logarithmic derivatives enter.

* The symmetric logarithmic derivative has matrix elements $L_{ij}=2R_{ij}/(p_i+p_j)$. Its variance gives the local quantum Fisher information $\mathcal F_S=\mathrm{Tr}(RL)$. The global information is $C_{SB}/T^2$. [De Pasquale et al. (2016)](https://www.nature.com/articles/ncomms12782) describe local susceptibility in terms of inverse temperature, whose information is $T^4\mathcal F_S$.
* The matrix logarithm derivative has entries $D_{ij}=R_{ij}(\log p_i-\log p_j)/(p_i-p_j)$ with the continuous extension at a tie. This gives $\partial_T H^*=-S^*I-\log\rho_S-TD$ and effective internal energy $E^*=H^*-T\partial_T H^*=U^*I+T^2D$. The thermodynamic entropy is $S(\rho_S)-\langle\partial_T H^*\rangle$.

[The thermometry checks](tests/check_thermometry.cpp) test the bound of [Miller and Anders (2018)](https://www.nature.com/articles/s41467-018-04536-7),

$$
T^4\mathcal F_S \le T^2\mathrm{Tr}\big[R(E^*-U^*I)\big]
  =\mathrm{Var}_{\mathrm{KM}}(E^*)\le \mathrm{Var}(E^*).
$$

The difference between ordinary and Kubo–Mori variance gives the averaged Wigner–Yanase–Dyson skew information. The 16-level oscillator example gives $0.07897024 \le 0.07944133 \le 0.07997297$.

`readout(effects)` takes a fixed positive operator-valued measurement, validated by [tomography](tomography.md), and returns outcome probabilities, derivatives and classical Fisher information $\sum_i (\partial_T p_i)^2/p_i$. `optimal_readout()` returns projectors in an eigenbasis of $L$, locally optimal at the specified nominal temperature. Optimizing the apparatus at every unknown true temperature would require calibration or adaptation. The local Cramér–Rao variance bound $1/(m\mathcal F)$ assumes $m$ independent preparations, regularity and local unbiasedness. It neither supplies a temperature estimate nor accounts for state preparation time.

## Retained oscillator and a population solver

[Anto-Sztrikacs and Segal (2021)](https://arxiv.org/abs/2103.05670) discuss reaction coordinates in heat transport. [Brenes, Garwoła and Segal (2025)](https://arxiv.org/abs/2501.04220) study strong interactions and noncommuting couplings. [Tabanera-Bravo et al. (2026 preprint)](https://arxiv.org/abs/2605.25760) examine the dependence of thermalization on the construction of local and global generators. These questions motivate varying the strength and resolution assumptions independently.

`reaction_coordinate(Hs,Q,omega,g,levels,counterterm)` explicitly builds

$$
H=H_S\otimes I+I\otimes \Omega a^\dagger a+gQ\otimes(a+a^\dagger)
 + c\frac{g^2}{\Omega}Q^2\otimes I .
$$

Here $a$ acts on oscillator number states $0,\ldots,N-1$, $c=0$ by default and $c=1$ with the counterterm. The residual coupling operator is $I\otimes(a+a^\dagger)$. The user supplies physical oscillator and residual-bath parameters. There is no automatic mapping from a continuum spectral density. When $[H_S,Q]=0$, completing the square in the infinite oscillator gives $H^*=H_S+(c-1)g^2Q^2/\Omega$. [Equilibrium checks](tests/check_thermal.cpp) verify this limit with and without the counterterm.

### Larger, fully resolved systems

`populations(H,baths)` requires **nondegenerate** energy levels and a resolved unique stationary distribution. The fully secular dynamics then preserve the diagonal sector even with repeated gaps. This routine computes the off-diagonal transition rates $W^b_{ij}$ from $j$ to $i$ using the same spectral-matrix factorization as the dense solver. Pure dephasing affects no populations or heat, so it only queries positive frequencies. The columns of $G=\sum_b W^b-\mathrm{diag}(\mathbf 1^T\sum_b W^b)$ sum to zero. The stationary solve uses pivoted QR, normalizes the null vector and checks the residual. `state` returns the density matrix in the original basis.

Define $A^b_{ij}=(E_i-E_j)W^b_{ij}$ and $B^b_{ij}=(E_i-E_j)^2W^b_{ij}$. To obtain long-time heat noise, differentiate the leading eigenpair of the tilted generator and solve the constrained equations

$$
J_b=\mathbf 1^T A^b p,\qquad Gx_b=(J_bI-A^b)p,\qquad\mathbf 1^T x_b=0,
$$
$$
S_{ab}=\delta_{ab}\mathbf 1^T B^a p+
       \mathbf 1^T(A^a x_b+A^b x_a).
$$

[Population checks](tests/check_thermal_populations.cpp) compare the cross covariances with the full coherent current monitor on a complex rotated three-level system, and with the quadratic characteristic equation for a spin over a range of rate scales. No $d^2$ by $d^2$ Liouvillian is constructed here.

### Convergence experiment

The [executable](examples/thermal.cpp) uses $H_S=0.58Z+0.28X$, $Q=X$, $\Omega=1.6$, $g=0.92$, and $c=0$. The equilibrium test uses $T=0.73$. A **separate** steady transport test uses Ohmic baths on $X\otimes I$ and $I\otimes(a+a^\dagger)$ at $1.1$ and $0.55$ respectively, with common strength $a_0=10^{-10}$. This small parameter keeps the external reservoirs weak while the retained interaction remains strong. Rates and noise scale linearly with $a_0$ here.

| $N$ | $F^*$ | $C^*$ | Equilibrium top probability | $J_\mathrm{hot}/a_0$ | $S_{\mathrm{hot,hot}}/a_0$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | −1.21416808 | 0.11991298 | 0.00950215 | 0.13195543 | 0.33801436 |
| 8 | −1.22431544 | 0.20070611 | 0.00001630 | 0.13255428 | 0.33920998 |
| 16 | −1.22433709 | 0.20233973 | 1.28e−11 | 0.13255667 | 0.33921794 |
| 24 | −1.22433709 | 0.20233974 | 4.54e−18 | 0.13255667 | 0.33921794 |
| 32 | −1.22433709 | 0.20233974 | 1.07e−24 | 0.13255667 | 0.33921794 |

Compare observables as well as the top population. At 16 levels the capacity still changes by over $10^{-8}$ on increasing the cutoff. At 32 levels the smallest numerically distinct Bohr-frequency separation exceeds the maximum exit rate by a factor of about 905. This diagnostic includes gaps with vanishing coupling and omits dephasing broadening. It is a scale check with no guarantee of secular accuracy. Near-degenerate manifolds require a block treatment, and stationary uniqueness and condition numbers matter close to decoupled sectors.

## Numerical limits and reproduction

* The dense transport path handles dimensions 1 through 12, up to 64 reservoirs, up to 64 couplings per reservoir and 4096 jumps. Building all columns of the real Liouvillian can be expensive well before those limits. The population path handles 2 through 128 levels with the same bath and coupling caps. Equilibrium methods use dense eigendecompositions. Choose dimensions that fit available memory.
* Degenerate gaps use an absolute roundoff window $1024\epsilon$ times the reference spectral width. Blocks below $1024\epsilon$ times each coupling norm can be discarded. Spectral matrices tolerate negative roundoff on the same relative scale. [Generator checks](tests/check_thermal_generator.cpp) cover degenerate transitions, complex spectra, Choi positivity and Gibbs stationarity. Physical grouping belongs in $H_0$. Splittings below numerical resolution cannot be inferred.
* Energies and entropies can lose precision when subtracting two large extensive quantities. Use consistent zero points, inspect current residuals and vary cutoffs and tolerances. Rare Boltzmann factors can underflow. A density matrix with smallest eigenvalue at or below $1024\epsilon$ times its largest has no resolved logarithm here. `mean_force` omits the Hamiltonian and `thermometry` rejects that case.
* The [independent Python calculation](tests/thermal_reference.py) was checked with QuTiP 5.4.0, NumPy 2.1.3 and SciPy 1.15.3. It constructs explicit V-system jumps, uses QuTiP steady states and matrix exponentials, differentiates the spin Bloch vector numerically, and diagonalizes a signed-energy rate matrix directly for the oscillator. It estimates noise from a five-point finite difference of the leading tilted eigenvalue on the imaginary axis. This comparison tests numerical agreement at matched assumptions. External software is optional for the C++ checks.

Run from the infrastructure root with a single-configuration CMake generator.

```sh
out=build/physis-thermal
cmake -S foundations/physis -B "$out" -DCMAKE_BUILD_TYPE=Release -DPHYSIS_CHECKS=ON
cmake --build "$out" --target example_physis_thermal check_physis_thermal \
    check_physis_thermometry check_physis_thermal_generator \
    check_physis_thermal_transport check_physis_thermal_populations
ctest --test-dir "$out" --output-on-failure -R '^check_physis_therm'
"$out/quantum/example_physis_thermal"
python foundations/physis/quantum/tests/thermal_reference.py \
    --example "$out/quantum/example_physis_thermal"
```
