# Open bosonic systems in phase space

[`gaussian.hpp`](include/physis/quantum/gaussian.hpp) evolves multimode Gaussian states under quadratic Hamiltonians and linear Lindblad jumps. It uses two real quadratures per mode and has no photon-number cutoff. It supports correlated baths, drives, mode mixing, squeezing, Gaussian channels, stable continuous and periodic solutions, photon statistics, ordered two-time correlations and conditional homodyne states. Link `physis::quantum` with C++20.

## Entanglement from two local squeezed reservoirs

Two resonant oscillators exchange photons at angular rate J. Each has an independent phase-locked squeezed reservoir at zero thermal occupation. The Hamiltonian is J(a₀†a₁ + a₁†a₀) in the rotating frame. Measure q on the first mode and examine the inferred p of the second.

```cpp
#include <physis/quantum/gaussian.hpp>
#include <cmath>
#include <iostream>

int main() {
  using namespace physis::quantum::gaussian;
  const double J=.7, rate=.5, r=.17;
  Matrix h(4);
  h(0,2)=h(2,0)=h(1,3)=h(3,1)=J;
  const double u=std::sqrt(rate)*std::cosh(r);
  const double v=std::sqrt(rate)*std::sinh(r);
  auto model=lindblad(h,{ladder(2,0,u,v),ladder(2,1,u,v)});
  auto start=State::thermal({0.,0.});
  auto transient=model.channel(3.)(start);
  auto steady=model.stationary();
  std::cout << transient.photons(0) << ' ' << steady.state.photons(0)
            << ' ' << steady.state.log_negativity({1}) << '\n';

  auto record=homodyne(steady.state,0,0.,.35,.8);
  std::cout << record.conditional.mean()[1] << ' '
            << record.conditional.covariance()(1,1) << '\n';
  std::cout << model.spectrum({1.,0.,0.,0.},J) << '\n';
}
```

The first mode has mean occupation 0.0226687 after three time units, approaching 0.0291795. The steady logarithmic negativity is 0.0772643 bits. At 80% efficiency a measured q of 0.35 conditions the second mode's p to a mean of 0.0338477 and variance 0.544035. The final line gives the stationary q₀ spectrum at angular frequency J, about 2.13929 in the chosen time unit.

The two amplitudes in one `ladder(modes,index,loss,gain)` form a **single** jump L = loss a + gain a†. The interference between those amplitudes is essential here. A conventional thermal bath at mean occupation n uses two independent jumps with amplitudes (√(γ(n+1)), 0) and (0, √(γn)). The rate belongs inside the jump through its square root, as in [the finite-level model](include/physis/quantum/lindblad.hpp). A general `LinearJump` can couple several modes coherently.

## Moments and quantum constraints

Use ℏ = 1, R = (q₀,p₀,q₁,p₁,…)ᵀ, a = (q+ip)/√2, [Rᵢ,Rⱼ] = iΩᵢⱼ, with Ω the direct sum of the blocks [[0,1],[−1,0]]. The mean is m and Vᵢⱼ = ⟨{Rᵢ−mᵢ,Rⱼ−mⱼ}⟩/2. Vacuum variance is 1/2. Convert conventions before importing data, especially those with vacuum variance 1.

* `State(V,m)` requires V + iΩ/2 ≥ 0. `State::thermal({n0,n1,…},m)` starts with independent thermal fluctuations and an optional coherent displacement in quadrature units. `keep({2,0})` traces out the remaining modes and reorders the survivors.
* For V = LLᵀ the Hermitian matrix iLᵀΩL has eigenvalues ±νⱼ. The positive values give the symplectic spectrum. For physical V each νⱼ ≥ 1/2. Purity is ∏ⱼ(2νⱼ)⁻¹. `entropy()` is the sum of oscillator entropies in **nats**, with effective occupations νⱼ − 1/2.
* `log_negativity(subset)` reverses momenta in the indicated subsystem and sums max(0,−log₂(2ν̃ⱼ)) for the resulting spectrum, in **bits**. This matches [the density-matrix conventions](include/physis/quantum/information.hpp). Zero log negativity alone cannot establish separability for a general multimode bipartition.
* For two-component mode blocks mᵢ and Vᵢⱼ, the mean photon number is (tr Vᵢᵢ + mᵢᵀmᵢ − 1)/2. Wick contraction gives Cov(nᵢ,nⱼ) = ‖Vᵢⱼ‖²_F/2 + mᵢᵀVᵢⱼmⱼ − δᵢⱼ/4. The final term is the commutator correction. This connected expression retains coherent-state shot noise at large displacements.

A channel acts by m′ = Xm + d and V′ = XVXᵀ + Y. Complete positivity requires Y + i(Ω − XΩXᵀ)/2 ≥ 0. `Channel(X,Y,d)` preserves the mode count. `first.then(second)` applies the channels in that order. Initial states and input maps are checked independently. A zero-noise transpose, for instance, maps every isolated one-mode covariance to another physical covariance and still fails the channel test.

## Evolution and stationarity

`lindblad(G,jumps,f)` uses H = RᵀGR/2 + fᵀR and Lᵣ = ∑ᵢ cᵣᵢ Rᵢ. G is real symmetric and each jump supplies one row of c, without complex conjugation. Set C = c†c. The exact moment equations are

```text
A = Ω(G + Im C)          D = Ω Re(C) Ωᵀ          b = Ωf
dm/dt = A m + b          dV/dt = A V + V Aᵀ + D
```

Equivalently supply `Dynamics(A,D,b)` directly. The infinitesimal complete-positivity test is D − i(AΩ + ΩAᵀ)/2 ≥ 0. The oscillator loss jump √γ a gives A = −γI/2, D = γI/2 in its rotating frame. A coherent drive changes the mean without changing V.

`channel(t)` uses a [Van Loan block exponential](https://doi.org/10.1109/TAC.1978.1101743) for a short interval h. The upper blocks of exp(h [[A,D,b],[0,−Aᵀ,0],[0,0,0]]) are X, B and d. Then Y = BXᵀ. The code rescales the source blocks and repeatedly doubles the physical channel to reach the requested duration. This handles a singular drift and avoids an exponentially growing inverse propagator for a long damped interval.

| Method | Stability margin | Moment equations |
| --- | --- | --- |
| `model.stationary()` | −max Re eig(A) | Am + b = 0 and AV + VAᵀ + D = 0 |
| `channel.stationary()` | 1 − max abs eig(X) | m = Xm + d and V = XVXᵀ + Y |

The result contains `state`, `margin` and the largest relative residual of the two equations. The continuous margin is a rate. The channel margin is dimensionless. Only strictly attracting solutions are supported. For a periodic sequence, compose one period and obtain its stationary state at the chosen phase. Apply a prefix of the sequence to find a different phase. The [calx Lyapunov solvers](../../calx/numerics/linalg/include/calx/linalg/riccati.hpp) use matrix sign iteration and discrete doubling. Continuous equations are rescaled by the largest drift entry before solving.

## Correlations and measurements

`ordered_lag(initial,t)` returns the connected matrix ⟨ΔR(t) ΔR(0)ᵀ⟩ = exp(At)(V + iΩ/2) for t ≥ 0 by quantum regression. Each fluctuation subtracts the mean at its own time. The imaginary part keeps operator order. In the stationary state, `spectrum(w,frequency)` for real weights w integrates the connected autocorrelation of wᵀR over both positive and negative time using exp(+iωt). It evaluates

```text
S(ω) = 2 Re [ wᵀ (−A − iωI)⁻¹ (V + iΩ/2) w ].
```

This is the unsymmetrized **internal** spectrum per angular frequency, with variance ∫S(ω) dω/(2π). A damped oscillator produces two Lorentzians centered at +ω₀ and −ω₀ with weights n+1 and n. Detector spectra additionally require the output-field coupling, vacuum feedthrough and its correlations. See [Clerk et al. on quantum noise](https://arxiv.org/abs/0810.4729).

`homodyne(state,mode,angle,outcome,efficiency)` measures √η(q cos θ + p sin θ) + √(1−η) q_vac, with θ in radians. The output uses the attenuated detector scale. Let its mean and variance be μ and σ², and its covariance with the other modes be k. For recorded value y the remaining modes acquire a mean shift k(y−μ)/σ² and a covariance reduction kkᵀ/σ². The result includes their conditional state, the unconditioned outcome mean and variance and the natural log probability density at y. At least one unmeasured mode must remain. This is a single destructive measurement. Continuous observation requires a filtering equation.

## Validation and scope

[The checks](tests/check_gaussian.cpp) compare the exact squeezed-pair entropy and negativity, shot noise, inefficient conditioning, the thermal spectrum at both frequency signs, singular diffusion, stiff damping and a lossy periodic squeezer. A driven parametric oscillator is also evolved with the existing density-matrix Lindblad propagator in 5 and 12 Fock levels. At 12 levels the photon variance and ordered regression correlation differ from their Gaussian limits by less than 4 × 10⁻¹⁰. This comparison probes normalization, Hamiltonian signs, ordering and convergence of the truncation.

For the phase-locked example, the checks sweep 15 pairs of equal squeezing and thermal occupation across the entanglement threshold and compare [Ayoub et al. (2026), equations 11–15](https://arxiv.org/pdf/2605.03978#page=2). The largest absolute log-negativity difference was below 10⁻¹³ bits. This tests the symmetric resonant rotating-frame model. The laboratory-frame periodically varying bath in that preprint requires additional time dependence. [Yazdi et al. (2025)](https://arxiv.org/abs/2509.16371) explore a related multimode optomechanical protocol with a squeezed reservoir.

The following SciPy reference uses a nonlocal jump, coherent mode mixing, parametric terms and a force. DOP853 integrates the moments directly, and the Bartels–Stewart algorithm solves the continuous Lyapunov equation. The largest observed covariance differences in the C++ check were 2.3 × 10⁻¹⁵ and 1.4 × 10⁻¹⁵, respectively.

```python
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_continuous_lyapunov as lyapunov
np.set_printoptions(precision=16)
O=np.kron(np.eye(2),[[0,1],[-1,0]])
H=np.array([[.70,.15,.18,.03],[.15,.55,.04,.16],
            [.18,.04,.82,-.06],[.03,.16,-.06,.67]])
J=np.array([[.7,.6j,.12-.04j,-.1j],[.06j,.08,.49,.66j],
            [.15,-.15j,.0,.0],[0.,0.,.24,-.24j]])
C=J.conj().T@J
A=O@(H+C.imag)
D=O@C.real@O.T
b=O@np.array([.13,-.07,.05,.2])
V=lyapunov(A,-D)
m=np.linalg.solve(A,-b)
print('steady',m,V)
def rhs(t,y):
    P=y[4:].reshape(4,4)
    return np.r_[A@y[:4]+b,(A@P+P@A.T+D).ravel()]
s0=np.r_[.1,-.35,.09,.5,np.diag([.45,.63,1.1,.55]).ravel()]
y=solve_ivp(rhs,[0,1.47],s0,method='DOP853',rtol=1e-13,atol=1e-15).y[:,-1]
print('transient',y[:4],y[4:].reshape(4,4))
print('partial transpose',np.linalg.eigvals(1j*O@np.diag([1,1,1,-1])@V@np.diag([1,1,1,-1])))
print('spectrum',np.linalg.eigvals(1j*O@V))
```

The methods target small to moderate dense mode sets. Matrix factorizations and exponentials take cubic work in the number of modes. Tests of Hermitian positivity use diagonal equilibration with a 2 × 10⁻¹¹ eigenvalue tolerance. The finite-channel test additionally allows 2 × 10⁻¹² on each noise diagonal for cancellation in Ω − XΩXᵀ. No noise is added to the evolved state. A stability margin within 2 × 10⁻¹² of zero in scaled units or a stationary residual above 10⁻⁸ is rejected. Severe squeezing, widely disparate mode scales, long phase accumulation and nonnormal drift can lose accuracy earlier. Check stability under rescaling, splitting and refinement. The residual measures backward error and cannot bound forward error near a singular solution.

The model assumes Gaussian inputs for the entropy, entanglement, conditioning and Wick observables. Quadratic Hamiltonians with linear Markovian jumps close the first two moments for more general inputs as well. Nonlinear interactions, dephasing jumps proportional to photon number, photon subtraction and other non-Gaussian processes require additional methods. [Weedbrook et al.](https://arxiv.org/abs/1110.3234) review Gaussian information, [Genoni, Lami and Serafini](https://arxiv.org/abs/1607.02619) treat conditioning and monitored dynamics, and [Barthel and Zhang](https://arxiv.org/abs/2112.08344) distinguish quasi-free Lindblad evolution from general quadratic dissipators.
