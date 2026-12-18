# Continuous homodyne monitoring and Gaussian feedback

[`gaussian_monitoring.hpp`](include/physis/quantum/gaussian_monitoring.hpp) connects [bosonic Gaussian dynamics](gaussian.md) to [linear quadratic control](../control/include/physis/control/linear.hpp). It gives the likelihood and the conditioned state for finite detector exposures, the covariance for a fully resolved continuous record, and the ideal steady feedback cost. Use C++20 with `physis::quantum` and `physis::control`.

## A damped oscillator under position measurement

```cpp
#include <physis/quantum/gaussian_monitoring.hpp>
#include <iostream>

int main() {
  using namespace physis::quantum::gaussian;
  Monitor detector(Matrix(2),{ladder(1,0,1.),{.8,0.}},{{1,0.,.75}});
  auto state=State::thermal({0.});
  auto bin=detector.bin(1.);
  auto prediction=bin.predict(state);
  auto record=prediction.condition({.1});
  std::cout << record.state.mean()[0] << ' '
            << record.state.covariance()(0,0) << ' '
            << record.log_density << '\n';

  calx::random::Stream rng(13,0,0,0);
  auto next=bin.predict(record.state).draw(rng);
  std::cout << next.integrated[0] << ' ' << next.whitened[0] << '\n';

  auto B=Rectangular::from_rows({{1.},{0.}});
  Matrix Q(2);
  Q(0,0)=1.;
  auto control=detector.regulate(B,Q,Matrix::identity(1));
  std::cout << control.filter.covariance(0,0) << ' '
            << control.unconditional.covariance()(0,0) << ' '
            << control.cost << '\n';
}
```

The oscillator loses excitations at rate 1. Its second Lindblad operator, 0.8q, couples to a homodyne probe with efficiency 0.75. The first line gives the posterior q mean 0.0299868, variance 0.336510 and log density −1.22060 after an integrated readout of 0.1. The next line simulates a second exposure. In the continuous-record limit, feedback penalizing q² and squared actuator effort gives a conditional variance of 0.3125, an unconditional variance of 0.396353 and a mean cost rate of 0.428381.

## Measurement convention

The quadratures are interleaved with [q,p] = i and vacuum variance 1/2. Use `Monitor(G,jumps,ports,f)` with the same quadratic Hamiltonian and linear jumps as `gaussian::lindblad`. Each `Port{jump,phase,efficiency}` selects a distinct zero-based output with local-oscillator phase φ in radians and efficiency η in [0,1]. Omitted jumps remain in the drift and diffusion. To split an output in half, replace its jump by two copies divided by √2. Measuring those copies with phases 0 and π/2 implements balanced heterodyne detection.

For each measured jump L = cᵀR, set z = √η exp(−iφ)c. Its signal row is Cⱼ = 2 Re(z)ᵀ and its process/readout covariance column is Sⱼ = −Ω Im(z). In the conventions of [Wiseman and Doherty, equations 11–17](https://arxiv.org/pdf/quant-ph/0408099#page=2), the conditional evolution is

```text
dY = C m dt + dW                         dW dWᵀ = I dt
K = V Cᵀ + S
dm = (A m + b + B u) dt + K dW
dV/dt = A V + V Aᵀ + D − K Kᵀ.
```

The correlation S can cancel the state-dependent gain exactly. For an ideal loss channel with a coherent input this cancellation preserves the coherent conditional state. Changing the measured phase of a Hermitian probe can reveal a stochastic kick to the conjugate quadrature even when C vanishes.

## Finite detector exposures

`bin(dt, input)` keeps one **integral** of each current per interval. The optional `input` adds a known constant quadrature drift, for example Bu held over the exposure. A bin can be reused as long as its parameters are unchanged. To assimilate a sequence, carry `record.state` into the next prediction and sum the returned log densities. If the data are averages I, pass I dt. The log density for averages includes an additional number_of_ports × log(dt) per bin from the Jacobian.

The endpoint quadratures and the commuting integrated outputs have joint Gaussian moments. Starting each integral at zero, propagate the augmented drift and diffusion

```text
F = [[A,0],[C,0]],     D_joint = [[D,S],[Sᵀ,I]],     drive = [b + input,0].
```

For compatibility with the Gaussian channel solver the implementation adds one inert conjugate to each output. The extra coordinates provide a completely positive extension. For a measured jump, the system/output block of the infinitesimal positivity matrix is −iΩ conjugate(z). Its outer product is exactly the measured fraction of that jump's contribution to the system block. Only the output **increments** enter the prediction, so there is no contribution from any initial register state.

The block exponential integrates these moments for constant coefficients. If the output covariance is LLᵀ and the system/output block is Bₓᵧ, then `whitened` is ξ = L⁻¹(Y−⟨Y⟩) and `innovation_gain()` is G = Bₓᵧ L⁻ᵀ. Conditioning shifts the endpoint mean by Gξ and reduces its covariance by GGᵀ. `draw` samples the same likelihood as `condition`. Detector electronics, dead time, filtering and quantization require additional modeling. At very high information gain the Schur complement can lose precision.

A rectangular exposure can discard information present in the detailed current. [Guilmin, Rouchon and Tilloy](https://arxiv.org/abs/2505.20382) develop a general time-averaged measurement formalism, and [Wonglakhon, Chantasri and Wiseman](https://arxiv.org/abs/2601.10937) study how time binning changes conditioning. Here exact finite-bin updates rely on Gaussianity. `continuous(initial,t,steps)` instead propagates the conditional covariance for the fully resolved record. It uses a linear fractional Riccati flow with block generator [[A₀,D₀],[CᵀC,−A₀ᵀ]], A₀ = A−SC and D₀ = D−SSᵀ. Increase the number of substeps for large intervals or widely separated rates. A per-step matrix 1-norm above 64 is rejected. `stationary()` solves the algebraic equation and checks stability of A−KC.

## Feedback and what can be observed

`regulate(B,Q,R)` uses a continuous record, linear actuator drift Bu, a positive semidefinite state penalty Q and a positive definite actuator penalty R. The cost rate is the expectation of the symmetrized quadrature cost plus uᵀRu. The optimal stationary command is −F m − f₀. The [continuous regulator](../control/include/physis/control/linear.hpp) gives P and F. For a constant drive b the affine correction is f₀ = R⁻¹Bᵀs with (A−BF)ᵀs = −Pb.

The conditional means fluctuate with drift A−BF and noise K. Their stationary covariance Σ solves a Lyapunov equation with diffusion KKᵀ. The unconditional covariance is V + Σ. Both the quantum uncertainty and the classical spread of estimates contribute to the cost. The checks reject unstable solutions and large Riccati or Lyapunov residuals. The controller assumes stabilizability, detectability, no actuator limits and zero delay. Applying it to sampled records with a held command changes the closed-loop dynamics. Inferring a conditional covariance experimentally also requires care, as discussed by [Sakai and Matsumoto](https://arxiv.org/abs/2607.06431).

## Checks and independent reference

[The tests](tests/check_gaussian_monitoring.cpp) cover a conserved quadrature, an observed conjugate kick, split and recombined detector ports, shot noise, multichannel likelihoods, entanglement from joint measurements of q₁−q₂ and p₁+p₂, and feedback stabilization of a gain bath. In the damped oscillator example, halving the interval reduces the excess variance from finite binning by approximately four.

An independent reference integrates the first two readout derivatives of the tilted Fock-space master equation using DOP853. It then obtains the Gaussian conditional moments from the endpoint/readout blocks. The 18- and 24-level covariances agree within 2 × 10⁻¹³. The C++ calculation agrees with the 24-level posterior to within 10⁻¹⁴. Separate SciPy Riccati and Lyapunov solves and a constrained quadratic minimization check the controller and the cost.

```python
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_continuous_are as care, solve_continuous_lyapunov as lyap
np.set_printoptions(precision=16)
w,g,f,h,rate,n,phase,eta=.81,.19,.16,-.22,.58,.07,.37,.73
t,record=.92,.24

def fock(N):
    a=np.diag(np.sqrt(np.arange(1,N)),1)
    q,p=(a+a.T)/np.sqrt(2),(a-a.T)/(1j*np.sqrt(2))
    H=w*a.T@a+1j*g/2*(a.T@a.T-a@a)+f*q+h*p
    jumps=[np.sqrt(rate*(n+1))*a,np.sqrt(rate*n)*a.T]
    c=np.sqrt(eta)*np.exp(-1j*phase)*jumps[0]
    def L(x):
        y=-1j*(H@x-x@H)
        for b in jumps:
            y+=b@x@b.T-.5*(b.T@b@x+x@b.T@b)
        return y
    def M(x):
        return c@x+x@c.conj().T
    def rhs(time,state):
        x,y,z=state.reshape(3,N,N)
        return np.array([L(x),L(y)+M(x),L(z)+2*M(y)+x]).ravel()
    init=np.zeros(3*N*N,complex)
    init[0]=1
    sol=solve_ivp(rhs,[0,t],init,method='DOP853',rtol=1e-13,atol=2e-16)
    rho,r1,r2=sol.y[:,-1].reshape(3,N,N)
    mean=r1.trace().real
    v=r2.trace().real-mean**2
    m=np.array([(x@rho).trace().real for x in (q,p)])
    V=np.array([[(x@y@rho).trace().real for y in (q,p)] for x in (q,p)])-np.outer(m,m)
    cross=np.array([(x@r1).trace().real for x in (q,p)])-m*mean
    print(N,mean,v,m+cross*(record-mean)/v,V-np.outer(cross,cross)/v)
for size in [12,18,24]:
    fock(size)

A=np.array([[g-rate/2,w],[-w,-g-rate/2]])
D=rate*(n+.5)*np.eye(2)
C=np.sqrt(2*eta*rate*(1+n))*np.array([[np.cos(phase),np.sin(phase)]])
S=-C.T/2
V=care(A.T,C.T,D,np.eye(1),s=S)
K=V@C.T+S
print('continuous',V,K)
B,Q,R=np.array([[0.],[1.]]),np.diag([1.,.4]),np.array([[.38]])
P=care(A,B,Q,R)
F=np.linalg.solve(R,B.T@P)
closed=A-B@F
spread=lyap(closed,-K@K.T)
# Solve the constant-mean constrained quadratic minimization separately.
M=np.block([[Q,np.zeros((2,1)),A.T],[np.zeros((1,2)),R,B.T],[A,B,np.zeros((2,2))]])
y=np.linalg.solve(M,[0,0,0,-h,f])
m,u=y[:2],y[2:3]
cost=np.trace(Q@(V+spread))+np.trace(R@F@spread@F.T)+m@Q@m+u@R@u
print('control',F,m,u,spread,cost)
```
