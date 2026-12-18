# SU(2) gradient flow and topological charge

[The gauge module](README.md) already supplies link variables, Wilson loops, heat baths and exact tests on surfaces. `<physis/gauge/wilson_flow.hpp>` evolves a **given** SU(2) configuration in Euclidean flow time, then measures local curvature on a four-dimensional torus. Flow smooths the field. Drawing an equilibrium ensemble still requires the Monte Carlo updates.

```cpp
#include <morphe/topology/constructions.hpp>
#include <physis/gauge/wilson_flow.hpp>
using namespace physis::gauge;
auto lattice = morphe::topology::torus_lattice({4,4,4,4});
GaugeField<SU2Group> u({},lattice);  // keep lattice alive
calx::random::Stream rng(34,0,0,0);
u.randomise(rng);
wilson_flow(u,0.2,20);
auto obs = clover(u,{4,4,4,4});
double q = obs.charge;
double t2E = 0.2*0.2*obs.mean_energy;
```

## Flow

Write S = `u.action(1)` = ∑ w_f (1 − Re tr U_f / 2), with finite nonnegative face weights. The [Wilson action](https://doi.org/10.1103/PhysRevD.10.2445) for SU(2) has β = 4/g₀². With generators T_j = −iσ_j/2 the left velocity `wilson_force(u)` is Z = −4 grad S, so dS/dt = −∑ |Z_e|²/4. A face traversing a link contributes ±2 times its weighted quaternion vector after transporting the holonomy to the link's tail. The sign tracks traversal direction. Each occurrence contributes separately, including words with repeated edges. Frozen links have zero velocity. This applies on valid CW complexes. The physical diffusion scale √(8t) in lattice units assumes a uniform isotropic grid with unit weights.

`wilson_flow(u,total_time,steps)` uses the third-order Lie-group Runge–Kutta method in [Lüscher, Appendix C](https://arxiv.org/abs/1006.4518) and changes the links in place. A stage uses all old links before applying exponentials. Reprojection corrects roundoff. Times are in units of a². Start with a step of 0.01 on the uniform 4D grid and halve it to check convergence. The explicit integrator cannot guarantee descent with arbitrary step size or large weights. Monitor S and the observable of interest.

## Observables and limits

`clover(u,sides)` expects row-major periodic sites, last axis fastest, one positive edge along each direction, each extent ≥ 2. It reconstructs the squares from the links and averages the four positively oriented loops based at each site in each plane. The traceless anti-Hermitian part of that average is a²G_μν = i **v**_μν·σ. Each `sites[x].tensor` stores these vectors in order 01, 02, 03, 12, 13, 23. The orientation is ε₀₁₂₃ = +1.

- `energy()` gives a⁴E = 2∑_{μ<ν} |**v**_μν|². `mean_energy` is its volume average.
- `charge()` gives a⁴q = (**v**₀₁·**v**₂₃ − **v**₀₂·**v**₁₃ + **v**₀₃·**v**₁₂)/(2π²). `charge` is its sum over all sites.

Q may take noninteger values at finite spacing. Rounding can hide discretization effects. A susceptibility measurement needs an ensemble, autocorrelation estimates, control of finite volume and a continuum extrapolation at fixed physical smoothing scale. Recent examples include [SU(3) charge cumulants](https://arxiv.org/abs/2501.08217), [fractional charge investigations](https://arxiv.org/abs/2501.16043) and [comparisons of flow discretizations](https://arxiv.org/abs/2603.05155). Their dynamical matter content, gauge groups and extrapolations lie outside this SU(2) calculation.

## Reproducible checks

[Tests](tests/check_wilson_flow.cpp) cover weighted action derivatives including repeated links, exact frozen boundaries, local gauge covariance of both flowed links and curvature, unitarity and pure gauges. With one free link of angle θ on a plaquette of weight w, tan(θ(t)/2) = exp(−wt) tan(θ(0)/2). At θ(0) = 0.7, w = 1.4 and t = 0.58 the 32-to-64-step error ratio is 8.06.

An independent complex 2×2 matrix calculation starts all links in direction μ at exp(i A_μ), with A = (0.3σ₁, 0.4σ₂, 0.5σ₃, 0.2(σ₁+σ₂+σ₃)/√3). Translation invariance reduces the ODE to four matrices. Define P(X,Y) = XYX†Y† and H_μ = ∑_{ν≠μ} [P(U_μ,U_ν)+P(U_μ,U_ν†)]. Integrate dU_μ/dt = −(H_μ−H_μ†) U_μ/2 with SciPy solve_ivp DOP853, relative tolerance 1e−13 and absolute tolerance 1e−14. At t = 0.32 the mean plaquette is 0.9911866942582883 and clover energy is 0.1713187814898063. The 256-step SU(2) results differ by 1.6e−11 and 2.8e−10 or less respectively.

A separate flux test embeds two unit Abelian fluxes through the 01 and 23 planes of a periodic n⁴ lattice, with equal or opposite signs. For φ = 2π/n², Q = ±2(sin φ/φ)² approaches ±2 and ∑ a⁴E = 8π²|Q|. The uniform configuration has zero force. Its O(n⁻⁴) charge error is particular to this smooth commuting field.
