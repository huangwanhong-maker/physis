# Scalar sources, Wick contractions and hybrid Monte Carlo

[scalar.hpp](include/physis/field_theory/scalar.hpp) supplies the finite-volume action, propagators and local updates. [scalar_hmc.hpp](include/physis/field_theory/scalar_hmc.hpp) adds a linear source, exact free-field moments and global proposals for the interacting field. The target measure is ∏ᵢ dφᵢ exp(−S) with lattice spacing and ℏ set to one,

S = ½ φᵀ(Δ + m²I)φ + (λ/24)∑ φᵢ⁴ − Jᵀφ.

Δ is the graph Laplacian of the complex's one-skeleton. Parallel edges count with multiplicity. Loops have zero kinetic term. Negative m² is allowed if λ > 0. Positive m² is required in the Gaussian model.

```cpp
#include <morphe/topology/constructions.hpp>
#include <physis/field_theory/scalar_hmc.hpp>
#include <physis/field_theory/statistics.hpp>
using namespace physis::field_theory;
auto ring = morphe::topology::circle(8);
std::vector<double> source(8,.13);
GaussianField reference(ring,.52,source);
auto four = reference.moment(std::array<std::size_t,4>{0,0,1,3});

calx::random::Stream rng(9184,1,0,0);
auto phi = reference.draw(rng);
ScalarHmc model(ring,{-.5,3.},source,.52);
std::vector<double> series;
for (int i=-1200; i<65536; ++i) {
  auto step = model.update(phi,rng,rng.uniform(1.,1.9),6);
  if (step.divergent) throw std::runtime_error("unstable proposal");
  if (i>=0) series.push_back(mean_square(phi)); // include rejections
}
auto second = binned(series,128);
```

## Free field

For A = Δ + m²I = LLᵀ, the mean μ = A⁻¹J and covariance G = A⁻¹ determine all Gaussian correlations. `log_partition()` is V log(2π)/2 − ∑ log Lᵢᵢ + Jᵀμ/2 for V vertices. `draw` solves Lᵀ(φ−μ) = z for independent standard normals z. Cholesky setup and covariance construction cost O(V³) work and O(V²) space.

Every connected component has a constant Laplacian mode. Its covariance satisfies m² G **1** = **1**. Even a positive Cholesky pivot can yield a biased zero mode when m² nearly disappears into the graph diagonal at double precision. Construction rejects a mass that disappears entirely or a stored covariance with maximum absolute defect in that identity above the square root of double machine epsilon. This checks the constant mode only. The user should still check conditioning near a massless limit.

`moment(sites)` uses [Isserlis' formula](https://doi.org/10.1093/biomet/12.1-2.134). Remove one insertion i. It contributes either μᵢ times the remaining moment or Gᵢⱼ times the moment after removing one further insertion j, summed over all remaining legs. The multiplicity table has ∏ᵢ (nᵢ + 1) states for counts nᵢ, capped at 2²⁰. High-degree moments can still overflow. The API gives full moments, including disconnected terms. Coincident legs here need no continuum regularization.

## Two choices of dynamics

[Hybrid Monte Carlo](https://doi.org/10.1016/0370-2693(87)91197-X) refreshes independent unit Gaussian momenta, follows a reversible volume-preserving trajectory and accepts with probability min(1, exp(−ΔH)). A rejected state repeats in the chain. `trajectory(phi,p,length,steps)` exposes the deterministic path endpoint before momentum reversal. `update` discards the momenta and reports the energy change, acceptance probability, decision and an arithmetic-overflow flag. A proposal overflow leaves the field unchanged. Finite but very large |ΔH| also calls for step refinement. Always monitor acceptance, tunneling and autocorrelation.

For the Metropolis test, the code differences each kinetic and potential contribution before summation. The on-site change from x to y is (y−x)[m²(y+x)/2 − J + λ(y+x)(y²+x²)/24]. This avoids losing a small energy change against a large additive offset from the source. On one vertex with m² = 1, λ = 0, J = 10¹⁰ and initial (φ,p) = (J,1), a unit Verlet step ends at (J+1,½) and has ΔH = ⅛. If changes in φ itself fall below floating-point resolution, recenter or rescale the problem.

* Omitting the final constructor argument gives velocity Verlet in field coordinates. The dynamic-size implementation uses O(V + E) work per step on E edges. The tests compare against the fixed-size calx integrator.
* A positive `reference_m2` gives an exact Gaussian rotation between interaction kicks. The reference uses the same source and Laplacian with mass squared r = `reference_m2`. For LLᵀ = Δ + rI and reference mean μ, let q = Lᵀ(φ−μ). The momenta in `trajectory` are conjugate to q. The Gaussian part is ½(|q|² + |p|²) up to a constant. Each kick uses L⁻¹[(m²−r)φ + λφ³/6] and each drift rotates (q,p) by the step angle. As in [exact Fourier acceleration](https://arxiv.org/abs/2404.09723), one π/2 trajectory gives an independent draw when r = m² and λ = 0. Cholesky implements this mechanism on a general graph, at O(V²) work per step. The split interacting trajectory is second order.

The [HMC overview](https://arxiv.org/abs/2501.19130) treats integrator choice and autocorrelation. Large periodic systems can benefit from Fourier methods. Near criticality, [multiscale generative sampling](https://arxiv.org/abs/2604.10209) is another active direction. No acceleration guarantee applies to a negative-mass double well, and a good acceptance rate alone does not establish phase mixing. The present API estimates finite-volume Euclidean observables. Continuum extrapolation, counterterms and real-time reconstruction require further input.

## Independent validation

[Checks](tests/check_scalar_hmc.cpp) include the Fourier-mode determinant and propagator, differentiation with respect to J, contractions through order 20, a one-step quarter-turn against direct Gaussian draws, reversibility, second-order Hamiltonian error, rejection and overflow. The interacting test uses a periodic eight-site ring, m² = −0.5, λ = 3, Jᵢ = 0.13. Each update scheme runs 1,200 warmup trajectories and 65,536 measured trajectories, with batch errors from 128 consecutive bins. It also checks ⟨φᵢ ∂S/∂φᵢ⟩ = 1 and ⟨exp(−ΔH)⟩ = 1.

An independent transfer integral uses SciPy `special.roots_legendre` nodes xᵢ and weights wᵢ scaled to [−7,7]. Define U(x) = −x²/4 + x⁴/8 − 0.13x, D = diag(x), and Kᵢⱼ = √(wᵢwⱼ) exp(−[(xᵢ−xⱼ)² + U(xᵢ)+ U(xⱼ)]/2). The reference partition function is Z = tr K⁸. Doubling 128 nodes to 256 leaves these numbers unchanged to the shown precision.

| Observable | Transfer reference |
| --- | ---: |
| tr(D K⁸)/Z | 0.332762591797 |
| tr(D² K⁸)/Z | 0.843803479611 |
| tr(D K⁴ D K⁴)/Z | 0.231123855267 |
| tr(D⁴ K⁸)/Z | 1.588328763108 |

Both seeded chains agree within 3.1 batch standard errors for all four entries. The stochastic regression tolerance is 4.5 errors.
