# Fields on a sprinkled spacetime

`<physis/quantum_gravity/causal_dynamics.hpp>` extends [the spacetime order](../spacetime/include/physis/spacetime/causal_set.hpp) from interval counting and dimension estimation to dynamics of scalar fields on fixed 2D and 4D causal sets. All lengths share a unit, with c = ℏ = 1 and signature (−,+,…,+).

```cpp
#include <physis/quantum_gravity/causal_dynamics.hpp>
using namespace physis;
calx::random::Stream rng(13,0,0,0);
auto points = quantum_gravity::sprinkle_conformal<2>(
    1., 400., 2., [](auto event){ return 1./(1.-event[0]); }, rng);
spacetime::CausalSet<2> order(std::move(points));
quantum_gravity::CausalDynamics<2> dynamics(order,400.,0.1);
double action = dynamics.action();
auto scalar = dynamics.curvature();
std::vector<double> source(order.size(),1.);
auto field = dynamics.solve(source,1.5);
```

The optional conformal sampler keeps causal relations in coordinates (η,x). It thins a homogeneous Poisson process to intensity ρ a(η,x)^d for metric a²(−dη²+dx²). Supply a positive upper bound for the scale factor throughout the centered **coordinate** diamond. A sampled violation throws. This sampling strategy becomes expensive near a divergent scale factor. The order's `events()` gives the sorted labeling to use for all fields.

## Two different retarded problems

Following [Benincasa and Dowker](https://arxiv.org/abs/1001.2725), call the retention probability ε, the effective density r = ρε, and n the number of points strictly between y and x. If pₖ is the probability of k successes in n Bernoulli trials with probability ε, define

- w₂(n) = 2ε(p₀ − 2p₁ + p₂),
- w₄(n) = ε(p₀ − 9p₁ + 16p₂ − 8p₃).

`box(phi)` gives Bφ(x) = b[−φ(x) + ∑_{y≺x} w(n) φ(y)], with b = 2r in 2D or 4√(r/6) in 4D. At ε = 1 this uses the first three or four layers. Choosing 0 < ε < 1 averages over independent thinning conditional on retaining x. The code recurses the binomial probabilities directly. The nonlocality length is r^(−1/d). In the smooth interior, the target is □φ − Rφ/2. Hence `curvature()` returns −2B1 and `action()` returns −∑ B1/ρ, the geometric normalization of ½∫R dV with finite-region boundary contributions. Individual values fluctuate strongly. Resolving smooth fields calls for a discreteness length much smaller than the nonlocality length, itself small compared with the physical variation scale. `solve(source,m)` solves (−B + m²)φ = source, including the diagonal response. This finite triangular inverse may amplify noise and can become ill-conditioned.

The separate [chain and link prescription](https://arxiv.org/abs/1701.07212) uses the full sprinkling regardless of ε. `propagate(strength,m)` applies the strict retarded matrix Kₘ satisfying Kₘ = K₀ − (m²/ρ) K₀ Kₘ. K₀ has entries ½ on ordered pairs in 2D or √(ρ/6)/(2π) on links in 4D and zero elsewhere. Its normalization here is for flat spacetime. A point impulse has strength one. Divide sampled volume-source values by ρ. Pass `Propagation::advanced` to apply the transpose. `commutator(strength,m)` applies the real retarded-minus-advanced matrix. A state or vacuum prescription would also be needed for Wightman functions. The 4D light-cone limit is distributional.

The cache takes at most O(R + N) space for N elements and R relations, in addition to the original order. Construction takes O(N² + RN/64) bitset work. Each subsequent application costs O(N + R) at most. Recent alternatives include [local operators](https://arxiv.org/abs/2506.18745), [quantum counting of action terms](https://arxiv.org/abs/2505.22217) and [link-based 1+1 propagators](https://arxiv.org/abs/2604.24812). These remain separate research directions. This implementation conditions on an order and does not sum over geometries.

## Checks

[The regression suite](tests/check_causal_dynamics.cpp) includes all 64 induced suborders of a six-event example, interval counts, the KG residual, reciprocity, spacelike commutation, boost invariance and scale dependence. Independent continuum and Poisson predictions for 4,096 seeded unit-duration diamonds are below. Fixed endpoints are added only for propagator measurements.

| Quantity | Reference | Measured mean |
| --- | ---: | ---: |
| 2D massive response, ρ = 40, m = 2, ½ J₀(2) from SciPy special.j0 | 0.111945 | 0.112749 |
| 4D massless response, ρ = 8, link probability exp(−π/3) times amplitude | 0.064491 | 0.063981 |
| 2D action, ρ = 40, ε = 0.1 | 1.729329 | 1.729632 |
| 2D conformal volume for a = 1/(1−η), −2 log(3/4) | 0.575364 | 0.575138 |

The action reference is twice the [finite-diamond expectation](https://arxiv.org/abs/1011.5191) 1 − exp(−rV) because of our geometric normalization. Even flat finite diamonds have a nonzero mean. These ensemble tests check the specified kernels and their normalizations. They do not establish a continuum limit for arbitrary curved backgrounds.
