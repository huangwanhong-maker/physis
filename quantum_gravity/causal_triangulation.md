# Causal dynamical triangulations of a cylinder

[`causal_triangulation.hpp`](include/physis/quantum_gravity/causal_triangulation.hpp) solves the pure 1+1 dimensional, fixed-topology model with a marked entrance and an unmarked exit. It computes the propagator, triangle-count fluctuations, slice profiles and two-time length probabilities. It also draws independent geometries directly from the conditioned measure. All positive interior lengths enter the transfer sum. Link `physis::quantum_gravity` with C++20.

## A finite-time bridge

```cpp
#include <physis/quantum_gravity/causal_triangulation.hpp>
#include <physis/spacetime/dimensions.hpp>
#include <cmath>
#include <iostream>

int main() {
  using namespace physis::quantum_gravity::cdt;
  const Bridge bridge(2,5,5,.5);
  const auto volume=bridge.volume();
  const auto slice=bridge.slice(2);
  std::cout << bridge.log_amplitude() << ' ' << volume.mean << ' '
            << volume.variance << '\n';
  std::cout << slice.mean << ' ' << slice.variance << ' '
            << std::exp(bridge.log_joint(1,3,4,5)) << '\n';

  Stream rng(17,2,1,0);
  const auto cylinder=bridge.draw(rng);
  const auto& mesh=cylinder.complex();
  mesh.validate();
  const auto dual=physis::spacetime::dual_graph(mesh);
  std::cout << mesh.vertices << ' ' << dual.vertices() << ' '
            << cylinder.future(0).size() << '\n';
}
```

The boundary circles have lengths 2 and 5 in links. Five strips connect six slices. At the critical triangle weight g = 1/2 the log amplitude is −3.72502. The mean volume is 42.8519 triangles with variance 257.321. At slice 2 the mean length is 4.37778 with variance 7.85284. The probability of observing lengths 3 and 5 at slices 1 and 4 together is 0.0312728. This seeded realization has 20 vertices, 33 faces and 18 vertices reachable by future-directed edges from vertex 0.

## Discrete measure

Each strip joins neighboring circular slices of positive integer lengths l and m. A U triangle has its spatial edge below, a D triangle above. Marking the first lower edge fixes the first triangle to U. Each ordering of the remaining l−1 up triangles and m down triangles occurs once. A geometry with N triangles has positive weight gᴺ after continuation to Euclidean signature. The finite area of a triangle is absorbed into the bare cosmological coupling. This implementation covers 0 < g ≤ 1/2. The model forbids spatial branching and topology change.

In the conventions of [Ambjørn and Loll, equations 7–20](https://arxiv.org/pdf/hep-th/9805108#page=5), the marked transfer matrix and composition rule are

```text
K₁(l,m) = binomial(l+m−1,m) g^(l+m)
K_{s+t}(l,m) = sum over n≥1 of K_s(l,n) K_t(n,m).
```

The mark absorbs the intermediate gluing factor. K_t(l,m)/K_t(m,l) = l/m. A propagator carries its partition weight. Conditioning on both boundaries and the time extent converts interior length weights to probabilities. `log_joint(s,n,t,k)` is the log of K_s(l,n) K_{t−s}(n,k) K_{T−t}(k,m) / K_T(l,m), for ordered times. `log_probability(s,n)` is the one-time marginal. A contradictory boundary or simultaneous observation gives negative infinity.

### Evaluating the infinite transfer sum

The row generating function ∑ₘ K_t(l,m) zᵐ is f_t(z)ˡ − f_t(0)ˡ, where f₀(z)=z and f_{t+1}(z)=g/(1−g f_t(z)). The subtraction excludes a zero-length exit. Each iterate has the form a + bz/(1−az), initialized with a = 0 and b = 1. One step gives a′ = g/(1−ga) and b′ = b a′². Extract the positive powers of z to obtain

```text
K_t(l,m) = sum over j=1,…,min(l,m)
           binomial(l,j) binomial(m−1,j−1) a^(l+m−2j) b^j.
```

The code accumulates these positive terms on a logarithmic scale. It keeps the mean and variance of j under their normalized weights. The first two derivatives of log K with respect to log g are the mean and variance of N. `volume()` computes them by differentiating the iterates, using the law of total variance to combine the terms.

For `slice(s)` insert an extra factor z per link of the observed slice. The composed map f_s(z f_{T−s}(y)) now has the form A + By/(1−Cy). Let a,b describe f_s, c,d describe f_{T−s}, and q = 1−acz. Then A = a + bcz/q, B = bdz/q² and C = c + daz/q. Each coefficient term gains A^(l−j) C^(m−j) B^j in place of its original power factors. Differentiating with respect to log z at z=1 gives the slice cumulants. Constructing a bridge takes O(T + min(l,m)) arithmetic. Its volume and single-slice moments then take constant time.

### Direct sampling

At current length l, with r+1 strips left and final length m, the next length n has weight K₁(l,n) K_r(n,m). Use a,b from f_r. Expanding the second factor and combining the two binomial coefficients gives a finite auxiliary index J and an unbounded conditional law.

```text
P(J=j) proportional to binomial(l+j−1,j) binomial(m−1,j−1)
                       × [g b / (a (1−g a))]^j,   j = 1,…,m
n = j + number of failures before l+j successes, success probability 1−g a.
```

The factorization follows from binomial(l+n−1,n) binomial(n,j) = binomial(l+j−1,j) binomial(l+n−1,n−j). The sum over n is a negative-binomial series. Each success probability is at least 1/2. Reversing the history multiplies its unconditioned weight by a boundary-only factor, so `draw_lengths` uses the smaller boundary as its target. Conditional on the lengths, `draw_strip` samples each marked word uniformly. There is no Markov-chain burn-in. Very large fluctuations near criticality can require substantial time and storage.

## Geometry and observables

`Cylinder({"UUDDUDUD","UDUUDDUD"})` builds the same representation used by `bridge.draw`. The apex of the first U sets vertex 0 of the next circular slice and hence the root of the next strip. Vertex labels increase by slice. `start(t)` and `length(t)` identify each slice. A word advances the lower index for U and the upper index for D. At each advance the triangulation joins the current pair by a directed timelike edge.

The [CW complex](../../morphe/topology/include/morphe/topology/cw_complex.hpp) retains the loops and parallel edges allowed by the marked transfer sum. Its first V edges are spatial, followed by the N timelike edges. There are V+N edges in total and Euler characteristic zero. `future(v)` computes strict reachability by timelike edges. This discrete relation alone cannot reconstruct the full light cone through triangle interiors. `deficit_angles()` measures curvature **after** rotation to equilateral triangles. Each incident corner contributes π/3 against an interior reference angle of 2π or a boundary turning reference of π. Include repeated corners. Their signed deficits sum to zero on a cylinder.

Use [the discrete dimension estimators](../spacetime/include/physis/spacetime/dimensions.hpp) on the one-skeleton or dual graph. Small cylinders have strong boundary and finite-size effects. A dimension estimate requires a resolved window of scales. These triangulations have a preferred foliation, unlike a Poisson [causal-set sprinkling](causal_dynamics.md).

## Continuum normalization and verification

For lattice spacing ε use l = L/ε, m = M/ε, t = T/ε and g = 1/(2 cosh(ε√Λ)). The lattice density K_t(l,m)/ε approaches the following [marked continuum propagator, equation 47](https://arxiv.org/pdf/hep-th/9805108#page=11).

```text
G(L,M,T) = k sqrt(L/M) exp(−h(L+M)) I₁(2k sqrt(LM))
k = √Λ / sinh(T√Λ),    h = √Λ coth(T√Λ).
```

For Λ = 0 take k = h = 1/T. Lengths and time use one unit with c = 1, and Λ is reciprocal squared length. `log_continuum` returns the natural log of the density in that unit. It cancels the dominant exponential analytically, uses [scaled I₁](../../calx/numerics/special_functions/include/calx/special_functions/bessel.hpp) for moderate arguments, the [small-argument series](https://dlmf.nist.gov/10.25#E2) below 0.1 and the [large-argument expansion](https://dlmf.nist.gov/10.40#E1) above 10⁴.

[The checks](tests/check_causal_triangulation.cpp) enumerate all marked strips through four links on each boundary. They validate orientations, cylinder homology, timelike reachability and curvature against [simplicial Regge geometry](../spacetime/include/physis/spacetime/regge.hpp) on a compatible mesh. For critical unit boundaries the exact amplitude is 1/(T+1)², mean triangle count 2T(T+2)/3 and variance 4T(T−1)(T+2)(T+3)/45. At L = 2, M = 3, T = 1, Λ = 0.6 the lattice log-density error decreases from about 0.001374 at ε = 0.1 to 0.000344 at ε = 0.05. For three ensembles of 30,000 independent histories each, sampled mean volumes and interior lengths agreed within 1.3 standard errors.

The following independent calculation multiplies truncated positive transfer matrices at g = 0.4, two fixed boundaries of 3 and 4 links and four strips. It propagates volume-weighted sums directly. Doubling the numerical cutoff from 40 to 80 leaves all tested digits stable. The C++ bridge has no such cutoff. The same script evaluates the continuum formula at high precision.

```python
from math import comb
import mpmath as mp
mp.mp.dps=60

def direct(cap):
    # Independent multiplication of positive strip transfer matrices
    g=mp.mpf('0.4')
    K=mp.matrix(cap,cap)
    for l in range(1,cap+1):
        for m in range(1,cap+1):
            K[l-1,m-1]=comb(l+m-1,l-1)*g**(l+m)
    # Propagate Z, Z*N and Z*N^2, N counting triangles.
    v=mp.matrix(3,cap)
    v[0,2]=1
    for t in range(4):
        nxt=mp.matrix(3,cap)
        for i in range(cap):
            for j in range(cap):
                n=i+j+2
                nxt[0,j]+=K[i,j]*v[0,i]
                nxt[1,j]+=K[i,j]*(v[1,i]+n*v[0,i])
                nxt[2,j]+=K[i,j]*(v[2,i]+2*n*v[1,i]+n*n*v[0,i])
        v=nxt
    z=v[0,3]
    mean=v[1,3]/z
    joint=K[2,1]*sum(K[1,r]*K[r,4] for r in range(cap))*K[4,3]/z
    print([mp.nstr(x,22) for x in (mp.log(z),mean,v[2,3]/z-mean**2,joint)])

for cap in (40,80):
    direct(cap)
def continuum(l,m,t,c):
    r=mp.sqrt(c)
    k=r/mp.sinh(r*t) if c else 1/t
    h=r/mp.tanh(r*t) if c else 1/t
    return mp.log(k*mp.sqrt(l/m)*mp.besseli(1,2*k*mp.sqrt(l*m)))-h*(l+m)

for x in ((2,3,1,'.6'),(2,3,1,0),(2,3,1500,1),(1,1,'1e-10',0)):
    print(mp.nstr(continuum(*map(mp.mpf,x)),24))
```

For broader settings, [Brunekreef, Görlich and Loll](https://arxiv.org/abs/2310.16744) develop local Monte Carlo moves in two and three dimensions. [Van der Duin and Loll](https://arxiv.org/abs/2404.17556) study curvature correlations, and [Barouki, Stubbs and Wheater](https://arxiv.org/abs/2501.17930) examine matter on causal random geometry. [The 2026 overview of CDT](https://arxiv.org/abs/2604.05641) discusses the higher-dimensional program. The exact factorization used here relies on pure two-dimensional gravity with cylindrical boundaries. Higher dimensions, dynamical matter, a complex Lorentzian weight or changing topology require different measures.
