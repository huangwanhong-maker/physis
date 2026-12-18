# Fixed-area causal triangulations with Ising matter

[`fixed_area.hpp`](include/physis/quantum_gravity/fixed_area.hpp) conditions the [marked CDT cylinder](causal_triangulation.md) on a fixed number of triangles. It counts geometries in arbitrary-precision integers and gives each a unique index. An Ising transfer matrix sums the spin degrees of freedom on each geometry. Both uniform and matter-weighted averages are available. Use C++20 with `physis::quantum_gravity`.

## A small sum over geometry and spins

```cpp
#include <physis/quantum_gravity/fixed_area.hpp>
#include <iostream>

int main() {
  using namespace physis::quantum_gravity::cdt;
  const FixedArea family(2,3,3,13);
  const Ising model{.45,1.1,.75,.09};
  const auto result=exact_matter(family,model,1000);
  std::cout << family.count().str() << ' ' << result.log_joint_partition << '\n'
            << result.quenched.log_partition << ' '
            << result.annealed.log_partition << '\n'
            << result.pure_profile[1] << ' ' << result.annealed_profile[1] << '\n';

  Stream rng(78,1,1,0);
  auto mesh=family.draw(rng);
  auto conditional=ising(mesh,model);
  auto estimate=sampled_matter(family,model,6000,rng);
  std::cout << conditional.energy.mean << ' '
            << estimate.effective_geometries << '\n';
}
```

With entrance length 2, exit length 3, three strips and 13 triangles there are 68 marked cylinders. Each has nine vertices and 512 spin assignments. The log of the joint partition function is 14.32517355. The two geometry averages give different results even at this size.

| Observable | Quenched | Annealed |
| --- | ---: | ---: |
| Normalized log partition | 10.10522832 | 10.10566585 |
| Mean total energy | −16.57881494 | −16.57590085 |
| Energy variance entering the heat capacity | 22.18852796 | 22.20336934 |
| Mean length of slice 1 | 1.88235294 | 1.87913951 |

## The finite ensemble

For T strips and endpoints l and m, area N counts triangles. One equilateral triangle has area √3 a²/4 for link length a after Wick rotation. Write the interior lengths as 1+xᵢ, xᵢ ≥ 0. Then

```text
N = l + m + 2(T−1) + 2 sum_i x_i.
```

The constructor checks parity, the minimum area and the exact area for one strip. The weighting gᴺ is common to all geometries and omitted throughout. The number of vertices is (N+l+m)/2. Every spatial edge has a fixed orientation. As in the variable-area model, the initial edge is marked and the next mark follows from the first up triangle.

Let W(i,j) = binomial(i+j−1,j) count possible strips. F(r,i,e) counts completions from length i with r strips left and e extra links to distribute. Start with F(1,i,0) = W(i,m) and F(1,i,e>0) = 0. The recurrence is

```text
F(r,i,e) = sum over y=0,…,e of W(i,1+y) F(r−1,1+y,e−y).
```

`count()` returns the exact [morphe integer](../../morphe/arithmetic/include/morphe/arithmetic/integer.hpp). `words(rank)` locates the containing block of completions, splits the index into a strip choice and suffix index by Euclidean division, then chooses U before D when indexing the possible strip words. `at(rank)` constructs a CW cylinder, retaining loops and multiple edges. Ranks run from zero through count−1. `draw(rng)` samples an unbiased integer in that interval. For large counts this uses random 32-bit words and rejection, preserving all significant bits. Independent draws are with replacement.

For E extra links the table needs O(T(E+1)²) integer cells and O(T(E+1)³) products or additions. The costs per operation grow with the bit lengths. One and two strips have direct formulas. Keep the extra area moderate. The allocation guards detect size overflow and cannot predict available RAM.

## Ising conventions

Each vertex carries a spin sᵢ = ±1. All spins, including those on the entrance and exit circles, are summed. `Ising{beta, spatial, temporal, field}` specifies inverse temperature β ≥ 0 and couplings Jₛ, Jₜ, h in common energy units with k_B = 1. The default couplings are both 1 and the field defaults to zero. The thermal weight is exp(−βH) for

```text
H = −Jₛ sum_spatial sᵢsⱼ − Jₜ sum_timelike sᵢsⱼ − h sum_i sᵢ.
```

The timelike label indicates which edges joined successive slices before continuation. This is an equilibrium statistical sum. Every parallel edge contributes. A spatial loop has sᵢ² = 1, so it contributes a constant energy −Jₛ. `SpinLaw` gives the natural log partition and the means and variances of total H and total magnetization M. Divide extensive quantities by the number of vertices for densities.

Starting at the entrance, `ising(cylinder,model)` sums over the previous spin row for each possible next row. It adds the new ring's field and spatial energy once, plus the timelike interactions across the joining strip. Each partial sum stores the spatial bond sum, temporal bond sum and magnetization of a minimum-energy history. The logarithmic weight and mean energy use that history as their origin. To merge alternatives, subtract the bond and spin counts before applying the couplings and shift both weights to the lower energy. Carry the same representation through the annealed sum over geometries. This preserves ground-state multiplicities and weak-field response even when a shared extensive energy is much larger than the thermal scale. Centered second moments track the within- and between-group contributions to variance.

The number of row pairs in a strip with lengths i,j is 2^(i+j), with O(i+j) bond work per pair. A long thin cylinder can therefore be tractable even with many spins. The configurable `max_pairs` default is 2²² per strip. An excessive row pair count aborts the calculation. Discarding such geometries would bias the ensemble. Final absolute energies and log partitions still have floating-point resolution. At extreme scales their smaller corrections can be lost when restoring the energy origin. Near-cancellation between different large coupling terms can also be ill-conditioned.

## What changes when matter affects geometry

Write C for the number of geometries, Z_G for one spin partition and ⟨·⟩₀ for the uniform average over the C marked cylinders.

* The quenched log partition is ⟨log Z_G⟩₀. Each geometry is sampled independently of its spin partition. Both energy and magnetization variances are averages of the **within-geometry** thermal variances. These determine the quenched response functions.
* The annealed log partition is log ⟨Z_G⟩₀. Joint expectations use geometry weights Z_G/∑Z_G. The variance includes the variation of the conditional means between geometries. `log_joint_partition` adds log C back to the normalized annealed log partition.
* The total heat capacity is β² Var(H) and the field susceptibility is β Var(M) under the respective averaging prescription. The `pure_profile` and `annealed_profile` fields give expected slice lengths, including the fixed endpoints.

`exact_matter` enumerates every geometry when C fits the supplied budget. `sampled_matter` instead computes the spin sums for independent uniform draws. The estimated log mean partition and self-normalized annealed expectations have finite-sample bias. `effective_geometries` is 1/∑wᵢ² for normalized weights among the enumerated or sampled entries. Repeated draws contribute separately. A small effective count warns of concentration. It cannot diagnose rare high-weight geometries that were never drawn. Compare independent batches, especially in strong fields or at low temperature.

## Checks and literature

[The checks](tests/check_fixed_area.cpp) recover the variable-area propagator by summing the fixed-area counts, exercise ranks beyond 64 bits, and compare with the free-boundary one-dimensional Ising solution on a cylinder with 81 vertices. For both ferromagnetic and mixed couplings on all 68 benchmark cylinders, [the independent dense Ising enumeration](../statistical_mechanics/include/physis/statistical_mechanics/ising.hpp) agrees with the spin transfer to within 5 × 10⁻¹³ in log Z and thermal moments. Finite differences check both energy and field responses under both averaging prescriptions.

The cold limit tests isolate the subtraction of large offsets. Set β = 10²⁰, Jₜ = h = 0 on the benchmark cylinders. For Jₛ = 1 every ring aligns independently, giving the same 2⁴ spin degeneracy on all 68 geometries and a mean first interior length of 32/17. For Jₛ = −1 odd rings are frustrated. The 36 geometries with two even interior rings dominate. Their odd exit ring contributes total spin ±1. A second test checks the effect of a field of 0.09 on two independently aligned three-site rings with Jₛ = 10²⁴.

This separate Python calculation enumerates the 34,816 joint configurations. It also checks the exact count 2,863,564,752,861,963,845,411,214 for a 95-triangle ensemble.

```python
from itertools import combinations,product
from math import comb,log,exp,fsum
from functools import cache

def strips(l,m):
    for cuts in combinations(range(1,l+m),m):
        i=j=0
        links=[]
        for k in range(l+m):
            links.append((i%l,j%m))
            if k in cuts:
                j+=1
            else:
                i+=1
        yield links

def ensemble():
    for n in (1,2,3):
        sizes=[2,n,4-n,3]
        start=[sum(sizes[:i]) for i in range(4)]
        rings=[(o+j,o+(j+1)%l) for o,l in zip(start,sizes) for j in range(l)]
        for words in product(*(strips(l,m) for l,m in zip(sizes,sizes[1:]))):
            links=[(start[t]+i,start[t+1]+j) for t,row in enumerate(words) for i,j in row]
            z=0
            for spin in product((-1,1),repeat=9):
                e=-1.1*sum(spin[a]*spin[b] for a,b in rings)
                e-=.75*sum(spin[a]*spin[b] for a,b in links)
                e-=.09*sum(spin)
                z+=exp(-.45*e)
            yield n,z

items=list(ensemble())
N=len(items)
total=fsum(z for n,z in items)
print(N,log(total),fsum(log(z) for n,z in items)/N,log(total/N))
print(fsum(n*z for n,z in items)/total)
@cache
def count(l,m,t,n):
    if t==1:
        return comb(l+m-1,m) if n==l+m else 0
    return sum(comb(l+r-1,r)*count(r,m,t-1,n-l-r)
               for r in range(1,(n-l-m)//2-(t-2)+1))
print(count(2,3,6,95))
```

[Ambjørn, Anagnostopoulos and Loll](https://arxiv.org/abs/hep-th/9904012) study Ising matter coupled to two-dimensional causal geometry. [Hernandez et al.](https://arxiv.org/abs/1301.1483) develop annealed transfer-matrix bounds. More recent work addresses [quenched conformal dimensions](https://arxiv.org/abs/2501.17930) and [functional renormalization of related matrix models](https://arxiv.org/abs/2504.01134). Boundary conditions, spin placements and treatment of short loops vary across these models. The calculations here test a finite cylinder with primal vertex spins. They do not locate an infinite-volume phase transition or determine continuum critical exponents.
