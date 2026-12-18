# Time-domain Maxwell fields on oriented cells

Use `<physis/electromagnetism/maxwell.hpp>` to propagate edge voltages and face fluxes on a two- or three-dimensional cell complex. The geometry and material enter through three diagonal arrays. On a uniform orthogonal box in vacuum this gives the staggered [Yee discretisation](https://doi.org/10.1109/TAP.1966.1138693). The implementation uses the same [sparse coboundaries](../discretisation/include/physis/discretisation/geometric.hpp) for boxes, periodic lattices, and user-supplied complexes.

## Conducting cavity example

The example drives one interior z-edge of a 30 cm box during one step, then measures the field energy and charge distribution.

```cpp
#include <physis/electromagnetism/maxwell.hpp>
#include <physis/electromagnetism/magnetisation.hpp>
#include <physis/units/constants.hpp>

using namespace physis::electromagnetism;
namespace disc = physis::discretisation;

auto box = disc::uniform_box({0,0,0}, {.3,.3,.3}, {10,10,10});
auto c = physis::units::si::speed_of_light;
auto mu = si::vacuum_permeability;
Dielectric vacuum{1/(mu*c*c), mu, 0.};
MaxwellSystem cavity(box.complex.topology, box_medium(box, vacuum), pec_box_edges(box));
auto u = cavity.initial(.8*cavity.cfl_limit());
disc::Cochain current(u.electric.size());
current.at(box.find(1, 4, {5,5,5})) = .01;  // A, positive towards +z
auto pulse = cavity.advance(u, current);
for (int i=0; i<100; ++i) cavity.advance(u);
auto energy_J = cavity.energy(u);
auto charge_C = cavity.charge(u);
auto flux_Wb = cavity.centred_magnetic(u);
```

The current pulse leaves charge at its endpoints. Use a closed edge loop for a drive with no charge deposition. Supply impressed current at the half step in amperes, integrated over each associated dual face. `initial(dt,E,B)` takes both fields at the **same** time, interpreting omitted arrays as zero. Internally `u.electric` is at n and `u.magnetic` at n−½. Use a fixed dt throughout a run. To change it, synchronise the magnetic field with `centred_magnetic` and construct a new staggered state.

## Materials and boundaries

The electric values integrate the electric field along oriented edges [V]. Magnetic values integrate flux density over oriented faces [Wb]. A face's boundary follows its right-hand orientation. In `MaxwellMedium` the positive electric star C maps voltage to displacement flux [C], the positive inverse magnetic star N maps magnetic flux to magnetomotive force [A], and the nonnegative G maps voltage to conduction current [A].

- On an orthogonal primal and dual grid use Cₑ = ε A*ₑ / ℓₑ, Gₑ = σ A*ₑ / ℓₑ and N𝒇 = ℓ*𝒇 / (μ A𝒇). For periodic cubic cells of side h the values are εh, σh and 1/(μh), respectively. The constructor takes arrays in the order **C, N, G**. `morphe::topology::torus_lattice({nx,ny,nz})` builds the corresponding topology.
- `box_medium` assembles these integrals on a nonuniform orthogonal 3D box, with absolute ε [F/m], μ [H/m] and σ [S/m]. A span of `Dielectric` entries follows the order of `box.cells[3]`. Each volume contributes one quarter of its transverse area per parallel edge and half its normal width per face. This clips the dual measures at exterior walls and averages ε, σ and inverse μ by their respective weights.
- `pec_box_edges(box)` selects all tangential edge voltages on perfect electric conductor (PEC) walls. A six-boolean mask selects individual walls in x−, x+, y−, y+, z−, z+ order. Initialise those voltages to zero. A normal magnetic flux already present through a PEC face stays fixed. Use zero there for a field-free conductor. The natural boundary has no exterior magnetic circulation term, corresponding to zero tangential H. Neither boundary absorbs outgoing waves.
- With general oriented complexes, supply physically appropriate stars. Topological validation alone does not establish a convergent spatial approximation. A 2-complex describes an edge-electric, face-magnetic reduction whose thickness must be accounted for in the material weights. It has no 3-cell constraints.

## Time stepping, charge and energy

Let K = d₁, D = d₀, and write B₋, B₊ for the two half-step values around E. With E′ the next voltage and Ē = (E + E′)/2, a step of length Δt satisfies

```text
B₊ − B₋    = −Δt K E
C(E′ − E)  =  Δt (Kᵀ N B₊ − I)
I          =  I_impressed + G Ē + I_PEC
```

The midpoint loss term requires only a scalar division per free edge. The update evaluates the midpoint and total current directly from the old field and forcing. This avoids losing finite currents when the new voltage rounds to minus the old voltage, or when imposed and conduction currents nearly cancel. A pinned edge carries the total current (Kᵀ N B₊)ₑ. Its reaction current cancels the remaining right-hand side and performs zero work. `advance` returns the total edge current, the Ohmic loss Δt ĒᵀGĒ and the supplied energy −Δt ĒᵀI_impressed.

`charge` computes q = −Dᵀ C E at vertices, with positive outgoing displacement flux counting positively. As K D = 0, q′ − q = Δt Dᵀ I. A positive current lowers the charge of its tail and increases the charge of its head. `magnetic_imbalance` computes d₂ B₋ on 3-cells. Since d₂ K = 0 this stays constant, even for an inconsistent initial field. Choose B = d₁ A for zero initial magnetic divergence. The solver preserves initial constraints and leaves any projection onto consistent data to the caller.

`energy` evaluates U = (Eᵀ C E + B₋ᵀ N B₊)/2. Taking the difference over one step and using both field equations gives U′ − U = supplied − ohmic_loss. The staggered cross term is essential. Writing it in terms of the synchronised magnetic field introduces the correction −Δt² Eᵀ Kᵀ N K E / 8 in U. Thus U is positive for Δt < 2/‖A‖₂ with A = √N K C⁻¹ᐟ² restricted to free edges. `cfl_limit()` uses the sufficient bound 2/√(‖A‖₁ ‖A‖∞), enforcing a strict inequality. For a uniform periodic cubic lattice this gives h/(2c), conservative compared with the plane-wave limit h/(√3 c). With no coupled free edges the bound is infinite. Resolve both the fastest waves of interest and the local dielectric relaxation times ε/σ. Large time steps relative to the latter can produce alternating signs even when the energy decays.

## Validation and scope

[The checks](tests/check_maxwell.cpp) exercise the vacuum TM₁₁₀ cavity mode with E_z proportional to sin(πx) sin(πy) in a 1 m × 1 m × 0.2 m PEC box. They test the staggered dispersion sin(ωΔt/2) = √2 (cΔt/h) sin(πh/2) and convergence to the continuum ω = √2 π c. Doubling resolution in x, y and time reduces the amplitude error by about four. Another run checks integrated work, dissipation, PEC reaction currents, charge continuity and magnetic divergence over 250 steps in a heterogeneous lossy medium.

For a separate independent time reference, two triangles share an oppositely oriented edge. A dense exponential advances their continuous-time Maxwell system, including constant impressed currents. In the test the largest voltage or synchronised flux error at 256 steps is about 3.2 × 10⁻⁶. This reference can be regenerated with SciPy.

```python
import numpy as np
from scipy.linalg import expm

K = np.array([[1,1,1,0,0],[0,0,-1,1,1]])
C = np.diag([1.,1.7,.6,1.2,1.3])
N = np.diag([.7,1.4])
G = np.diag([.17,.05,.12,0.,.23])
I = np.array([.01,.02,-.04,.03,-.07])
A = np.zeros((8,8))
A[:5,:5] = np.linalg.solve(C,-G)
A[:5,5:7] = np.linalg.solve(C,K.T@N)
A[:5,7] = np.linalg.solve(C,-I)
A[5:7,:5] = -K
u = np.array([.3,-.7,.9,.4,-.8,.2,-.3,1.])
print(expm(.85*A)@u)
```

The method assumes local, linear, time-independent, nondispersive media. Each step costs linear work in the number of incidences and field entries. [Stern et al.](https://arxiv.org/abs/0707.4470) derive discrete forms and variational integrators for electromagnetism, with [source terms and charge conservation](https://arxiv.org/abs/0803.2070). Other approaches include [divergence-preserving implicit schemes with absorbing layers](https://arxiv.org/abs/1105.5625). Recent preprints study [higher-order mimetic curls on periodic domains](https://arxiv.org/abs/2612.15135) and [learned electric metric operators for inverse design](https://arxiv.org/abs/2612.15160). These approaches, anisotropic tensor stars, absorbing layers, dispersive polarisation and particle deposition remain outside this implementation.
