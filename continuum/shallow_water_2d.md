# Flow over uneven terrain in two dimensions

Use [`Basin`](include/physis/continuum/shallow_water_2d.hpp) when water has inertia, can cross a crest, and carries a dissolved tracer. Set up a projected rectangular grid in metres. A state is a cell average. The stepper is explicit, unsplit in space and adaptive in time. Link `physis::continuum` with C++20.

## A short release over a sill

A 0.4 m deep pool occupies two cells along the west wall. A sill covers one link and a wall closes the other. Inspect the water and tracer exported through a dry outfall.

```cpp
#include <physis/continuum/shallow_water_2d.hpp>
#include <cmath>
#include <iostream>

int main() {
  using namespace physis::continuum::sheet;
  Grid grid{2, 5, 1., 1.25};
  std::vector<Bed> bed(grid.size(), Bed{0., .018});
  Basin basin(grid, bed, {{0, 1, .1}, {5, 6}}, {{9, Side::east, Kind::outfall}});
  std::vector<State> initial(grid.size());
  initial[0] = initial[5] = {.4, 0, 0, .012};
  auto run = basin.advance(initial, 4.);
  auto left = basin.stored(run.cells);
  auto exported = run.by_face.at(0).out;
  std::cout << run.steps << " steps, " << exported.water << " m3 and "
            << exported.tracer << " kg exported\n";
  return exported.water > 0 && std::abs(left.water + exported.water - 1.) < 1e-12
      && std::abs(left.tracer + exported.tracer - .03) < 1e-12 ? 0 : 1;
}
```

### Coordinates, state and boundaries

Index `row * columns + column` in row-major order. Positive $x$ goes east with the columns and positive $y$ south with the rows. Negate a northward velocity before forming $q_y$. Cell area is `dx * dy`. Geographic longitude and latitude require projection first. Convert all levels and crests to the same vertical datum.

| Argument | Meaning |
|---|---|
| `State{h,qx,qy,tracer}` | Water depth in m, $q_x=h u$, $q_y=h v$ in m²/s and tracer mass $m$ in kg/m². Concentration is $m/h$ in kg/m³. Use zero momentum and mass at exactly zero depth. |
| `Bed{elevation,manning,active}` | Fixed bottom in m, Manning coefficient $n$ in s/m$^{1/3}$ and whether water can occupy the cell. Inactive cells are solid obstacles and must start empty. |
| `Obstacle{i,j}` | Two reflecting walls on the link joining active edge neighbours. No diagonal, wraparound or repeated links. |
| `Obstacle{i,j,crest}` | A thin bed rise to a given absolute elevation at least as high as either bed. Only water above the crest enters the flux calculation. This idealization has no rating curve or culvert. |
| `Boundary{cell,side,kind,ghost}` | One outer edge. A corner can have two. Omitted faces reflect the normal velocity. `open` extrapolates the whole state and can admit water. `outfall` faces a dry exterior on the same bed. `supplied` uses a fixed exterior state in grid axes. These are ghost states. The actual discharge is the numerical flux. |
| `Parameters{gravity,courant,film}` | Defaults are 9.81 m/s², 0.85 and $10^{-10}$ m. The thin-film threshold suppresses momentum while retaining water and tracer. |

`step(w,cap)` returns a new state after **at most** the cap in seconds. Use its `elapsed` for subsequent forcing. `advance(w,duration,max_steps)` reaches the requested time with fixed boundaries or throws when the step budget is exhausted. `Basin` owns its geometry and never changes the initial vector. The returned `boundary` sums `by_face` in the input order. At a reversing face, `in` and `out` integrate the two directions separately over the stages. Audit volume and tracer independently with

$$
\mathrm{stored}_{\rm end}-\mathrm{stored}_{\rm start}
=\mathrm{boundary.in}-\mathrm{boundary.out}.
$$

### Numerical model

For depth $h$, bed $b$, velocity $\mathbf u$ and $\mathbf q=h\mathbf u$, advance

$$
\partial_t h+\nabla\cdot\mathbf q=0,\qquad
\partial_t\mathbf q+\nabla\cdot(\mathbf q\otimes\mathbf u+\tfrac12 gh^2 I)
=-gh\nabla b - g n^2|\mathbf q|\mathbf q /h^{7/3},\qquad
\partial_t m+\nabla\cdot(m\mathbf u)=0.
$$

The [face calculation](include/physis/continuum/sheet_flux.hpp) uses [hydrostatic reconstruction](https://publications.imp.fu-berlin.de/478/1/file_2004_siam.pdf). Set $b^*$ to the higher bed or the crest. Reconstruct $H_i=\max(0,h_i-(b^*-b_i))$, retaining wet velocities. Denote the nonnegative magnitudes of the left and right wave bounds by $a,b'$. Enclose zero and both $u\pm\sqrt{gH}$ pairs in the wet case, using normal velocities. At a wet-to-dry front use $u-c,u+2c$, with $c=\sqrt{gH}$. Reflect these bounds for a dry left cell. Two dry traces give no flux.

With $l=b'/(a+b')$, $r=a/(a+b')$, the HLL water flux is $F=F_L+F_R$, where

$$
F_L=l H_L (u_L+a),\qquad F_R=r H_R (u_R-b').
$$

Write $A=F_L u_L+F_R u_R$ and $\Delta p=g(H_R^2-H_L^2)/2$. The two normal momentum fluxes, after cancelling each cell's own constant pressure across opposite faces, are $A+r\Delta p$ at left and $A-l\Delta p$ at right. At rest, matching wet levels or two dry traces give zero. The pressure jump supplies the impulse from the bed. Tangential momentum and tracer use the donor velocity and concentration selected by the sign of $F$.

For each cell $i$, sum $\max(a,b')/\Delta x_n$ over its four faces, with $\Delta x_n$ the spacing normal to the face. The step times the largest such sum must be at most `courant`, strictly below one. Each outgoing water flux is bounded by the donor depth times the face speed. This leaves a nonnegative fraction of the original water and tracer in each Euler stage. The two-stage strong-stability-preserving Runge–Kutta method averages the start with a second Euler update. If the intermediate wave speeds require a shorter step, discard the trial and repeat. Invalid states raise an error. No negative depths are silently clipped. Finally divide the momentum by $1+\Delta t\,g n^2|\mathbf q|/h^{7/3}$, the exact frozen-depth drag update.

## Checks and accuracy

Run `check_physis_sheet_flow` and `check_physis_sheet_solutions`. The [flow tests](tests/check_sheet_flow.cpp) include 4,096 comparisons with independently evaluated physical fluxes, a rotated grid, walls and sills, a still lake, separate inlet and outlet budgets and 64 random basins at Courant number 0.999. The [solution tests](tests/check_sheet_solutions.cpp) use exact uniform drag and a diagonal pulse with a closed-form finite-volume transport stencil. Two refinement studies follow the approach of [SWASHES](https://arxiv.org/abs/1110.0288).

| Reference | Grids | Fine depth error | Fine momentum error | Fine / coarse depth error |
|---|---|---:|---:|---:|
| Ritter release onto a dry bed | 120 → 240 columns | 0.00620 | 0.00503 | 0.679 |
| Stoker release into 0.1 m | 120 → 240 columns | 0.00717 | 0.00520 | 0.585 |
| Translating wet disk | 32² → 64² | 0.0571 | 0.139 | 0.584 |

Releases from 1 m depth run for 0.5 s in a 10 m channel. Errors average absolute deviations from [pointwise exact solutions](include/physis/continuum/shallow_water.hpp) at cell centres, scaling by the upstream depth and that depth times the wave speed. For the disk, use $b=k|\mathbf x|^2$, $k=\omega^2/(2g)$ and $h=k[R^2-|\mathbf x-\mathbf d(t)|^2]_+$, with $\mathbf d(t)=0.4(\cos\omega t,\sin\omega t)$ m. The spatially uniform velocity is $\dot{\mathbf d}$. With $R=1.2$ m and $\omega=2$ rad/s the quarter-period centre error drops from 6.1 to 3.1 cm. Disk errors sum absolute depth or Euclidean momentum deviations and divide by the discrete water mass in depth units or that mass times the translation speed.

## When to use a different model

- First-order spatial reconstruction diffuses fronts. Time integration is second order for smooth inviscid flow and first order with split drag. Repeat the resolution study on the actual topography. A missed low crossing can dominate the result. [Steep slopes with shallow water](https://arxiv.org/abs/1206.4986) can truncate hydrostatic traces and impede flow artificially.
- This model assumes depth-averaged hydrostatic motion. It omits wave dispersion, vertical jets, erosion, diffusion and reactions. A tracer can identify the water source but cannot by itself predict water quality. Reflection and fixed ghost states can contaminate a short reach.
- [Entropy-stable reconstruction research](https://doi.org/10.1016/j.jcp.2025.113802) offers stronger discrete guarantees. The checks here establish observed errors for these cases and make no general entropy claim.
- Compare [urban culvert representations](https://www.sciencedirect.com/science/article/pii/S0022169425020682) before replacing a closed crossing with an open sill. Underground conveyance, surcharge and inlet limitations need additional equations and observations. The [Environment Agency benchmark suite](https://assets.publishing.service.gov.uk/media/6033a943d3bf7f721f4b0d49/_SC120002_Benchmarking_2D_hydraulic_models_Report.pdf#page=165) separates urban rain and point sources from coupled sewer tests.
