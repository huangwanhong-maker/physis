# discretisation: Structure-Preserving Discretisation

*Status: draft (2026-10-29): discrete exterior calculus on morphe's CW complexes, with real cochains, their coboundaries, potentials and the Hodge decomposition ([decision 0008](../development/decisions/0008-cochains-hodge-and-the-sphere.md)); complexes realised in space, boxes, and cochains on boxes as fields ([decision 0012](../development/decisions/0012-fields-as-sections.md), its [theory](../docs/theory/fields.md) §9).* Finite differences, finite volumes, finite elements, spectral methods in C++, and geometric and Lie-group integrators are planned. A JavaScript stand-in for the spectral transform on the sphere and for longitude–latitude grids is in [`js/`](../js/) ([decision 0003](../development/decisions/0003-provisional-javascript-stand-in.md)).

## 1. Purpose

Discretisations that keep the structure of the continuous problem: d∘d = 0, Stokes's theorem, the orthogonal splitting of forms. The first is discrete exterior calculus on morphe's complexes, which the economics domain uses for the circulation of value and electromagnetism on complexes will use for its fields.

## 2. Concepts

- **Cochains.** A k-cochain is a real number on each k-cell; the coboundary is the transpose of the cellular boundary. (d₀φ)(e) = φ(head) − φ(tail), and (d₁ω)(f) is the integral of ω round the attaching word of f, so that d₁d₀ = 0 and Stokes's theorem hold by construction (Desbrun, Hirani, Leok and Marsden 2005).
- **Potentials and the tree gauge.** Integrating a 1-cochain along a spanning forest gives a potential whose coboundary agrees with it on the forest. The values left on the chords are the integrals round the fundamental cycles: complete invariants modulo exact cochains, all zero exactly when the cochain is exact.
- **The Hodge decomposition.** With diagonal Hodge stars (weights on edges and 2-cells), a 1-cochain splits orthogonally into d₀α (exact: a potential's gradient), δ₁γ (co-exact: curl round the 2-cells) and h (harmonic: closed and co-closed, carrying the integrals round the cycles no 2-cell fills, of dimension b₁) (Eckmann 1944; Lim 2020).
  - The dense method solves the two normal equations by calx's solve, made definite by bases of their kernels: the components, and the 2-cycles of the subcomplex of the 2-cells and their edges (morphe).
  - The sparse method, beyond 1500 vertices or 2-cells, uses calx's conjugate gradients on the singular, consistent systems.
- **Complexes realised in space.** The topology is morphe's; the geometry, a position for each vertex, is additional data, and the two are checked against each other. The coboundary in every degree is the transpose of the cellular boundary. The measures of the cells are lengths, vector areas, signed volumes by the divergence theorem, and centroids. In a complex of dimension n embedded in n dimensions, each facet has a conormal, and the incidences agree with the geometry: $d(i,f)=o_i\sigma(i,f)$.
- **Boxes and their cochains.** A box is a product of cut intervals (morphe `product`); a point is located by a binary search along each axis, and a box refined by $r$ nests in the coarse one. A cochain on a box is a field. It pairs with chains, and has a value at a point in degree 0 (Whitney's multilinear interpolation) and in degree $n$ (a density). Its transfer to a refinement, the de Rham map of the Whitney interpolant, commutes with $d$ and keeps the total of a top cochain.
- **Flows with conductances.** A flow is a 1-chain. With a conductance c_e > 0 on each edge (Ohm's law), its drop F / c is a cochain, decomposed with W₁ = c; multiplied back by c, the three parts are flows, orthogonal in the energy Σ F² / c. The driven flow c d₀α carries the whole boundary and the other two none (Kirchhoff's current law, Kirchhoff 1847); the local flow is the same amount round every edge of a 2-cell. The pairing Σ F ω of a flow with a cochain splits into the pairings of like parts.

## 3. Content

| Header | Content |
|---|---|
| `cochains.hpp` | `Cochain`; `d0`, `d1`, `d0_transpose`, `d1_transpose`; `integral(ω, path)`; `potential(X, ω)` → `Potential{phi, chords, defect, in_tree}`; `components(X)` |
| `geometric.hpp` | `Coboundary` and `coboundary(X, k)` in every degree; `GeometricComplex`, `Measures` and `measure()` (lengths, vector areas, signed volumes, centroids); `Facets` and `facets()` (conormals, the cells behind and ahead, the boundary); `BoxComplex` (cells with their axes and least vertex; `find`, `locate`, `index`), `box_complex`, `uniform_box`, `refine` |
| `cochain_field.hpp` | `CochainField` (a cochain on a box as a field: `pair` with chains, `coboundary`, evaluation in degrees 0 and $n$), `transfer(coarse, fine, k, c)` |
| `hodge.hpp` | `Weights{edge, face}`, `HodgeOptions{method, dense_limit, tolerance}`; `hodge_decomposition(X, ω, W, options)` and `hodge_decompositions` (many at once) → `HodgeDecomposition{exact, coexact, harmonic, potential, curl, norms, sparse, iterations, residual}`; `harmonic_basis(X, W)`; `inner1`; `flow_decomposition(X, F, conductance, face_weights, options)` → `FlowDecomposition{driven, local, global, potential, circulation, energies, drop}` |
| `adaptive_networks.hpp` | `AdaptationResponse`, `power_response`, `saturating_response`; `AdaptiveEdge`, `NetworkLoad`, `AdaptiveFlows`; `AdaptiveNetwork`, conductances that adapt to their flow on `kirchhoff.hpp` (`set_load`, `set_loads`, `set_source_sink`, `set_conductivity`, `hold`, `cut`, `release`, `flows`, `rate`, `step`, `step_euler`, `run`, `lyapunov`, `material`, `active_edges`, `cycle_rank`) (decision 0030, proposed) |
| `contrastive.hpp` | `EnergySystem`, `OutputCost`, `EnergyMinimum`, `minimise_energy`; `equilibrium_propagation`, `coupled_learning`; `ResistorStates`, `ResistorLearningNetwork` on `kirchhoff.hpp` (`free_state`, `clamped_state`, `nudged_state`, `read`, `cost`, `cost_gradient`, `coupled_contrast`, `equilibrium_contrast`, `output_conductance`, `network`, `as_energy_system`) (decision 0030, proposed) |
| `sheaves.hpp` | `CellularSheaf` (`add_edge`, `coboundary`, `laplacian`, `energy`, `spectrum` with its frustration and least positive eigenvalue, `h0`, `h1`, `global_sections`, `project_to_sections`, `diffuse`, `harmonic_extension`); `constant_sheaf`; `Transport`, `connection_sheaf` with orthogonal restriction maps (Hansen and Ghrist 2019; Singer and Wu 2012); [decision 0030](../development/decisions/0030-the-laws-beneath-every-family-of-physical-computing.md), proposed |

## 4. Checks

`tests/check_cochains.cpp` (107 checks):

- **On eight complexes** (the 4 × 3 lattice torus, the surface of genus 2, the projective plane, the Klein bottle, the dunce hat, the octahedral sphere, a grid disc and a graph):
  - d₁d₀ = 0 and Stokes;
  - an exact cochain's potential recovered;
  - with random weights, the parts adding up to ω, orthogonal, the harmonic part closed and co-closed, the co-exact part carrying the whole curvature, and the harmonic part decomposing into itself;
  - the dense and sparse methods agreeing to 10⁻⁸;
  - the harmonic dimension equal to b₁(X; ℝ);
  - a flow with random conductances: its driven part carrying its whole boundary and the circulating parts none, the energies adding up, its pairing with a cochain splitting into like parts.
- **A 60 × 60 lattice torus** decomposed by the sparse method.

`tests/check_geometric.cpp` (18 checks):

- **Boxes of one, two and three dimensions:** $dd=0$ in every degree; the measures of their cells; the facets, 40 on the boundary and 28 inside a box of 4 × 2 × 2 cubes; the orientation identity on every facet.
- **Cochain fields:** the pairing with chains, Whitney's interpolation of an affine 0-cochain exact, a density constant in its cell, a refusal in other degrees.
- **The transfer** to a refinement commuting with $d$ in every degree, and keeping a top cochain's total.
- **Closed forms:** a circle's chord carrying its integral; the weighted cycle's harmonic part c/w_e; a triangle's integral ln 0.6, harmonic while unfilled and curvature once filled; Ohm's law on two parallel conductances.

`tests/check_adaptive_networks.cpp` (22 checks): one tube relaxing to f(I₀)/γ in closed form, Runge–Kutta at order 4; Thomson's envelope ∂P/∂D_e = −L_e Q_e²/D_e² against differences; the Lyapunov function never rising for the power and saturating laws; at μ = 1 the tubes left open exactly the edges of morphe's Dijkstra path, with p_s − p_t its length (Bonifaci, Mehlhorn and Varma 2012); loops kept at μ = 0.5 and a spanning tree at μ = 1.5 on a grid; Murray's law at μ = 4/3; for μ > 1 a longer path started wider winning, against the claim that every μ > 1 finds the shortest path; sign symmetry; the saturating law's rest D* = f(I₀)/γ.

`tests/check_sheaves.cpp` (16 checks): the constant sheaf's Laplacian D − A with dim H⁰ the components and dim H¹ = E − V + C; line sheaves of odd and even monodromy on a cycle; dim H⁰ − dim H¹ = dim C⁰ − dim C¹ on twenty random sheaves; the energy identity; a plane connection on an m-cycle with λ_min = 2 − 2 cos(θ/m); an SO(3) connection whose section is its holonomy's axis; harmonic extension on a path; diffusion to the projection onto H⁰.

`tests/check_contrastive.cpp` (12 checks): the free and nudged states of a resistor network as minima of E = ½ Σ k Δv² found by Newton's method; the adjoint gradient against differences; equilibrium propagation's one-sided estimate at order 1 in β and its symmetric one at order 2 (Scellier and Bengio 2017); coupled learning's clamped state as a nudged state, its contrast tending to ∇C_H at order 1, and with one output H times the plain gradient; a step against the contrast lowering the cost; equilibrium propagation on cubic resistors against differences.

## 5. Dependencies

morphe `topology` (CW complexes, homology with generators, products), `combinatorics` (spanning forests), `algebra`; physis `geometry` (vectors) and `fields` (cochain fields); calx `linalg` (dense solve, CSR, conjugate gradients; Cholesky in `contrastive.hpp`) and `quadrature` (Gauss–Kronrod in `adaptive_networks.hpp`). In the checks, calx `random` and `verification`, and morphe's shortest paths.

## 6. References

- Desbrun, M., Hirani, A. N., Leok, M. and Marsden, J. E. (2005), Discrete exterior calculus, arXiv:math/0508341.
- Eckmann, B. (1944), Harmonische Funktionen und Randwertaufgaben in einem Komplex, *Comment. Math. Helv.* 17, 240–255; Dodziuk, J. (1976), Finite-difference approach to the Hodge theory of harmonic forms, *Amer. J. Math.* 98, 79–104.
- Lim, L.-H. (2020), Hodge Laplacians on graphs, *SIAM Review* 62, 685–715.
- Jiang, X., Lim, L.-H., Yao, Y. and Ye, Y. (2011), Statistical ranking and combinatorial Hodge theory, *Math. Program.* 127, 203–244.
- Kirchhoff, G. (1847), Ueber die Auflösung der Gleichungen, auf welche man bei der Untersuchung der linearen Vertheilung galvanischer Ströme geführt wird, *Ann. Phys. Chem.* 72, 497–508.
- Curry, J. (2014), *Sheaves, Cosheaves and Applications*, PhD thesis, University of Pennsylvania.
- Hansen, J. and Ghrist, R. (2019), Toward a spectral theory of cellular sheaves, *J. Appl. Comput. Topol.* 3, 315–358.
- Singer, A. and Wu, H.-T. (2012), Vector diffusion maps and the connection Laplacian, *Comm. Pure Appl. Math.* 65, 1067–1144.

## 7. Open Questions

1. **Non-diagonal Hodge stars** (circumcentric duals of simplicial meshes), for fields on curved surfaces.
2. **Higher degrees**: 2-cochains on 3-complexes, for electromagnetism in three dimensions.
3. **A sparse factorisation** beside conjugate gradients, for many right-hand sides on one large complex.
