# 0029. Networks of Conduits with Monotone Laws

- **Status:** Accepted, provisionally (2026-11-13).
- **Date:** 2026-11-13
- **Decided by:** the infrastructure's civil-engineering domain (its ADR 0107), founded for the water networks the handbook *Material and Ecological Conditions of Life* names (EPANET's hydraulics and WNTR's resilience), at the user's request to implement the handbook's methods. The physics of a network of conduits names no fluid and no pipe, so Claude wrote it here.

## 1. Context

`discretisation/kirchhoff.hpp` (decision 0022) solves networks whose edges obey Ohm's law, a linear law. A water main, a gas pipeline, a district heating loop and a ventilation duct lose potential along each edge by a nonlinear law: Darcy–Weisbach's h ∝ Q|Q|, Hazen–Williams' h ∝ Q|Q|^0.852. A pump adds a head that falls with its flow. Each law is increasing in the flow, and that is all the solution needs to be unique.

## 2. Decision

- **`discretisation/conduits.hpp`**:
  - a `ConduitNetwork` of edges, each with a `LossLaw` returning h(Q) and h′(Q);
  - `power_law(r, n)`, `linear_law(g)`, `gain_law(h₀, r, n)` (a pump's curve as a negative loss), `in_series(laws)`;
  - `solve_conduits(net, fixed, withdrawal, options)`.
- **The method.** Newton's method with the flows eliminated: Todini and Pilati's global gradient algorithm, the method of EPANET.
  - Each iteration solves a weighted graph Laplacian, densely or by conjugate gradients.
  - Continuity holds exactly after every iteration.
  - The slope is floored where a power law is flat at zero flow.
  - A step that would raise the energy residual is halved.
- **What is refused.** A part of the network that touches no fixed potential.

## 3. Alternatives Considered

- **Hardy Cross's loop corrections.** Rejected: slower, and they need the loops found. Todini and Pilati's method needs only the incidence.
- **In the domain.** Rejected: gas, heat and water networks share the method, and it names none of them. The domain holds the laws that name water: Hazen–Williams' coefficients, Darcy–Weisbach with Swamee and Jain's friction factor, pump curves.
- **Inside `kirchhoff.hpp`.** Rejected: the linear solver is direct and is relied upon as it is. Linear laws in conduits.hpp reproduce it, which is checked.

## 4. Consequences

Eight checks:

- linear laws give Kirchhoff's networks to 10⁻¹¹;
- one conduit, and two in parallel, in closed form;
- a chain with withdrawals by hand;
- a pump against a rising main;
- a looped grid: residual and balance at rounding, and the content minimal under every circulation round a cell (Maxwell's principle);
- a part touching no fixed potential refused.
