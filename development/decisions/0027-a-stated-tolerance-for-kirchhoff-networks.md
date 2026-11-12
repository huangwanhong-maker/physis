# 0027. A Stated Tolerance for Kirchhoff Networks

- **Status:** Accepted (2026-11-13).
- **Decided by:** Claude, for the infrastructure's ADR 0101 (the ecology domain founded), whose circuit theory of habitat solves Kirchhoff networks on a city's grid of resistances.

## 1. Context

`solve_kirchhoff` (decision 0022) solves large networks by calx's conjugate gradients, preconditioned by the diagonal, to a relative residual of 10⁻¹³. On a landscape of about 120,000 cells, with resistances spanning a factor of forty and each habitat patch joined as one node of high degree, the iteration sat at a rounding floor above that residual and did not stop. The answer was not wrong, only refused: the residual reachable in double precision grows with the conductances' spread and with the largest degree.

## 2. Decision

- `solve_kirchhoff(net, fixed, injection, tolerance = 1e-13)`: the caller may state a looser relative residual. The default, and every existing result, is unchanged.
- A caller that loosens it says so, and states the accuracy its answers keep. The ecology domain's circuits use 10⁻¹⁰, effective resistances good to about ten digits, beyond what a resistance surface is known to.

## 3. Alternatives Considered

- **A looser default.** Rejected: networks whose answers are held to 10⁻¹³ (Thomson's principle, the closed forms of decision 0022) would lose what they were checked to.
- **Accepting a stalled iteration at its last residual.** Rejected: a solver that answers when it did not converge, without saying so, hides the one fact the caller needs.
- **A multigrid or an incomplete Cholesky preconditioner in calx.** Deferred: the right remedy for very large grids, and calx's to write when a network needs it.

## 4. Consequences

- **Interfaces.** Additive; nothing existing changes.
- **Checks.** The ecology domain's circuits are held to closed forms on strips to 10⁻⁹ and to Rayleigh's monotonicity on a random landscape. Melbourne's canopy grid solves its 28 pairs of patches in about 90 s.
