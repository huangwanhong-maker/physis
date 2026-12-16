# dynamics: Dynamical Systems

*Status: draft (2026-10-23): linear propagators and hybrid systems.* Discrete-time maps, delay and stochastic dynamics, equilibria, stability, bifurcation, Lyapunov exponents and invariant measures are planned (the infrastructure's [map of the mathematics](https://github.com/huangwanhong-maker/The-Science-Infrastructures/blob/main/docs/mathematics.md), §5).

## 1. Purpose

A dynamical system as an object: its state space, its flow, its events and what it keeps invariant. The methods that integrate a vector field knowing nothing of it are calx's (`integrators`); a field equation in space becomes a dynamical system through `discretisation`. Domains state their systems here: a neuron, a box model of the climate, an epidemic.

## 2. Concepts

- **Linear systems** x' = A x + B u + c are integrated exactly over a step by the exponential of the augmented matrix [[A, B, c], [0, 0, 0]] h (Van Loan 1978), whose blocks give e^{Ah} and the integrals of e^{As} against the input and the constant (Rotter and Diesmann 1999). Components may be held still. In SI units the components of one state can differ by ten orders of magnitude, so the matrix is made dimensionless by the components' typical sizes, rounded to powers of two, before it is exponentiated.
- **Hybrid systems** flow between events, fire when the state enters a guard set (tested on the grid), jump, and dwell for a while with some components held: the integrate-and-fire neuron and its refractory period are the type. A system may also declare a silent jump, `settle`, applied after each step's flow and emitting no event: a second jump set (Goebel, Sanfelice and Teel 2012), with which a guard is given hysteresis, so that an upward crossing is counted once.
- **Gated systems** declare, for each gate, its steady state and time constant, and are integrated by Rush and Larsen's exponential method.

## 3. Content

| Header | Content |
|---|---|
| `linear.hpp` | `Propagator<N, M>`, `propagator(A, B, c, h, held, sizes)` |
| `transition.hpp` | `flow`, `flow_through`, `flow_until`; `Transition`, `transition`, `transition_until`, `at_crossing`; `jacobian`: a field's flow with its derivative Φ, by calx's DOP853 and jets, with events and the differential of a Poincaré map (decision 0034, proposed) |
| `hybrid.hpp` | The concepts `System`, `LinearFlow`, `NonlinearFlow`, `Gated`, `Hybrid`, `Settling`; `linear_propagator<S>`; `step<S>` by Euler, Heun, RK4, Dormand–Prince or Rush–Larsen with held components; `simulate<S>`, one trajectory with its events |
| `delay.hpp` | `DelayIntegrator<F>`: one constant delay by the method of steps, RK4 with a cubic Hermite midpoint (`step`, `advance`, `stored`, `set_state`, `time`, `state`); `constant_history`; `hopf_frequency`, `hopf_gain`, the Hopf boundary of x′ = a x + b x(t − τ); `characteristic_root`, Newton on λ = a + b e^{−λτ} (decision 0030, proposed) |
| `phase_oscillators.hpp` | `PhaseNetwork`: detunings, couplings, a bias and an injection of order m with its ramp; its field, `lyapunov`, `is_gradient`, `injection_at`; `binarise`, `discretise`, `distance_to_lock`, `phases_of`; `vertex_hessian`, `phase_hessian`, `equilibrium_near`; `noisy_step`; `adler_locked_phase`, `adler_slip_frequency`; provisional (decision 0030, proposed) |
| `inertial_oscillators.hpp` | `InertialOscillators`, the second-order Kuramoto model (`synchronous_frequency`, `centre_frequency`, totals); `two_node_critical_coupling`, `two_node_locked_difference`; `weighted_laplacian`, `laplacian_pseudoinverse`, `synchronisation_stress`; `LockedState`, `locked_state` (Newton); `linear_spectrum`, `stability_margin`; `AggregateResponse` (`initial_rate`, `steady_deviation`, `deviation`, `extreme`, `extreme_time`) (decision 0030, proposed) |
| `observers.hpp` | `observability_matrix`, `observability_rank`, `observable`, `controllability_rank`, `pbh_rank`, `observability_gramian`; `polynomial_from_roots`, `characteristic_polynomial`, `polynomial_of`; `ackermann_gain`, `observer_gain`, `observer_decay_rate`; `ScalarKalmanBucy`; `minimum_data_rate` (decision 0030, proposed) |

## 4. Checks

`tests/check_dynamics.cpp`: the propagator of a membrane and its synaptic current against the closed form at equal and unequal time constants, and with held components; scaling by the components' sizes against none; the events of an integrate-and-fire system on the grid against its closed-form first passage; Rush and Larsen's step, exact for frozen coefficients and of order one otherwise.

`tests/check_transition.cpp` (8 checks): a linear field's Φ against its matrix exponential; the pendulum's against differences, its determinant 1; the derivative of a crossing against differences.

`tests/check_delay.cpp` (12 checks): x′ = b x(t − τ) with a constant history reproduced to rounding on [0, 4τ], where its closed form is a polynomial the step integrates exactly, and order 4 beyond; the characteristic root of x′ = −x(t − 1) against Lambert's W₀(−1); a damped path's rate and frequency against the dominant root; the Hopf boundary in closed form at a = 0 and on the characteristic equation at a = −1, the path decaying at 0.95 b_H and growing at 1.05 b_H; Mackey and Glass's equation settling below its Hopf delay and oscillating above it.

`tests/check_phase_oscillators.cpp` (14 checks): the field against −∇E by central differences; E never rising along a trajectory; every vertex of {0, π}⁶ an equilibrium with E = K H(s) − N K_s/2; the closed-form Hessian against differences; every vertex a strict minimum above the freezing threshold, and not every one below it; Kuramoto's limit against `kuramoto.hpp`; Adler's locked phase and slip frequency; ⟨cos 2θ⟩ under noise against the von Mises law I₁(κ)/I₀(κ).

`tests/check_inertial_oscillators.cpp` (17 checks): the synchronous frequency Σ P / Σ D, and Σ P / Σ (D + g) with restoring terms; two nodes locking at asin(P/K) above K_c = P from near the locked state and slipping from rest, the coexistence that inertia brings, with no locked state below K_c; Newton's locked state against the integrated one; the linearisation's eigenvalues over the Laplacian's; Dörfler, Chertkov and Bullo's stress on a tree; the aggregate's response, nadir and initial rate against integration, exact for uniform D/M, g/M and T.

`tests/check_observers.cpp` (13 checks): Kalman's rank of a double integrator and of a path seen at an end and at its centre, the PBH test naming the two invisible modes; controllability as the dual; the characteristic polynomial from its roots; Ackermann's placement; a Luenberger observer's error decaying at the placed rate; the scalar Kalman–Bucy filter against the Riccati equation; the Gramian in closed form and its conditioning; the data rate of an unstable system.

## 5. Dependencies

physis `units` (conceptually); calx `linalg` (with QR, `expm`, general eigenvalues and `Rectangular` for the observers; Cholesky and `symmetric_eigen` in the checks), `integrators`, `solvers` (Brent's method in `delay.hpp`'s `hopf_frequency`) and `random` (`phase_oscillators.hpp`'s `noisy_step`).

## 6. References

- Van Loan, C. F. (1978), Computing integrals involving the matrix exponential, *IEEE Trans. Autom. Control* 23, 395–404.
- Rotter, S. and Diesmann, M. (1999), Exact digital simulation of time-invariant linear systems with applications to neuronal modeling, *Biol. Cybern.* 81, 381–402.
- Goebel, R., Sanfelice, R. G. and Teel, A. R. (2012), *Hybrid Dynamical Systems*, Princeton University Press.
- Rush, S. and Larsen, H. (1978), A practical algorithm for solving dynamic membrane equations, *IEEE Trans. Biomed. Eng.* 25, 389–392.

## 7. Open Questions

1. Events located between grid points (by interpolation or root finding) for systems whose event times matter more finely than the step.
2. Stochastic dynamics: the system here, the statistics in the inference library, the methods in calx.
