# control: Systems With Inputs and Outputs

*Status: draft (2026-12-17; [decision 0034](../development/decisions/0034-the-mechanics-of-flight-in-space.md), proposed): linear systems and their regulators, attitude, guidance.* Nonlinear and model-predictive control, and the identification of systems, are planned.

## 1. Purpose

How a system that can be acted on is brought where it should be, and how its state is found from what is seen of it. A domain names the vehicle and its motors; the laws are here. The statistics of an estimate are tyche's (`assimilation`); the systems without inputs are `dynamics`'.

## 2. Concepts

- **The linear–quadratic regulator.** The feedback that makes ∫ xᵀQx + uᵀRu least, from the stabilising solution P of Riccati's equation. The least cost is x₀ᵀPx₀, and the closed loop is stable. The steady observer is its dual.
- **Attitude from directions.** Wahba's problem, solved as an eigenproblem of the quaternion, with the covariance of its error. With gyroscopes, a filter carries the attitude as a quaternion, and its error as a small rotation beside the gyroscopes' bias.
- **Guidance.** What would be missed if nothing more were done, in place and in velocity, sets the acceleration. For a landing with the least propellant, the lower bound on the thrust is not convex, and a slack makes it so without losing anything at the optimum.

## 3. Content

| Header | Content |
|---|---|
| `linear.hpp` | `controllable_dimension`, `controllable`, `observable`; `Regulator`, `lqr`, `lqr_discrete`; `steady_observer`; `Sampled`, `sampled`; `closed_loop`, `stable` |
| `attitude.hpp` | `Sighting`, `AttitudeFix`, `wahba`, `triad`; `AttitudeFilter`; `AttitudeRegulator`, `attitude_rates`, `slew_time` |
| `guidance.hpp` | `zem_zev`, `time_to_go`; `Ascent`, `linear_tangent_ascent`; `Lander`, `Descent`, `powered_descent` |

## 4. Checks

- `tests/check_linear.cpp` (12): the double integrator's regulator in closed form; relative motion about a circular orbit, controllable, but not by a radial thrust alone; the cost a closed loop pays against x₀ᵀPx₀; sampling; the observer as the dual.
- `tests/check_attitude.cpp` (13): Wahba's problem on perfect sightings and, on noisy ones, with the covariance it states; the filter's errors within its covariance and its bias found; the regulator as the oscillator it is designed to be, and under bounded torques.
- `tests/check_guidance.cpp` (17): the zero-effort law arrives at the optimum's cost; linear-tangent steering reaches its orbit, and every departure from it takes longer; a powered descent within its bounds, its relaxation exact, its thrust at one bound or the other.

## 5. Dependencies

physis `geometry` (rotations); calx `linalg` (Riccati's equations, the exponential, the symmetric eigenproblem), `optimisation` (cone programs, Brent's minimiser), `solvers`.

## 6. References

- Açıkmeşe, B. and Ploen, S. R. (2007). Convex programming approach to powered descent guidance for Mars landing. *J. Guid. Control Dyn.* 30, 1353.
- Anderson, B. D. O. and Moore, J. B. (1990). *Optimal Control: Linear Quadratic Methods*. Prentice Hall.
- Bryson, A. E. and Ho, Y.-C. (1975). *Applied Optimal Control*. Hemisphere.
- D'Souza, C. N. (1997). An optimal guidance law for planetary landing. AIAA 97-3709.
- Guo, Y., Hawkins, M. and Wie, B. (2013). Applications of generalized zero-effort-miss/zero-effort-velocity feedback guidance algorithm. *J. Guid. Control Dyn.* 36, 810.
- Lefferts, E. J., Markley, F. L. and Shuster, M. D. (1982). Kalman filtering for spacecraft attitude estimation. *J. Guid. Control* 5, 417.
- Shuster, M. D. and Oh, S. D. (1981). Three-axis attitude determination from vector observations. *J. Guid. Control* 4, 70.
- Wahba, G. (1965). A least squares estimate of satellite attitude. *SIAM Rev.* 7, 409.

## 7. Open Questions

- Model-predictive control on calx's cone programs, with a horizon that recedes.
- Reaction wheels and their momentum, control moment gyroscopes and magnetic torques: actuators, perhaps robotics's.
