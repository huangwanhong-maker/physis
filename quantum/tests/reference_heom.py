"""Independent HEOM and enlarged Lindblad checks with QuTiP 5.4.

Optional, offline after installing NumPy, SciPy and QuTiP. All cases are
synthetic and dimensionless with hbar and k_B equal to one.
"""

import numpy as np
import qutip as qt
from qutip.solver.heom import DrudeLorentzBath, DrudeLorentzPadeBath, HEOMSolver

X, Z = qt.sigmax(), qt.sigmaz()
H = .31 * X + .18 * Z
RHO = qt.fock_dm(2, 0)
OPTIONS = dict(atol=2e-13, rtol=2e-12, nsteps=50000, normalize_output=False,
               method="vern9", progress_bar="")


def drude(factory, depth):
    env = factory(Z, .13, .7, .85, 2)
    delta, tail = env.terminator()
    generator = qt.liouvillian(H, [np.sqrt(.071) * qt.sigmam()]) + tail
    solver = HEOMSolver(generator, env, max_depth=depth, options={**OPTIONS, "store_ados": True})
    out = solver.run(RHO, [0, 1.25])
    print(factory.__name__, "depth", depth, "residual", delta.real)
    print("density", out.states[-1].full()[0])
    if depth == 4:
        stationary, _ = solver.steady_state(use_mkl=False)
        print("stationary", stationary.full()[0])
        print("rates", [float(x.vk) for x in env.exponents])
        print("real coefficients", [float(x.ck) for x in env.exponents])
        print("first unscaled ADO", out.ado_states[-1].extract((1, 0, 0)).full()[0])


def oscillator(levels):
    # The enlarged oscillator model is independent of the HEOM discretization.
    occ, kappa, g, omega = .15, .66, .23, 1.15
    ident = qt.qeye(levels)
    a = qt.tensor(qt.qeye(2), qt.destroy(levels))
    x, z = qt.tensor(X, ident), qt.tensor(Z, ident)
    h = qt.tensor(H, ident) + omega * a.dag() * a + g * z * (a + a.dag())
    collapse = [np.sqrt(kappa * (1 + occ)) * a, np.sqrt(kappa * occ) * a.dag()]
    rho = qt.tensor(RHO, qt.thermal_dm(levels, occ))

    def evolve(state, duration):
        return qt.mesolve(h, state, [0, duration], collapse, options=OPTIONS).states[-1]

    first = evolve(rho, 1.25)
    two_time = (z * evolve(x * first, .81)).tr()
    print("oscillator levels", levels, "density", first.ptrace(0).full()[0])
    print("ordered correlation", two_time)
    return first.ptrace(0).full(), two_time


if __name__ == "__main__":
    np.set_printoptions(precision=14)
    print("QuTiP", qt.__version__)
    for bath in [DrudeLorentzBath, DrudeLorentzPadeBath]:
        for depth in (3, 4, 6):
            drude(bath, depth)
    a, b = oscillator(14)
    c, d = oscillator(18)
    np.testing.assert_allclose(a, c, rtol=0, atol=2e-10)
    assert abs(b - d) < 2e-10
