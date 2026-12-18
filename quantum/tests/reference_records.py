"""Independent QuTiP and SciPy reference calculations for check_records.cpp.

The QuTiP Liouvillian uses column stacking. Fourier inversion of the complex generating
map gives the resolved transfer matrices without forming a block count generator.
Direct word enumeration checks the transformed ensemble without backward square roots.
All data are synthetic in units with hbar = 1. No input files or network required.
"""

from itertools import product

import numpy as np
import qutip as qt
import scipy
from scipy.linalg import expm

X, Y, Z, I = qt.sigmax(), qt.sigmay(), qt.sigmaz(), qt.qeye(2)
RHO = (I + .23 * X - .41 * Y + .66 * Z) / 2
H = .37 * X + .11 * Y - .23 * Z
JUMPS = [np.sqrt(.79) * qt.sigmam(), np.sqrt(.16) * qt.sigmap(), np.sqrt(.09) * Z]
ETA = (.72, .15, .08)
DARK = .035
FIELD = -.84


def vector(x):
    return qt.operator_to_vector(x).full().ravel()


def matrix(v):
    return v.reshape((2, 2), order="F")


def sandwich(k):
    return qt.sprepost(k, k.dag()).full()


def fourier_bins(h, t, points):
    generator = qt.liouvillian(h, JUMPS).full()
    detection = DARK * np.eye(4) + sum(e * sandwich(k) for e, k in zip(ETA, JUMPS))
    angles = np.exp(2j * np.pi * np.arange(points) / points)
    maps = [expm(t * (generator + (z - 1) * detection)) for z in angles]
    zero, one = (np.fft.fft(maps, axis=0) / points)[:2]
    return np.array([zero, one, maps[0] - zero - one])


def schedule(points):
    bins = []
    for i, t in enumerate((.81, 1.3, .57, .77, .39)):
        h = H if i % 2 == 0 else -.13 * X + .31 * Y + .07 * Z
        maps = fourier_bins(h, t, points)
        if i in (0, 2, 3):
            maps[1] = sandwich(Y) @ maps[1]
            maps[2] = sandwich(X) @ maps[2]
        bins.append(maps)
    return np.array(bins)


def records():
    steps = schedule(64)
    np.testing.assert_allclose(steps, schedule(128), rtol=0, atol=2e-14)
    rho = vector(RHO)
    record = (0, 1, 2, 1, 0)
    probabilities, totals = [], []
    probe = [sandwich((I + sign * Y) / 2) for sign in (1, -1)]
    past = np.zeros(2)
    for word in product(range(3), repeat=len(steps)):
        state = rho.copy()
        for k, y in enumerate(word):
            if k == 2 and word == record:
                for i, intervention in enumerate(probe):
                    branch = intervention @ state
                    for m in range(k, len(word)):
                        branch = steps[m, word[m]] @ branch
                    past[i] = np.trace(matrix(branch)).real
            state = steps[k, y] @ state
        p = np.trace(matrix(state)).real
        assert p > 0
        if word == record:
            print("selected log probability", np.log(p))
            print("selected density row 0", matrix(state)[0] / p)
            print("Y outcomes inserted before step 2", past / past.sum())
        probabilities.append(p)
        totals.append(sum(word))
    totals = np.array(totals)
    p = np.array(probabilities)
    np.testing.assert_allclose(p.sum(), 1., atol=1e-13, rtol=0)
    for field in (0., FIELD):
        w = p * np.exp(-field * totals)
        log_z = np.log(w.sum())
        w /= w.sum()
        mean = w @ totals
        print("field, log Z, mean, variance", field, log_z, mean, w @ (totals - mean)**2)
    unconditioned = rho
    for step in steps:
        unconditioned = step.sum(axis=0) @ unconditioned
    print("final density row 0", matrix(unconditioned)[0])


def continuous():
    # Homodyne current generating function from the continuous tilted master equation.
    rho = vector(RHO)
    phase, eta, t = .37, ETA[0], 1.2
    a = np.sqrt(eta) * np.exp(-1j * phase) * JUMPS[0]
    current = (qt.spre(a) + qt.spost(a.dag())).full()
    generator = qt.liouvillian(H, JUMPS).full()

    def mgf(z):
        flow = expm(t * (generator + z * current + .5 * z**2 * np.eye(4)))
        return np.trace(matrix(flow @ rho))

    def moments(points):
        # Taylor coefficients on a complex circle. No subtraction of close real values.
        radius = .5
        circle = radius * np.exp(2j * np.pi * np.arange(points) / points)
        c = np.fft.fft([mgf(z) for z in circle]) / points
        mean = c[1].real / radius
        return np.array([mean, 2 * c[2].real / radius**2 - mean**2, np.log(mgf(-FIELD).real)])

    reference = moments(64)
    np.testing.assert_allclose(reference, moments(128), atol=1e-13, rtol=0)
    options = dict(atol=1e-13, rtol=1e-13, normalize_output=False, method="vern9", progress_bar="")
    exact = qt.mesolve(H, RHO, [0., t], JUMPS, options=options).states[-1]
    np.testing.assert_allclose(vector(exact), expm(t * generator) @ rho, atol=3e-12, rtol=0)
    print("continuous homodyne mean, variance, log Z", reference)
    print("mesolve density row 0", exact.full()[0])


if __name__ == "__main__":
    np.set_printoptions(precision=16)
    print("QuTiP", qt.__version__, "SciPy", scipy.__version__, "NumPy", np.__version__)
    records()
    continuous()
