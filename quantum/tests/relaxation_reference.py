"""Check every example row with complex QuTiP superoperators and SciPy."""

import argparse
import collections
import subprocess

import numpy as np
import qutip as qt
from scipy import linalg as la
from scipy.optimize import brentq


def vec(a):
    return np.asarray(a).ravel(order="F")


def mat(v):
    n = int(np.sqrt(len(v)))
    return v.reshape(n, n, order="F")


def stationary(generator, d):
    # Replace the scalar null mode by a trace constraint.
    row = vec(np.eye(d))
    return la.solve(generator + np.outer(row, row), row)


def restriction(generator, d):
    basis = la.null_space(vec(np.eye(d))[None, :])
    return basis.conj().T @ generator @ basis, basis


def transmon(j, detuning=0):
    return qt.liouvillian(j*qt.sigmax() + .5*detuning*qt.sigmaz(),
                          [np.sqrt(4.4)*qt.sigmam(), np.sqrt(.05)*qt.sigmaz()]).full()


X = qt.liouvillian(qt.sigmax(), []).full()
EXCITED = np.array([1., 0., 0., 0.])
BLOCH = np.array([vec(a.full()).conj() for a in (qt.sigmax(), qt.sigmay(), qt.sigmaz())])


def readout(j, t):
    evolution, tangent = la.expm_frechet(t*transmon(j), t*X)
    state = evolution @ EXCITED
    slope = tangent @ EXCITED
    r = (BLOCH @ state).real
    dr = (BLOCH @ slope).real
    p, dp = state[0].real, slope[0].real
    # Independent Bloch ball formula. At t=0 the input is fixed and pure.
    fisher = dp*dp/(p*(1-p)) if t else -1.
    quantum = dr @ dr + (r @ dr)**2/(1-r @ r) if t else 0.
    return p, dp, fisher, quantum


def qubit_reference():
    for j in (.1, .525, 1.8):
        for i in range(101):
            t = i/50
            yield "pulse", (j, t, *readout(j, t))
        g = transmon(j)
        rho = stationary(g, 2)
        for w in (0., .2, 1., 2.4, 4., 7., 10., 20.):
            m = 1j*w*np.eye(4) - g + np.outer(rho, vec(np.eye(2)))
            p = la.solve(m, X @ rho)[0]
            yield "harmonic", (j, w, p.real, p.imag)
    for i in range(161):
        j = .125 + i/200
        root = np.sqrt(complex(1.05**2 - 4*j*j))
        yield "scan", (j, -3.35-root.real, -3.35+root.real, root.imag, *readout(j, .65))
    for n, center, j, delta in [(2, -3.35, .525, 0.), (3, -3., 2.1*np.sqrt(2/27), 2.1/np.sqrt(27))]:
        g, _ = restriction(transmon(j, delta), 2)
        a = g - center*np.eye(3)
        # The EP2 has one unrelated simple pole in the traceless sector.
        ranks = [np.linalg.matrix_rank(np.linalg.matrix_power(a, k), tol=1.e-10) - (3-n)
                 for k in (1, 2, 3)]
        yield "cluster", (n, center, *ranks)
        for y in (.001, .002, .005, .01, .02, .05, .1, .2, .5, 1.):
            yield "pseudo", (n, y, la.svdvals(a - 1j*y*np.eye(3))[-1])


def physical(a):
    w, u = la.eigh(a)
    shift = brentq(lambda x: np.maximum(w - x, 0).sum() - 1, w[0] - 2, w[-1])
    return (u * np.maximum(w-shift, 0)) @ u.conj().T


def distance(a, b):
    return .5*la.svdvals(a-b).sum()


def shelving_reference():
    kets = [qt.basis(3, k) for k in range(3)]
    a = kets[0] * kets[1].dag()
    h = a + .04*kets[0]*kets[2].dag()
    generator = qt.liouvillian(h+h.dag(), [a]).full()
    g, b = restriction(generator, 3)
    dark = kets[2].proj().full()
    rho = mat(stationary(generator, 3))

    # Use full left and right complex eigenvectors instead of Riesz quadrature.
    w, left, right = la.eig(generator, left=True, right=True)
    _, slow, fast = np.argsort(-w.real)[:3]
    lam = w[slow].real
    r = mat(right[:, slow] / right[-1, slow])
    r /= la.norm(r)
    f = mat(left[:, slow] / np.vdot(vec(r), left[:, slow]))
    assert la.norm(f-f.conj().T) + la.norm(r-r.conj().T) < 1.e-10
    p = b.conj().T @ np.outer(vec(r), vec(f).conj()) @ b
    lo, _, hi = la.eigvalsh(f)
    plus, minus = physical(rho+hi*r), physical(rho+lo*r)
    e1, e2 = distance(plus, rho+hi*r), distance(minus, rho+lo*r)
    peq = -lo/(hi-lo)
    yield "phases", (-lam, -w[fast].real, peq, -lam*peq, -lam*(1-peq), e1, e2)
    radius = np.sqrt(1+la.norm(rho)**2-2*la.eigvalsh(rho)[0])

    jumps = [a] + [np.sqrt(.01/3)*x*y.dag() for x in kets for y in kets]
    merger, _ = restriction(qt.liouvillian(0*h, jumps).full(), 3)
    for k in range(121):
        t = 10**(k/20-2)
        hs = la.svdvals(la.expm(t*merger))[0]
        # The merging channel preserves distinction from the third level.
        # Its singular pair attains this bound for this classical diagonal block.
        tv = np.exp(-.01*t)
        yield "gain", (t, hs, tv, tv, min(1., np.sqrt(4/3)*hs))
        state = mat(la.expm(t*generator) @ vec(dark))
        weight = peq + np.exp(lam*t)*f[2, 2].real/(hi-lo)
        pred = weight*plus + (1-weight)*minus
        gain = la.svdvals(la.expm(t*g) - np.exp(lam*t)*p)[0]
        bound = min(1., np.sqrt(2/3)*radius*gain + max(e1, e2))
        yield "dark", (t, state[2, 2].real, pred[2, 2].real, distance(state, pred), bound, gain)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", help="path to example_physis_relaxation")
    rows = subprocess.check_output([parser.parse_args().executable], text=True).splitlines()
    expected = list(qubit_reference()) + list(shelving_reference())
    errors = collections.defaultdict(list)
    for row, (label, values) in zip(rows, expected, strict=True):
        tag, *fields = row.split()
        if label != tag:
            raise ValueError(f"Expected {label} and received {tag}")
        for k, (value, reference) in enumerate(zip(fields, values, strict=True)):
            # EP2 pole locations have sqrt(epsilon) sensitivity at coalescence.
            poles = label == "scan" and 1 <= k <= 3
            tol = 2.e-7 if poles else 3.e-10
            error = abs(float(value) - reference)
            if not error <= tol:
                raise ValueError(f"Mismatch {row} column {k} expected {reference}")
            errors["poles" if poles else tag].append(error)
    for key, observations in errors.items():
        print(key, len(observations), "max absolute error", max(observations))
    print(len(expected), "rows compared")


if __name__ == "__main__":
    main()
