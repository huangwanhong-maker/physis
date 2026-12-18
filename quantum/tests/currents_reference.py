"""Independent current comparisons with complex, column-stacked density matrices."""
import argparse
from math import factorial
from pathlib import Path
import subprocess

import numpy as np
from scipy.integrate import quad_vec
from scipy.linalg import eigvals, expm, solve


def system():
    h = np.array([[0, .62, -.11j], [.62, .34, .25+.13j], [.11j, .25-.13j, -.6]])
    jumps = np.zeros((4, 3, 3), dtype=complex)
    jumps[0, 1, 0], jumps[1, 0, 1], jumps[2, 1, 2] = np.sqrt([1.3, .88, .42])
    jumps[3, 0, 1:] = [.25, -.31j]
    reports = [[(.6, [1, 0, 1]), (.25, [0, 1, 1])], [(.82, [0, 1, -1])],
               [(.93, [1, 0, 0])], [(.6, [1, 1, 0])]]
    background = [(.04, [1, 1, -1]), (.14, [0, 0, 1])]
    identity = np.eye(3)
    generator = -1j*(np.kron(identity, h) - np.kron(h.T, identity))
    records = []
    for jump, marks in zip(jumps, reports):
        recycling = np.kron(jump.conj(), jump)
        loss = jump.conj().T @ jump
        generator += recycling - .5*(np.kron(identity, loss)+np.kron(loss.T, identity))
        records.extend((np.array(x), p*recycling) for p, x in marks)
    records.extend((np.array(x), r*np.eye(9)) for r, x in background)
    trace = identity.ravel()
    stationary = solve(generator + np.outer(trace, trace), trace)
    np.testing.assert_allclose(generator @ stationary, 0., atol=1.e-13)
    np.testing.assert_allclose(trace @ stationary, 1.)
    modes = eigvals(generator)
    gap = -np.sort(modes.real)[-2]
    projector = np.outer(stationary, trace)
    left = sum(np.outer(x, trace @ m) for x, m in records)
    right = sum(np.outer(m @ stationary, x) for x, m in records)
    centered = (np.eye(9)-projector) @ right
    shot = sum((trace @ m @ stationary)*np.outer(x, x) for x, m in records)
    return generator, records, stationary, gap, projector, left, centered, shot


def contour(generator, records, direction, radius):
    # Cauchy's formula on a complex circle. Follow the simple eigenvalue
    # analytically connected to zero, checking that it stays isolated.
    values = []
    for z in radius*np.exp(2j*np.pi*np.arange(96)/96):
        tilted = generator + sum(np.expm1(z*(x @ direction))*m for x, m in records)
        poles = sorted(eigvals(tilted), key=abs)
        if 2*abs(poles[0]) >= abs(poles[1]):
            raise ArithmeticError("shrink the contour to isolate the zero branch")
        values.append(poles[0])
    return np.fft.fft(values)[1:9]/96 * np.array([factorial(k)/radius**k for k in range(1, 9)])


def verify(executable):
    g, records, rho, gap, projection, a, b, shot = system()
    identity = np.eye(9)

    def correlation(t):
        return a @ expm(t*g) @ b

    def spectrum(w):
        # Project away the stationary pole using a rank-one shift.
        forward = a @ solve(1j*w*identity-g+projection, b)
        return shot + forward + forward.conj().T

    def gate(t):
        normal = quad_vec(lambda u: (t-u)*correlation(u), 0., t, epsabs=1e-12)[0]
        return t*shot + normal + normal.T

    def between(early, delay, late):
        # Integrate the two gates with a trapezoidal overlap kernel.
        left, right = sorted([early, late])
        total = early+late
        return quad_vec(lambda u: min(u, left, total-u)*correlation(u+delay),
                        0., total, points=[left, right], epsabs=1e-12)[0]

    p = expm(.91*g)
    # Integrate over gates of equal width for the first nonzero lag,
    # then propagate the centered jump states by complete periods.
    x = quad_vec(lambda u: min(u, .84-u)*(expm((u+.49)*g) @ b),
                 0., .84, points=[.42], epsabs=1e-12)[0]
    lagged = []
    for _ in range(96):
        lagged.append(a @ x)
        x = p @ x
    if np.linalg.norm(lagged[-1]) > 1.e-12:
        raise ArithmeticError("insufficient lag cutoff")

    def sampled(phase):
        positive = sum(np.exp(-1j*k*phase)*v for k, v in enumerate(lagged, 1))
        return gate(.42) + positive + positive.conj().T

    exact = {"steady": lambda _: rho.reshape(3, 3, order="F"),
             "mean": lambda _: a @ rho, "shot": lambda _: shot,
             "correlation": correlation, "spectrum": spectrum, "gate": gate,
             "between": lambda delay: between(.8, delay, .6), "sampled": sampled}
    directions = [[1., 0., 0.], [1., -.5, .23], [0., 0., -1.]]
    counts = {}
    total = 0
    for line in subprocess.check_output([executable, "--reference"], text=True).splitlines():
        tag, value, *numbers = line.split()
        v = float(value)
        counts[tag] = counts.get(tag, 0)+1
        result = np.array(numbers, float).reshape(-1, 2) @ np.array([1., 1j])
        if tag == "steady":
            np.testing.assert_allclose(v, gap, atol=1e-12, rtol=0)
            total += 1
        if tag == "cumulants":
            w = directions[int(v)]
            first = contour(g, records, w, .17)
            second = contour(g, records, w, .21)
            np.testing.assert_allclose(first, second, atol=1.e-4, rtol=1e-7)
            for k, (measured, reference) in enumerate(zip(result, second), 1):
                np.testing.assert_allclose(measured, reference, rtol=1.e-9,
                                           atol=2e-15*factorial(k)/.21**k, err_msg=f"cumulant {k}")
            if len(result) != 8:
                raise ValueError("expected all cumulants")
            print("cumulants along", w, result.real)
        else:
            target = np.ravel(exact[tag](v))
            np.testing.assert_allclose(result, target, atol=2e-12, rtol=2e-11, err_msg=f"{tag} {v}")
        total += result.size
    if counts != dict(steady=1, mean=1, shot=1, spectrum=9, correlation=6, gate=6,
                      between=6, sampled=5, cumulants=3):
        raise ValueError("missing current statistics")
    print(f"Checked {total} values including complex cross spectra. Relaxation gap {gap:.8f}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    verify(parser.parse_args().executable.resolve())
