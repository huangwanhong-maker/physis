"""Complex Liouville-space reference for rare events, independent of C++.

SciPy uses column stacking, complex eigendecomposition, contour derivatives
and full matrix exponentials. The C++ executable emits the same examples
from tests/rare_cases.hpp using Hermitian coordinates and stationary currents.
"""

import argparse
from pathlib import Path
import subprocess

import numpy as np
from scipy.linalg import eig, eigvals, expm, solve

DOWN = np.array([[0., 0.], [1., 0.]])
X = DOWN + DOWN.T
Y = 1j*(DOWN - DOWN.T)
Z = np.diag([1., -1.])


def systems():
    yield ("marks", .48*X + .11*Y + .23*Z,
           [np.sqrt(1.2)*DOWN, np.sqrt(.35)*DOWN.T, np.sqrt(.19)*Z],
           [[(.68, [1, .25]), (.18, [-.4, 1])], [(.83, [-1, .3])], [(.2, [0, 1])]],
           [(.13, [.25, 2]), (.07, [-.4, 0])],
           [[-.9, .25], [0, 0], [.4, -.2], [.6, .5]])
    yield ("reservoirs", .5*Z, [np.sqrt(rate)*op for rate, op in zip(
           [.8, 1.3, .2, 1.1], [DOWN.T, DOWN, DOWN.T, DOWN])],
           [[(1, [1])], [(1, [-1])], [], []], [], [[-.6]])
    for coupling in [.2, .1, .05]:
        h = np.array([[0, 1, coupling], [1, 0, 0], [coupling, 0, 0]])
        jump = np.zeros_like(h, dtype=float)
        jump[0, 1] = 2
        yield (f"blink {coupling}", h, [jump], [[(1, [1])]], [],
               [[-.05], [-.02], [0.], [.02], [.05]])


def generator(h, jumps):
    identity = np.eye(len(h))
    effective = h - .5j*sum(op.conj().T @ op for op in jumps)
    ket = -1j*np.kron(identity, effective)
    return ket, [np.kron(op.conj(), op) for op in jumps], 1j*np.kron(effective.conj(), identity)


def derivatives(function, gap, *, real=True):
    # Complex Cauchy integral at a simple pole. Follow the eigenvalue
    # analytically connected to the unbiased value, checking isolation.
    start = eigvals(function(0.))
    base = start[start.real.argmax()]
    radius = min(.012, .03*gap)
    zs = radius * np.exp(2j*np.pi*np.arange(48)/48)
    values = []
    for z in zs:
        poles = sorted(eigvals(function(z)), key=lambda v: abs(v-base))
        if 2*abs(poles[0]-base) >= abs(poles[1]-base):
            raise ValueError("Contour comes too close to a crossing")
        values.append(poles[0]-base)
    first = np.mean(values/zs)
    second = 2*np.mean(values/(zs*zs))
    return (first.real, second.real) if real else (first, second)


def compare(reader, name, h, jumps, reports, dark, fields):
    n = len(h)
    eye = np.eye(n*n)
    count = len(fields[0])
    ket, recycle, bra = generator(h, jumps)
    weights = [(p, np.array(mark), r) for r, marks in zip(recycle, reports)
               for p, mark in marks]
    weights.extend((rate, np.array(mark), eye) for rate, mark in dark)

    def tilt(field):
        result = ket + bra + sum(recycle)
        return result + sum(p*np.expm1(mark @ field)*r for p, mark, r in weights)

    def check(tag, value, atol=2.e-8, rtol=2.e-7):
        np.testing.assert_allclose(reader(tag), np.ravel(value), atol=atol, rtol=rtol, equal_nan=False)

    def matrix(tag, value):
        check(tag, np.column_stack((value.real.ravel(), value.imag.ravel())))

    def operator(vector):
        return vector.reshape((n, n), order="F")

    trends = []
    for u in fields:
        bias = np.asarray(u)
        a = tilt(bias)
        roots, left, right = eig(a, left=True, right=True)
        j = roots.real.argmax()
        theta = roots[j].real
        gap = theta - np.sort(roots.real)[-2]
        r = operator(right[:, j])
        r /= np.trace(r)
        ell = operator(left[:, j])
        ell /= np.trace(ell @ r)
        w, v = np.linalg.eigh(ell)
        root = (v * np.sqrt(w)) @ v.conj().T
        inverse = np.linalg.inv(root)
        first = np.zeros(count)
        second = np.zeros((count, count))
        for i, direction in enumerate(np.eye(count)):
            first[i], second[i, i] = derivatives(lambda z: tilt(bias + z*direction), gap)
            for k in range(i):
                both = direction + np.eye(count)[k]
                _, variance = derivatives(lambda z: tilt(bias + z*both), gap)
                second[i, k] = second[k, i] = .5*(variance - second[i, i] - second[k, k])
        check("growth", [theta, gap, w[-1]/w[0], bias @ first - theta])
        matrix("right", r)
        matrix("left", ell)
        matrix("steady", root @ r @ root)
        eff = h - h[0, 0]*np.eye(n) - .5j*sum(op.conj().T @ op for op in jumps)
        k = root @ eff @ inverse
        matrix("H", .5*(k + k.conj().T))
        for jump, marks in zip(jumps, reports):
            factor = 1 + sum(p*np.expm1(np.dot(mark, bias)) for p, mark in marks)
            matrix("jump", np.sqrt(factor)*root @ jump @ inverse)
        check("gradient", first)
        check("curvature", second, atol=3.e-7, rtol=3.e-6)
        terminal = operator(expm(a*2.3)[:, 0])
        check("window", [np.log(np.trace(terminal).real)])
        matrix("state", terminal/np.trace(terminal))
        trends.append((gap, first[0], second[0, 0]))
    if name.startswith("blink"):
        print(f"{name}  gap {trends[2][0]:.6g}  curvature {trends[2][2]:.6g}  "
              f"mean at ±0.05 {trends[0][1]:.6g}, {trends[-1][1]:.6g}")

    # Ordinary current as a function of independent log jump rates.
    tr = np.eye(n).ravel()
    p0 = np.outer(tr, tr)
    isolated = np.linalg.eigvals(ket + bra + sum(recycle))
    gap = -np.sort(isolated.real)[-2]
    means = np.array([sum((p*np.array(mark) for p, mark in marks), np.zeros(count))
                      for marks in reports] + [mark for _, mark in dark])

    def rates(controls):
        changed = [op*np.exp(.5*z) for op, z in zip(jumps, controls)]
        pre, events, post = generator(h, changed)
        state = solve(pre + sum(events) + post + p0, tr)
        backgrounds = [r*np.exp(z) for (r, _), z in zip(dark, controls[len(jumps):])]
        return np.array([(tr @ r @ state).real for r in events] + backgrounds)

    activity = rates(np.zeros(len(means)))
    jac = []
    for axis in np.eye(len(means)):
        d = 2.e-4*axis
        col = (rates(-2*d) - 8*rates(-d) + 8*rates(d) - rates(2*d))/(12*2.e-4)
        jac.append(means.T @ col)
    jac = np.array(jac).T

    # Opposite log speed changes of the ket and bra. Minus the
    # curvature at zero gives the joint system-output Fisher rate.
    def speed(z):
        return (np.exp(z)*ket + np.exp(-z)*bra + sum(recycle)
                + sum(r for r, _ in dark)*(1-np.cosh(z))*eye)

    _, curvature = derivatives(speed, gap)
    check("activity", [activity.sum(), -curvature], atol=2.e-6)
    check("rates", activity)
    check("response", jac)
    check("floor", (jac / activity) @ jac.T)

    # Two independent models on the bra and ket side. Continue the
    # coefficients analytically in complex z, including adjoint terms.
    # The mixed derivative probes the complex Markov covariance without
    # using the C++ adjoint Poisson equation or gauge projection.
    perturb = np.zeros_like(h, dtype=complex)
    perturb[0, 1], perturb[1, 0] = .1+.3j, .1-.3j
    directions = [
        (h, [.5*op for op in jumps], 1.),
        (perturb, [(.17+.26j)*op.T.conj()-.15*op for op in jumps], -.2),
        (np.zeros_like(h), [1j*op for op in jumps], 0.)
    ]

    def model(u, index):
        k, corrections, log_dark = directions[index]
        changed = [op+u*c for op, c in zip(jumps, corrections)]
        adj = [op.T.conj()+u*c.T.conj() for op, c in zip(jumps, corrections)]
        loss = sum(a @ b for a, b in zip(adj, changed))
        return h + u*k, changed, adj, loss, u*log_dark

    def overlap(u, a, v, b):
        right, _, adj, loss_a, x = model(u, a)
        left, ops, _, loss_b, y = model(v, b)
        identity = np.eye(n)
        return (np.kron(identity, -1j*left-.5*loss_b) +
                np.kron((1j*right-.5*loss_a).T, identity) +
                sum(np.kron(ad.T, op) for ad, op in zip(adj, ops)) +
                sum(r for r, _ in dark)*eye*(np.exp(.5*(x+y))-.5*(np.exp(x)+np.exp(y))))

    def means_at(index, step):
        new_h, new_j, _, _, beta = model(step, index)
        begin, events, end = generator(new_h, new_j)
        state = solve(begin + end + sum(events) + p0, tr)
        flux = [(tr @ event @ state).real for event in events]+[r*np.exp(beta) for r, _ in dark]
        return means.T @ flux

    gradient = []
    fisher = np.zeros((3, 3), dtype=complex)
    for a in range(3):
        step = min(1.e-4, gap*1.e-3)
        grad = (means_at(a, -2*step) - 8*means_at(a, -step) +
                8*means_at(a, step) - means_at(a, 2*step))/(12*step)
        gradient.append(grad)
        for b in range(3):
            # (d_u + d_v)^2 - (d_u - d_v)^2 = 4 d_u d_v.
            plus = derivatives(lambda z: overlap(z, a, z, b), gap, real=False)[1]
            minus = derivatives(lambda z: overlap(z, a, -z, b), gap, real=False)[1]
            fisher[a, b] = plus - minus
    gradient = np.array(gradient).T
    np.testing.assert_allclose(fisher, fisher.T.conj(), atol=3.e-7)
    check("gradient_controls", gradient)
    check("quantum", fisher.real, atol=3.e-7)
    check("imaginary", fisher.imag, atol=3.e-7)
    check("optimized", gradient @ np.linalg.pinv(fisher.real, rcond=1.e-9) @ gradient.T,
          atol=1.e-6, rtol=1.e-6)
    covariance = np.zeros((count, count))
    for a, direction in enumerate(np.eye(count)):
        covariance[a, a] = derivatives(lambda z: tilt(z*direction), gap)[1]
        for b in range(a):
            _, var = derivatives(lambda z: tilt(z*(direction+np.eye(count)[b])), gap)
            covariance[a, b] = covariance[b, a] = .5*(var-covariance[a, a]-covariance[b, b])
    check("from_means", gradient.T @ np.linalg.pinv(covariance) @ gradient,
          atol=1.e-6, rtol=1.e-6)


def tail(binary):
    # Count sectors zero through five and one absorbing >=6 sector. This
    # computes the tail directly without subtracting two values near one.
    ket, (event,), bra = generator(.5*X, [DOWN])
    g = np.kron(np.eye(7), ket + bra) + np.kron(np.diag(np.ones(6), -1), event)
    g[-4:, -4:] += event
    final = expm(4*g)[:, 3]
    exact = (final[-4]+final[-1]).real
    row = subprocess.check_output([binary, "--tail"], text=True).split()
    if row[0] != "tail":
        raise ValueError("Missing tail result")
    n, hits, log_p, rse, effective, global_ess, log_z = map(float, row[1:])
    sampled = np.exp(log_p)
    if abs(sampled - exact) > 6*rse*sampled or effective < 300 or n != 4096:
        raise ValueError("Importance sampling check failed")
    print(f"P(N >= 6)  exact {exact:.9g}  estimate {sampled:.9g}  "
          f"estimated SE {rse*sampled:.3g}  hits {hits:.0f}/{n:.0f}")
    print(f"Effective paths for the event {effective:.2f}, overall {global_ess:.2f}, "
          f"mean weight {np.exp(log_z):.4f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    args = parser.parse_args()
    binary = args.binary.resolve()
    lines = iter(subprocess.check_output([binary, "--reference"], text=True).splitlines())

    def reader(label):
        prefix, *values = next(lines).split()
        if prefix != label:
            raise ValueError(f"Expected {label}, got {prefix}")
        return np.array(values, float)

    for case in systems():
        compare(reader, *case)
    if next(lines, None) is not None:
        raise ValueError("Unexpected lines")
    print("Checked 20 tilted models, 5 response Jacobians and 5 complex information matrices.")
    tail(binary)


if __name__ == "__main__":
    main()
