"""QuTiP three-qubit propagation and an independent block SDP for the example."""

from argparse import ArgumentParser
from subprocess import check_output

import cvxpy as cp
import numpy as np
import qutip as qt
from scipy.optimize import brentq
from scipy.special import rel_entr


def matrix(v, n=4):
    return (v[::2] + 1j * v[1::2]).reshape(n, n)


def simulate(state, times):
    # Reference, system, environment. The C++ model propagates only the
    # last two factors and infers a map from four separate preparations.
    identity, x, y, z = qt.qeye(2), qt.sigmax(), qt.sigmay(), qt.sigmaz()

    def op(a, b):
        return qt.tensor(identity, a, b)

    h = 0.5 * (op(x, x) + op(y, y)) + 0.11 * op(z, identity) + 0.18 * op(identity, x) + 0.07 * op(y, z)
    jumps = [np.sqrt(0.14) * op(identity, qt.destroy(2)), np.sqrt(0.015) * op(z, identity)]
    env = qt.Qobj(np.diag([0.92, 0.08]))
    initial = qt.tensor(qt.Qobj(state, dims=[[2, 2], [2, 2]]), env)
    result = qt.mesolve(
        h,
        initial,
        times,
        jumps,
        options={"method": "vern9", "normalize_output": False, "atol": 1.0e-13, "rtol": 1.0e-12},
    )
    return [s.ptrace([0, 1]).full() for s in result.states]


def sdp(a, b, direction=0):
    # Unnormalized Choi matrices. Apply the earlier channel on the
    # reference leg by its transposed Kraus matrices. Use Watrous's
    # two-cover block program, including both partial trace objectives.
    vals, vecs = np.linalg.eigh(2 * a)
    j = cp.Variable((4, 4), hermitian=True)
    u = cp.Variable((4, 4), hermitian=True)
    v = cp.Variable((4, 4), hermitian=True)
    s, t = cp.Variable(), cp.Variable()
    identity = np.eye(2)
    links = [np.kron(col.reshape(2, 2), identity) for col in vecs.T]
    error = 2 * b - sum(max(0.0, w) * (r @ j @ r.conj().T) for w, r in zip(vals, links))

    def trace_out(m):
        return m[::2, ::2] + m[1::2, 1::2]

    constraints = [
        j >> 0,
        trace_out(j) == identity,
        cp.bmat([[u, error], [error.H, v]]) >> 0,
        s * identity - trace_out(u) >> 0,
        t * identity - trace_out(v) >> 0,
    ]
    objective = (s + t) / 4
    if direction:
        constraints.append(objective <= 0.57)
        objective = direction * cp.real(j[0, 0])
    problem = cp.Problem(cp.Minimize(objective), constraints)
    value = problem.solve(solver="SCS", eps=2.0e-9, max_iters=300000)
    if problem.status != "optimal":
        raise RuntimeError(problem.status)
    return value


def tomography(hits):
    # Direct Pauli transfer matrix regression. Treat each measured
    # component as a signed sample mean. The 18 settings have equal size.
    axes = [p.full() for p in (qt.sigmax(), qt.sigmay(), qt.sigmaz())]
    inputs = [np.eye(2), *axes]
    rows = []
    for x in axes:
        for sign in (1, -1):
            state = (np.eye(2) + sign * x) / 2
            for y in axes:
                tester = 2 * np.kron(state.T, y)
                rows.append([np.vdot(tester, np.kron(i, j) / 2).real for i in inputs for j in axes])
    pinv = np.linalg.pinv(rows)
    coeff = pinv @ (2 * hits / 20000 - 1)
    raw = np.eye(4) / 4 + sum(c * np.kron(inputs[k // 3], axes[k % 3]) / 2 for k, c in enumerate(coeff))
    radius = np.sqrt(0.5 * np.log(2 * 2 * 12 / 0.025) / 20000) * 2 * np.linalg.norm(pinv)
    return raw, radius


def check_interval(lo, hi, value):
    if lo > value + 2.0e-7 or hi < value - 2.0e-7 or hi - lo > 2.1e-7:
        raise AssertionError((lo, hi, value))
    return abs(value - 0.5 * (lo + hi))


def ceiling(early, initial, effect, majorant, relay):
    # Apply the first map to the actual prepared reference-system state.
    # Optimize a fresh unnormalized relay Choi matrix on that state.
    tensor = (2, 2, 2, 2)
    after = np.einsum("ikjl,krls->irjs", initial.reshape(tensor), 2 * early.reshape(tensor))
    score = np.einsum("ikjl,irjs->krls", after.conj(), effect.reshape(tensor)).reshape(4, 4)
    j = cp.Variable((4, 4), hermitian=True)
    problem = cp.Problem(
        cp.Maximize(cp.real(cp.trace(score @ j))), [j >> 0, j[::2, ::2] + j[1::2, 1::2] == np.eye(2)]
    )
    value = problem.solve(solver="SCS", eps=2.0e-9, max_iters=300000)
    if problem.status != "optimal":
        raise RuntimeError(problem.status)
    cap = np.trace(majorant).real
    if (
        value > cap + 2.0e-8
        or np.linalg.eigvalsh(np.kron(majorant, np.eye(2)) - score).min() < -2.0e-10
    ):
        raise AssertionError((value, cap))
    if np.linalg.eigvalsh(relay).min() < -2.0e-10 or np.vdot(score, 2 * relay).real > value + 2.0e-8:
        raise AssertionError("invalid comparison relay")
    np.testing.assert_allclose(relay[::2, ::2] + relay[1::2, 1::2], np.eye(2) / 2, atol=1.0e-10)
    return value, cap


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("example")
    args = parser.parse_args()
    output = check_output([args.example, "--all"], text=True)
    records = {}
    for line in output.splitlines():
        name, *fields = line.split()
        records.setdefault(name, []).append(np.asarray(fields, float))
    times = [0.0, 0.77, 1.5, 2.35, 3.08]
    np.testing.assert_allclose([x[0] for x in records["state"]], times)
    bell = np.array([1, 0, 0, 1]) / np.sqrt(2)
    states = simulate(np.outer(bell, bell), times)
    deviation = max(np.linalg.norm(matrix(v[1:]) - s) for s, v in zip(states, records["state"]))
    if deviation > 1.0e-10:
        raise AssertionError(deviation)
    distances = []
    for i, j, lo, hi, ok in records["window"]:
        if not ok:
            raise AssertionError("unfinished solve")
        distances.append(check_interval(lo, hi, sdp(states[int(i)], states[int(j)])))
    if len(distances) != 10:
        raise AssertionError(len(distances))
    lo_min, hi_min, lo_max, hi_max = records["range"][0]
    left = sdp(states[2], states[4], 1)
    right = -sdp(states[2], states[4], -1)
    if not (lo_min - 2.0e-7 <= left <= hi_min + 2.0e-7 and lo_max - 2.0e-7 <= right <= hi_max + 2.0e-7):
        raise AssertionError((left, right))

    def pauli(p):
        ops = [qt.qeye(2), qt.sigmax(), qt.sigmay()]
        kets = [np.kron(np.eye(2), op.full()) @ bell for op in ops]
        return sum(w * np.outer(v, v.conj()) for w, v in zip([1 - 2 * p, p, p], kets))

    distances.append(check_interval(*records["pauli"][0][1:], sdp(pauli(0.12), pauli(0.20))))
    fitted = []
    for obs, raw, fit, estimate in zip(
        records["hits"], records["raw"], records["fit"], records["estimate"]
    ):
        v, r = tomography(obs[1:])
        np.testing.assert_allclose(matrix(raw[1:]), v, atol=1.0e-12)
        np.testing.assert_allclose(estimate[2], r, atol=1.0e-12)
        # For this seed and shot budget both unprojected estimates are physical.
        fitted.append(matrix(fit[1:]))
        np.testing.assert_allclose(fitted[-1], v, atol=1.0e-10)
    distances.append(check_interval(*records["fitted"][0][:2], sdp(*fitted)))
    # Independent physical implementation of the binary witness.
    initial = matrix(records["preparation"][0])
    effect = matrix(records["readout"][0])
    out = simulate(initial, [0.0, times[4]])[-1]
    probability = np.trace(effect @ out).real
    k, n, p, low, cap, lower = records["heldout"][0]
    maximum, bound = ceiling(
        fitted[0], initial, effect, matrix(records["majorant"][0], 2), matrix(records["relay"][0])
    )
    np.testing.assert_allclose(bound + records["estimate"][0][1], cap, atol=1.0e-11, rtol=0)
    np.testing.assert_allclose(probability, p, atol=1.0e-10, rtol=0)
    freq = k / n

    def tail(q):
        return n * (rel_entr(freq, q) + rel_entr(1 - freq, 1 - q)) + np.log(0.025)

    np.testing.assert_allclose(brentq(tail, 0.5 * freq, freq), low, atol=1.0e-11, rtol=0)
    np.testing.assert_allclose(lower, max(0.0, low - cap))
    print(f"QuTiP maximum channel Frobenius error {deviation:.3g}")
    print(f"{len(distances)} block SDPs, maximum midpoint difference {max(distances):.3g}")
    print(f"two constrained block SDPs, prediction range [{left:.9f}, {right:.9f}]")
    print(f"optimal fitted relay success {maximum:.10f}, dual bound {bound:.10f}")
    print(f"holdout probability {probability:.10f} and lower bound {lower:.10f}")


if __name__ == "__main__":
    main()
