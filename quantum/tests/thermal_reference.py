"""Independent finite thermal benchmarks with QuTiP and SciPy."""

from argparse import ArgumentParser
import subprocess
import numpy as np
import qutip as qt
from scipy.linalg import eig, eigvals, eigh, logm


def variance(tilted):
    """Differentiate the leading eigenvalue on the imaginary axis."""

    def rate(angle):
        return np.max(eigvals(tilted(1j * angle)).real)

    h = 0.004
    return (2 * rate(2 * h) - 32 * rate(h) + 30 * rate(0.0)) / (12 * h * h)


def vee(delta, resolved, alpha=-0.5, left=4.0, right=3.99):
    """Gerry and Segal, Eqs. 35, 38 and 40-41. Explicit V-system collapse operators."""
    base = qt.basis(3, 0)
    e1, e2 = qt.basis(3, 1), qt.basis(3, 2)
    h = (1.0 - delta) * e1.proj() + e2.proj()
    falls = [base * e1.dag(), base * e2.dag()]
    jumps = []
    hot = []
    for i, (temperature, ratio) in enumerate([(left, 1.0), (right, alpha)]):
        lines = [(1.0, falls[0] + ratio * falls[1])]
        if resolved and delta > 0:
            lines = [(1.0 - delta, falls[0]), (1.0, ratio * falls[1])]
        for omega, op in lines:
            nbar = 1.0 / np.expm1(omega / temperature)
            down = np.sqrt(0.01 * omega * (nbar + 1)) * op
            up = np.sqrt(0.01 * omega * nbar) * op.dag()
            jumps.extend([down, up])
            if i == 0:
                hot.extend([(-omega, down), (omega, up)])

    steady = qt.steadystate(h, jumps)
    current = sum(heat * qt.expect(op.dag() * op, steady) for heat, op in hot)
    base = qt.liouvillian(h, jumps).full()

    def tilted(z):
        return base + sum(np.expm1(z * heat) * qt.sprepost(op, op.dag()).full() for heat, op in hot)

    return [current, steady[1, 2].real, steady[1, 2].imag, variance(tilted)]


def canonical(h, t):
    matrix = (-h / t).expm()
    z = matrix.tr().real
    rho = matrix / z
    u = qt.expect(h, rho)
    f = -t * np.log(z)
    cp = (qt.expect(h * h, rho) - u**2) / t**2
    return rho, np.array([f, u, (u - f) / t, cp])


def coordinate(n, verbose=False):
    """Full matrix exponential for equilibrium, direct Pauli eigenproblem for transport."""
    x, z = qt.sigmax(), qt.sigmaz()
    a = qt.destroy(n)
    bath = 1.6 * a.dag() * a
    left = qt.tensor(x, qt.qeye(n))
    right = qt.tensor(qt.qeye(2), a + a.dag())
    total = (
        qt.tensor(0.58 * z + 0.28 * x, qt.qeye(n)) + qt.tensor(qt.qeye(2), bath) + 0.92 * left * right
    )
    rho, combined = canonical(total, 0.73)
    properties = combined - canonical(bath, 0.73)[1]
    reduced = rho.ptrace(0)
    tail = rho.ptrace(1)[-1, -1].real

    # Independent qubit formula using a finite difference of Bloch coordinates.
    def bloch(state):
        return np.array(qt.expect([x, qt.sigmay(), z], state))

    def shifted(k):
        return bloch(canonical(total, 0.73 + k * step)[0].ptrace(0))

    step = 0.0005
    r = bloch(reduced)
    dr = (shifted(-2) - 8 * shifted(-1) + 8 * shifted(1) - shifted(2)) / (12 * step)
    local = dr @ dr + (r @ dr) ** 2 / (1.0 - r @ r)
    spin_z = dr[2] ** 2 / (1.0 - r[2] ** 2)
    if verbose:
        print("F*, U*, S*, C*", properties)
        print("Reduced state", reduced.full().real)
        print("H*", np.real(properties[0] * np.eye(2) - 0.73 * logm(reduced.full())))
        print(
            "S_vN, mutual information",
            qt.entropy_vn(reduced),
            qt.entropy_vn(reduced) + qt.entropy_vn(rho.ptrace(1)) - combined[2],
        )

    # Work in units of the common rate constant. Every nonzero
    # transition contributes with its actual signed energy.
    energy, vectors = eigh(total.full())
    change = energy[:, None] - energy[None, :]
    rates = []
    for t, op in [(1.1, left), (0.55, right)]:
        w = vectors.conj().T @ op.full() @ vectors
        mask = ~np.eye(len(energy), dtype=bool)
        rate = np.zeros_like(change)
        rate[mask] = np.abs(w[mask]) ** 2 * change[mask] / np.expm1(change[mask] / t)
        rates.append(rate)
    generator = sum(rates)
    generator -= np.diag(generator.sum(axis=0))
    values, states = eig(generator)
    p = states[:, np.argmin(abs(values))].real
    p /= sum(p)
    current = np.sum(rates[0] * change * p[None, :])
    noise = variance(lambda z: generator + np.expm1(z * change) * rates[0])
    return [
        properties[0],
        properties[1],
        properties[3],
        reduced[0, 1].real,
        tail,
        combined[3] / 0.73**2,
        local,
        spin_z,
        current,
        noise,
    ]


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--example")
    args = parser.parse_args()
    np.set_printoptions(precision=14)
    cases = {}
    for d in [0.0, 0.003, 0.03, 0.3]:
        for kind in ["clustered", "resolved"]:
            cases[kind, d] = vee(d, kind == "resolved")
    for levels in [4, 6, 8, 12, 16, 24, 32]:
        cases["coordinate", levels] = coordinate(levels, levels == 16)
    for k, v in cases.items():
        print(k, np.array(v))
    if args.example:
        observed = {}
        for line in subprocess.check_output([args.example], text=True).splitlines():
            if line.startswith("#"):
                continue
            kind, index, *fields = line.split()
            observed[kind, float(index)] = np.array(fields, dtype=float)
        if observed.keys() != cases.keys():
            raise ValueError("unexpected example output")
        for key, expected in cases.items():
            np.testing.assert_allclose(observed[key][:-1], expected[:-1], rtol=2.0e-10, atol=1.0e-12)
            np.testing.assert_allclose(observed[key][-1], expected[-1], rtol=1.0e-8, atol=1.0e-9)
        print("All reference cases agree.")
