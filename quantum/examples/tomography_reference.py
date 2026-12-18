"""Reanalyse Giarmatzi et al.'s public shot counts with Physis and CVXPY.

The reference uses independent Pauli testers and explicit partial traces.
The original inputs and reference estimates are fetched only on request.
"""

import argparse
import hashlib
from io import BytesIO
import itertools
import json
from pathlib import Path
import subprocess

import numpy as np

BASE = ("https://raw.githubusercontent.com/Christina-Giar/NMN-tomo/"
        "154235f8bbf5e70eb71c325370a67b1894490452/")
RUNS = {
    "uq": ("NMN_lab_rslts.json", "97,97", 9216,
           "b52afa57cced174839059e6438e17dc49ead33ae6687c44f58f6f2c664dcdc43"),
    "ibm": ("NMN_tomog_rerun.json", "21.333,21.333", 8000,
            "450db9360fbd162fd12e5be13655e45e1d19f29049f96c9fdb2ab6616b00c657"),
}


def checked_file(name, digest, cache, fetch):
    path = cache / Path(name).name
    if path.is_file():
        payload = path.read_bytes()
    elif fetch:
        payload = subprocess.check_output([
            "curl", "--fail", "--silent", "--show-error", "--location",
            "--proto", "=https", "--max-time", "90", "--retry", "2", BASE + name,
        ])
    else:
        raise FileNotFoundError(f"{path} absent, use --fetch to download")
    if hashlib.sha256(payload).hexdigest() != digest:
        raise ValueError(f"digest mismatch for {path}")
    if not path.exists():
        cache.mkdir(parents=True, exist_ok=True)
        path.write_bytes(payload)
    return payload


def archive(device, cache, fetch):
    name, key, n, digest = RUNS[device]
    return json.loads(checked_file(name, digest, cache, fetch))[key], n


def published(projection, device, cache, fetch):
    from scipy.io import loadmat

    digest = "b218569927447b06fe3357859f5b31dc2214d74fd34af6400b46e02c5a35c981"
    raw = checked_file("Ws/Wphys_all.mat", digest, cache, fetch)
    key = "Wph_uq_9797" if device == "uq" else "Wph_ibm_2121"
    stored = loadmat(BytesIO(raw), variable_names=[key])[key] / 4
    error = np.linalg.norm(projection - stored)
    print(f"distance to archived projection {error:.6g}")
    if not error < 5e-5:
        raise ValueError("disagrees with the authors' Frobenius projection")


def settings(raw, n):
    # Reunite the two outcomes associated with the same intermediate pulse.
    # After outcome 1 the prepared state is the antipode. The archive keys
    # identify the *actual* preparation, as in the authors' exp2probs().
    angles = itertools.product("xyz", "pm", "xyz", "xyz", "xyz", "pm")
    for i, s, j, k, m, t in angles:
        plus = raw[",".join((i + s, j, k + t, m))]
        minus = raw[",".join((i + s, j, k + ("m" if t == "p" else "p"), m))]
        counts = [plus["00"], plus["01"], minus["10"], minus["11"]]
        if sum(counts) != n:
            raise ValueError("branch regrouping failed")
        yield (i, s, j, k, m, t), counts


def physis(binary, rows):
    text = "\n".join(" ".join(map(str, c)) for _, c in rows) + "\n"
    result = subprocess.run([str(binary.resolve())], input=text, text=True,
                            stdout=subprocess.PIPE, check=True)
    report = {}
    matrices = {k: [] for k in ("matrix", "projection", "trained", "trained_product")}
    for line in result.stdout.splitlines():
        key, *values = line.split()
        if key in matrices:
            matrices[key].append(complex(*map(float, values)))
        else:
            report[key] = float(values[0])
            print(f"{key} {report[key]:.10g}")
    if report["rank"] != 204 or report["parameters"] != 204 or report["gap"] > 1e-7:
        raise ValueError("failed tomography diagnostics")
    return {k: np.reshape(arr, (16, 16)) for k, arr in matrices.items()}, report


def break_diagnostic(raw, report):
    def lower(row):
        a = row["00"] + row["01"]
        b = row["10"] + row["11"]
        diff = row["00"] / a - row["10"] / b
        radius = np.sqrt(.5 * (1/a + 1/b) * np.log(40 * len(raw)))
        return max(0., abs(diff) - radius)

    winner = max(raw, key=lambda k: lower(raw[k]))
    print(f"largest conditional lower bound at {winner} with counts {raw[winner]}")
    np.testing.assert_allclose(lower(raw[winner]), report["max_break_lower"], atol=1e-10)


def design(rows):
    sigma = dict(x=np.array([[0, 1], [1, 0]]),
                 y=np.array([[0, -1j], [1j, 0]]),
                 z=np.diag([1, -1]))
    identity = np.eye(2)
    tester, data = [], []
    for (i, s, j, k, m, t), counts in rows:
        for a, b in itertools.product((1, -1), repeat=2):
            left = np.kron(identity + (1 if s == "p" else -1) * sigma[i].T,
                           identity + a * sigma[j])
            right = np.kron(identity + a * (1 if t == "p" else -1) * sigma[k].T,
                            identity + b * sigma[m])
            tester.append(np.kron(left, right).conj().ravel() / 4)
        data.extend(counts)
    return np.array(tester), np.array(data)


def benchmark(matrices, report, rows, solve):
    x = matrices["matrix"]
    a, counts = design(rows)
    prob = np.real(a @ x.ravel())
    np.testing.assert_allclose(prob.reshape(-1, 4).sum(1), 1., atol=1e-10, rtol=0)
    np.testing.assert_allclose(x, x.conj().T, atol=1e-10, rtol=0)
    if np.linalg.eigvalsh(x)[0] < -1e-10:
        raise ValueError("positivity failed")
    marginal = np.trace(x.reshape(4, 2, 2, 4, 2, 2), axis1=2, axis2=5).reshape(8, 8)
    first = np.trace(marginal.reshape(4, 2, 4, 2), axis1=1, axis2=3)
    np.testing.assert_allclose(marginal, np.kron(first, np.eye(2)/2), atol=1e-10, rtol=0)
    np.testing.assert_allclose(np.trace(first.reshape(2, 2, 2, 2), axis1=1, axis2=3),
                               np.eye(2)/2, atol=1e-10, rtol=0)
    freq = counts.reshape(-1, 4)
    freq = (freq / freq.sum(1, keepdims=True)).ravel()
    use = counts > 0
    deviance = 2 * counts[use] @ np.log(freq[use] / prob[use])
    np.testing.assert_allclose(deviance, report["deviance"], rtol=1e-10)
    # Hold out paired pulse signs together, every fifth pair from zero.
    held = (np.arange(len(counts)) // 8) % 5 == 0
    for key, metric in (("trained", "test_deviance"), ("trained_product", "test_product_deviance")):
        obs = held & use
        predicted = np.real(a[obs] @ matrices[key].ravel())
        score = 2 * counts[obs] @ np.log(freq[obs] / predicted)
        np.testing.assert_allclose(score, report[metric], rtol=1e-10)

    # Independent unweighted linear estimator. Every setting has the same
    # shot count and all outcome probabilities at I/16 equal 1/4. The
    # allowed Pauli strings end in a traceless output or in an idle pair.
    unit = np.eye(2)
    basis = [unit, np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]),
             np.diag([1, -1])]
    directions = np.array([
        np.kron(np.kron(basis[i], basis[j]), np.kron(basis[k], basis[m])).ravel()
        for i, j, k, m in itertools.product(range(4), repeat=4)
        if m or (j and not k)
    ])
    reset = np.diag([1, 0])
    h = 4 * np.kron(np.kron(basis[3], unit), np.kron(reset, reset))
    response = np.real(a @ directions.T)
    target = np.real(directions @ h.ravel())
    weights, _, rank, _ = np.linalg.lstsq(response.T, target, rcond=None)
    if rank != 204:
        raise ValueError("independent rank check failed")
    span = np.ptp(weights.reshape(-1, 4), axis=1)
    radius = np.linalg.norm(span) * np.sqrt(np.log(40) / (2 * sum(rows[0][1])))
    np.testing.assert_allclose(weights @ (freq - .25), report["z_memory"], atol=1e-10)
    np.testing.assert_allclose(radius, report["z_radius"], atol=1e-10)
    if not solve:
        return

    # Independent conic optimization. No recursive projectors or eigenspace
    # retractions, no initialization from the C++ estimate.
    import cvxpy as cp
    state = cp.Variable((16, 16), hermitian=True)
    prefix = cp.Variable((4, 4), hermitian=True)
    constraints = [
        state >> 0,
        cp.partial_trace(state, [8, 2], axis=1) == cp.kron(prefix, np.eye(2)/2),
        cp.partial_trace(prefix, [2, 2], axis=1) == np.eye(2)/2,
    ]
    prediction = cp.real(a[use] @ cp.vec(state, order="C"))
    objective = -(counts[use] / counts.sum()) @ cp.log(prediction)
    problem = cp.Problem(cp.Minimize(objective), constraints)
    problem.solve(solver="CLARABEL", tol_gap_abs=2e-8, tol_gap_rel=2e-8, tol_feas=1e-9)
    if problem.status != cp.OPTIMAL:
        raise RuntimeError(f"solver status {problem.status}")
    per_shot = -counts[use] @ np.log(prob[use]) / counts.sum()
    difference = abs(per_shot - problem.value)
    distance = np.linalg.norm(state.value - x)
    print(f"objective difference per shot {difference:.6g}")
    print(f"Frobenius distance {distance:.6g}")
    if difference > 1e-7 or distance > 5e-5:
        raise ValueError("independent estimate disagrees")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--device", choices=RUNS, default="uq")
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--solve", action="store_true", help="also solve independently in CVXPY")
    args = parser.parse_args()
    raw, n = archive(args.device, args.cache, args.fetch)
    rows = list(settings(raw, n))
    matrices, report = physis(args.binary, rows)
    break_diagnostic(raw, report)
    if args.solve:
        published(matrices["projection"], args.device, args.cache, args.fetch)
    benchmark(matrices, report, rows, args.solve)


if __name__ == "__main__":
    main()
