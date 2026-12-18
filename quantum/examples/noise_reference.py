"""Validate a diamond spin example against a separate finite-pulse integral and SciPy fit.

Experimental traces credited to Martina et al. (2023), DOI 10.1088/2632-2153/acd2a6.
See ../noise.md for units and assumptions. Only --fetch enables network access.
"""

import argparse
from hashlib import sha256
import io
from pathlib import Path
import subprocess

import numpy as np
from scipy.optimize import least_squares
from scipy.special import roots_legendre

BASE = ("https://raw.githubusercontent.com/trianam/noiseSpectroscopyNV/"
        "8fd086ca9b08ca7142ac441cb7c95999e58b3bee/experimentalData/experimental_data_2021/")
DIGESTS = {
    1: "6413de13e207bf98e86f470209d0ccdf1961f71bf8e78d62813b2a1d8057282f",
    8: "5a8fa2da6c868aefae6f2aed1b513f9bb05f6d75b46a883013ca0d5a170f1075",
    16: "6dbbf9771656e05c453eb70f5c091e78988fdbea6835c4c9e4292a43386bd303",
    24: "4b76935483bacb8c2bfc263bd38165a799313bacb4e6f90dd3bae27fd4920a1f",
    32: "5663986f4b73dc8a4f7df2a727ae1f3fffb0a33e766a06da76a153c217553403",
    40: "6406784e155360d97aa1bbfeb7f1ba85af4150f54ea8e723a65097dba5eaf41d",
    48: "0813f7bf9a24c4c3fd95c9e21ab8199ab582d222cc8f6bed51906afe57edb485",
}


def measurements(cache, fetch):
    rows = []
    for n, digest in DIGESTS.items():
        name = f"ndata_t1-1.65-1.83--2.75-3.05us_N{n}.dat"
        path = cache / name
        if path.is_file():
            raw = path.read_bytes()
        elif fetch:
            raw = subprocess.check_output([
                "curl", "--fail", "--silent", "--show-error", "--location", "--max-time",
                "45", "--retry", "2", "--proto", "=https", BASE + name])
        else:
            raise FileNotFoundError(f"Missing {path}. Use --fetch to download the seven traces.")
        if sha256(raw).hexdigest() != digest:
            raise ValueError(f"Digest mismatch for {name}")
        if not path.is_file():
            cache.mkdir(parents=True, exist_ok=True)
            path.write_bytes(raw)
        values = np.loadtxt(io.BytesIO(raw))
        if values.shape != (3, 50):
            raise ValueError(f"Unexpected 3-by-50 trace in {name}")
        rows.extend((n, t, y, s) for t, y, s in values.T.tolist())
    return np.array(rows)


def design(n, t1):
    """Evaluate the endpoint and jump formula at 48 Gauss nodes per band."""
    total = 2*n*t1
    columns = [total/2]
    nodes, weights = roots_legendre(48)
    j = np.arange(1, n.max() + 1)
    jumps = 2*(-1.)**(j - 1)*(j <= n[:, None])
    flip_times = (2*j - 1)*t1[:, None]
    for k in range(8):
        low = (412 + k*5)/1000
        w = 2*np.pi*(low + .0025*(nodes + 1))
        boundaries = ((-1.)**n)[:, None]*np.exp(1j*total[:, None]*w) - 1
        pulses = np.sum(jumps[:, :, None]*np.exp(1j*flip_times[:, :, None]*w), axis=1)
        y = (boundaries + pulses)/(1j*w)
        columns.append(.0025*(np.abs(y)**2 @ weights))
    return np.column_stack(columns)


def check_resolution(n, t1, y_hat, sigma, jac, powers, reported):
    """Independent minimum-norm solve in whitened coordinates via an SVD."""
    target = np.zeros(9)
    target[4:6] = .01
    weights = np.linalg.lstsq(jac.T, target, rcond=None)[0]
    j = np.arange(1, n.max() + 1)
    jumps = 2*(-1.)**(j - 1)*(j <= n[:, None])
    expected = [target @ powers, np.linalg.norm(weights)]
    for f in (.432, .144, .0864):
        w = 2*np.pi*f
        pulse_sum = np.sum(jumps*np.exp(1j*w*(2*j - 1)*t1[:, None]), axis=1)
        v = (((-1.)**n)*np.exp(2j*w*n*t1) - 1 + pulse_sum)/(1j*w)
        expected.append(-weights @ (y_hat/sigma * .5*abs(v)**2))
    np.testing.assert_allclose(reported, expected, rtol=1e-6, atol=1e-8)
    print("       excess variance, local bound, three line responses", np.round(reported, 7))


def compare(executable, rows):
    n, t, y, sigma = rows.T
    n = n.astype(int)
    stream = io.StringIO()
    np.savetxt(stream, rows, fmt=["%d", "%.17g", "%.17g", "%.17g"])
    result = subprocess.check_output([str(executable.resolve()), "--nv"],
                                     input=stream.getvalue(), text=True)
    summary = {}
    curves = {}
    resolution = {}
    for line in result.splitlines():
        kind, name, *rest = line.split()
        if kind == "prediction":
            curves.setdefault(name, []).append(np.array(rest, float))
        elif kind == "resolution":
            resolution[name] = np.array(rest, float)
        elif kind == "summary":
            summary[name] = np.array(rest, float)
        else:
            raise ValueError(f"Invalid output row {line}")
    K = design(n, t)
    fitted = n <= 32
    print(f"{fitted.sum()} training rows and {(~fitted).sum()} held out")
    for name, scale in [("floor", 0), ("bands", 0), ("smooth", 2)]:
        A = K[:, :1] if name == "floor" else K
        cpp = np.array(curves[name])
        np.testing.assert_allclose(cpp[:, :2], rows[:, :2], rtol=1e-14)
        np.testing.assert_allclose(cpp[:, 3:], A, rtol=1e-11, atol=1e-12)

        def residual(x):
            return np.r_[((np.exp(-A @ x) - y)/sigma)[fitted], scale*np.diff(x[1:])]

        # Independent bounded trust-region fit with a nonzero start and numerical Jacobian.
        sol = least_squares(residual, np.full(A.shape[1], .002), bounds=(0, np.inf),
                            method="trf", jac="3-point", ftol=1e-13, xtol=1e-13, gtol=1e-13)
        if not sol.success:
            raise RuntimeError(sol.message)
        predicted = np.exp(-A @ sol.x)
        error = np.abs(predicted - y)
        loss = (error/sigma)**2
        scores = [loss[fitted].mean(), loss[~fitted].mean(), error[~fitted].mean()]
        np.testing.assert_allclose(cpp[:, 2], predicted, rtol=0, atol=3e-7)
        np.testing.assert_allclose(summary[name][:3], scores, rtol=1e-6, atol=1e-8)
        np.testing.assert_allclose(summary[name][6:], sol.x, rtol=1e-6, atol=3e-7)
        jac = (-A*(predicted/sigma)[:, None])[fitted, :]
        if np.linalg.matrix_rank(jac) != summary[name][3]:
            raise AssertionError(f"Data rank mismatch for {name}")
        print(f"{name:6} train mean z^2 {scores[0]:.5f}   held mean z^2 {scores[1]:.5f}   "
              f"held MAE {scores[2]:.6f}   max |C++ - SciPy| {max(abs(cpp[:, 2] - predicted)):.2g}")
        print("       fitted powers", np.round(summary[name][6:], 7))
        if name == "bands":
            check_resolution(n[fitted], t[fitted], predicted[fitted], sigma[fitted],
                             jac, sol.x, resolution[name])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("cache", type=Path, help="Directory for the seven measurements")
    parser.add_argument("--fetch", action="store_true", help="Download missing traces via HTTPS")
    args = parser.parse_args()
    compare(args.executable, measurements(args.cache, args.fetch))
