"""Reference values for physis's H-function and grey atmosphere, from mpmath's quadrature at 25 digits.

H(μ; ϖ₀) by its explicit integral, ln H(μ) = −(μ/π) ∫₀^∞ ln(1 − ϖ₀ arctan(x)/x) dx / (1 + μ²x²), evaluated by
tanh-sinh quadrature (not by physis's Gauss–Kronrod panels); the moments α₁, α₂, α₃ of the conservative H by
quadrature of those values; Hopf's function q(τ) by its integral over H (milne.hpp, eq. 5); and the coefficients of
the quadratic limb law that fits H(μ)/H(1) by least squares over the disc's area (milne.hpp, eq. 7), from the
moments. It writes tests/fixtures/grey-reference.txt, which check_milne.cpp reads:

    python3 foundations/physis/radiation/tests/make_fixtures.py

It takes a few minutes.
"""

from __future__ import annotations

import datetime
from functools import lru_cache
from pathlib import Path

import mpmath as mp

OUT = Path(__file__).resolve().parent / "fixtures" / "grey-reference.txt"
mp.mp.dps = 25

MUS = ("0.001", "0.01", "0.1", "0.3", "0.5", "0.8", "1", "2", "10")
ALBEDOS = ("1", "0.999", "0.9", "0.5", "0.1")
TAUS = ("0", "0.01", "0.1", "0.5", "1", "2", "5")


def one_minus(x, w):
    """1 − w arctan(x)/x, its x → 0 limit taken by the series so that nothing cancels."""
    if x < mp.mpf("1e-3"):
        a = x**2 / 3 - x**4 / 5 + x**6 / 7 - x**8 / 9 + x**10 / 11
    else:
        a = (x - mp.atan(x)) / x
    return (1 - w) + w * a


@lru_cache(maxsize=None)
def H(mu, w):
    if mu == 0:
        return mp.mpf(1)
    f = lambda x: mp.log(one_minus(x, w)) / (1 + mu * mu * x * x) if x > 0 else mp.mpf(0)
    return mp.exp(-mu / mp.pi * mp.quad(f, [0, 1, 10, 100, mp.inf]))


def main():
    lines = [f"# mpmath {mp.__version__}, {datetime.date.today().isoformat()}, {mp.mp.dps} digits"]
    lines.append("# H  albedo  mu  H(mu)")
    for w in ALBEDOS:
        for m in MUS:
            lines.append(f"H {w} {m} {mp.nstr(H(mp.mpf(m), mp.mpf(w)), 20)}")
    one = mp.mpf(1)
    a = [mp.quad(lambda m: H(m, one) * m**n, [0, mp.mpf("0.1"), 1]) for n in range(4)]
    qinf = a[2] / a[1]
    lines.append("# moment  n  alpha_n (albedo 1)")
    for n in range(4):
        lines.append(f"moment {n} {mp.nstr(a[n], 20)}")

    def R(m):
        if m <= 0:
            return one
        if m >= 1:
            return mp.mpf(0)
        L = 1 - m / 2 * mp.log((1 + m) / (1 - m))
        return 1 / (H(m, one) * (L * L + (mp.pi * m / 2) ** 2))

    lines.append("# hopf  tau  q(tau)")
    for t in TAUS:
        tau = mp.mpf(t)
        q = qinf - mp.quad(lambda m: R(m) * mp.exp(-tau / m) if m > 0 else mp.mpf(0), [0, mp.mpf("0.1"), 1]) / (2 * mp.sqrt(3))
        lines.append(f"hopf {t} {mp.nstr(q, 20)}")
    h1 = H(one, one)
    b1 = mp.mpf(1) / 6 - (a[1] - a[2]) / h1
    b2 = mp.mpf(1) / 12 - (a[1] - 2 * a[2] + a[3]) / h1
    lines.append("# quadratic  u1  u2")
    lines.append(f"quadratic {mp.nstr(120 * b1 - 180 * b2, 20)} {mp.nstr(300 * b2 - 180 * b1, 20)}")
    OUT.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
