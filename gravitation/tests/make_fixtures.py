"""Reference values for physis's Lane–Emden solutions, from mpmath at 30 digits.

The Lane–Emden equation ξ⁻²(ξ²θ′)′ = −θⁿ is integrated in ξ, the standard form, by mpmath's Taylor-series
integrator (odefun), from ξ₀ = 10⁻³ where the series θ = 1 − ξ²/6 + nξ⁴/120 − n(8n − 5)ξ⁶/15120 (Horedt 2004,
Polytropes, eq. 2.9) leaves an error of order ξ₀⁸. The first zero ξ₁ is bracketed and found by the Illinois
method; θ is cut at 0 (θⁿ for θ ≤ 0 taken as 0), which leaves the solution before ξ₁ unchanged. physis's own
integration takes θ as its variable instead, so the two share no formulation. It writes
tests/fixtures/lane-emden-reference.txt, which check_lane_emden.cpp reads:

    python3 foundations/physis/gravitation/tests/make_fixtures.py
"""

from __future__ import annotations

import datetime
from pathlib import Path

import mpmath as mp

OUT = Path(__file__).resolve().parent / "fixtures" / "lane-emden-reference.txt"
mp.mp.dps = 30


def solve(n):
    n = mp.mpf(n)
    x0 = mp.mpf("1e-3")
    th0 = 1 - x0**2 / 6 + n * x0**4 / 120 - n * (8 * n - 5) * x0**6 / 15120
    dth0 = -x0 / 3 + n * x0**3 / 30 - n * (8 * n - 5) * x0**5 / 2520
    pos = lambda t: t if t > 0 else mp.mpf(0)
    sol = mp.odefun(lambda x, y: [y[1], -pos(y[0]) ** n - 2 * y[1] / x], x0, [th0, dth0])
    # Bracket the zero on a grid, then refine.
    a, b = mp.mpf(1), mp.mpf(1)
    while sol(b)[0] > 0:
        a, b = b, b + mp.mpf("0.25")
    xi1 = mp.findroot(lambda x: sol(x)[0], (a, b), solver="illinois", tol=mp.mpf("1e-28"))
    omega1 = -(xi1**2) * sol(xi1)[1]
    return xi1, omega1


def main():
    lines = [f"# mpmath {mp.__version__}, {datetime.date.today().isoformat()}: n  xi1  omega1"]
    for n in ("1.5", "2", "2.5", "3", "3.5", "4", "4.5"):
        xi1, omega1 = solve(n)
        lines.append(f"{n} {mp.nstr(xi1, 20)} {mp.nstr(omega1, 20)}")
        print(lines[-1], flush=True)
    OUT.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
