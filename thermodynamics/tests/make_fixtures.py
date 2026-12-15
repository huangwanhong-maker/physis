"""Reference values for physis's degenerate Fermi gas, from mpmath's quadrature at 40 digits.

The pressure and kinetic energy integrals of the completely degenerate gas,
I_P(x) = ∫₀^x t⁴ (1 + t²)^{-1/2} dt and I_K(x) = ∫₀^x t² [(1 + t²)^{1/2} − 1] dt, are evaluated by
tanh-sinh quadrature on their defining integrands (not the closed forms nor the series that physis uses).
It writes tests/fixtures/fermi-reference.txt, which check_fermi.cpp reads:

    python3 foundations/physis/thermodynamics/tests/make_fixtures.py
"""

from __future__ import annotations

import datetime
from pathlib import Path

import mpmath as mp

OUT = Path(__file__).resolve().parent / "fixtures" / "fermi-reference.txt"
mp.mp.dps = 40

XS = ("1e-4", "1e-2", "0.1", "0.3", "0.4999", "0.5", "0.5001", "0.8", "1", "2", "10", "100", "1e4")


def main():
    lines = [f"# mpmath {mp.__version__}, {datetime.date.today().isoformat()}: x  I_P(x)  I_K(x)"]
    for s in XS:
        x = mp.mpf(s)
        ip = mp.quad(lambda t: t**4 / mp.sqrt(1 + t * t), [0, x])
        # (1 + t²)^{1/2} − 1 = t² / ((1 + t²)^{1/2} + 1), without cancellation.
        ik = mp.quad(lambda t: t**4 / (mp.sqrt(1 + t * t) + 1), [0, x])
        lines.append(f"{s} {mp.nstr(ip, 25)} {mp.nstr(ik, 25)}")
    OUT.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
