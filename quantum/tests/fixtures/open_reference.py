"""Regenerate small independent Liouvillian and counting fixtures with QuTiP."""
from pathlib import Path

import numpy as np
import qutip as qt


def entries(name, matrix):
    a = np.asarray(matrix).ravel()
    rows = [f"inline constexpr std::array<std::complex<double>,{a.size}> {name}{{{{"]
    rows.extend(f"  {{{v.real:.17g}, {v.imag:.17g}}}," for v in a)
    return "\n".join([*rows, "}};"])


def main():
    h = qt.Qobj([[0.2, 0.4-0.1j, 0.15j], [0.4+0.1j, -0.3, -0.23],
                 [-0.15j, -0.23, 0.1]])
    a, b, c = (qt.basis(3, i) for i in range(3))
    jumps = [np.sqrt(0.7)*b*a.dag(), np.sqrt(0.3)*c*b.dag(),
             np.sqrt(0.2)*a*c.dag(), np.sqrt(0.08)*(a.proj()-b.proj())]
    generator = qt.liouvillian(h, jumps)
    steady = qt.steadystate(h, jumps)
    t = 3.7
    step = (generator*t).expm()
    initial = (a+0.5j*b-0.3*c).unit().proj()
    evolved = qt.mesolve(h, initial, [0., t], jumps,
                         options=dict(atol=1.e-13, rtol=1.e-13)).states[-1]
    detector = jumps[0]
    delays = [0., 0.1, 0.8, 1.5, 4.]
    g2 = qt.correlation_3op_1t(h, steady, delays, jumps, detector.dag(),
                                detector.dag()*detector, detector, solver='es')
    g2 = g2/qt.expect(detector.dag()*detector, steady)**2

    # Independent count distribution from a discrete inversion of the
    # characteristic function. Aliasing by 64 counts is negligible here.
    jump = sum(eta*qt.sprepost(x, x.dag()) for x, eta in zip(jumps, [0.8, 0., 0.35, 0.]))
    n = 64
    phase = np.exp(2j*np.pi*np.arange(n)/n)
    counts = []
    for z in phase:
        rho = ((generator+(z-1)*jump)*t).expm()(initial)
        counts.append(rho.tr())
    p = np.fft.fft(counts)/n
    assert np.max(np.abs(p.imag)) < 1e-12 and np.min(p.real) > -1e-12
    mean = p.real @ np.arange(n)
    variance = p.real @ (np.arange(n)-mean)**2
    assert np.max(np.abs(p[32:])) < 1.e-12
    out = [f"// Generated with QuTiP {qt.__version__} by open_reference.py.",
           "#pragma once", "#include <array>", "#include <complex>",
           "namespace open_reference {",
           entries("generator", qt.to_choi(generator).full()),
           entries("channel", qt.to_choi(step).full()),
           entries("steady", steady.full()), entries("evolved", evolved.full()),
           entries("correlation", g2), entries("statistics", [mean, variance, counts[n//4]]),
           "} // namespace open_reference", ""]
    Path(__file__).with_suffix(".hpp").write_text("\n".join(out))


if __name__ == "__main__":
    main()
