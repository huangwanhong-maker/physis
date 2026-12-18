"""Independent checks of mesh periods and theta derivatives. See ../jacobian.md.

Requires numpy, scipy and mpmath. The marked mesh uses jumps in the original
angular charts. The theta calculation uses a fixed box and 70 decimal digits.
"""
from itertools import product

import mpmath as mp
import numpy as np
from scipy import linalg


def handle(n, m, skew):
    xyz, faces, jumps = [], [], []
    for i, j in product(range(n), range(m)):
        u, v = 2*np.pi*i/n, 2*np.pi*j/m
        x, y, z = (2.4+np.cos(v))*np.cos(u), (2.4+np.cos(v))*np.sin(u), np.sin(v)
        xyz.append((1.3*x, y, .7*z+.35*x) if skew else (x, y, z))
        for corners in (((i, j), (i+1, j), (i+1, j+1)), ((i, j), (i+1, j+1), (i, j+1))):
            faces.append([(a % n)*m+b % m for a, b in corners])
            jumps.append([(a//n, b//m) for a, b in corners])
    puncture = 2*(2*m+2)
    rim = faces.pop(puncture)
    assert not np.any(jumps.pop(puncture))
    return np.array(xyz), np.array(faces), np.array(jumps), rim


def marked_periods():
    x, faces_a, labels_a, rim_a = handle(7, 5, False)
    y, faces_b, labels_b, rim_b = handle(8, 6, True)
    other = np.delete(np.arange(len(y)), rim_b)
    image = np.zeros(len(y), dtype=int)
    image[rim_b] = rim_a[::-1]
    image[other] = len(x)+np.arange(len(other))
    xyz = np.vstack([x, y[other]+[7.4, 2., .62]])
    system, forcing = [], []
    for h, (faces, labels) in enumerate([(faces_a, labels_a), (image[faces_b], labels_b)]):
        for f, lab in zip(faces, labels):
            # Direct tangent gradients of the two local barycentric coordinates.
            tangents = xyz[f[1:]]-xyz[f[0]]
            root_area = np.sqrt(np.linalg.norm(np.cross(*tangents))/2)
            lift = root_area*np.linalg.pinv(tangents)
            block = np.zeros((3, len(xyz)))
            block[:, f[1:]] = lift
            block[:, f[0]] = -lift.sum(1)
            system.append(block[:, 1:])
            source = np.zeros((3, 4))
            source[:, h::2] = lift @ (lab[1:]-lab[0])
            forcing.append(source)
    a, b = np.vstack(system), np.vstack(forcing)
    potentials = linalg.lstsq(a, -b)[0]
    gradients = a @ potentials + b
    gram = gradients.T @ gradients
    j = np.kron([[0, 1], [-1, 0]], np.eye(2))
    # Complex generalized eigenproblem. Normalize the entire negative-imaginary
    # subspace directly at the A-cycles, without a matrix square root.
    spectrum, basis = linalg.eig(-j, gram)
    v = basis[:, spectrum.imag < 0]
    tau = v[2:] @ linalg.inv(v[:2])
    np.testing.assert_allclose(tau, tau.T, atol=2e-14)
    assert np.min(np.linalg.eigvalsh(tau.imag)) > 0
    print("energy", gram.tolist())
    print("star spectrum", spectrum)
    print("periods", tau.tolist())
    return tau


def reference_sum(tau, point, epsilon, delta, extent):
    g = len(point)
    jet = mp.matrix(g+1)
    for n in product(range(-extent, extent+1), repeat=g):
        u = mp.matrix([mp.mpf(k)+mp.mpf(c)/2 for k, c in zip(n, epsilon)])
        arg = mp.matrix(point)+mp.matrix(delta)/2
        term = mp.exp(mp.j*mp.pi*(u.T*(tau*u+2*arg))[0])
        derivative = mp.matrix([1]+[2*mp.pi*mp.j*a for a in u])
        jet += term*(derivative*derivative.T)
    return jet


def theta(tau, point, epsilon, delta):
    y = mp.matrix([x.imag for x in point])
    imaginary = tau.apply(mp.im)
    scale = mp.pi*(y.T*mp.lu_solve(imaginary, y))[0]
    jet = reference_sum(tau, point, epsilon, delta, 14)
    smaller = reference_sum(tau, point, epsilon, delta, 11)
    assert mp.norm(jet-smaller) < mp.mpf("1e-48")
    print("log scale", mp.nstr(scale, 22))
    print("scaled value, gradient and Hessian", mp.nstr(mp.exp(-scale)*jet, 22))


if __name__ == "__main__":
    mp.mp.dps = 70
    period = marked_periods()
    theta(mp.matrix(period.tolist()), [.12+.05j, -.33+.12j], [1, 0], [1, 1])
    diagonal = [.17+1.3j, -.37+1.12j]
    off_diagonal = .28+.91j
    theta(mp.matrix([[diagonal[0], off_diagonal], [off_diagonal, diagonal[1]]]),
          [.15-.23j, -.47+.36j], [1, 1], [0, 1])
