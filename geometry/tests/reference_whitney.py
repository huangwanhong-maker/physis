"""Small independent Whitney-form references using NumPy and SciPy.

The code assembles the one-form metric from analytic barycentric moments,
uses weighted least squares for the exact/coexact projections and solves
the generalized symmetric eigenproblem directly with LAPACK.
"""

import numpy as np
from scipy.linalg import cholesky, eigh, lstsq, solve


def check(vertices, triangles, relative=False):
    points = np.asarray(vertices, dtype=float)
    faces = np.asarray(triangles, dtype=int)
    edges = sorted({tuple(sorted([a, b])) for t in faces for a, b in zip(t, np.roll(t, -1))})
    nv, ne, nf = len(points), len(edges), len(faces)
    mass = [np.zeros((n, n)) for n in [nv, ne, nf]]
    d0, d1 = np.zeros((ne, nv)), np.zeros((nf, ne))
    for e, (u, v) in enumerate(edges):
        d0[e, u], d0[e, v] = -1, 1
    for f, tri in enumerate(faces):
        x = points[tri]
        jac = x[1:] - x[0]
        gram = jac @ jac.T
        area = .5 * np.sqrt(np.linalg.det(gram))
        moment = area / 12 * (np.eye(3) + 1)
        mass[0][np.ix_(tri, tri)] += moment
        mass[2][f, f] = 1 / area
        gradients = np.array([[-1, -1], [1, 0], [0, 1]]) @ np.linalg.solve(gram, jac)
        products = gradients @ gradients.T
        local = []
        for i, a in enumerate(tri):
            j = (i + 1) % 3
            b = tri[j]
            e = edges.index(tuple(sorted([a, b])))
            local.append((i, j, e) if a < b else (j, i, e))
            d1[f, e] = 1 if a < b else -1
        for i, j, e in local:
            for k, l, g in local:
                mass[1][e, g] += (moment[i, k] * products[j, l] + moment[j, l] * products[i, k]
                                   - moment[i, l] * products[j, k] - moment[j, k] * products[i, l])

    if relative:
        boundary = (d1 != 0).sum(axis=0) == 1
        interior = ~np.any(d0[boundary] != 0, axis=0)
        mass[0] = mass[0][np.ix_(interior, interior)]
        mass[1] = mass[1][np.ix_(~boundary, ~boundary)]
        d0, d1 = d0[np.ix_(~boundary, interior)], d1[:, ~boundary]

    m0, m1, m2 = mass
    codiff1 = solve(m0, d0.T @ m1, assume_a="pos") if m0.size else d0.T.copy()
    codiff2 = solve(m1, d1.T @ m2, assume_a="pos")
    for k, matrix in enumerate([codiff1 @ d0, d0 @ codiff1 + codiff2 @ d1, d1 @ codiff2]):
        if matrix.size:
            print("spectrum", k, eigh(mass[k] @ matrix, mass[k], eigvals_only=True))
    v = (np.arange(len(m1)) * 7 % 13 - 5) / 7
    factor = cholesky(m1, lower=False)

    def projection(basis):
        return basis @ lstsq(factor @ basis, factor @ v)[0] if basis.size else np.zeros_like(v)

    exact, coexact = projection(d0), projection(codiff2)
    print("energy", v @ m1 @ v)
    print("exact", exact)
    print("coexact", coexact)
    print("harmonic", v - exact - coexact)


if __name__ == "__main__":
    np.set_printoptions(precision=13, linewidth=120, suppress=True)
    print("folded patch")
    check([[0, 0, 0], [2, 0, 0], [2, 1, .5], [0, 1, 0], [.32, .21, .16]],
          [[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]])
    points = [[0, 0, 0], [3, 0, 0], [3, 3, 0], [0, 3, 0],
              [1, 1, 0], [2, 1, 0], [2, 2, 0], [1, 2, 0]]
    faces = []
    for i in range(4):
        j = (i + 1) % 4
        faces.extend([[i, j, j + 4], [i, j + 4, i + 4]])
    for condition in (False, True):
        print("relative annulus" if condition else "absolute annulus")
        check(points, faces, condition)
