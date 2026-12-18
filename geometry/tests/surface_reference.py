"""Reproduce the bent fan heat response by independent dense SciPy solves.

Run python3 -B tests/surface_reference.py. The solve uses barycentric gradients
from the pseudoinverse of the two edge columns. No files are read or written.
"""
import numpy as np
from scipy.linalg import pinv, solve

p = np.array([[.1, -.05, .28], [1., 0., .1], [.5, .9, -.1], [-.55, .81, 0.],
              [-1., -.14, .05], [-.48, -.87, -.05], [.52, -.9, .1]])
triangles = [[0, i+1, (i+1) % 6+1] for i in range(6)]
mass = np.zeros(7)
gram = np.zeros((7, 7))
faces = []
edges = set()
for t in triangles:
    E = (p[t[1:]] - p[t[0]]).T
    area = .5 * np.sqrt(np.linalg.det(E.T @ E))
    d = pinv(E)
    grad = np.vstack((-d.sum(axis=0), d))
    mass[t] += area / 3
    gram[np.ix_(t, t)] += area * grad @ grad.T
    faces.append((t, area, grad))
    for j in range(3):
        edges.add(tuple(sorted((t[j-1], t[j]))))
h = np.mean([np.linalg.norm(p[i]-p[j]) for i, j in sorted(edges)])
for sources in [[1], [2, 5]]:
    rhs = np.zeros(7)
    rhs[sources] = 1
    heat = solve(np.diag(mass) + h*h*gram, rhs, assume_a="pos")
    rhs *= 0.
    for t, area, grad in faces:
        X = -heat[t] @ grad
        rhs[t] += area * grad @ (X / np.linalg.norm(X))
    distance = np.zeros(7)
    keep = np.setdiff1d(np.arange(7), sources)
    distance[keep] = solve(gram[np.ix_(keep, keep)], rhs[keep], assume_a="pos")
    print("sources", sources)
    print("heat", heat.tolist())
    print("distance", distance.tolist())
