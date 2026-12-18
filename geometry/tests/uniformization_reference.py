"""Independent curvature fit by finite-difference root finding, in vertex order."""
import numpy as np
from scipy.optimize import root

height = [0., .1, .08, .18, .53, .16, -.08, .25, -.14]
p = np.array([(i % 3, i // 3, h) for i, h in enumerate(height)])
faces = [(i, i+1, i+4) for i in (0, 1, 3, 4)] + [(i, i+4, i+3) for i in (0, 1, 3, 4)]
turn = np.full(9, np.pi)
turn[4] = 2 * np.pi
goal = np.zeros(9)
goal[[0, 2, 6, 8]] = .5 * np.pi


def residual(free, circles):
    u = np.r_[0., free]

    def distance(i, j):
        if circles:
            return np.exp(u[i]) + np.exp(u[j])
        return np.linalg.norm(p[i] - p[j]) * np.exp(.5 * (u[i] + u[j]))

    k = turn.copy()
    for face in faces:
        i, j, l = face
        for _ in face:
            a, b, c = distance(j, l), distance(l, i), distance(i, j)
            k[i] -= np.arccos((b*b + c*c - a*a) / (2*b*c))
            i, j, l = j, l, i
    return (k - goal)[1:]


for circles in (False, True):
    fit = root(residual, np.zeros(8), args=(circles,), tol=1.e-12)
    assert fit.success and np.linalg.norm(fit.fun, np.inf) < 5.e-13
    print("tangent circles" if circles else "vertex scaling")
    print([0.] + fit.x.tolist())
