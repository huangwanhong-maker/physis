"""Independent shape derivatives via high precision numerical differentiation.

The reference uses arccos of the face normals, explicit circle centers,
and a dense saddle-point solve. Requires mpmath and NumPy.
"""

import mpmath as mp
import numpy as np

mp.mp.dps = 50
V = mp.mpf
points = [V(a) for a in """.12 -.08 1.45 -.11 .05 -.84 1.24 .08 .04
                           -.14 .83 -.08 -.96 -.07 -.1 .04 -1.03 .12""".split()]
faces = [(0, 2, 3), (0, 3, 4), (0, 4, 5), (0, 5, 2),
         (1, 3, 2), (1, 4, 3), (1, 5, 4), (1, 2, 5)]
direction = [V((i * 7 + 3) % 13 - 6) / 9 for i in range(len(points))]


def dot(x, y):
    return mp.fdot(x, y)


def cross(u, v):
    return mp.matrix([u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2],
                      u[0]*v[1] - u[1]*v[0]])


def unit(x):
    return x / mp.norm(x)


def tangent(x, y, z):
    u = y - x
    v = z - x
    a, b, c = dot(u, u), dot(u, v), dot(v, v)
    # Solve the 2x2 system of perpendicular bisectors in the triangle's plane.
    center = x + ((a*c - b*c) * u + (a*c - a*b) * v) / (2 * (a*c - b*b))
    return unit(cross(cross(u, v), x - center))


def observation(x):
    p = [mp.matrix(x[j:j+3]) for j in range(0, len(x), 3)]
    mass = [V(0)] * len(p)
    moments = [V(0)] * len(p)
    vol, angles = V(0), V(0)
    third = {}
    for i, j, k in faces:
        a = mp.norm(cross(p[j]-p[i], p[k]-p[i])) / 2
        vol += dot(p[i], cross(p[j], p[k])) / 6
        for u, v, w in [(i, j, k), (j, k, i), (k, i, j)]:
            mass[u] += a / 3
            third[u, v] = w
    for i, j in third:
        if i > j:
            continue
        k, l = third[i, j], third[j, i]
        edge = p[j]-p[i]
        n = unit(cross(edge, p[k]-p[i]))
        m = unit(cross(-edge, p[l]-p[j]))
        sign = mp.sign(-dot(n, p[l]-p[i]))
        contribution = mp.norm(edge) * sign * mp.acos(dot(n, m)) / 2
        moments[i] += contribution
        moments[j] += contribution
        angles += mp.acos(dot(tangent(p[i], p[j], p[k]), tangent(p[i], p[l], p[j])))
    area = sum(mass)
    moment = sum(moments)
    bend = sum(a * (c/a - V('.45'))**2 for a, c in zip(mass, moments))
    energy = (V('.65') * bend - V('.12') * 4 * mp.pi + V('.18') * area
              - V('.07') * vol + V('.015') * (moment - V('18.1'))**2)
    return energy, angles - len(p) * mp.pi, area, vol, moment


def displaced(idx, h, t):
    return [x + h * (i == idx) + t * v for i, (x, v) in enumerate(zip(points, direction))]


def grad(component):
    return np.array([float(mp.diff(lambda h: observation(displaced(i, h, 0))[component], 0))
                     for i in range(len(points))])


def action(component):
    def mixed(i):
        return mp.diff(lambda h, t: observation(displaced(i, h, t))[component], (0, 0), (1, 1))
    return np.array([float(mixed(i)) for i in range(len(points))])


if __name__ == "__main__":
    np.set_printoptions(precision=16, linewidth=120)
    print("energy, circle, area, volume, moment", [float(v) for v in observation(points)])
    gradients = [grad(i) for i in range(4)]
    for i in range(2):
        print("gradient", i, gradients[i])
        print("Hessian action", i, action(i))

    p = np.array(points, float).reshape(-1, 3)
    mass = np.zeros(len(p))
    stiffness = np.zeros((len(p), len(p)))
    for tri in faces:
        face = p[list(tri)]
        a = np.linalg.norm(np.cross(face[1]-face[0], face[2]-face[0])) / 2
        # Basis gradients from the local coordinate pseudoinverse.
        d = np.linalg.pinv(np.stack((face[1]-face[0], face[2]-face[0]), axis=1))
        grad_basis = np.vstack((-d.sum(axis=0), d))
        mass[list(tri)] += a / 3
        stiffness[np.ix_(tri, tri)] += a * grad_basis @ grad_basis.T
    op = np.diag(mass) + .42**2 * stiffness
    g = np.kron(op @ np.diag(1 / mass) @ op, np.eye(3))
    c = np.array(gradients[2:])
    kkt = np.block([[g, c.T], [c, np.zeros((2, 2))]])
    answer = np.linalg.solve(kkt, np.r_[-gradients[0], 0., 0.])
    print("velocity and multipliers", answer)
    print("slope", answer[:-2] @ gradients[0])

    # Independent constrained spectrum at a stationary regular octahedron.
    points = list(map(V, [0, 0, 1, 0, 0, -1, 1, 0, 0, 0, 1, 0, -1, 0, 0, 0, -1, 0]))
    p = np.array(points, float).reshape(-1, 3)
    force, area = grad(0), grad(2)
    multiplier = -np.dot(area, force) / np.dot(area, area)
    print("octahedron area multiplier", multiplier)

    def lagrangian(i, j, a, b):
        y = [x + a * (k == i) + b * (k == j) for k, x in enumerate(points)]
        energy, _, area_y, _, _ = observation(y)
        return energy + V(multiplier) * area_y

    hess = np.zeros((len(points), len(points)))
    for i in range(len(points)):
        for j in range(i+1):
            fn = lambda a, b: lagrangian(i, j, a, b)
            hess[i, j] = hess[j, i] = float(mp.diff(fn, (0, 0), (1, 1)))
    normals = [area]
    for e in np.eye(3):
        normals.extend([np.tile(e, len(p)), np.cross(e, p).ravel()])
    # All six lumped masses are equal by symmetry.
    _, _, vt = np.linalg.svd(normals, full_matrices=True)
    basis = vt[len(normals):].T / np.sqrt(2 / np.sqrt(3))
    print("octahedron eigenvalues", np.linalg.eigvalsh(basis.T @ hess @ basis))
