"""Independent dense complex solution on a regular hexagonal cone."""

import numpy as np
from scipy.linalg import solve

# The cone apex is vertex 0. The six base vertices have consecutive
# counterclockwise labels, radius one and chord length one.
side = np.hypot(1., .6)
beta = np.arccos(.5 / side)
apex_angle = np.pi - 2 * beta
area = .5 * side * np.sin(beta)
mass = np.diag(np.array([6, 2, 2, 2, 2, 2, 2]) * area / 3)
time = .7 * ((side + 1) / 2)**2
scalar = np.zeros((7, 7))
connection = np.zeros((7, 7), dtype=complex)


def edge(i, j, w, transport):
    # D X = X_j - R_ij X_i. Form the weighted Hermitian incidence product.
    d = np.eye(7)[j] - transport * np.eye(7)[i]
    row = np.eye(7)[j] - np.eye(7)[i]
    connection[:] += w * np.outer(d.conj(), d)
    scalar[:] += w * np.outer(row, row)


for k in range(6):
    edge(0, k + 1, 1 / np.tan(beta), -np.exp(1j * (beta - k * np.pi / 3)))
    edge(k + 1, (k + 1) % 6 + 1, .5 / np.tan(apex_angle), -np.exp(2j * beta))

values = np.array([0, 1 + .7j, 0, 0, -.3 + .4j, 0, 0])
weights = np.array([0, .8, 0, 0, 2.1, 0, 0])
u = solve(mass + time * connection, values * weights, assume_a="her")
den = solve(mass + time * scalar, weights, assume_a="pos")
mag = solve(mass + time * scalar, np.abs(values) * weights, assume_a="pos")
np.set_printoptions(precision=14)
print("time", time)
print("values", u / np.abs(u) * mag / den)
print("coherence", np.abs(u) / mag)
print("support", den)
print("one-triangle holonomy", np.exp(1j * (np.pi / 3 - apex_angle)))
