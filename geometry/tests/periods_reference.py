"""Independent labeled-coordinate construction for the test torus."""
import numpy as np
from scipy.linalg import solve


def periods(n, m):
    u, v = np.indices((n, m))
    a, b = 2*np.pi*u/n, 2*np.pi*v/m
    radius = 2.4 + np.cos(b)
    xyz = np.stack((1.3*radius*np.cos(a), radius*np.sin(a),
                    .7*np.sin(b) + .35*radius*np.cos(a)), axis=-1).reshape(-1, 3)
    jump = np.array([[1/n, 0.], [1/n, 1/m], [0., 1/m]])
    vertex = np.arange(m*n).reshape(n, m)
    right, up = np.roll(vertex, -1, 0), np.roll(vertex, -1, 1)
    diagonal = np.roll(up, -1, 0)
    # Assemble the gradient of a multi-valued piecewise linear function
    # directly from labels and branch increments. No graph trees are used.
    A, B = [], []
    for grid, steps in [((vertex, right, diagonal), jump[:2]),
                        ((vertex, diagonal, up), jump[1:])]:
        for face in np.stack(grid, axis=-1).reshape(-1, 3):
            edges = xyz[face[1:]] - xyz[face[0]]
            weight = np.sqrt(np.linalg.norm(np.cross(*edges))/2)
            lift = weight*np.linalg.pinv(edges)
            block = np.zeros((3, n*m))
            block[:, face[1:]] = lift
            block[:, face[0]] = -lift.sum(1)
            A.append(block[:, 1:])
            B.append(lift@steps)
    A, B = np.vstack(A), np.vstack(B)
    solution = solve(A.T@A, -A.T@B, assume_a='pos')
    gradient = A@solution + B
    gram = gradient.T@gradient
    tau = (-gram[0, 1] + 1j*np.sqrt(np.linalg.det(gram))) / gram[1, 1]
    print(gram.tolist(), tau, np.sqrt(np.linalg.det(gram))-1)


if __name__ == "__main__":
    periods(13, 9)
