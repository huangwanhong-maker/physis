"""Independent disk parameterization checks with libigl 2.6.3 and NumPy.

Run python3 -B tests/parameterization_reference.py. No data files needed.
"""
import igl
import numpy as np

p = np.array([[.1, -.05, .28], [1., 0., .1], [.5, .9, -.1], [-.55, .81, 0.],
              [-1., -.14, .05], [-.48, -.87, -.05], [.52, -.9, .1]])
f = np.array([[0, i+1, (i+1) % 6+1] for i in range(6)], dtype=np.int64)
b = np.arange(1, 7, dtype=np.int64)
lengths = np.linalg.norm(p[b] - p[np.roll(b, -1)], axis=1)
angles = 2*np.pi*np.r_[0, np.cumsum(lengths[:-1])]/np.sum(lengths)
circle = np.column_stack([np.cos(angles), np.sin(angles)])
uv = igl.harmonic(p, f, b, circle, 1)
print("Harmonic center", uv[0].tolist())
lscm, _ = igl.lscm(p, f, np.array([1, 4], dtype=np.int64), np.array([[0., 0.], [1., 0.]]))
print("LSCM", lscm.tolist())
energy = 0.
dilation = 1.
for t in f:
    E = (p[t[1:]]-p[t[0]]).T
    J = (lscm[t[1:]]-lscm[t[0]]).T @ np.linalg.pinv(E)
    large, small = np.linalg.svd(J, compute_uv=False)
    area = np.linalg.norm(np.cross(E[:, 0], E[:, 1]))/2
    energy += area*(large-small)**2
    dilation = max(dilation, large/small)
print("Conformal energy and maximum dilation", energy, dilation)
