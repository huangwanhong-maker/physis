"""Independent symbolic oracle for the graph z = xy. Requires SymPy 1.13.3.

Run with python3 -B tests/covariant_reference.py. No files are written.
"""
from itertools import product

from sympy import Matrix, exp, simplify, symbols
from sympy.diffgeom import (
    CoordSystem, Manifold, Patch, TensorProduct, metric_to_Christoffel_2nd,
    metric_to_Ricci_components,
)

xs = symbols("x y", real=True)
chart = CoordSystem("graph", Patch("U", Manifold("M", 2)), xs)
x, y = chart.base_scalars()
dx, dy = chart.base_oneforms()
D = chart.base_vectors()
tp = TensorProduct
g = ((1+y*y)*tp(dx, dx) + (1+x*x)*tp(dy, dy)
     + x*y*(tp(dx, dy) + tp(dy, dx)))
gamma = metric_to_Christoffel_2nd(g)
mixed = Matrix([[x*x, x+y*y], [x*y, x*x+2*y]])
idx = range(2)


def nabla(a, mat):
    connection = Matrix([[gamma[i, a, j] for j in idx] for i in idx])
    return mat.applyfunc(D[a]) + connection*mat - mat*connection


def at_point(z):
    return simplify(z.subs({x: 1, y: 2}))


d = [nabla(a, mixed) for a in idx]
for a, b in product(idx, repeat=2):
    h = nabla(a, d[b])
    for j in idx:
        h -= gamma[j, a, b]*d[j]
    print("Hessian", a, b, h.applyfunc(at_point))

u = x*y/3
rescaled = metric_to_Ricci_components(exp(2*u)*g)
ginv = Matrix([[1+y*y, x*y], [x*y, 1+x*x]]).inv()*exp(-2*u)
R = at_point(sum(ginv[i, j]*rescaled[i, j] for i, j in product(idx, repeat=2)))
print("Scalar curvature of exp(2xy/3) g", R, R.evalf(18))
