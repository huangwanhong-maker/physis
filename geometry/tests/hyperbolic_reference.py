"""Independent high-precision stationary point in the hyperboloid model.

Run python3 -B tests/hyperbolic_reference.py with mpmath installed.
"""
import mpmath as mp

mp.mp.dps = 65
points = [(".5", ".21", 3), ("-.41", ".06", 1), (".1", "-.7", 2), ("-.5", "-.35", 4)]


def lift(a, b, w):
    x, y = mp.mpf(a), mp.mpf(b)
    d = 1-x*x-y*y
    return (2/d-1, 2*x/d, 2*y/d, w)


data = [lift(*p) for p in points]


def variance(x, y):
    # Independent coordinates X,Y on the curvature -1 hyperboloid.
    t = mp.sqrt(1+x*x+y*y)
    return sum(w*mp.acosh(t*T-x*X-y*Y)**2 for T, X, Y, w in data)/sum(w for T, X, Y, w in data)


x, y = mp.findroot(lambda u, v: (mp.diff(variance, (u, v), (1, 0)),
                                mp.diff(variance, (u, v), (0, 1))), (0, 0))
d = 1+mp.sqrt(1+x*x+y*y)
print("Ball coordinates", mp.nstr(x/d, 21), mp.nstr(y/d, 21))
print("Variance", mp.nstr(variance(x, y), 21))
