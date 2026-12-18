"""Independent extrinsic, coordinate and symbolic checks of example_physis_cartan.

Pass the compiled example path. No downloads. The two external inputs to the
orbit illustration are documented in cartan.md. They are not library defaults.
"""

import argparse
from decimal import Decimal, localcontext
import math
import subprocess

import numpy as np
from scipy.integrate import solve_ivp
import sympy as sp


def run(binary, *args):
    out = subprocess.check_output([binary, *args], text=True)
    result = {}
    for line in out.splitlines():
        name, *numbers = line.split()
        result.setdefault(name, []).append(np.array(numbers, dtype=float))
    return result


def integrate(rhs, a, b, y):
    sol = solve_ivp(rhs, (a, b), y, method="DOP853", rtol=2e-13, atol=2e-15)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[:, -1]


def sphere(data):
    # Embed the 3-sphere in R4. A parallel vector has entirely normal
    # ambient derivative. Orthogonality to position fixes its magnitude.
    def state(t):
        p = np.array([.3*np.cos(2*t), .4*np.sin(t), .2*t+.15*np.sin(3*t)])
        dp = np.array([-.6*np.sin(2*t), .4*np.cos(t), .2+.45*np.cos(3*t)])
        scale = 2/(1+p@p)
        normal = np.r_[scale*p, scale-1]
        axes = np.vstack((np.eye(3)-scale*np.outer(p,p), -scale*p))
        return normal, scale*axes@dp, axes

    def rhs(t, y):
        normal, speed, _ = state(t)
        frame = y[:12].reshape(4,3)
        components = frame.T@speed
        return np.r_[-np.outer(normal, components).ravel(), components]

    start, stop = 0., 2.7
    y = integrate(rhs, start, stop, np.r_[state(start)[2].ravel(), np.zeros(3)])
    transport = state(stop)[2].T@y[:12].reshape(4,3)
    ref = np.r_[transport.ravel(),y[12:]]
    print("S3 reference endpoint",y[12:].tolist())
    errors = []
    for row in data:
        error = np.abs(row[1:-1]-ref)
        print("S3", int(row[0]), "linear %.7g displacement %.7g" %
              (error[:9].max(),error[9:].max()))
        np.testing.assert_allclose(row[-1],0,atol=1.e-12)
        errors.append(error.max())
    np.testing.assert_array_less(np.array(errors[2:]), np.array(errors[1:-1])/10)
    np.testing.assert_allclose(data[-1][1:-1],ref,rtol=0,atol=2e-10)


def gamma_matrices():
    zero, eye = sp.zeros(2), sp.eye(2)
    def block(x, y):
        return zero.row_join(x).col_join(y.row_join(zero))
    pauli = [sp.Matrix([[0,1],[1,0]]), sp.Matrix([[0,-sp.I],[sp.I,0]]), sp.diag(1,-1)]
    return [block(-eye, eye)] + [block(x,x) for x in pauli]


def anisotropic(data, gyroscope):
    # Solve in the coordinate basis, using the metric connection of a
    # diagonal Bianchi I line element. The spin equation uses a Clifford
    # commutator, independent of the implementation via the SL(2,C) cover.
    rates = np.array([.21,-.17,.13])
    eta = np.diag([-1.,1.,1.,1.])
    gamma = np.array([np.array(g,complex) for g in gamma_matrices()])
    generators = np.einsum("aij,bjk->abik",gamma,gamma)/4
    def frame(t):
        return np.diag(np.r_[1.,np.exp(rates*t)])

    def rhs(t,y):
        x = np.array([1.,-.25*np.sin(t),.38*np.cos(2*t),.15])
        a = np.array([0.,-.25*np.cos(t),-.76*np.sin(2*t),0.])
        h = frame(t)
        g = h@eta@h
        conn = np.zeros((4,4))
        conn[0,1:] = rates*x[1:]*np.diag(g)[1:]
        conn[1:,0] = rates*x[1:]
        conn[1:,1:] = np.diag(rates)
        force = np.zeros((4,4))
        if gyroscope:
            acc = a+conn@x
            force = (np.outer(x,g@acc)-np.outer(acc,g@x))/(-x@g@x)
        operator = force-conn
        axes = y[:16].reshape(4,4)
        spin = y[20:].reshape(4,4)
        hd = np.diag(np.r_[0.,rates])@h
        local = eta@(hd+h@operator)@np.linalg.inv(h)
        spinop = np.einsum("ab,abij->ij",local,generators)
        return np.r_[(operator@axes).ravel(), np.linalg.solve(axes,x),
                     (spinop@spin).ravel()]

    start, stop = -.3, 2.2
    y0 = np.r_[np.linalg.inv(frame(start)).ravel(),np.zeros(4),np.eye(4).ravel()]
    y = integrate(rhs, start, stop, y0.astype(complex))
    linear = frame(stop)@y[:16].reshape(4,4)
    spin = y[20:].reshape(4,4)[:2,:2]
    ref = np.r_[linear.ravel().real,y[16:20].real,np.ascontiguousarray(spin).view(float).ravel()]
    np.testing.assert_allclose(data,ref,rtol=0,atol=3e-10)
    print("gyroscope" if gyroscope else "parallel", "max error %.7g" % max(abs(data-ref)))


def symbolic(data):
    # The second slash is computed by redifferentiating the first slash as
    # a function. This route does not need a Hessian of the coframe.
    gs = gamma_matrices()
    p = sp.symbols("t a b d", real=True)
    t,a,b,d = p
    h = [sp.Rational(k,100) for k in [21,-17,13]]
    psi = sp.Matrix([a*b+t*d+sp.I*t*t,sp.exp(d)+sp.I*a*a*b,
                     sp.sin(t)+sp.I*d*b,t*a+1+sp.I*(t-b)])
    def slash(v):
        out = gs[0]*(v.diff(t)+sum(h)*v/2)
        for i in range(3):
            out += sp.exp(-t*h[i])*gs[i+1]*v.diff(p[i+1])
        return out
    scalar = sum(h)**2+sum(z*z for z in h)
    first = slash(psi)
    second = slash(first)
    action = -psi*scalar/4
    at = dict(zip(p,[sp.Rational(x,100) for x in (31,-27,43,11)]))
    ref = [complex(z.subs(at).evalf(24)) for v in (first,second,second-action,action) for z in v]
    numbers = np.r_[np.array(ref).view(float),float(scalar)]
    np.testing.assert_allclose(data,numbers,rtol=0,atol=5e-15)
    print("Dirac max error %.7g" % max(abs(data-numbers)))


def topology(data):
    # Euler sequence on CP^2. Integral of h^2 = 1 with complex orientation.
    # The code uses x0,x1,y0,y1. This reverses the sign of p1[CP^2].
    h = sp.symbols("h")
    chern = sp.expand((1+h)**3)
    c1,c2 = [chern.coeff(h,k) for k in [1,2]]
    # The tangent bundle of S4 is stably trivial, and S4 has two cells.
    expect = [int(c2), -int(c1**2-2*c2), 2, 0]
    np.testing.assert_allclose(data,expect,rtol=0,atol=2.e-13)
    print("characteristic numbers",expect)


def orbit(binary):
    # IAU 2015 B3 nominal equatorial radius, 642 km GP-B altitude.
    with localcontext() as ctx:
        ctx.prec = 55
        pi = Decimal("3.14159265358979323846264338327950288419716939937510582")
        mu, radius = Decimal("3.986004e14"), Decimal("6378100")+Decimal("642000")
        period = 2*pi*(radius**3/mu).sqrt()
        angle = 2*pi*(1-(1-3*mu/(radius*299792458**2)).sqrt())
        annual = angle/period*31557600*648000000/pi
        row = run(binary,str(mu),str(radius))["orbit"][0]
        np.testing.assert_allclose(row[[0,2,4]],list(map(float,(period,angle,annual))),
                                   rtol=1.e-14,atol=0.)
        np.testing.assert_allclose(row[1],float(angle),atol=1.e-14,rtol=0.)
        np.testing.assert_allclose(row[3],float(annual),atol=.015,rtol=0.)
        np.testing.assert_allclose(row[5:],0.,atol=1.e-12)
        print("orbital period %.9f s, drift %.7f mas/yr, transported %.7f" %
              (period,annual,row[3]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("example")
    binary_path = parser.parse_args().example
    rows = run(binary_path)
    sphere(rows["sphere"])
    anisotropic(rows["parallel"][0],False)
    anisotropic(rows["gyroscope"][0],True)
    symbolic(rows["dirac"][0])
    topology(rows["numbers"][0])
    orbit(binary_path)
