"""Reference values for universe.hpp and growth.hpp: distances, ages and volumes by astropy.cosmology 7.0, and
the growth factor of flat matter with a cosmological constant by mpmath's hypergeometric function.

    python3 tests/make_universe_fixtures.py > tests/fixtures/universe-reference.inc

Each universe: H0 (km/s/Mpc), Ω_m, Ω_r (light and massless neutrinos at 2.7255 K), Ω_Λ or Ω_de, w0, wa; then for
each redshift: comoving distance along the line of sight, across it, luminosity distance, D_A(z/2, z) (Mpc),
lookback time and age (Gyr of 365.25 d), comoving volume (Gpc³).
"""
import mpmath as mp
import numpy as np
from astropy import units as u
from astropy.cosmology import LambdaCDM, w0waCDM

mp.mp.dps = 30
print("// Written by tests/make_universe_fixtures.py (astropy", __import__("astropy").__version__ + ", mpmath", mp.__version__ + "). Do not edit.")
cases = [
    LambdaCDM(H0=70, Om0=0.3, Ode0=0.7, Tcmb0=0),
    LambdaCDM(H0=67.66, Om0=0.30966, Ode0=0.69, Tcmb0=2.7255, Neff=3.046),
    LambdaCDM(H0=50, Om0=0.2, Ode0=0.0, Tcmb0=0),
    LambdaCDM(H0=72, Om0=0.5, Ode0=0.9, Tcmb0=2.7255, Neff=3.046),
    w0waCDM(H0=68, Om0=0.31, Ode0=0.69, w0=-0.83, wa=-0.75, Tcmb0=0),
]
for c in cases:
    w0, wa = getattr(c, "w0", -1.0), getattr(c, "wa", 0.0)
    print("U(%r, %r, %r, %r, %r, %r)" % tuple(float(x) for x in (c.H0.value, c.Om0, c.Ogamma0 + c.Onu0, c.Ode0, w0, wa)))
    for z in (0.05, 1.0, 6.0, 1089.0):
        v = [c.comoving_distance(z).to_value(u.Mpc), c.comoving_transverse_distance(z).to_value(u.Mpc), c.luminosity_distance(z).to_value(u.Mpc),
             c.angular_diameter_distance_z1z2(z / 2, z).to_value(u.Mpc), c.lookback_time(z).to_value(u.Gyr), c.age(z).to_value(u.Gyr), c.comoving_volume(z).to_value(u.Gpc**3)]
        print("Z(" + ", ".join(repr(float(x)) for x in [z] + v) + ")")
for om in (0.1, 0.3, 0.7, 1.0):
    for a in (0.01, 0.5, 1.0, 3.0):
        x = mp.mpf(a) ** 3 * (1 - mp.mpf(om)) / mp.mpf(om)
        D = a * mp.hyp2f1(mp.mpf(1) / 3, 1, mp.mpf(11) / 6, -x)
        f = mp.diff(lambda l: mp.log(mp.e ** l * mp.hyp2f1(mp.mpf(1) / 3, 1, mp.mpf(11) / 6, -mp.e ** (3 * l) * (1 - mp.mpf(om)) / mp.mpf(om))), mp.log(a))
        print("G(%r, %r, %s, %s)" % (om, a, mp.nstr(D, 17), mp.nstr(f, 17)))
