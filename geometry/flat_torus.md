# Elliptic functions and the periodic Green potential

Use `<physis/geometry/flat_torus.hpp>` with `physis::geometry`. A flat torus identifies points in the complex plane differing by an integer combination of **full** periods $a,b$. The one-argument constructor uses $1,\tau$, so the modulus from [harmonic coordinates on a closed mesh](periods.md) can be used directly.

```cpp
#include <physis/geometry/flat_torus.hpp>
#include <iostream>

int main() {
  using physis::geometry::FlatTorus;
  using C = FlatTorus::Complex;
  FlatTorus t(C(1.2,-.3), C(.693,1.191));
  auto e = t.elliptic({.081,-.339});
  auto g = t.green({.081,-.339});
  std::cout << e.wp << " " << e.derivative << " " << e.zeta << '\n'
            << g.potential << " " << g.gradient << " "
            << g.xx*g.yy - g.xy*g.xy << '\n';
}
```

The potential is about $0.09123045347$. Its gradient stores the two Cartesian partial derivatives as real and imaginary components. For several point sources, sum their strengths times `green(target - source)`, omitting self terms. The uniform background exactly cancels the mean source. Its contribution vanishes for neutral systems. A coordinate built from a surface mesh measures distances in the flat metric, which can differ from those on the original surface.

## What can change with a different basis?

Lattice reduction produces $\alpha$ and $\alpha\tau$ with $|\Re\tau|\le 1/2$, $|\tau|\ge 1$ and $\Im\tau>0$, allowing the input basis to have either orientation. Read $\alpha,\tau$ with `first_period()` and `modulus()`. Boundary choices can be nonunique. Area is $A=|\alpha|^2\Im\tau$. The functions and derivatives refer to the original coordinates.

The [Weierstrass series](https://dlmf.nist.gov/23.8) give $\wp,\wp',\zeta$ with $\zeta'=-\wp$. The first two are periodic. Evaluating $\zeta$ after reduction restores both additive shifts, using $\eta_1=\pi^2 E_2/3$ and $\eta_\tau=\tau\eta_1-2\pi i$ for the normalized full periods. The invariants give

$$
(\wp')^2=4\wp^3-g_2\wp-g_3,\quad
g_2=\frac{4\pi^4 E_4}{3\alpha^4},\quad
g_3=\frac{8\pi^6 E_6}{27\alpha^6}.
$$

The dimensionless `j_invariant()` returns $j(i)=1728$. With $Q=e^{2\pi i\tau}$ it uses $E_4^3/[Q\prod_{n\ge1}(1-Q^n)^{24}]$, which avoids subtracting nearly equal modular forms near the cusp.

## Green function and critical points

In $w=z/\alpha$, with $T=\Im\tau$, the zero-mean solution to $-\Delta G=2\pi(\delta_0-1/A)$ is

$$
G(z)=-\log\left|\frac{\vartheta_1(\pi w,e^{\pi i\tau})}{\eta(\tau)}\right|
+\frac{\pi(\Im w)^2}{T}.
$$

Here $\eta$ is the Dedekind eta function. The horizontal average at $0\le v=\Im w/T\le1$ is $\pi T(v^2-v+1/6)$, giving zero average over the whole cell. The trace of the Hessian away from the pole is $2\pi/A$. Its traceless part follows by taking the real part of $(\wp(w;1,\tau)+\eta_1-\pi/T)\,dw^2$.

[Lin and Wang](https://arxiv.org/abs/math/0608358) analyze the dependence of critical points on the modulus. On a square lattice the center is a minimum and the two axial half periods are saddles. For $\tau=e^{i\pi/3}$ the three half periods are saddles, and the two triangle centers are minima. The tests check stationarity and the Hessian signatures, without assuming a global classification from local data.

## Accuracy and reproducibility

Reduce into the central cell before summing. The factors $Qe^{\pm2\pi i w}$ have magnitude at most $e^{-\pi\sqrt{3}/2}<0.066$. Summing 22 terms puts the first omitted term even in the normalized derivative series, with its $n^2$ weight and $16\pi^3$ prefactor, below $2\times10^{-21}$. Roundoff, coordinate cancellation near poles and rescaling can dominate this truncation. Exponential expressions for the trigonometric terms avoid overflow on tall cells. Evaluation rejects nonfinite inputs, unresolved lattice poles, shifts of $2^{40}$ periods or more in a reduction step and out-of-range results. A very tall cell can have representable potential and unrepresentable $j$. This is floating-point arithmetic. Use [FLINT's rigorous modular functions](https://flintlib.org/doc/acb_modular/index.html) for enclosure calculations.

[The checks](tests/check_flat_torus.cpp) include basis changes, the addition theorem, the Legendre relation, finite differences, averaging and high aspect ratios. Reproduce the independent constants with mpmath at 60 digits.

```python
import mpmath as m
m.mp.dps = 60
a, t, w = m.mpc(1.2, -.3), m.mpc(.31, 1.07), m.mpc(.13, -.25)
p, q = m.pi, m.expjpi(t)
logtheta = lambda x: m.log(m.jtheta(1, p*x, q))
eta1 = -p*p*m.jtheta(1, 0, q, 3)/(3*m.jtheta(1, 0, q, 1))
print((-m.diff(logtheta,w,2)-eta1)/a**2, -m.diff(logtheta,w,3)/a**3)
print((m.diff(logtheta,w)+eta1*w)/a, 1728*m.kleinj(t))
print(-m.re(logtheta(w))+m.log(abs(m.eta(t)))+p*w.imag**2/t.imag)
```

[Recent work on discrete period matrices and homological quasi-trees](https://arxiv.org/abs/2506.02317) studies periods on embedded graphs. A useful follow-up would measure convergence of the Green kernel away from its singularity under mesh refinement. For multiple handles see [higher-genus periods and Riemann theta functions](jacobian.md). Mesh discretization error bounds for the Green potential remain open.
