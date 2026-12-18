# From an observer to a polarized ray in curved spacetime

[`geodesic_transfer.hpp`](include/physis/radiation/geodesic_transfer.hpp) connects [geodesic and Jacobi transport](../geometry/jacobi.md) with [polarized radiative transfer](polarized_transfer.md). One trace provides the sampled path, the transported polarization axes, the frequency and length factors for a moving fluid, and the angular map of an infinitesimal beam. The same samples can be reused at multiple frequencies in the geometric-optics limit.

## A pixel at two frequencies

This example puts a static camera at radius 12 gravitational lengths in the Schwarzschild exterior. It observes an emitting layer with a power-law electron population plus a cold rotating component. Use C++20 and link `physis::radiation` and `physis::spacetime` for this example.

```cpp
#include <physis/radiation/geodesic_transfer.hpp>
#include <physis/spacetime/models.hpp>
#include <cmath>
#include <iostream>
#include <numbers>

int main() {
  using namespace physis::radiation;
  const physis::spacetime::Schwarzschild metric{1.};
  const double r=12., s=std::sqrt(1.-2./r);
  const RayCamera camera{
    {0.,r,std::numbers::pi/2.,0.},
    {1./s,0.,0.,0.}, {0.,-s,0.,0.},
    {0.,0.,1./r,0.}, {0.,0.,0.,1./r}
  };
  const RayGrid grid{5.,96,1e10};
  auto ray=trace_ray(metric,camera.pixel(.08,-.04),grid,[](const RayPoint& p) {
    RayVector fluid{1./std::sqrt(-p.metric[0][0]),0.,0.,0.};
    return PlasmaFrame{fluid,RayVector{0.,0.,1.,0.}};
  });
  std::cout << ray.flow.position[1] << ' ' << ray.angular_diameter_m() << '\n';

  auto plasma=[](const RaySample&,double hz) {
    auto c=power_law_synchrotron(hz,2.3e11,3.,1e-25,1e-11);
    c.rho[2]=cold_faraday_v(hz,1e12,1e-5);
    return c;
  };
  for (double hz : {2.3e11,3.45e11}) {
    auto image=ray.transfer(hz,plasma);
    auto stokes=image.observed;
    std::cout << hz << ' ' << stokes.I << ' ' << stokes.linear()/stokes.I
              << ' ' << stokes.evpa() << '\n';
  }
}
```

Here one geometric length is 10¹⁰ m. All dimensional spacetime coordinates, the gravitational length GM/c² and the affine interval use this same unit. The medium remains static throughout the traced interval and uses the projected polar coordinate axis as its local +Q direction. For the synchrotron prescription this corresponds to a sky-projected magnetic field perpendicular to that axis. The cold component has density 10¹² m⁻³ and signed field along photon propagation 10⁻⁵ T. These illustrative normalizations specify a transfer problem without a dynamical model for the gas.

The ray reaches radius 7.46309. Its angular diameter distance rounds to 5.00 × 10¹⁰ m. The three transfer outputs have the following approximate values.

| Frequency | I in W m⁻² sr⁻¹ Hz⁻¹ | Linear fraction | EVPA in radians |
| --- | ---: | ---: | ---: |
| 230 GHz | 3.30146 × 10⁻¹⁵ | 0.659142 | 0.108352 |
| 345 GHz | 2.82304 × 10⁻¹⁵ | 0.729000 | 0.049932 |

## Geometry and conventions

Use one smooth four-dimensional chart with signature (−,+,+,+), c = 1 and a metric compatible with the second derivatives used by `geometry::jacobi_flow`. All input vectors are contravariant in that chart. `RayCamera` holds the event and an orthonormal tetrad. Its velocity defines the time orientation. Its sight axis points toward the source. The last two axes define the observer's ordered screen.

* `pixel(x,y)` uses pinhole slopes in units of focal length. For sight n and screen f,h, its direction is (n + xf + yh)/√(1+x²+y²). The same shortest spatial rotation carries the two screen axes to the new direction. Positive screen angles run from the first axis to the second. Check handedness when importing emission, Faraday or circular polarization coefficients.
* The affine coordinate λ increases from zero at the camera into the past. The initial tangent K = n − uₒ has K·uₒ = 1. The endpoint `flow.velocity` follows that convention. In the plasma callback `point.photon` is the **future** photon k = −K. A ray with this normalization has observer energy Eₒ = 1.
* At each midpoint the frame callback returns the unit four-velocity u and optionally an axis for +Q. With E = −k·u > 0, the frequency ratio g = Eₒ/E, comoving frequency ν = νₒ/g, spatial propagation direction d = k/E − u and comoving length Δℓ = E Δλ × `metres_per_unit` follow directly. These relations include both gravitational shift and fluid motion.
* Let b be either parallel-transported screen axis. The fluid representative e = b + (u·b) k/E satisfies e·u = e·k = 0. Adding a multiple of the null tangent preserves screen inner products. The code checks the resulting tetrad before removing small numerical drift. A supplied +Q axis a gives χ = atan2(a·e₂, a·e₁). Its normalization and its components along k and u drop out. Omit the axis if the coefficients already use the transported screen. A vanishing projection is ambiguous and rejected.
* `trace_ray` calls the fluid model from observer to source. Stored `samples` and `transfer` traverse the path from source to observer. This order matters whenever adjacent transfer matrices fail to commute. The optional far-boundary Stokes vector must already use the transported observer screen and observer-frequency intensity convention. A local boundary intensity would require multiplication by its own g³. Each slab adds its own g³-weighted emission.

The half-interval solves share geodesic, parallel-frame and Jacobi integration stages. Their parallel maps and full four-block covariant variations compose in the order of traversal. `flow` contains the final beam data at the far **face**. The sample nearest that face lies half an interval closer to the camera. `optics.matrix` maps infinitesimal sky angles about the chosen pixel to endpoint separations in the parallel screen. It takes offsets on the pixel's own tangent plane. The determinant gives signed area per solid angle in squared geometric length units. `angular_diameter_m()` scales the square root of its absolute value to metres.

Surface brightness already follows invariant transfer. For an image integrate I over the observer's solid angle, using dΩ = dx dy/(1+x²+y²)³ᐟ² for pinhole slopes. Applying the optical determinant to I again would count focusing twice. To combine Q and U over an extended image, first specify how each local screen is related to the analysis basis.

## Accuracy and limits

`RayGrid{affine_depth, segments, metres_per_unit, steps_per_half, tolerance}` uses equal affine cells. The defaults after the first two arguments are 1, 1 and 10⁻⁶. Increase `steps_per_half` to refine the fourth-order RK4 geometry between a face and its midpoint. Increase `segments` to resolve variations of emissivity, opacity, frequency and basis. Smooth profiles give second-order midpoint transfer. Align discontinuities with faces when possible.

`max_null_error` monitors |K·K|/Eₒ² at faces and midpoints reached by the integration. `max_frame_error` records the largest absolute inner-product residual of the camera, transported frames and fluid frames. Exceeding `tolerance` throws. The camera tetrad and fluid velocity have separate 10⁻¹⁰ normalization checks. Strong boosts, a coordinate singularity or cancellation in a nearly longitudinal projected axis can cost accuracy. Inspect `flow.defect()` and refine both discretizations until the required observables converge. Small defects alone cannot certify endpoint accuracy or a caustic's parity.

The far face is specified by affine depth. The caller chooses this depth within a regular chart. There is no event search for a surface, horizon or caustic, and a fixed step can cross a singularity undetected. The model neglects refraction, scattering between rays, diffraction and feedback on the fluid. Time-dependent media can use the sampled coordinate time. The plasma prescription, physical domain, boundary conditions and any finite-beam or instrument averaging are caller inputs.

## Independent checks

[The C++ checks](tests/check_geodesic_transfer.cpp) include a transverse Lorentz boost, a foreground rotating screen, two flat-coordinate representations of an inertial polarization axis and the following nontrivial comparisons.

* In flat spacetime with axes twisted by ωz the connection rotates the screen components. For an emitting axis fixed in the chart, direct integration gives Q+iU = 0.6 ∫₀ᴸ exp(2iωz) dz. For an axis fixed in inertial space the rotation disappears.
* In the flat slicing of de Sitter spacetime with scale factor exp(Ht) and observer at t = 0, a = 1 − Hλ, comoving radial coordinate = λ/a, g = a and D_A = λ in geometric units. A unit proper emissivity gives I = (L − HL² + H²L³/3) × `metres_per_unit`. Halving the cell width divides the intensity error by four.
* In Kerr spacetime the oblique ray below uses M = 1, a = 0.65, a static camera, rotating gas and all four Stokes components. The independent calculation uses SciPy DOP853, complex-step metric derivatives and endpoint differences of neighboring rays in place of Jacobi integration. A continuous backward-in-λ ODE integrates the source and opacity toward the camera. At 64 cells the absolute radius error is about 2.3 × 10⁻¹¹. The maximum Stokes error is 4.42 × 10⁻⁶, compared with 1.77 × 10⁻⁵ at 32 cells. The finite-difference optical matrix at angular step 10⁻⁵ gives D_A ≈ 4.999981327.

The script prints the endpoint and screen, the differential at three angular steps and the four observer intensities followed by scalar optical depth and signed rotation depth. The script uses k as its **past** tangent and therefore E = u·k.

```python
import numpy as np
from scipy.integrate import solve_ivp
np.set_printoptions(precision=16)
def metric(x):
    _,r,t,_ = x
    a = .65
    h = np.sin(t)**2
    s = r*r + (a*np.cos(t))**2
    g = np.zeros((4,4),dtype=x.dtype)
    g[0,0] = 2*r/s-1
    g[0,3] = g[3,0] = -2*r*a*h/s
    g[1,1] = s/(r*r-2*r+a*a)
    g[2,2] = s
    g[3,3] = (r*r+a*a+2*r*a*a*h/s)*h
    return g
def rhs(t,z):
    x,k,f,h = z.reshape(4,4)
    dg = np.array([metric(x+1j*1e-24*v).imag/1e-24 for v in np.eye(4)])
    lower = .5*(dg.transpose(2,0,1)+dg.transpose(1,2,0)-dg)
    conn = np.linalg.solve(metric(x),np.einsum('ijk,j->ik',lower,k))
    return np.r_[k,-conn@k,-conn@f,-conn@h]
def pixel(basis,dx,dy):
    n,f,h = basis
    l = np.sqrt(1+dx*dx+dy*dy)
    p = (n+dx*f+dy*h)/l
    return p,f-dx/(l+1)*(n+p),h-dy/(l+1)*(n+p)
x0=np.array([0.,10.,1.12,.15])
g0=metric(x0)
u=np.array([1/np.sqrt(-g0[0,0]),0,0,0])
n=np.array([0,-1/np.sqrt(g0[1,1]),0,0])
f=np.array([0,0,1/np.sqrt(g0[2,2]),0])
h=np.array([-g0[0,3]/g0[0,0],0,0,1])
h/=np.sqrt(h@g0@h)
central=pixel((n,f,h),.28,-.21)
def ray(dx,dy):
    n,f,h = pixel(central,dx,dy)
    return solve_ivp(rhs,[0,5],np.r_[x0,n-u,f,h],method='DOP853',rtol=1e-13,atol=2e-15,dense_output=True).sol
path=ray(0.,0.)
x,k,f,h=path(5).reshape(4,4)
print('endpoint',x,'past tangent',k,'f',f,'h',h)
for eps in [.0001,.00005,.00001]:
    cols=[]
    for i in range(2):
        a=eps*np.eye(2)[i]
        cols.append((ray(*a)(5)[:4]-ray(*-a)(5)[:4])/(2*eps))
    M=np.array([f,h])@metric(x)@np.array(cols).T
    print('map',M,np.sqrt(np.abs(np.linalg.det(M))))
def transfer(lam,S):
    x,k,f,h=path(lam).reshape(4,4)
    g=metric(x)
    u=np.array([1,0,0,.055])
    u=u/np.sqrt(-(u@g@u))
    E=u@g@k
    axis=np.array([0,.31,1.,.45])
    F=f-(f@g@u)/E*k
    H=h-(h@g@u)/E*k
    chi=np.arctan2(axis@g@H,axis@g@F)
    c,s=np.cos(2*chi),np.sin(2*chi)
    R=np.array([[c,-s,0],[s,c,0],[0,0,1]])
    j=np.array([.3,.12,-.07,.015])*E**(-1.2)
    a=np.array([.2,.04,.03,-.008])*E**(-1.8)
    rho=R@np.array([-.11,.14,.35])*E**(-2.)
    P=S[1:4]
    return -E*np.r_[j[0]/E**3-a[0]*S[0]-(R@a[1:])@P,
             R@j[1:]/E**3-a[0]*P-S[0]*(R@a[1:])+np.cross(rho,P),a[0],rho[2]]
value=solve_ivp(transfer,[5,0],[.15,.06,.03,-.03,0,0],method='DOP853',rtol=1e-13,atol=2e-15)
print('observed',value.y[:,-1])
```

## Related methods

[The Sachs treatment of a light bundle](https://arxiv.org/abs/0911.2244) follows its transverse deformation. [Bilocal geodesic operators](https://arxiv.org/abs/1811.10284) describe variations at both endpoints. Here the full variational map provides the beam, and an explicitly transported screen carries the polarization reference. [ipole](https://arxiv.org/abs/1712.03057) transports a coherency tensor and solves the local Stokes equations in the plasma frame. [The EHT code comparison](https://arxiv.org/abs/2303.12004) examines agreement between complete polarized ray tracers. Recent work explores [accuracy and performance of Kerr polarization transport](https://arxiv.org/abs/2511.07762) and [GPU imaging of analytic and simulated plasma with KPolaris](https://arxiv.org/abs/2609.26298). The checks here concern individual rays and their differential optics. A full image comparison would also require matched fluid data, basis conventions, camera geometry and numerical resolution.
