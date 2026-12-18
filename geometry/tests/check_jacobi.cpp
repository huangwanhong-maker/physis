#include <physis/geometry/jacobi.hpp>
#include <physis/geometry/conformal.hpp>
#include <physis/geometry/hyperbolic.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace pg=physis::geometry;
namespace {
using calx::verification::Suite;
using P=pg::Point<2>;
using V=pg::Point<3>;
using Four=pg::Point<4>;
constexpr double pi=std::numbers::pi;

template<class F> bool rejected(F f) {
  try { f(); }
  catch (const std::logic_error&) { return true; }
  return false;
}

template<std::size_t n>
double error(const pg::Point<n>& p,const pg::Point<n>& q) {
  double r=0;
  for (std::size_t i=0; i<n; ++i) r=std::hypot(r,p[i]-q[i]);
  return r;
}

void straight(Suite& s) {
  const pg::Euclidean<2> plane;
  const auto f=pg::jacobi_flow(plane,{.2,-.6},{.4,.1},-2,4);
  const P dx{1.,.1},du{.3,-.4};
  s.check("Negative affine interval",error(f.position,{-.6,-.8}),1e-15);
  s.check("Flat separation",error(f.propagate(dx,du).separation,{.4,.9}),1e-15);
  s.check("Flat rate",error(f.propagate(dx,du).rate,du),1e-15);
  s.check("Flat signed volume",f.signed_volume()-1.,1e-15);
  const auto z=pg::jacobi_flow(pg::PolarPlane{},{2.,.3},{.6,.2},0.,1);
  s.check("Zero interval has identity exp derivative",z.signed_volume()-1.,0.);
  s.check("Zero interval returns coordinate data",error(z.coordinate_variation(dx,du),pg::phase(dx,du)),1e-15);
  // A radial line from r=2 to r=5 rescales angular vector components by 2/5.
  const auto radial=pg::jacobi_flow(pg::PolarPlane{},{2.,.3},{1.,0.},3.,128);
  s.check("Flat in polar coordinates",radial.signed_volume()-1.,3e-10);
  s.check("Angular component in polar coordinates",radial.parallel({0,1})[1]-.4,3e-10);
  s.check("Polar chart coordinate Jacobian",pg::determinant(radial.exp_differential())-.4,3e-10);
}

void sphere(Suite& s) {
  const pg::RoundSphere g{2.5};
  constexpr P x{pi/2,.3},u{0.,.8};
  const double t=2.3,w=u[1];
  auto integrate=[&](std::size_t steps) { return pg::jacobi_flow(g,x,u,t,steps); };
  const auto r=integrate(256);
  s.check("Sphere transverse separation response",r.A[0][0]-std::cos(w*t),5e-11);
  s.check("Sphere transverse rate response",r.B[0][0]-std::sin(w*t)/w,5e-11);
  s.check("Sphere bending towards geodesic",r.C[0][0]+w*std::sin(w*t),5e-11);
  s.check("Sphere longitudinal separation",r.B[1][1]-t,2e-14);
  s.check("Sphere volume",r.signed_volume()-std::sin(w*t)/(w*t),5e-11);
  const auto coarse=integrate(16),fine=integrate(32);
  s.check("Fourth order of separation",calx::verification::order(
    std::abs(coarse.A[0][0]-std::cos(w*t)),std::abs(fine.A[0][0]-std::cos(w*t)))-4.,.08);
  const auto focus=pg::jacobi_flow(g,x,u,pi/w,512);
  s.check("First conjugate point",focus.signed_volume(),3e-11);
  s.require("Orientation after first conjugate point",pg::jacobi_flow(g,x,u,4.,128).signed_volume()<0);
  // The orthonormal meridional and eastward frame rotates with the
  // connection cos(theta) d(phi) on a latitude.
  const double theta=.94;
  const auto circle=[=](auto t) {
    using std::sin;
    using T=decltype(t);
    return std::array<T,2>{theta,t+.35*sin(t)};
  };
  const auto p=pg::transport_along(g,circle,0.,2*pi,512);
  const auto q=pg::transport_along(g,circle,2*pi,0.,512);
  const double angle=-2*pi*std::cos(theta);
  s.check("Latitude holonomy under nonuniform speed",
    error(p({1.,0.}),{std::cos(angle),std::sin(angle)/std::sin(theta)}),4e-10);
  s.check("Reversing prescribed path",error(q(p(u)),u),3e-11);
  s.check("Transport along a point",error(pg::transport_along(g,circle,0.,0.,2)(u),u),0.);
}

void negative_curvature(Suite& s) {
  const pg::PoincareBall<3> h(2.1);
  const V x{.13,-.17,.28},y{-.25,.37,.14},v{-.2,.5,.36};
  const auto u=h.log_map(x,y);
  const auto r=pg::jacobi_flow(h,x,u,1.,256);
  const double t=h.distance(x,y)/h.radius();
  s.check("Closed form exponential in Poincare ball",error(y,r.position),4e-11);
  s.check("Closed form geodesic transport",error(h.parallel_transport(x,y,v),r.parallel(v)),4e-11);
  s.check("Hyperbolic three-volume",r.signed_volume()-std::pow(std::sinh(t)/t,2),1e-10);
  const auto defect=r.defect();
  s.check("Geodesic carries its tangent",defect.tangent,4e-12);
  s.check("Hyperbolic transport isometry",defect.isometry,3e-9);
  s.check("Hyperbolic Wronskian",defect.wronskian,3e-9);
  const auto back=pg::jacobi_flow(h,r.position,r.velocity,-1.,256);
  const auto f=r.propagate(u,v);
  const auto b=back.propagate(f.separation,f.rate);
  s.check("Reversal returns both Jacobi initial data",error(b.separation,u)+error(b.rate,v),3e-10);
}

// The metric induced on (x,y,xy) has off-diagonal terms and variable curvature.
struct Saddle {
  static constexpr std::size_t n=2;
  template<class T> pg::Matrix<T,n> operator()(const std::array<T,n>& p) const {
    const auto [x,y]=p;
    return {{{1.+y*y,x*y},{x*y,1.+x*x}}};
  }
};

void variations(Suite& s) {
  const Saddle g;
  const P x{.2,-.5},u{.7,.65};
  constexpr double t=1.35;
  const auto f=pg::tidal_operator(pg::levi_civita(g,x),u);
  const auto k=pg::curvature(g,x);
  double tidal=0;
  for (int i=0; i<2; ++i)
    for (int b=0; b<2; ++b) {
      double v=0;
      for (int j=0; j<2; ++j)
        for (int a=0; a<2; ++a) v+=k.Riemann[i][j][a][b]*u[j]*u[a];
      tidal=std::hypot(tidal,f[i][b]-v);
    }
  s.check("Tidal operator vs full Riemann tensor",tidal,2e-15);
  // Differentiate the coordinate flow of the separate Dormand-Prince
  // geodesic integrator. No curvature or covariant rates enter this check.
  const auto r=pg::jacobi_flow(g,x,u,t,256);
  double variation=0;
  for (int j=0; j<4; ++j) {
    pg::Phase<2> d{};
    d[j]=1;
    const auto v=r.coordinate_variation(pg::position<2>(d),pg::velocity<2>(d));
    auto endpoint=[&](double h) {
      auto z=pg::phase(x,u);
      z[j]+=h;
      pg::geodesic_step(g,z,t,pg::Stepper::dopri5,{1e-14,1e-14});
      return z;
    };
    constexpr double h=2e-4;
    const auto a=endpoint(-2*h),b=endpoint(-h),c=endpoint(h),e=endpoint(2*h);
    for (int i=0; i<4; ++i)
      variation=std::hypot(variation,(a[i]-8*b[i]+8*c[i]-e[i])/(12*h)-v[i]);
  }
  s.check("Full coordinate phase differential vs finite differences",variation,2e-9);
  s.check("Wronskian on a saddle",r.defect().wronskian,4e-10);
}

// Unit equatorial radius, WGS84 flattening, geodetic latitude and longitude.
struct Ellipsoid {
  static constexpr std::size_t n=2;
  template<class T> pg::Matrix<T,n> operator()(const std::array<T,n>& x) const {
    using std::sin;
    using std::cos;
    constexpr double f=1./298.257223563,e2=f*(2-f);
    const auto h=1.-e2*sin(x[0])*sin(x[0]);
    pg::Matrix<T,n> m{};
    m[0][0]=(1.-e2)*(1.-e2)/(h*h*h);
    m[1][1]=cos(x[0])*cos(x[0])/h;
    return m;
  }
  P unit(const P& x,double azimuth) const {
    const auto g=(*this)(x);
    return {std::cos(azimuth)/std::sqrt(g[0][0]),std::sin(azimuth)/std::sqrt(g[1][1])};
  }
};

void geographic(Suite& s) {
  // Independent GeographicLib geod_gendirect in PROJ 9.5.1. See jacobi.md.
  constexpr double rad=pi/180.,az=61.*rad,t=1.2345;
  const P x{33.*rad,-15.*rad};
  const P y{34.32329544164612*rad,73.00961438725223*rad};
  const Ellipsoid g;
  const auto r=pg::jacobi_flow(g,x,g.unit(x,az),t,256);
  const auto v=g.unit(x,az+pi/2),w=g.unit(y,117.3628789208031*rad+pi/2);
  const auto p=r.propagate(v,{}),q=r.propagate({},v);
  s.check("GeographicLib ellipsoid endpoint",error(r.position,y),7e-11);
  s.check("GeographicLib final transverse direction",error(r.parallel(v),w),7e-11);
  s.check("GeographicLib reduced length m12",pg::contract(g(y),w,q.separation)-.9437276232510362,7e-11);
  s.check("GeographicLib scale M12",pg::contract(g(y),w,p.separation)-.3292301615188171,7e-11);
  s.check("GeographicLib scale M21",pg::contract(g(y),w,q.rate)-.32930014237919997,7e-11);
}

struct Minkowski {
  static constexpr std::size_t n=4;
  template<class T> pg::Matrix<T,n> operator()(const std::array<T,n>&) const {
    pg::Matrix<T,n> g{};
    g[0][0]=-1.;
    g[1][1]=g[2][2]=g[3][3]=1.;
    return g;
  }
};

// Harte & Drivas (2012), equations (3.90)–(3.93), in Brinkmann coordinates.
struct PlaneWave {
  static constexpr std::size_t n=4;
  double horizontal=1.;
  template<class T> pg::Matrix<T,n> operator()(const std::array<T,n>& p) const {
    pg::Matrix<T,n> g{};
    g[0][0]=horizontal*p[2]*p[2]-p[3]*p[3];
    g[0][1]=g[1][0]=-1.;
    g[2][2]=g[3][3]=1.;
    return g;
  }
};

void optics(Suite& s) {
  const Four observer{.5,1,0,0},e1{0,0,1,0},e2{0,0,0,1};
  constexpr double t=3.4;
  const auto r=pg::jacobi_flow(PlaneWave{},{},{1.,0,0,0},t,512);
  const auto beam=pg::null_screen(r,observer,e1,e2);
  s.check("Vacuum plane wave defocusing",beam.matrix[0][0]-std::sinh(t),1e-9);
  s.check("Vacuum plane wave focusing",beam.matrix[1][1]-std::sin(t),1e-10);
  s.require("Negative image parity after the first caustic",beam.signed_area<0);
  s.check("Plane wave inverse van Vleck determinant",r.signed_volume()-std::sin(t)*std::sinh(t)/(t*t),1e-10);
  s.check("Area distance for negative parity",beam.angular_diameter_distance-
    std::sqrt(std::abs(std::sin(t)*std::sinh(t))),6e-10);
  s.check("Plane wave Wronskian",r.defect().wronskian,1e-10);
  const auto rescaled=pg::jacobi_flow(PlaneWave{},{},{2.5,0,0,0},t/2.5,512);
  s.check("Affine normalization cancels in the screen",pg::null_screen(rescaled,observer,e1,e2).signed_area-
    beam.signed_area,3e-12);

  // Rotate both screen axes. The singular values should stay fixed.
  const auto rotated=pg::null_screen(r,observer,{0,0,.6,.8},{0,0,-.8,.6});
  s.check("Screen principal axes after rotation",std::hypot(rotated.major-std::sinh(t),
    rotated.minor-std::abs(std::sin(t))),1e-9);
  s.check("Rotation preserves signed area",rotated.signed_area-beam.signed_area,1e-13);
  // Isotropic plane wave, equations (3.85)–(3.87). Both axes vanish
  // at pi and both change sign, so the area stays positive across pi.
  auto isotropic=[&](double time) {
    return pg::null_screen(pg::jacobi_flow(PlaneWave{-1.},{},{1.,0,0,0},time,512),observer,e1,e2);
  };
  s.require("Even caustic multiplicity preserves parity",isotropic(3.).signed_area>0 &&
    isotropic(3.3).signed_area>0);
  s.check("Both axes focus at an even caustic",isotropic(pi).major,5e-11);
  s.check("Point source at the observer",isotropic(0.).major,0.);

  // Flat dust FLRW with a(eta)=eta^2, a_o=1. For unit observed
  // frequency on a past-directed ray, d eta / d lambda = -1/a^2.
  const auto g=pg::conformal_metric(Minkowski{},[](const auto& x) {
    using std::log;
    return 2.*log(x[0]);
  });
  const Four u{1.,0.,0.,0.},k{-1.,.8,.6,0.};
  const double eta=.75,a=eta*eta,lambda=(1.-std::pow(eta,5))/5.;
  const auto flrw=pg::jacobi_flow(g,u,k,lambda,512);
  const Four emitter{1./a,0,0,0};
  const auto image=pg::null_screen(flrw,u,{0.,-.6,.8,0.},e2);
  s.check("Dust FLRW conformal endpoint",error(flrw.position,{eta,.8*(1.-eta),.6*(1.-eta),0.}),2e-11);
  s.check("Dust FLRW redshift factor",pg::redshift_factor(flrw,u,emitter)-1./a,5e-11);
  s.check("Dust FLRW angular diameter distance",image.angular_diameter_distance-a*(1.-eta),2e-11);
  s.check("Dust FLRW isotropic screen",std::hypot(image.matrix[0][0]-image.matrix[1][1],
    image.matrix[0][1])+std::abs(image.matrix[1][0]),2e-12);
}

void invalid(Suite& s) {
  const auto inf=std::numeric_limits<double>::infinity();
  const auto g=pg::PolarPlane{};
  s.require("Singular starting point",rejected([&]{pg::jacobi_flow(g,{},{},1.,4);}));
  s.require("Invalid tangent even at zero interval",rejected([&]{pg::jacobi_flow(g,{1.,0.},{inf,0.},0.,1);}));
  s.require("No zero step count",rejected([&]{pg::jacobi_flow(g,{1.,0.},{},0.,0);}));
  s.require("No infinite interval",rejected([&]{pg::jacobi_flow(g,{1.,0.},{},inf,4);}));
  s.require("Transport checks the endpoint",rejected([&]{
    pg::transport_along(g,[](auto t){return std::array{1.-t,t};},0.,1.,8);
  }));
  const Four o{1.,0,0,0},e{0,0,1.,0},h{0,0,0,1.};
  const auto f=pg::jacobi_flow(Minkowski{},{},{1.,1.,0,0},1.,8);
  s.require("Reject unrepresentable screen area",rejected([&]{
    pg::null_screen(pg::jacobi_flow(Minkowski{},{},{1.,1.,0,0},1e-200,8),o,e,h);
  }));
  s.require("Reject duplicate screen vectors",rejected([&]{pg::null_screen(f,o,e,e);}));
  s.require("Reject longitudinal screen vector",rejected([&]{pg::null_screen(f,o,{0.,1.,0.,0.},h);}));
  s.require("Reject invalid observer",rejected([&]{pg::null_screen(f,e,e,h);}));
  s.require("Reject inconsistent time orientation",rejected([&]{pg::redshift_factor(f,o,{-1.,0.,0.,0.});}));
  s.require("Reject timelike ray",rejected([&]{
    pg::null_screen(pg::jacobi_flow(Minkowski{},{},o,1.,8),o,e,h);
  }));
  s.require("Reject zero ray",rejected([&]{
    pg::null_screen(pg::jacobi_flow(Minkowski{},{},{},1.,8),o,e,h);
  }));
}
}  // namespace

int main() {
  Suite s;
  straight(s);
  sphere(s);
  negative_curvature(s);
  variations(s);
  geographic(s);
  optics(s);
  invalid(s);
  return s.done();
}
