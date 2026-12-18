#include <physis/geometry/geodesic_shooting.hpp>
#include <physis/geometry/hyperbolic.hpp>
#include <calx/verification/check.hpp>

#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace pg=physis::geometry;
namespace {
using calx::verification::Suite;
using pg::ShootingStatus;
using P=pg::Point<2>;
constexpr double pi=std::numbers::pi;

double error(P u,P v) { return std::hypot(u[0]-v[0],u[1]-v[1]); }
template<class F> bool rejected(F f) {
  try { f(); }
  catch (const std::logic_error&) { return true; }
  return false;
}
struct Skew {
  static constexpr std::size_t n=2;
  template<class T> pg::Matrix<T,n> operator()(const std::array<T,n>&) const {
    return {{{1e-12,.3},{.3,1e12}}};
  }
};

void flat(Suite& s) {
  const auto p=pg::shoot_geodesic(Skew{},{},{1.e6,-2.e-6},{});
  s.require("Anisotropic affine metric closes in one step",p.converged() && p.iterations==1);
  s.check("Oblique frame length",p.length-std::sqrt(3.8),2e-14);
  s.check("Physical stretches on a skew grid",std::hypot(p.minimum_stretch-1,p.maximum_stretch-1),2e-14);
  const auto q=pg::shoot_geodesic(pg::RoundSphere{}, {1.,.4},{1.,.4},{});
  const auto variation=q.variation({.2,.3},{-.1,.8});
  s.require("Zero length is regular for exp and nonsmooth for distance",
            q.converged() && q.length==0 && !variation.length);
  s.check("Coincident points have velocity differential dy-dx",
          error(variation.initial_velocity,{-.3,.5}),1e-15);

  const P x{1.2,.2},y{3.4,1.1};
  const double delta=y[1]-x[1];
  const auto shot=pg::shoot_geodesic(pg::PolarPlane{},x,y,{});
  s.require("Straight line in polar coordinates",shot.converged() && shot.refinements>0);
  const P exact{y[0]*std::cos(delta)-x[0],y[0]*std::sin(delta)/x[0]};
  s.check("Polar line direction",error(shot.flow.initial_velocity,exact),1e-9);
  s.check("No artificial polar chart conditioning",shot.minimum_stretch-1.,1e-9);
}

// Great circle by projection of the opposite endpoint onto the tangent
// plane. Colatitude and longitude components at the starting endpoint.
P velocity(P x,P y) {
  const double d=y[1]-x[1];
  const double c=std::cos(x[0])*std::cos(y[0])+std::sin(x[0])*std::sin(y[0])*std::cos(d);
  const double a=std::acos(c),r=a/std::sin(a);
  return {r*(std::cos(x[0])*std::sin(y[0])*std::cos(d)-std::sin(x[0])*std::cos(y[0])),
          r*std::sin(y[0])*std::sin(d)/std::sin(x[0])};
}

void sphere(Suite& s) {
  const pg::RoundSphere g{2.3};
  const P x{1.2,.1},y{.87,1.4};
  const auto shot=pg::shoot_geodesic(g,x,y,{});
  s.require("Round sphere closes",shot.converged());
  const auto u=velocity(x,y);
  const double angle=std::hypot(u[0],std::sin(x[0])*u[1]);
  s.check("Spherical tangent",error(shot.flow.initial_velocity,u),3e-10);
  s.check("Physical length on scaled sphere",shot.length-g.radius*angle,5e-10);
  s.check("Longitudinal differential",shot.maximum_stretch-1.,5e-10);
  s.check("Transverse differential",shot.minimum_stretch-std::sin(angle)/angle,5e-10);
  auto replay=pg::phase(x,shot.flow.initial_velocity);
  pg::geodesic_step(g,replay,1.,pg::Stepper::dopri5,{1e-14,1e-14});
  s.check("Independent Dormand-Prince replay",error(pg::position<2>(replay),y),3e-10);

  const P dx{.23,-.16},dy{-.17,.31};
  const auto v=shot.variation(dx,dy);
  auto opposite=[&](double h) {
    const P p{x[0]+h*dx[0],x[1]+h*dx[1]},q{y[0]+h*dy[0],y[1]+h*dy[1]};
    const auto a=velocity(p,q),b=velocity(q,p);
    return std::array<double,5>{a[0],a[1],-b[0],-b[1],std::sqrt(pg::contract(g(p),a,a))};
  };
  constexpr double h=1.e-5;
  auto derivative=opposite(h);
  const auto negative=opposite(-h);
  for (int i=0; i<5; ++i) derivative[i]=(derivative[i]-negative[i])/(2*h);
  s.check("Both endpoints moving, initial tangent",error(v.initial_velocity,{derivative[0],derivative[1]}),5e-10);
  s.check("Both endpoints moving, final tangent",error(v.final_velocity,{derivative[2],derivative[3]}),5e-10);
  s.check("Boundary first variation of length",v.length.value()-derivative[4],5e-10);

  const P equator{pi/2.,0.};
  const auto long_arc=pg::shoot_geodesic(g,equator,{pi/2.,4.},{});
  s.require("Unwrapped longitude follows the requested long arc",
    long_arc.converged() && long_arc.length>g.radius*pi && long_arc.flow.signed_volume()<0);
  const auto antipode=pg::shoot_geodesic(g,equator,{pi/2.,pi},{0,pi});
  s.require("Exact closure alone cannot pass at a conjugate point",
            antipode.residual<1e-10 && antipode.status==ShootingStatus::ill_conditioned);
  s.require("Unresolved variation refused",rejected([&]{ antipode.variation({},{}); }));
  pg::ShootingOptions limited;
  limited.coarse_steps=4;
  limited.max_refinements=0;
  const auto coarse=pg::shoot_geodesic(g,equator,{pi/2.,2.},{0.,2.},limited);
  s.require("Exact closure with coarse differential fails refinement",
            coarse.residual<1e-14 && coarse.status==ShootingStatus::underresolved);
  const double span=pi-.001;
  const auto close=pg::shoot_geodesic(g,equator,{pi/2.,span},{0.,span});
  s.require("Nearby regular endpoint uses increased resolution",close.converged() && close.steps>=512);
  s.check("Almost conjugate transverse stretch",close.minimum_stretch-std::sin(span)/span,5e-12);
  pg::ShootingOptions guarded;
  guarded.minimum_rcond=.001;
  s.require("Application condition threshold",
    pg::shoot_geodesic(g,equator,{pi/2.,span},{0.,span},guarded).status==ShootingStatus::ill_conditioned);
}

void ball(Suite& s) {
  const pg::PoincareBall<2> g;
  const P x{.7,0.},y{-.7,.1};
  const auto r=pg::shoot_geodesic(g,x,y,{});
  s.require("Backtracking across a long hyperbolic arc",r.converged() && r.backtracks>0);
  s.check("Exact hyperbolic logarithm",error(r.flow.initial_velocity,g.log_map(x,y)),4e-10);
  s.check("Exact hyperbolic distance",r.length-g.distance(x,y),1e-9);
  s.check("Hyperbolic transverse stretch",r.maximum_stretch-std::sinh(r.length)/r.length,2e-8);
  pg::ShootingOptions options;
  options.max_backtracks=0;
  s.require("Undamped step can fail",pg::shoot_geodesic(g,x,y,{},options).status==ShootingStatus::no_descent);
  options.max_iterations=0;
  s.require("Iteration budget enforced",
    pg::shoot_geodesic(g,x,y,{},options).status==ShootingStatus::iteration_limit);
}

// GeographicLib inverse geodesic crossing the antimeridian.
struct Ellipsoid {
  static constexpr std::size_t n=2;
  template<class T> pg::Matrix<T,n> operator()(const std::array<T,n>& x) const {
    using std::sin;
    using std::cos;
    constexpr double f=1./298.257223563,e2=f*(2.-f);
    const auto h=1.-e2*sin(x[0])*sin(x[0]);
    return {{{(1.-e2)*(1.-e2)/(h*h*h),0.},{0.,cos(x[0])*cos(x[0])/h}}};
  }
};

void ellipsoid(Suite& s) {
  constexpr double rad=pi/180.;
  const P x{35.*rad,139.*rad},y{37.*rad,238.*rad};
  const Ellipsoid g;
  auto bearing=[&](P a,P u) {
    return std::atan2(std::sqrt(g(a)[1][1])*u[1],std::sqrt(g(a)[0][0])*u[0]);
  };
  const auto r=pg::shoot_geodesic(g,x,y,{});
  s.require("Oblate geodesic crosses the antimeridian",r.converged());
  s.check("GeographicLib inverse length",r.length-1.3269693561844649,1e-9);
  s.check("GeographicLib initial azimuth",bearing(x,r.flow.initial_velocity)-54.38821366855708*rad,1e-9,"rad");
  s.check("GeographicLib final azimuth",bearing(y,r.flow.velocity)-123.51168859620998*rad,1e-9,"rad");
  s.check("GeographicLib reduced length",r.minimum_stretch*r.length-.9704711752847064,2e-9);
}

struct Mixed {
  static constexpr std::size_t n=2;
  template<class T> pg::Matrix<T,n> operator()(const std::array<T,n>& p) const {
    return {{{1.,0.},{0.,p[0]*p[0]-.01}}};
  }
};

void invalid(Suite& s) {
  const auto inf=std::numeric_limits<double>::infinity();
  const pg::Euclidean<2> g;
  s.require("Invalid target",rejected([&]{pg::shoot_geodesic(g,{},{inf,0.},{});}));
  s.require("Invalid tangent",rejected([&]{pg::shoot_geodesic(g,{},{},{0.,inf});}));
  s.require("Interior signature change",rejected([&]{
    pg::shoot_geodesic(Mixed{},{-.5,0},{.5,0},{1.,0.});
  }));
  s.require("Singular chart",rejected([&]{pg::shoot_geodesic(pg::PolarPlane{},{},{1.,2.},{});}));
  pg::ShootingOptions o;
  o.tolerance=0.;
  s.require("Invalid tolerance",rejected([&]{pg::shoot_geodesic(g,{},{},{},o);}));
  o={};
  o.max_refinements=std::numeric_limits<std::size_t>::max();
  s.require("Impossible doubling budget",rejected([&]{pg::shoot_geodesic(g,{},{},{},o);}));
}
}  // namespace

int main() {
  Suite s;
  flat(s);
  sphere(s);
  ball(s);
  ellipsoid(s);
  invalid(s);
  return s.done();
}
