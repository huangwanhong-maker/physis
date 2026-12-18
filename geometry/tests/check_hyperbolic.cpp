#include <physis/geometry/hyperbolic.hpp>
#include <physis/geometry/geodesic.hpp>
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

template<class F> bool rejected(F f) {
  try { f(); }
  catch (const std::logic_error&) { return true; }
  catch (const std::overflow_error&) { return true; }
  return false;
}
template<std::size_t n> double error(const pg::Point<n>& a, const pg::Point<n>& b) {
  double dev=0;
  for (std::size_t i=0; i<n; ++i) dev=std::hypot(dev,a[i]-b[i]);
  return dev;
}

void geometry(Suite& s) {
  const pg::PoincareBall<3> h(1.7);
  const V x{.3,-.12,.43}, y{-.5,.18,.24}, v{.3,.17,-.55};
  const auto k=pg::curvature(h,x);
  double dev=0;
  const double a=h.radius(), K=-1/(a*a);
  for (int i=0;i<3;i++)
    for (int j=0;j<3;j++)
      for (int l=0;l<3;l++)
        for (int m=0;m<3;m++)
          dev=std::max(dev,std::abs(k.Riemann[i][j][l][m] -
            K*((i==l ? k.g[j][m] : 0.)-(i==m ? k.g[j][l] : 0.))));
  s.check("Constant curvature tensor by second-order jets",dev,2e-14);
  s.check("Scalar curvature with physical radius",k.scalar-6*K,2e-14);
  const auto X=h.hyperboloid(x),Y=h.hyperboloid(y);
  const auto d=h.distance(x,y);
  const auto inner=X[0]*Y[0]-X[1]*Y[1]-X[2]*Y[2]-X[3]*Y[3];
  s.check("Lorentzian distance formula",d-a*std::acosh(inner/(a*a)),2e-15);
  s.check("Hyperboloid inverse",error(x,h.from_hyperboloid(X)),2e-15);
  const auto H=h.half_space(x), J=h.half_space(y);
  s.check("Upper half-space distance",d-2*a*std::asinh(error(H,J)/(2*std::sqrt(H.back()*J.back()))),3e-15);
  s.check("Half-space inverse",error(x,h.from_half_space(H)),2e-15);
  const auto L=h.log_map(x,y);
  s.check("Log has geodesic length",h.tangent_norm(x,L)-d,2e-15);
  s.check("Exponential of logarithm",error(h.exp_map(x,L),y),2e-15);
  const auto forward=h.parallel_transport(x,y,v);
  s.check("Transport preserves metric norm",h.tangent_norm(x,v)-h.tangent_norm(y,forward),2e-15);
  s.check("Transport reverse",error(v,h.parallel_transport(y,x,forward)),2e-15);
  auto backward=h.log_map(y,x);
  for (auto& q : backward) q=-q;
  s.check("Transport of geodesic tangent",error(backward,h.parallel_transport(x,y,L)),2e-15);
  s.require("Stationary geodesic",h.exp_map(x,{})==x && h.log_map(x,x)==V{} &&
    h.parallel_transport(x,x,v)==v && h.distance(x,x)==0.);
  const auto other=pg::PoincareBall<3>(4.1);
  s.check("Distance scales with radius",other.distance(x,y)/d-4.1/a,2e-15);
  dev=0;
  for (int i=0;i<=32;i++) {
    const double t=i/32.;
    const auto z=h.interpolate(x,y,t);
    dev=std::max({dev,std::abs(h.distance(x,z)-d*t),std::abs(h.distance(y,z)-d*(1-t)),
                 error(z,h.interpolate(y,x,1-t))});
  }
  s.check("Constant speed and reversal",dev,3e-15);
  // Integrate both geodesic and parallel transport equations using only
  // the independent chart Christoffel routine, with affine horizon one.
  using State=std::array<double,9>;
  State data{x[0],x[1],x[2],L[0],L[1],L[2],v[0],v[1],v[2]};
  const auto equations=[&](const State& q,State& out) {
    const auto G=pg::christoffel(h,{q[0],q[1],q[2]});
    out={};
    for (int i=0;i<3;i++) {
      out[i]=q[3+i];
      for (int j=0;j<3;j++)
        for (int k=0;k<3;k++) {
          out[3+i]-=G[i][j][k]*q[3+j]*q[3+k];
          out[6+i]-=G[i][j][k]*q[3+j]*q[6+k];
        }
    }
  };
  for (int i=0;i<512;i++) calx::integrators::rk4<9>(equations,data,1./512);
  s.check("Direct geodesic integration",error(y,{data[0],data[1],data[2]}),2e-11);
  s.check("Direct parallel transport integration",error(forward,{data[6],data[7],data[8]}),2e-11);
}

void triangles(Suite& s) {
  const pg::PoincareBall<2> h{2.};
  const P x{-.24,.19}, y{.56,.21}, z{.23,.65};
  const double area=h.triangle_area(x,y,z);
  const double pi=std::numbers::pi;
  const auto angle=[&](const P& a,const P& b,const P& c) {
    const auto u=h.log_map(a,b), v=h.log_map(a,c);
    return std::atan2(std::abs(u[0]*v[1]-u[1]*v[0]),u[0]*v[0]+u[1]*v[1]);
  };
  const double defect=pi-angle(x,y,z)-angle(y,z,x)-angle(z,x,y);
  s.check("Gauss-Bonnet triangle area",area-4*defect,5e-15);
  s.check("Area invariant under reordering",h.triangle_area(z,y,x)-area,1e-15);
  s.check("Degenerate triangle has no area",h.triangle_area(x,y,h.interpolate(x,y,.6)),1e-15);
  // On a diameter the exact area vanishes even at the last few
  // representable points. Direction subtraction used to produce 1e-3.
  const P edge{.45359612142557726,.89120736006143531};
  s.check("Near-boundary diameter remains collinear",
          h.triangle_area(edge,{},P{edge[0]/2,edge[1]/2}),1e-14);
  // At the origin the unit-radius area is 2 atan2(|det(u,v)|,1-u·v).
  // Independent reference from the exact binary64 inputs at 90 digits.
  const P u{.59999999999999987,.79999999999999993};
  const auto permutations=[&](const P& v,double unit_area) {
    const std::array vertices{P{},u,v};
    std::array indices{0,1,2};
    double deviation=0;
    do {
      const double result=h.triangle_area(vertices[indices[0]],vertices[indices[1]],vertices[indices[2]]);
      deviation=std::max(deviation,std::abs(result-4*unit_area));
    } while (std::next_permutation(indices.begin(),indices.end()));
    return deviation;
  };
  s.check("All permutations with one near-boundary point",
          permutations({1./3,-.2},.765797434091886665),2e-14);
  s.check("All permutations with neighboring near-boundary points",
          permutations({.5999999999999998,.8},1.1334584350470127),2e-14);
  auto w=h.parallel_transport(x,y,{1.,0.});
  w=h.parallel_transport(y,z,w);
  w=h.parallel_transport(z,x,w);
  s.check("Negative curvature gives clockwise holonomy",std::atan2(w[1],w[0])+defect,1e-15);
  const auto a=h.from_half_space({0.,2.}),b=h.from_half_space({0.,5.});
  s.check("Vertical geodesic length",h.distance(a,b)-2*std::log(2.5),1e-15);
  s.check("Height is geometric at midpoint",h.half_space(h.interpolate(a,b,.5)).back()-std::sqrt(10.),2e-15);
}

void means(Suite& s) {
  const pg::PoincareBall<2> h;
  const std::array points{P{.5,.21},P{-.41,.06},P{.1,-.7},P{-.5,-.35}};
  const std::array weights{3.,1.,2.,4.};
  const auto result=h.frechet_mean(points,weights,1e-13);
  s.require("Converged damped Newton mean",result.converged && result.gradient_norm<=1e-13);
  // tests/hyperbolic_reference.py solves in hyperboloid coordinates.
  s.check("mpmath weighted Fréchet mean",error(result.point,{-.08403438852626962879,-.20342982473377490675}),1e-13);
  s.check("mpmath variance",result.variance-1.70270149338747194737,2e-15);
  const auto other=pg::PoincareBall<2>{3.}.frechet_mean(points,weights,1e-13);
  s.check("Mean independent of curvature radius in ball coordinates",error(result.point,other.point),1e-14);
  s.check("Variance scales quadratically",other.variance/result.variance-9.,3e-15);
  const auto two=h.frechet_mean(points,std::array{1.,3.,0.,0.});
  s.check("Two nonzero weights give exact geodesic division",
          error(two.point,h.interpolate(points[0],points[1],.75)),1e-11);
  const auto unfinished=h.frechet_mean(points,weights,1e-13,0);
  s.require("Iteration limit reported",!unfinished.converged && unfinished.iterations==0 &&
    unfinished.variance>result.variance);
  const auto radial=h.frechet_mean(std::array{P{.99,0.},P{-.995,0.},P{0.,.9},P{0.,-.9}});
  s.require("Dispersed symmetric data converge",radial.converged && std::abs(radial.point[1])<1e-12);
  s.require("No negative weights",rejected([&]{h.frechet_mean(points,std::array{-1.,1.,3.,5.});}));
  s.require("No zero total",rejected([&]{h.frechet_mean(points,std::array<double,4>{});}));
}

void limits(Suite& s) {
  const pg::PoincareBall<2> h;
  const double e=std::nextafter(1.,0.);
  s.check("Distance near ideal boundary remains finite",
          h.distance({0.,0.},{e,0.})-std::log((1.+e)/(1.-e)),8e-15);
  s.check("Opposite near-boundary points have origin midpoint",error(h.interpolate({e,0.},{-e,0.},.5),{}),1e-15);
  const double x=.2, y=std::nextafter(x,.5);
  s.check("Nearby points avoid acosh cancellation",
          h.distance({x,0.},{y,0.})*(1-x*x)/(2*(y-x))-1.,1e-15);
  s.require("Boundary points rejected",rejected([&]{h.distance({1.,0.},{});}));
  s.require("Null hyperboloid point rejected",rejected([&]{h.from_hyperboloid({1.,1.,0.});}));
  s.require("Future sheet required",rejected([&]{h.from_hyperboloid({-1.,0.,0.});}));
  s.require("Half-space boundary rejected",rejected([&]{h.from_half_space({-.1,0.});}));
  s.require("Unrepresentable exponential rejected",rejected([&]{h.exp_map({},{100.,0.});}));
  s.require("Nonfinite tangent rejected",rejected([&]{h.exp_map({},{std::numeric_limits<double>::infinity(),0.});}));
  s.require("Invalid radius rejected",rejected([]{pg::PoincareBall<2> bad(0.);}));
}
}  // namespace

int main() {
  Suite s;
  geometry(s);
  triangles(s);
  means(s);
  limits(s);
  return s.done();
}
