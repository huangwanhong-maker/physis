#include <physis/radiation/geodesic_transfer.hpp>
#include <physis/spacetime/models.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace {
using namespace physis::radiation;
using physis::geometry::contract;
using calx::verification::Suite;
namespace space=physis::spacetime;
constexpr double pi=std::numbers::pi;
constexpr RayCamera camera{{},{1,0,0,0},{0,0,0,1},{0,1,0,0},{0,0,1,0}};

template<class F> bool rejects(F f) {
  try { f(); } catch (const std::exception&) { return true; }
  return false;
}

double error(const RayVector& a,const RayVector& b) {
  double worst=0;
  for (int i=0; i<4; ++i) worst=std::max(worst,std::abs(a[i]-b[i]));
  return worst;
}

PlasmaFrame rest(const RayPoint&) { return {{1.,0.,0.,0.}}; }

void flat(Suite& s) {
  const space::MinkowskiCartesian metric;
  // Photon k=(1,0,0,-1). A transverse boost by 0.6 gives E=1.25
  // and changes the representative of e1 to e1+0.6 k.
  const auto moving=[](const RayPoint&) {
    return PlasmaFrame{{1.25,.75,0.,0.},RayVector{1.6,.4,1.,-2.6}}; // e1' + e2 + 2k - .8u
  };
  auto path=trace_ray(metric,camera,{2.,8,3.},moving);
  const auto& far=path.samples.front();
  s.check("past endpoint",error(path.flow.position,{-2.,0.,0.,2.}),1e-14);
  s.check("source-first midpoint",far.point.affine_distance-1.875,1e-14);
  s.check("future photon in coefficient callback",error(far.point.photon,{1.,0.,0.,-1.}),0.);
  s.check("transverse Doppler frequency shift",far.segment.g-.8,1e-14);
  s.check("comoving path with metric scale",far.segment.length_m-.9375,1e-14);
  s.check("screen representative in moving fluid frame",error(far.screen[0],{.6,1.,0.,-.6}),1e-14);
  s.check("gauge independent screen angle",far.segment.angle-pi/4,1e-14);
  s.check("rest-space photon aberration",error(far.direction,{-.45,-.75,0.,-.8}),1e-14);
  s.check("angular distance in metres",path.angular_diameter_m()-6.,1e-14);
  double frequency_error=0;
  auto result=path.transfer(2e9,[&](const RaySample&,double hz) {
    frequency_error=std::max(frequency_error,std::abs(hz/2.5e9-1.));
    return PolarizedCoefficients{{1.,.5}};
  });
  s.check("local frequency seen by plasma",frequency_error,1e-14);
  s.check("optically thin beaming through moving slab",result.observed.I-7.5*.8*.8*.8,1e-13);
  s.check("projected linear source",result.observed.U/result.observed.I-.5,1e-14);
  s.check("projected Q",result.observed.Q,1e-14);

  const auto screens=trace_ray(metric,camera,{2.,2},rest);
  const auto layered=screens.transfer(1e9,[](const RaySample& sample,double) {
    if (sample.point.position[3]>1.) return PolarizedCoefficients{{1.,1.}};
    return PolarizedCoefficients{{},{},{0.,0.,pi/2}};
  });
  s.check("near screen acts after distant emitter",layered.observed.U-1.,1e-14);
  const auto oblique=trace_ray(metric,camera.pixel(.3,-.4),{3.,4},rest);
  const double scale=3./std::sqrt(1.25);
  s.check("pinhole direction",error(oblique.flow.position,{-3.,.3*scale,-.4*scale,scale}),1e-14);
  s.check("flat Jacobi map at oblique pixel",oblique.optics.signed_area-9.,1e-13);
}

// Flat Cartesian coordinates after rotating the x,y axes by rate*z.
// This gives a nonzero connection and an exactly known screen twist.
struct Twisted {
  static constexpr std::size_t n=4;
  double rate;
  template<class T>
  physis::geometry::Matrix<T,4> operator()(const std::array<T,4>& x) const {
    physis::geometry::Matrix<T,4> g{};
    g[0][0]=T(-1.);
    g[1][1]=g[2][2]=T(1.);
    g[1][3]=g[3][1]=-rate*x[2];
    g[2][3]=g[3][2]=rate*x[1];
    g[3][3]=1.+rate*rate*(x[1]*x[1]+x[2]*x[2]);
    return g;
  }
};

void screen_transport(Suite& s) {
  constexpr double w=.67,L=2.2;
  const auto path=trace_ray(Twisted{w},camera,{L,64},[](const RayPoint&) {
    return PlasmaFrame{camera.velocity,camera.first};
  });
  double worst=0;
  for (const auto& sample : path.samples) {
    const auto angle=w*sample.point.position[3];
    worst=std::max({worst,std::abs(sample.segment.angle-angle),
      error(sample.screen[0],{0.,std::cos(angle),-std::sin(angle),0.})});
  }
  s.check("parallel screen in rotating flat chart",worst,1e-9);
  const auto source=[](const RaySample&,double){return PolarizedCoefficients{{1.,.6}};};
  const auto image=path.transfer(1.,source).observed;
  s.check("continuous twist analytic Q",image.Q-.6*std::sin(2*w*L)/(2*w),2e-5);
  s.check("continuous twist analytic U",image.U-.6*(1.-std::cos(2*w*L))/(2*w),1e-4);
  const auto fixed=trace_ray(Twisted{w},camera,{L,64},[](const RayPoint& p) {
    const auto angle=w*p.position[3];
    return PlasmaFrame{camera.velocity,RayVector{0.,std::cos(angle),-std::sin(angle),0.}};
  });
  s.check("inertial source has no spurious chart rotation",fixed.transfer(1.,source).observed.U,1e-9);
}

void expansion(Suite& s) {
  const space::DeSitterFlat metric{5.};
  constexpr double L=2.,H=.2,m_per_unit=3.;
  const auto calculate=[&](std::size_t n){return trace_ray(metric,camera,{L,n,m_per_unit,2},rest);};
  const auto coarse=calculate(16),fine=calculate(32);
  // Along the past ray a(lambda)=1-H lambda, chi=lambda/a.
  s.check("expanding-chart time",fine.flow.position[0]-std::log(1.-H*L)/H,5e-10);
  s.check("comoving distance",fine.flow.position[3]-L/(1.-H*L),1e-9);
  s.check("angular diameter in expanding chart",fine.angular_diameter_m()-m_per_unit*L,1e-9);
  double worst=0;
  for (const auto& sample : fine.samples)
    worst=std::max(worst,std::abs(sample.segment.g-(1.-H*sample.point.affine_distance)));
  s.check("cosmological frequency factors",worst,5e-10);
  const auto source=[](const RaySample&,double){return PolarizedCoefficients{{1.}};};
  const auto analytic=m_per_unit*(L-H*L*L+H*H*L*L*L/3.);
  const auto a=coarse.transfer(1.,source).observed.I-analytic;
  const auto b=fine.transfer(1.,source).observed.I-analytic;
  s.check("redshifted integrated emissivity",b,8e-5);
  s.check("cosmological transfer midpoint convergence",a/b-4.,.001);
}

RayCamera oblique(const space::Kerr& hole) {
  const RayVector x{0.,10.,1.12,.15};
  const auto g=hole(x);
  RayVector azimuth{-g[0][3]/g[0][0],0.,0.,1.};
  const auto length=std::sqrt(contract(g,azimuth,azimuth));
  for (auto& v : azimuth) v/=length;
  const RayCamera centre{x,{1/std::sqrt(-g[0][0]),0,0,0},{0,-1/std::sqrt(g[1][1]),0,0},
                         {0,0,1/std::sqrt(g[2][2]),0},azimuth};
  return centre.pixel(.28,-.21);
}

void kerr_reference(Suite& s) {
  const space::Kerr hole{1.,.65};
  const auto frame=[](const RayPoint& point) {
    RayVector u{1.,0.,0.,.055};
    const double n=std::sqrt(-contract(point.metric,u,u));
    for (auto& x : u) x/=n;
    return PlasmaFrame{u,RayVector{0.,.31,1.,.45}};
  };
  const auto coefficients=[](const RaySample&,double hz) {
    const double E=hz/2.3e11,j=std::pow(E,-1.2),a=std::pow(E,-1.8),r=1/(E*E);
    return PolarizedCoefficients{{.3*j,.12*j,-.07*j,.015*j},{.2*a,.04*a,.03*a,-.008*a},{-.11*r,.14*r,.35*r}};
  };
  const auto coarse=trace_ray(hole,oblique(hole),{5.,32},frame);
  const auto fine=trace_ray(hole,oblique(hole),{5.,64},frame);
  // Separate SciPy DOP853 integration, complex-step metric derivatives
  // and directly differenced nearby null geodesics, see guide.
  constexpr RayVector endpoint{-6.005594012520437,5.916496186303894,1.3492855651433178,-.0273831806698288};
  s.check("Kerr endpoint vs DOP853",error(fine.flow.position,endpoint),2e-10);
  s.check("Kerr ray RK4 convergence",error(coarse.flow.position,endpoint)/error(fine.flow.position,endpoint)-16.,1.);
  s.check("Kerr basis vs independent parallel transport",error(fine.flow.parallel(oblique(hole).first),
          {.0398184085572625,.357524320004085,.1506209676546265,.0224538325035919}),1e-10);
  s.check("Jacobi differential vs nearby rays",error({fine.optics.matrix[0][0],fine.optics.matrix[0][1],
          fine.optics.matrix[1][0],fine.optics.matrix[1][1]},
          {5.01396218354796,-.0163987329418692,-.0163991551492708,4.986093089486631}),2e-8);
  s.require("Kerr null and tetrad defects",fine.max_null_error<4e-11 && fine.max_frame_error<4e-11);
  s.check("composed covariant Wronskian",fine.flow.defect().wronskian,1e-7);
  constexpr Stokes background{.15,.06,.03,-.03};
  const auto a=coarse.transfer(2.3e11,coefficients,background);
  const auto b=fine.transfer(2.3e11,coefficients,background);
  const auto discrepancy=[](Stokes x) {
    return error({x.I,x.Q,x.U,x.V},{.861480634166602,.2519632126442333,.169780053809865,-.0454330232636157});
  };
  s.check("all Stokes through rotating Kerr plasma vs DOP853",discrepancy(b.observed),5e-6);
  s.check("Kerr transfer refinement",discrepancy(a.observed)/discrepancy(b.observed)-4.,.01);
  s.check("Kerr optical depth",b.optical_depth-.9649721975133979,2e-6);
  s.check("Kerr signed rotation depth",b.rotation_depth-1.6737246807423858,4e-6);
  s.require("coarse trajectory guard",rejects([&]{trace_ray(hole,oblique(hole),{5.,3,1.,1,1e-10},frame);}));
}

void guards(Suite& s) {
  const space::MinkowskiCartesian flat;
  auto bad=camera;
  bad.second=bad.first;
  s.require("reject collapsed camera screen",rejects([&]{trace_ray(flat,bad,{1.,4},rest);}));
  s.require("reject degenerate axis",rejects([&]{trace_ray(flat,camera,{1.,4},[](const RayPoint& p){
    return PlasmaFrame{camera.velocity,p.photon};
  });}));
  s.require("reject past velocity",rejects([&]{trace_ray(flat,camera,{1.,4},[](const RayPoint&){
    return PlasmaFrame{{-1.,0.,0.,0.}};
  });}));
  s.require("reject nonunit fluid",rejects([&]{trace_ray(flat,camera,{1.,4},[](const RayPoint&){
    return PlasmaFrame{{1.,.2,0.,0.}};
  });}));
  s.require("reject nonpositive scale",rejects([&]{trace_ray(flat,camera,{1.,4,-1.},rest);}));
  s.require("reject no substeps",rejects([&]{trace_ray(flat,camera,{1.,4,1.,0},rest);}));
  s.require("reject excessive path storage",rejects([&]{trace_ray(flat,camera,
           {1.,std::numeric_limits<std::size_t>::max()},rest);}));
  s.require("require Lorentzian geometry",rejects([&]{trace_ray(physis::geometry::Euclidean<4>{},camera,{1.,1},rest);}));
}
}  // namespace

int main() {
  Suite s;
  flat(s);
  screen_transport(s);
  expansion(s);
  kerr_reference(s);
  guards(s);
  return s.done();
}
