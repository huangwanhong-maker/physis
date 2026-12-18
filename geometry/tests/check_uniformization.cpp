#include <physis/geometry/uniformization.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace pg=physis::geometry;
namespace {
using calx::verification::Suite;
using calx::verification::max_difference;
using Surface=pg::SurfaceGeometry;
using Mesh=Surface::Mesh;
using Model=pg::ConformalSurface;
using Status=pg::UniformizationStatus;
using Field=std::vector<double>;
constexpr double pi=std::numbers::pi;
template<class F> bool rejected(F f) {
  try { f(); }
  catch (const std::logic_error&) { return true; }
  return false;
}

Mesh cone(std::size_t m,double height) {
  Mesh mesh;
  mesh.points.push_back({0.,0.,height});
  for (std::size_t i=0; i<m; ++i) {
    const double theta=2*pi*i/m;
    mesh.points.push_back({std::cos(theta),std::sin(theta),0.});
    mesh.triangles.push_back({0,i+1,(i+1)%m+1});
  }
  return mesh;
}
Mesh grid(std::size_t n) {
  Mesh mesh;
  for (std::size_t i=0; i<n*n; ++i) {
    mesh.points.push_back({double(i%n),double(i/n),0.});
    if (i%n+1<n && i/n+1<n) {
      mesh.triangles.push_back({i,i+1,i+1+n});
      mesh.triangles.push_back({i,i+1+n,i+n});
    }
  }
  return mesh;
}
Surface patch() {
  auto g=grid(3);
  constexpr std::array<double,9> h{0.,.1,.08,.18,.53,.16,-.08,.25,-.14};
  for (int i=0; i<9; ++i) g.points[i][2]=h[i];
  return Surface(std::move(g));
}
Surface tetra() {
  // Equilateral base, apex at distance 1.5 from every base vertex.
  const double r=std::sqrt(3.)/6.;
  return Surface({{{0.,0.,0.},{1.,0.,0.},{.5,3*r,0.},{.5,r,std::sqrt(2.25-1./3)}},
                  {{0,2,1},{0,1,3},{1,2,3},{2,0,3}}});
}

void differentials(Suite& s) {
  const auto base=patch();
  const Model scaled(base);
  const auto circles=Model::tangent_circles(base,{1.,.6,.9,.5,.8,.4,.3,1.,1.});
  const auto g=scaled.metric(Field(9));
  s.check("Initial metric agrees with embedded angle defects",
    max_difference(g.curvature,base.angle_defect()),3e-15);
  double dw=0;
  for (std::size_t e=0; e<base.edges().size(); ++e)
    dw=std::max(dw,std::abs(base.edges()[e].weight-g.weight[e]));
  s.check("Derivative weights agree with embedded cotangents",dw,3e-15);
  const Field u{.07,-.16,.1,-.08,.01,.03,.11,.12,.04};
  const Field du{.1,-.3,.5,-.9,.6,.3,-.8,.1,.5};
  for (const auto* m : {&scaled,&circles}) {
    const auto variation=m->curvature_variation(u,du);
    const auto other=m->curvature_variation(u,u);
    const auto null=m->curvature_variation(u,Field(9,1.));
    s.check("Uniform rescaling is in the kernel",max_difference(null,Field(9)),0.);
    s.check("Symmetry of curvature differential",std::inner_product(u.begin(),u.end(),variation.begin(),0.)-
             std::inner_product(du.begin(),du.end(),other.begin(),0.),4e-16);
    auto eval=[&](double h) {
      auto y=u;
      for (int i=0; i<9; ++i) y[i]+=h*du[i];
      return m->metric(y).curvature;
    };
    constexpr double h=1.e-4;
    const auto a=eval(-2*h),b=eval(-h),c=eval(h),d=eval(2*h);
    Field fd(9);
    for (int i=0; i<9; ++i) fd[i]=(a[i]-8*b[i]+8*c[i]-d[i])/(12*h);
    s.check(m->uses_circles() ? "Tangency Hessian vs five-point stencil" :
      "Scaling Hessian vs five-point stencil",max_difference(fd,variation),4e-11);
    const auto k=m->metric(u).curvature;
    s.check("Discrete Gauss-Bonnet on a disk",std::accumulate(k.begin(),k.end(),0.)-2*pi,4e-15);
  }
}

void reference(Suite& s) {
  // tests/uniformization_reference.py uses SciPy, numerical derivatives
  // and the ordinary law of cosines. Prescribe four right-angle corners.
  const Model a(patch());
  const auto b=Model::tangent_circles(patch(),Field(9,1.));
  const Field ref_a{0.,-.009365656538006792,-.007053396410796577,-.013649938357296014,
    -.12182789139012232,-.0015105229981407524,-.10065093052039975,-.023567738203634614,-.11265438658795486};
  const Field ref_b{0.,-.564523045008212,-1.4458966320277564,-.5645230450082126,
    -.38887186283384273,-.5645230450082155,-1.445896632027757,-.5645230450082162,-5.860379081731246e-14};
  Field target(9);
  target[0]=target[2]=target[6]=target[8]=pi/2;
  for (const auto* m : {&a,&b}) {
    auto fit=m->prescribe(target);
    s.require("Rectangle prescription closes including gauge vertex",
      fit.converged() && fit.residual<1e-10 && fit.metric.log_scale[0]==0.);
    s.check(m->uses_circles() ? "SciPy radii for rectangular packing" : "SciPy scales for terrain patch",
      max_difference(fit.metric.log_scale,m->uses_circles() ? ref_b : ref_a),3e-10);
    const auto disk=m->develop(fit.metric.log_scale);
    s.require("Developed rectangle is embedded",disk.map.diagnostics().embedding());
    s.check("Developed metric closes on all edges",disk.maximum_relative_edge_error,2e-10);
    const auto& p=disk.map.coordinates();
    s.check("Four right angles give parallel opposite sides",std::hypot(p[0][0]+p[8][0]-p[2][0]-p[6][0],
      p[0][1]+p[8][1]-p[2][1]-p[6][1]),4e-10);
    auto shifted=fit.metric.log_scale;
    for (auto& x : shifted) x+=.7;
    const auto g=m->metric(shifted);
    s.check("Global log offset preserves curvature",max_difference(g.curvature,fit.metric.curvature),6e-15);
    s.check("Global log offset rescales lengths",g.length[3]/fit.metric.length[3]-std::exp(.7),1e-15);
  }
}

void exact(Suite& s) {
  const Model g(tetra());
  const auto r=g.prescribe(Field(4,pi));
  s.require("Closed sphere triangulation solved",r.converged());
  s.check("Apex scale giving regular tetrahedron",r.metric.log_scale[3]+2*std::log(1.5),1e-10);
  s.check("Every tetrahedral edge normalized",max_difference(r.metric.length,Field(6,1.)),1e-10);
  const auto q=g.prescribe(Field(4,pi),{},Field(4,-.25));
  s.check("Retained input gauge",q.metric.log_scale[3]-r.metric.log_scale[3]+.25,1e-12);
  const Model steep{Surface(cone(6,10.))};
  const auto f=steep.flatten();
  s.require("Backtracking avoids violating triangle inequalities",f.converged() && f.backtracks>0);
  s.check("A cone becomes a regular hexagon",f.metric.log_scale[0]+std::log(101.),5e-12);
  s.check("Pinned boundary scales preserved",max_difference(
    std::span<const double>(f.metric.log_scale).subspan(1),Field(6)),0.);
  const auto hex=steep.develop(f.metric.log_scale);
  s.require("A point in the developed disk lifts to the source cone",
    !hex.maximum_relative_circle_overlap && hex.map.locate({.25,.1}).has_value());

  // 3, 9 and 40 tangent unit circles surrounding the central circle.
  double err=0,overlap=0;
  for (std::size_t n : {3,9,40}) {
    const auto m=Model::tangent_circles(Surface(cone(n,5.)),Field(n+1,1.));
    const auto fit=m.flatten();
    s.require("Tangency flower converges",fit.converged());
    err=std::max(err,std::abs(fit.metric.radii[0]+1.-1./std::sin(pi/n)));
    const auto disk=m.develop(fit.metric.log_scale);
    overlap=std::max(overlap,disk.maximum_relative_circle_overlap.value());
  }
  s.check("Central radius from circular symmetry",err,3e-12);
  s.check("Packing passes global overlap check",overlap,5e-12);
  // A simple disk can still have two nonadjacent disks overlapping.
  Surface pair({{{0,0,0},{1,0,0},{0,1,0},{0,-1,0}},{{0,1,2},{1,0,3}}});
  const auto model=Model::tangent_circles(pair,{.01,1.,1.,1.});
  const auto disk=model.develop(Field(4));
  s.require("Embedded centers alone do not certify a packing",
    disk.map.diagnostics().embedding() && disk.maximum_relative_circle_overlap.value()>.7);
}

void mobius(Suite& s) {
  // The reciprocal map w=1/z scales chords by 1/(|z_i||z_j|).
  // Prescribe only the boundary log scales and zero interior curvature.
  constexpr std::size_t side=13;
  auto mesh=grid(side);
  Field exact(mesh.points.size());
  for (std::size_t i=0; i<mesh.points.size(); ++i) {
    auto& p=mesh.points[i];
    p={2.+p[0]/(side-1),1.+p[1]/(side-1),0.};
    exact[i]=-std::log(p[0]*p[0]+p[1]*p[1]);
  }
  const Model m{Surface(std::move(mesh))};
  // Start with a smooth extension that perturbs all interior nodes.
  auto guess=exact;
  for (std::size_t i=0; i<guess.size(); ++i) if (!m.surface().boundary()[i]) guess[i]+=.15;
  const auto r=m.flatten(guess);
  s.require("Reciprocal map uses a sparse interior solve",r.converged() && r.cg_iterations>10);
  s.check("Möbius scale recovery on 169 vertices",max_difference(r.metric.log_scale,exact),5e-10);
  const auto d=m.develop(r.metric.log_scale);
  s.require("Reciprocal chart passes embedding checks",d.map.diagnostics().embedding());
  const auto& p=d.map.coordinates();
  // Compare a long nonedge chord as a global check on the tree unfolding.
  const double expected_real=2./5.-3./13.,expected_imag=1./5.-2./13.;
  s.check("Möbius opposite corners",std::hypot(p.front()[0]-p.back()[0],p.front()[1]-p.back()[1])-
    std::hypot(expected_real,expected_imag),1e-10);
  pg::UniformizationOptions o;
  o.cg_iterations=1;
  s.require("Unresolved linear solve is visible",m.flatten(guess,o).status==Status::linear_failure);
}

void invalid(Suite& s) {
  const Model steep{Surface(cone(6,10.))};
  const Model closed(tetra());
  const auto circles=Model::tangent_circles(tetra(),Field(4,1e-300));
  const auto enlarged=circles.metric(Field(4,710.));
  s.check("Large log change with compensating small radius",
    enlarged.curvature[0]-pi,5e-15);
  const auto opposite=Model::tangent_circles(tetra(),Field(4,1e300)).metric(Field(4,-710.));
  s.check("Large negative log change with large radius",opposite.radii[0]*enlarged.radii[0]-1.,2e-13);
  s.require("A radius that cannot be represented is rejected",rejected([&]{
    circles.metric(Field(4,-710.));
  }));
  s.require("Full targets must pass Gauss-Bonnet",rejected([&]{closed.prescribe(Field(4));}));
  s.require("Angle sum must be strictly positive",rejected([&]{
    closed.prescribe(Field{2*pi,pi,pi/2,pi/2});
  }));
  s.require("Closed mesh is not automatically flattened",rejected([&]{closed.flatten();}));
  s.require("Closed mesh has no disk development",rejected([&]{closed.develop(Field(4));}));
  s.require("Curved cone cannot be developed without a cut",rejected([&]{steep.develop(Field(7));}));
  s.require("Invalid prescribed metric rejected",rejected([&]{
    auto u=Field(7); u[0]=-20.; steep.metric(u);
  }));
  s.require("Invalid log scale rejected",rejected([&]{steep.metric(Field(7,std::numeric_limits<double>::infinity()));}));
  s.require("Wrong number of targets",rejected([&]{steep.prescribe(Field(2));}));
  s.require("Duplicate pins rejected",rejected([&]{steep.prescribe(Field(7),std::array<std::size_t,2>{1,1});}));
  s.require("Nonpositive base radius rejected",rejected([&]{Model::tangent_circles(tetra(),{1,0,1,1});}));
  pg::UniformizationOptions o;
  o.max_backtracks=0;
  s.require("Unsafe undamped step refused",steep.flatten({},o).status==Status::no_descent);
  o.max_iterations=0;
  s.require("Iteration failure explicit",steep.flatten({},o).status==Status::iteration_limit);
}
}  // namespace

int main() {
  Suite s;
  differentials(s);
  reference(s);
  exact(s);
  mobius(s);
  invalid(s);
  return s.done();
}
